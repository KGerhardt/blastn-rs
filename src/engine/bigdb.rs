//! Databases larger than memory (docs/plans/big_db.md): the memory budget,
//! whether the database can stay resident, the loop order, and the
//! stretches of a stretch-major pass with their page reads and releases.
//!
//! Nothing here changes output: it decides how parts are cut and in which
//! order the setups meet the subjects, both output-independent.

use crate::db::seqdb::NsqAdvice as Advice;
use crate::db::target::Target;

/// Where the memory budget came from (the `timing db` line).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Source {
    /// `BLAST_RS_MEM_BUDGET`
    Env,
    /// the process's cgroup v2 `memory.max` (or an ancestor's)
    CgroupV2,
    /// the process's cgroup v1 `memory.limit_in_bytes` (or an ancestor's)
    CgroupV1,
    /// `SLURM_MEM_PER_NODE`
    SlurmNode,
    /// `SLURM_MEM_PER_CPU` x the job's CPUs on the node
    SlurmCpu,
    /// `/proc/meminfo` `MemAvailable`
    MemAvailable,
    /// nothing readable: unlimited
    None,
}

impl Source {
    fn name(self) -> &'static str {
        match self {
            Source::Env => "env",
            Source::CgroupV2 => "cgroup2",
            Source::CgroupV1 => "cgroup1",
            Source::SlurmNode => "slurm_node",
            Source::SlurmCpu => "slurm_cpu",
            Source::MemAvailable => "memavailable",
            Source::None => "none",
        }
    }
}

/// A limit at or past this is "unlimited" (cgroup v1 writes 2^63 - 4096).
const UNLIMITED: u64 = 1 << 60;

fn read_u64(path: &str) -> Option<u64> {
    let s = std::fs::read_to_string(path).ok()?;
    let s = s.trim();
    if s == "max" {
        return None;
    }
    s.parse::<u64>().ok().filter(|&v| v < UNLIMITED)
}

/// The smallest finite limit of `file` in `root + path` and its ancestors.
fn cgroup_limit(root: &str, path: &str, file: &str) -> Option<u64> {
    let mut p = std::path::PathBuf::from(path.trim_start_matches('/'));
    let mut best: Option<u64> = None;
    loop {
        let full = std::path::Path::new(root).join(&p).join(file);
        if let Some(v) = full.to_str().and_then(read_u64) {
            best = Some(best.map_or(v, |b| b.min(v)));
        }
        if !p.pop() {
            break;
        }
    }
    best
}

/// The process's cgroup memory limit: v2 (`0::/path`) or v1 (a line whose
/// controllers include `memory`), the smallest of the cgroup and its
/// ancestors.
fn cgroup() -> Option<(u64, Source)> {
    let text = std::fs::read_to_string("/proc/self/cgroup").ok()?;
    let mut out: Option<(u64, Source)> = None;
    for line in text.lines() {
        let mut it = line.splitn(3, ':');
        let (_, ctl, path) = (it.next()?, it.next()?, it.next()?);
        let found = if ctl.is_empty() {
            cgroup_limit("/sys/fs/cgroup", path, "memory.max").map(|v| (v, Source::CgroupV2))
        } else if ctl.split(',').any(|c| c == "memory") {
            cgroup_limit("/sys/fs/cgroup/memory", path, "memory.limit_in_bytes").map(|v| (v, Source::CgroupV1))
        } else {
            None
        };
        if let Some(f) = found {
            if out.is_none_or(|o| f.0 < o.0) {
                out = Some(f);
            }
        }
    }
    out
}

/// Slurm's memory grant for this job on this node (MB in the environment).
fn slurm() -> Option<(u64, Source)> {
    let mb = |k: &str| std::env::var(k).ok().and_then(|v| v.trim().parse::<u64>().ok()).filter(|&v| v > 0);
    if let Some(n) = mb("SLURM_MEM_PER_NODE") {
        return Some((n << 20, Source::SlurmNode));
    }
    let per = mb("SLURM_MEM_PER_CPU")?;
    // the job's CPUs on this node: SLURM_CPUS_ON_NODE, else per task
    let cpus = ["SLURM_CPUS_ON_NODE", "SLURM_CPUS_PER_TASK"]
        .iter()
        .find_map(|k| std::env::var(k).ok().and_then(|v| v.trim().parse::<u64>().ok()))
        .unwrap_or(1)
        .max(1);
    Some((per * cpus << 20, Source::SlurmCpu))
}

fn mem_available() -> Option<u64> {
    let text = std::fs::read_to_string("/proc/meminfo").ok()?;
    let line = text.lines().find(|l| l.starts_with("MemAvailable:"))?;
    line.split_whitespace().nth(1)?.parse::<u64>().ok().map(|kb| kb << 10)
}

/// The run's memory budget, bytes, and where it came from: the smallest of
/// the cgroup limit, Slurm's grant and `MemAvailable`
/// (`BLAST_RS_MEM_BUDGET` overrides).
pub(crate) fn budget() -> (u64, Source) {
    static B: std::sync::OnceLock<(u64, Source)> = std::sync::OnceLock::new();
    *B.get_or_init(|| {
        if let Some(v) = std::env::var("BLAST_RS_MEM_BUDGET").ok().and_then(|v| v.parse::<u64>().ok()) {
            return (v, Source::Env);
        }
        let mut best = (u64::MAX, Source::None);
        for c in [cgroup(), slurm(), mem_available().map(|v| (v, Source::MemAvailable))].into_iter().flatten() {
            if c.0 < best.0 {
                best = c;
            }
        }
        best
    })
}

/// The loop order of a window's parts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Order {
    /// each part scans the whole database (today's)
    Query,
    /// the database stretch by stretch, every setup over each stretch
    Stretch,
}

/// What the run knows about its database before searching.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DbFit {
    /// the searched volumes' `.nsq` bytes (0: a `-subject` set)
    pub(crate) nsq_bytes: u64,
    pub(crate) budget: u64,
    pub(crate) source: Source,
    /// the database stays in memory while the parts scan it
    pub(crate) resident: bool,
    /// the order the windows' parts run in (when there is more than one)
    pub(crate) order: Order,
    /// a stretch's `.nsq` bytes (stretch-major)
    pub(crate) stretch_bytes: u64,
}

/// The database's fit: resident while its `.nsq` is at most half the
/// budget (placeholder until the Anvil grid, docs/plans/big_db.md); a
/// database that is not resident runs stretch-major, stretches an eighth of
/// the budget (two in flight). `BLAST_RS_DB_ORDER=query|stretch` forces the
/// order, `BLAST_RS_STRETCH_BYTES` the stretch size.
pub(crate) fn fit(tgt: &Target) -> DbFit {
    let (budget, source) = budget();
    let nsq_bytes = match tgt {
        Target::Db(db) => db.volumes.iter().map(|v| v.nsq_len() as u64).sum(),
        Target::Subjects(_) => 0,
    };
    let resident = matches!(tgt, Target::Subjects(_)) || nsq_bytes <= budget / 2;
    let forced = std::env::var("BLAST_RS_DB_ORDER").ok();
    let order = match forced.as_deref() {
        Some("stretch") if matches!(tgt, Target::Db(_)) => Order::Stretch,
        Some("query") => Order::Query,
        _ if resident => Order::Query,
        _ => Order::Stretch,
    };
    let stretch_bytes = std::env::var("BLAST_RS_STRETCH_BYTES")
        .ok()
        .and_then(|v| v.parse::<u64>().ok())
        .unwrap_or(budget / 8)
        .max(1);
    DbFit { nsq_bytes, budget, source, resident, order, stretch_bytes }
}

impl DbFit {
    /// The `timing db` line (BLAST_RS_TIMING).
    pub(crate) fn report(&self) -> String {
        format!("timing db nsq_bytes {} budget {} source {} resident {} order {} stretch_bytes {} read {}",
                self.nsq_bytes, self.budget, self.source.name(), u8::from(self.resident),
                match self.order { Order::Query => "query", Order::Stretch => "stretch" }, self.stretch_bytes,
                Read::get().name())
    }
}

/// How a stretch's pages come in (`BLAST_RS_STRETCH_READ`; measured,
/// docs/plans/big_db.md).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Read {
    /// page faults as the scan reaches them
    Fault,
    /// `MADV_WILLNEED` on the next stretch when one starts
    WillNeed,
    /// a helper thread reads the next stretch through the page cache
    /// (large `pread`s) while one is scanned
    Pread,
}

impl Read {
    pub(crate) fn get() -> Read {
        match std::env::var("BLAST_RS_STRETCH_READ").ok().as_deref() {
            Some("fault") => Read::Fault,
            Some("willneed") => Read::WillNeed,
            Some("pread") => Read::Pread,
            _ => Read::DEFAULT,
        }
    }

    /// chosen by the local measurement (docs/plans/big_db.md)
    const DEFAULT: Read = Read::WillNeed;

    fn name(self) -> &'static str {
        match self {
            Read::Fault => "fault",
            Read::WillNeed => "willneed",
            Read::Pread => "pread",
        }
    }
}

/// The searched OIDs cut into stretches of about `bytes` packed bytes each
/// (by the `.nin` offsets alone), at subject boundaries: index ranges into
/// `oids`. A subject larger than a stretch is a stretch of its own.
pub(crate) fn stretches(tgt: &Target, oids: &[usize], bytes: u64) -> Vec<std::ops::Range<usize>> {
    let mut out = Vec::new();
    let (mut start, mut acc) = (0usize, 0u64);
    for (k, &o) in oids.iter().enumerate() {
        let b = (tgt.plan_len(o) / 4 + 1) as u64;
        if k > start && acc + b > bytes {
            out.push(start..k);
            (start, acc) = (k, 0);
        }
        acc += b;
    }
    if start < oids.len() {
        out.push(start..oids.len());
    }
    out
}

/// The `.nsq` byte ranges of OIDs `oids[r]`, per volume: (volume index,
/// byte range).
fn byte_ranges(tgt: &Target, oids: &[usize], r: std::ops::Range<usize>) -> Vec<(usize, std::ops::Range<usize>)> {
    let Target::Db(db) = tgt else { return Vec::new() };
    let mut out: Vec<(usize, std::ops::Range<usize>)> = Vec::new();
    for &o in &oids[r] {
        let (v, i) = db.locate_index(o);
        let br = db.volumes[v].nsq_range(i);
        match out.last_mut() {
            Some((lv, lr)) if *lv == v && br.start <= lr.end + (1 << 16) => lr.end = lr.end.max(br.end),
            _ => out.push((v, br)),
        }
    }
    out
}

/// A stretch-major pass's page handling: the next stretch read ahead, a
/// finished one released (mapping and page cache), so the pass holds about
/// two stretches' pages.
pub(crate) struct Pages<'t> {
    tgt: &'t Target,
    oids: &'t [usize],
    read: Read,
    /// a `Read::Pread` read-ahead in flight
    ahead: Option<std::thread::JoinHandle<()>>,
}

impl<'t> Pages<'t> {
    pub(crate) fn new(tgt: &'t Target, oids: &'t [usize]) -> Self {
        Pages { tgt, oids, read: Read::get(), ahead: None }
    }

    /// Stretch `r` is about to be scanned; `next` comes after it.
    pub(crate) fn start(&mut self, next: Option<std::ops::Range<usize>>) {
        if let Some(h) = self.ahead.take() {
            let _ = h.join();
        }
        let Some(next) = next else { return };
        let Target::Db(db) = self.tgt else { return };
        let ranges = byte_ranges(self.tgt, self.oids, next);
        match self.read {
            Read::Fault => {}
            Read::WillNeed => {
                for (v, br) in ranges {
                    db.volumes[v].advise_nsq(br, Advice::WillNeed);
                }
            }
            Read::Pread => {
                let paths: Vec<(std::path::PathBuf, std::ops::Range<usize>)> =
                    ranges.into_iter().map(|(v, br)| (db.volumes[v].nsq_path(), br)).collect();
                self.ahead = Some(std::thread::spawn(move || {
                    use std::os::unix::fs::FileExt;
                    let mut buf = vec![0u8; 8 << 20];
                    for (p, br) in paths {
                        let Ok(f) = std::fs::File::open(&p) else { continue };
                        let mut at = br.start;
                        while at < br.end {
                            let n = (br.end - at).min(buf.len());
                            match f.read_at(&mut buf[..n], at as u64) {
                                Ok(0) | Err(_) => break,
                                Ok(k) => at += k,
                            }
                        }
                    }
                }));
            }
        }
    }

    /// Stretch `r` is done: its pages leave the mapping and the page cache.
    pub(crate) fn release(&mut self, r: std::ops::Range<usize>) {
        let Target::Db(db) = self.tgt else { return };
        for (v, br) in byte_ranges(self.tgt, self.oids, r) {
            db.volumes[v].advise_nsq(br, Advice::DontNeed);
        }
    }
}

impl Drop for Pages<'_> {
    fn drop(&mut self) {
        if let Some(h) = self.ahead.take() {
            let _ = h.join();
        }
    }
}


#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn cgroup_limits_walk_ancestors() {
        let d = std::env::temp_dir().join(format!("bigdb_cg_{}", std::process::id()));
        let leaf = d.join("a/b");
        std::fs::create_dir_all(&leaf).unwrap();
        std::fs::write(d.join("a/memory.max"), "1000\n").unwrap();
        std::fs::write(leaf.join("memory.max"), "max\n").unwrap();
        assert_eq!(cgroup_limit(d.to_str().unwrap(), "/a/b", "memory.max"), Some(1000));
        std::fs::write(leaf.join("memory.max"), "500\n").unwrap();
        assert_eq!(cgroup_limit(d.to_str().unwrap(), "/a/b", "memory.max"), Some(500));
        std::fs::write(d.join("a/memory.max"), "9223372036854771712\n").unwrap();
        std::fs::write(leaf.join("memory.max"), "9223372036854771712\n").unwrap();
        assert_eq!(cgroup_limit(d.to_str().unwrap(), "/a/b", "memory.max"), None);
        let _ = std::fs::remove_dir_all(&d);
    }
}
