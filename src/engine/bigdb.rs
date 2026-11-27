//! Databases larger than memory (docs/plans/big_db.md): the memory budget,
//! whether the database can stay resident, the loop order, and the
//! stretches of a stretch-major pass with their page reads and releases.
//!
//! Nothing here changes output: it decides how parts are cut and in which
//! order the setups meet the subjects, both output-independent.

use crate::db::seqdb::NsqAdvice as Advice;
use crate::db::target::Target;

/// The memory rule: 2 GB per working thread, pooled: the run as a whole
/// gets threads x 2 GB, shared among threads as needed (no thread is held to
/// 2 GB itself). It covers the WHOLE run, working
/// space (setups, hit lists, the subject cache, traceback windows) and the
/// database's mapped pages alike. `BLAST_RS_MEM_PER_THREAD` (bytes)
/// overrides it. Every memory decision uses it: the traceback's piece
/// sizing ([`super::tback`]) and the database's fit here.
pub(crate) const MEM_PER_THREAD: u64 = 2 << 30;

/// [`MEM_PER_THREAD`], or `BLAST_RS_MEM_PER_THREAD`.
pub(crate) fn mem_per_thread() -> u64 {
    static B: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *B.get_or_init(|| {
        std::env::var("BLAST_RS_MEM_PER_THREAD").ok().and_then(|v| v.parse::<u64>().ok()).filter(|&v| v > 0)
            .unwrap_or(MEM_PER_THREAD)
    })
}

/// The run's memory budget, bytes: [`mem_per_thread`] x `threads`.
pub(crate) fn budget(threads: usize) -> u64 {
    mem_per_thread().saturating_mul(threads.max(1) as u64)
}

/// Stretches a stretch-major pass scans at once at the default stretch size
/// (claims run ahead of the lowest unfinished stretch by at most this
/// many); one more is read ahead. See [`DbFit::in_flight`].
pub(crate) const IN_FLIGHT: usize = 2;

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
    /// the database stays in memory while the parts scan it
    pub(crate) resident: bool,
    /// the order the windows' parts run in (when there is more than one)
    pub(crate) order: Order,
    /// a stretch's `.nsq` bytes (stretch-major)
    pub(crate) stretch_bytes: u64,
}

/// The database's fit within the run's budget ([`budget`]: 2 GB x threads,
/// working space included). Shares (placeholders until the Anvil grid,
/// docs/plans/big_db.md):
/// - resident (query-major) while the `.nsq` is at most half the budget:
///   the mapped database keeps at most half, working space the rest;
/// - otherwise stretch-major, a stretch a twelfth of the budget with
///   [`IN_FLIGHT`] scanned at once plus one read ahead: mapped pages at most
///   a quarter, working space the rest.
/// Working space in either order: the window's setups (about `s_q` bytes
/// per unmasked query base; two cache-sized parts per thread, a few MB per
/// thread), the held prelim lists (bounded per query by the hit-list
/// size), and the traceback, which sizes its pieces from the resident set
/// against the same budget. `BLAST_RS_DB_ORDER=query|stretch` forces the
/// order, `BLAST_RS_STRETCH_BYTES` the stretch size.
pub(crate) fn fit(tgt: &Target, threads: usize) -> DbFit {
    let budget = budget(threads);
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
        .unwrap_or(budget / (4 * (IN_FLIGHT as u64 + 1)))
        .max(1);
    DbFit { nsq_bytes, budget, resident, order, stretch_bytes }
}

impl DbFit {
    /// Stretches scanned at once with `threads` threads: as many as the
    /// database's share of the budget (a quarter) holds with one more read
    /// ahead, `share / stretch_bytes - 1` (at least 1), and no more than
    /// `max(IN_FLIGHT, threads)` -- [`IN_FLIGHT`] at the default stretch;
    /// smaller stretches (few units each) get up to one per thread, so the
    /// threads always have items, without claims racing far ahead of the
    /// releases (page-cache churn: 80 kB stretches with no cap ran 5x
    /// slower).
    pub(crate) fn in_flight(&self, threads: usize) -> usize {
        let share = self.budget / 4;
        let bytes = ((share / self.stretch_bytes.max(1)).saturating_sub(1) as usize).max(1);
        bytes.min(IN_FLIGHT.max(threads))
    }

    /// The `timing db` line (BLAST_RS_TIMING).
    pub(crate) fn report(&self) -> String {
        format!("timing db nsq_bytes {} budget {} per_thread {} resident {} order {} stretch_bytes {} db_read {}",
                self.nsq_bytes, self.budget, mem_per_thread(), u8::from(self.resident),
                match self.order { Order::Query => "query", Order::Stretch => "stretch" }, self.stretch_bytes,
                Read::get().name())
    }
}

/// How database bytes are brought into memory: one path for every cold
/// access ([`bring_in`]: the default mode's pre-read before the measured
/// parts, a stretch-major pass's read-ahead). `BLAST_RS_DB_READ`; the
/// default is chosen by measurement (docs/plans/big_db.md). Output never
/// depends on it: it only changes how pages arrive.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Read {
    /// a load of one byte per 4 kB page (a page fault each: ~11 us cold)
    Fault,
    /// `MADV_WILLNEED`: the kernel's read-ahead, asynchronous
    WillNeed,
    /// large `pread`s into the page cache (the mapping then takes minor
    /// faults only)
    Pread,
    /// `MADV_POPULATE_READ`: the mapping's page tables filled in the kernel
    /// (no faults later); falls back to `Pread` where unsupported
    Populate,
}

impl Read {
    pub(crate) fn get() -> Read {
        match std::env::var("BLAST_RS_DB_READ").ok().as_deref() {
            Some("fault") => Read::Fault,
            Some("willneed") => Read::WillNeed,
            Some("pread") => Read::Pread,
            Some("populate") => Read::Populate,
            _ => Read::DEFAULT,
        }
    }

    /// `Fault`, by the Anvil measurement (docs/plans/big_db.md): all of nt
    /// (1.24 TB, 500 16S records, 16 threads, one node) stretch-major in
    /// 4440 s by faults vs 4820 s by `pread` (sys 1929 vs 4198 s); with
    /// hits the read is not the bottleneck and the read-ahead methods only
    /// add kernel work
    const DEFAULT: Read = Read::Fault;

    fn name(self) -> &'static str {
        match self {
            Read::Fault => "fault",
            Read::WillNeed => "willneed",
            Read::Pread => "pread",
            Read::Populate => "populate",
        }
    }
}

/// The bytes one [`bring_in`] work item covers.
const PIECE: usize = 8 << 20;

/// Brings `.nsq` byte ranges `ranges` (volume, bytes) into memory by
/// `read`, in pieces of [`PIECE`] bytes on `run` (the calling thread and
/// the pool's helpers; `None`: this thread alone). Returns when the bytes
/// are in, except under `WillNeed` (advice only).
pub(crate) fn bring_in(tgt: &Target, ranges: &[(usize, std::ops::Range<usize>)], read: Read,
                       run: Option<&super::setup::Run>) {
    let Target::Db(db) = tgt else { return };
    if read == Read::WillNeed {
        for (v, br) in ranges {
            db.volumes[*v].advise_nsq(br.clone(), Advice::WillNeed);
        }
        return;
    }
    let pieces: Vec<(usize, std::ops::Range<usize>)> = ranges
        .iter()
        .flat_map(|(v, br)| {
            (br.start..br.end).step_by(PIECE).map(move |a| (*v, a..(a + PIECE).min(br.end)))
        })
        .collect();
    let one = |(v, br): &(usize, std::ops::Range<usize>)| {
        let vol = &db.volumes[*v];
        match read {
            Read::Fault => vol.touch_nsq(br.clone()),
            Read::Pread => vol.pread_nsq(br.clone()),
            Read::Populate => vol.advise_nsq(br.clone(), Advice::PopulateRead),
            Read::WillNeed => {}
        }
    };
    match run {
        Some(run) => {
            run.map(&pieces, one);
        }
        None => pieces.iter().for_each(one),
    }
}

/// The searched OIDs' `.nsq` bytes, per volume ([`bring_in`]'s ranges).
pub(crate) fn all_ranges(tgt: &Target, oids: &[usize]) -> Vec<(usize, std::ops::Range<usize>)> {
    byte_ranges(tgt, oids, 0..oids.len())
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

/// A stretch-major pass's page handling: the next stretch brought in
/// ([`bring_in`], on a thread of its own) while one is scanned, a finished
/// one released (mapping and page cache), so the pass holds about two
/// stretches' pages.
pub(crate) struct Pages<'t, 's, 'e> {
    tgt: &'t Target,
    oids: &'t [usize],
    read: Read,
    scope: &'s std::thread::Scope<'s, 'e>,
    /// the read-ahead in flight
    ahead: Option<std::thread::ScopedJoinHandle<'s, ()>>,
}

impl<'t: 's, 's, 'e> Pages<'t, 's, 'e> {
    pub(crate) fn new(tgt: &'t Target, oids: &'t [usize], scope: &'s std::thread::Scope<'s, 'e>) -> Self {
        Pages { tgt, oids, read: Read::get(), scope, ahead: None }
    }

    /// A stretch is about to be scanned (its read-ahead, if any, waited
    /// for); `next` comes after it and is brought in meanwhile.
    pub(crate) fn start(&mut self, next: Option<std::ops::Range<usize>>) {
        if let Some(h) = self.ahead.take() {
            let _ = h.join();
        }
        let Some(next) = next else { return };
        let ranges = byte_ranges(self.tgt, self.oids, next);
        let (tgt, read) = (self.tgt, self.read);
        if read == Read::WillNeed {
            bring_in(tgt, &ranges, read, None);
            return;
        }
        self.ahead = Some(self.scope.spawn(move || bring_in(tgt, &ranges, read, None)));
    }

    /// Stretch `r` is done: its pages leave the mapping and the page cache.
    pub(crate) fn release(&mut self, r: std::ops::Range<usize>) {
        let Target::Db(db) = self.tgt else { return };
        for (v, br) in byte_ranges(self.tgt, self.oids, r) {
            db.volumes[v].advise_nsq(br, Advice::DontNeed);
        }
    }

    /// The read-ahead in flight, finished.
    pub(crate) fn wait(&mut self) {
        if let Some(h) = self.ahead.take() {
            let _ = h.join();
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn budget_is_the_per_thread_rule() {
        if std::env::var_os("BLAST_RS_MEM_PER_THREAD").is_none() {
            assert_eq!(budget(1), 2 << 30);
            assert_eq!(budget(16), 32 << 30);
            assert_eq!(budget(0), 2 << 30);
        }
    }
}
