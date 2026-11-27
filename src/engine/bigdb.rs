//! Databases larger than memory: the memory budget, whether the database
//! can stay resident, the loop order, and the page reads and releases of a
//! stretch-major pass.
//!
//! None of this changes the output, only how parts are cut and the order
//! in which setups meet subjects.

use crate::db::seqdb::NsqAdvice as Advice;
use crate::db::target::Target;

/// 2 GB per thread, pooled across the run. Covers working memory and
/// mapped database pages. Override with BLAST_RS_MEM_PER_THREAD (bytes).
pub(crate) const MEM_PER_THREAD: u64 = 2 << 30;

pub(crate) fn mem_per_thread() -> u64 {
    static B: std::sync::OnceLock<u64> = std::sync::OnceLock::new();
    *B.get_or_init(|| {
        std::env::var("BLAST_RS_MEM_PER_THREAD").ok().and_then(|v| v.parse::<u64>().ok()).filter(|&v| v > 0)
            .unwrap_or(MEM_PER_THREAD)
    })
}

/// The run's memory budget in bytes.
pub(crate) fn budget(threads: usize) -> u64 {
    mem_per_thread().saturating_mul(threads.max(1) as u64)
}

/// Stretches scanned at once at the default stretch size, plus one read
/// ahead. See [`DbFit::in_flight`].
pub(crate) const IN_FLIGHT: usize = 2;

/// Loop order of a window's parts.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Order {
    /// Each part scans the whole database.
    Query,
    /// Walk the database stretch by stretch, running every setup over each.
    Stretch,
}

/// What the run knows about its database before searching.
#[derive(Clone, Copy, Debug)]
pub(crate) struct DbFit {
    /// Total .nsq bytes searched; 0 for -subject.
    pub(crate) nsq_bytes: u64,
    pub(crate) budget: u64,
    /// The database stays in memory while the parts scan it.
    pub(crate) resident: bool,
    pub(crate) order: Order,
    pub(crate) stretch_bytes: u64,
}

/// Decides how the database fits the run's budget. If the .nsq is at most
/// half the budget it stays resident and parts run query-major. Otherwise
/// the pass is stretch-major with stretches of a twelfth of the budget,
/// so mapped pages take at most a quarter and the rest is left for working
/// memory. BLAST_RS_DB_ORDER=query|stretch forces the order and
/// BLAST_RS_STRETCH_BYTES the stretch size.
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
    /// Stretches scanned at once: as many as a quarter of the budget holds
    /// with one more read ahead, capped at `max(IN_FLIGHT, threads)`. The
    /// cap matters for small stretches, where unbounded read-ahead churns
    /// the page cache.
    pub(crate) fn in_flight(&self, threads: usize) -> usize {
        let share = self.budget / 4;
        let bytes = ((share / self.stretch_bytes.max(1)).saturating_sub(1) as usize).max(1);
        bytes.min(IN_FLIGHT.max(threads))
    }

    /// The `timing db` line printed under BLAST_RS_TIMING.
    pub(crate) fn report(&self) -> String {
        format!("timing db nsq_bytes {} budget {} per_thread {} resident {} order {} stretch_bytes {} db_read {}",
                self.nsq_bytes, self.budget, mem_per_thread(), u8::from(self.resident),
                match self.order { Order::Query => "query", Order::Stretch => "stretch" }, self.stretch_bytes,
                Read::get().name())
    }
}

/// How cold database pages are read into memory, set by BLAST_RS_DB_READ.
/// Only affects how pages arrive, never the output.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Read {
    /// Touch one byte per 4 kB page, taking a page fault each.
    Fault,
    /// MADV_WILLNEED, asynchronous kernel read-ahead.
    WillNeed,
    /// Large preads into the page cache, so the mapping only takes minor
    /// faults.
    Pread,
    /// MADV_POPULATE_READ, which fills the page tables up front. Falls back
    /// to Pread where unsupported.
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

    /// Faulting measured fastest on a full nt scan. When there are hits the
    /// read is not the bottleneck, and the read-ahead methods only add
    /// kernel time.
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

/// Bytes per [`bring_in`] work item.
const PIECE: usize = 8 << 20;

/// Reads `(volume, byte range)` .nsq ranges into memory, split across
/// `run`'s threads, or on this thread alone when `run` is None. Returns
/// once the bytes are in, except for WillNeed which is only advice.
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

/// The .nsq byte ranges of all searched OIDs, for [`bring_in`].
pub(crate) fn all_ranges(tgt: &Target, oids: &[usize]) -> Vec<(usize, std::ops::Range<usize>)> {
    byte_ranges(tgt, oids, 0..oids.len())
}

/// Cuts `oids` at subject boundaries into stretches of about `bytes` packed
/// bytes, using only the .nin offsets. Returns index ranges into `oids`. A
/// subject larger than a stretch gets a stretch of its own.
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

/// `(volume, byte range)` .nsq ranges of `oids[r]`, with nearby ranges merged.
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

/// Page handling for a stretch-major pass. The next stretch is read on its
/// own thread while the current one is scanned, and finished stretches are
/// released, so the pass holds about two stretches' pages.
pub(crate) struct Pages<'t, 's, 'e> {
    tgt: &'t Target,
    oids: &'t [usize],
    read: Read,
    scope: &'s std::thread::Scope<'s, 'e>,
    ahead: Option<std::thread::ScopedJoinHandle<'s, ()>>,
}

impl<'t: 's, 's, 'e> Pages<'t, 's, 'e> {
    pub(crate) fn new(tgt: &'t Target, oids: &'t [usize], scope: &'s std::thread::Scope<'s, 'e>) -> Self {
        Pages { tgt, oids, read: Read::get(), scope, ahead: None }
    }

    /// Call before scanning a stretch. Waits for its read-ahead and starts
    /// reading `next`.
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

    /// Drops stretch `r`'s pages from the mapping and the page cache.
    pub(crate) fn release(&mut self, r: std::ops::Range<usize>) {
        let Target::Db(db) = self.tgt else { return };
        for (v, br) in byte_ranges(self.tgt, self.oids, r) {
            db.volumes[v].advise_nsq(br, Advice::DontNeed);
        }
    }

    /// Waits for the read-ahead in flight.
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
