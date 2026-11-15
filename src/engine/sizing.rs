//! The default mode's part size, measured in the run (`-part-rule
//! measure`, the default; docs/plans/subject_pieces.md step 2).
//!
//! The first part is small: a quarter of what keeps a part's lookup table
//! and query kernels in the L2 cache (about 10 bytes per unmasked query
//! base; one table over thousands of short probes cost 1.5-1.9x more per
//! seed hit than many small ones, w03). It runs alone, on every thread
//! (its subjects cut into units), and measures:
//! - the database scan's floor: each part scans the whole database; the
//!   first part probes each chunk a second time, the presence tests alone
//!   (`Lookup::probe_only`), and times that: what every part repeats,
//!   whatever its queries (their chains and extensions are query work);
//! - the work per unmasked query base (the process's CPU time over the
//!   part, less the floor);
//! - the hit lists' bytes per unmasked query base (what a part holds until
//!   its traceback and commit).
//!
//! The other parts are then cut at `min(memory cap, max(floor size, cache
//! size))` unmasked bases: as large as the cache size, larger when the
//! scan would otherwise cost more than 5% of a part, and never so large
//! that the parts in flight hold more than their share of memory. The cut
//! never changes output (default mode: every query searched as if alone).

use std::sync::atomic::{AtomicBool, AtomicU64, Ordering::Relaxed};

/// The database scan's cost, measured while the first part runs: its
/// chunks probed a second time (presence tests alone), bases and ns.
#[derive(Default)]
pub(crate) struct Probe {
    on: AtomicBool,
    bases: AtomicU64,
    ns: AtomicU64,
}

impl Probe {
    pub(crate) fn on(&self) -> bool {
        self.on.load(Relaxed)
    }

    pub(crate) fn set(&self, on: bool) {
        self.on.store(on, Relaxed);
    }

    pub(crate) fn add(&self, bases: u64, ns: u64) {
        self.bases.fetch_add(bases, Relaxed);
        self.ns.fetch_add(ns, Relaxed);
    }

    /// The probing's ns per database base, and its own CPU seconds (the
    /// second probes: not part of the first part's work).
    pub(crate) fn per_base(&self) -> Option<(f64, f64)> {
        let (b, ns) = (self.bases.load(Relaxed), self.ns.load(Relaxed));
        (b > 0).then(|| (ns as f64 / b as f64, ns as f64 * 1e-9))
    }
}

/// Unmasked query bases a part's table and query kernels keep in the L2
/// cache (10 bytes per base): the L2 size from sysfs (1 MB if unknown), or
/// `BLAST_RS_PART_CACHE_BASES`.
pub(crate) fn cache_bases() -> usize {
    if let Some(v) = std::env::var("BLAST_RS_PART_CACHE_BASES").ok().and_then(|v| v.parse::<usize>().ok()) {
        return v.max(1);
    }
    let l2 = std::fs::read_to_string("/sys/devices/system/cpu/cpu0/cache/index2/size").ok().and_then(|s| {
        let s = s.trim();
        let (num, mul) = match s.as_bytes().last() {
            Some(b'K') => (&s[..s.len() - 1], 1 << 10),
            Some(b'M') => (&s[..s.len() - 1], 1 << 20),
            _ => (s, 1),
        };
        num.parse::<usize>().ok().map(|n| n * mul)
    });
    (l2.unwrap_or(1 << 20) / 10).max(1024)
}

/// The first part's unmasked bases.
pub(crate) fn first_bases() -> usize {
    (cache_bases() / 4).max(1)
}

/// The bytes a part may hold (its hit lists until the commit): 512 MB, or
/// `BLAST_RS_PART_BYTES`.
fn part_bytes() -> f64 {
    std::env::var("BLAST_RS_PART_BYTES").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(512.0 * 1024.0 * 1024.0)
}

/// The process's CPU seconds (user + system, `/proc/self/stat`), or `None`.
pub(crate) fn cpu_secs() -> Option<f64> {
    let s = std::fs::read_to_string("/proc/self/stat").ok()?;
    let rest = &s[s.rfind(')')? + 1..];
    let f: Vec<&str> = rest.split_whitespace().collect();
    let ticks: f64 = f.get(11)?.parse::<f64>().ok()? + f.get(12)?.parse::<f64>().ok()?;
    Some(ticks / 100.0)
}

/// What the first part measured.
#[derive(Debug)]
pub(crate) struct Measured {
    /// its unmasked query bases
    pub q: usize,
    /// its CPU seconds
    pub cpu: f64,
    /// the scan's floor per part, CPU seconds
    pub floor: f64,
    /// its hit lists' bytes
    pub bytes: usize,
}

/// The unmasked bases of the parts after the first.
pub(crate) fn rest_bases(m: &Measured) -> usize {
    let q = m.q.max(1) as f64;
    let work = (m.cpu - m.floor).max(1e-3) / q;
    // the scan at most 5% of a part's CPU
    let floor = 19.0 * m.floor / work;
    // held hits: the lists and their traced copies
    let per = (2.0 * m.bytes as f64 / q).max(1.0);
    let mem = part_bytes() / per;
    let size = mem.min(floor.max(cache_bases() as f64));
    size.max(1.0) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn sizes_follow_the_floor_and_memory() {
        // a floor of 4 s per part, 1.67 ms of work per base: floor size
        // 19 * 4 / 1.67e-3 = 45.5 kb; memory: 87 kB held per base twice
        let m = Measured { q: 13_000, cpu: 4.0 + 13_000.0 * 1.67e-3, floor: 4.0, bytes: 13_000 * 87_000 / 2 };
        let b = rest_bases(&m);
        assert!((5_000..7_000).contains(&b), "{b}");
        let m = Measured { bytes: 1000, ..m };
        let b = rest_bases(&m);
        assert!((45_000..46_000).contains(&b) || b == cache_bases(), "{b}");
    }
}
