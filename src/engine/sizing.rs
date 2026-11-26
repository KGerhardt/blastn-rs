//! The default mode's part size, measured in the run (`-part-rule
//! measure`, the default; docs/plans/subject_pieces.md step 2).
//!
//! Every part scans the whole database, so a part costs a fixed amount `a`
//! (the scan, whatever its queries) plus `b` per unmasked query base. Both
//! are measured from two parts run alone, on every thread (their subjects
//! cut into units), before the rest is planned:
//! - part A: a quarter of the cache size (what keeps a part's lookup table
//!   and query kernels in L2, about 10 bytes per unmasked query base; one
//!   table over thousands of short probes cost 1.5-1.9x more per seed hit
//!   than many small ones, w03);
//! - part B: the cache size.
//!
//! The line through their CPU times gives `a` and `b`. The run's one-time
//! costs are kept out of both: the database's pages are touched before A
//! (a cold file is read from disk once, by whichever part comes first), and
//! the traceback's decodes of shared whole subjects ([`Once`]) are taken
//! out of each part's CPU. Charged to A, those made a part's work look ten
//! times its real rate (w05: 62.5k RNA-seq reads vs gator, 54 parts where
//! about 3 do, 2.3x the wall of one).
//! The output's work (the sink, and a drained run's batch hook and writer
//! thread) is kept out too: the first batch to reach it pays the whole
//! input's query ids (`QueryIds::all`), which charged part A 24.6 CPU-s
//! at 100M reads (Anvil 2026-11-22: a 12.4 s fixed cost per part in the
//! fit), and the rest scales with hits, not with how parts are cut.
//!
//! The other parts are then cut at `min(memory cap, max(floor size, cache
//! size))` unmasked bases: as large as the cache size, larger when the scan
//! would otherwise cost more than 5% of a part (`a <= 0.05 (a + b n)`), and
//! never so large that the parts in flight hold more than their share of
//! memory. The cut never changes output (default mode: every query searched
//! as if alone).

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// The run's one-time costs (CPU ns): the traceback's decodes of shared
/// whole subjects, paid by the first part to reach each subject; and the
/// output's work (see the module notes). Thread
/// CPU time, as the parts' measure is CPU time: wall time counted a decode
/// that waited for a core on a busy node (w05 at 64 partitions: 0.92 s
/// against 0.58 s), and the fit then took too much off a part.
#[derive(Default)]
pub(crate) struct Once {
    ns: AtomicU64,
}

impl Once {
    /// `f`, its time added.
    pub(crate) fn timed<R>(&self, f: impl FnOnce() -> R) -> R {
        let t = clock(libc::CLOCK_THREAD_CPUTIME_ID);
        let r = f();
        if let (Some(a), Some(b)) = (t, clock(libc::CLOCK_THREAD_CPUTIME_ID)) {
            self.ns.fetch_add(((b - a).max(0.0) * 1e9) as u64, Relaxed);
        }
        r
    }

    /// The seconds so far.
    pub(crate) fn secs(&self) -> f64 {
        self.ns.load(Relaxed) as f64 * 1e-9
    }
}

/// Brings the searched subjects' packed bases into memory before the
/// measured parts ([`super::bigdb::bring_in`], the run's read method, on
/// the run's threads): a cold database is read here, not by them.
pub(crate) fn touch(run: &super::setup::Run, tgt: &crate::db::target::Target, oids: &[usize]) {
    let t = std::time::Instant::now();
    let read = super::bigdb::Read::get();
    super::bigdb::bring_in(tgt, &super::bigdb::all_ranges(tgt, oids), read, Some(run));
    if super::timing::on() {
        eprintln!("timing touch {:.3} s", t.elapsed().as_secs_f64());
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

/// Part A's unmasked bases.
pub(crate) fn first_bases() -> usize {
    (cache_bases() / 4).max(1)
}

/// Part B's unmasked bases.
pub(crate) fn second_bases() -> usize {
    cache_bases()
}

/// The bytes a part may hold (its hit lists until the commit): 512 MB, or
/// `BLAST_RS_PART_BYTES`.
fn part_bytes() -> f64 {
    std::env::var("BLAST_RS_PART_BYTES").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(512.0 * 1024.0 * 1024.0)
}

/// A CPU clock's seconds (`clock_gettime`), or `None`.
fn clock(id: libc::clockid_t) -> Option<f64> {
    let mut t = libc::timespec { tv_sec: 0, tv_nsec: 0 };
    // SAFETY: `t` is a valid timespec for the call to fill
    let ok = unsafe { libc::clock_gettime(id, &mut t) } == 0;
    ok.then_some(t.tv_sec as f64 + t.tv_nsec as f64 * 1e-9)
}

/// The process's CPU seconds (all threads, user + system; ns resolution,
/// not `/proc`'s 10 ms ticks), or `None`.
pub(crate) fn cpu_secs() -> Option<f64> {
    clock(libc::CLOCK_PROCESS_CPUTIME_ID)
}

/// One measured part: its unmasked query bases, CPU seconds (one-time
/// costs out) and hit lists' bytes.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Sample {
    pub q: usize,
    pub cpu: f64,
    pub bytes: usize,
}

/// The fixed cost per part and the cost per unmasked base, CPU seconds,
/// from parts A and B (`b`: the line's slope, at least 5% of B's mean rate,
/// at most its mean rate; `a`: the line's mean intercept, at least 0).
pub(crate) fn fit(a: &Sample, b: &Sample) -> (f64, f64) {
    let (qa, qb) = (a.q.max(1) as f64, b.q.max(1) as f64);
    let mean_b = b.cpu.max(1e-6) / qb;
    let slope = if qb >= 1.5 * qa { (b.cpu - a.cpu) / (qb - qa) } else { mean_b };
    let per = slope.clamp(0.05 * mean_b, mean_b);
    let fixed = (((a.cpu - per * qa) + (b.cpu - per * qb)) / 2.0).max(0.0);
    (fixed, per)
}

/// The unmasked bases whose hit lists fit a part's memory share, at the
/// highest rate measured (held hits: the lists and their traced copies).
fn mem_bases(s: &[&Sample]) -> f64 {
    let rate = s.iter().map(|s| s.bytes as f64 / s.q.max(1) as f64).fold(0.0, f64::max);
    part_bytes() / (2.0 * rate).max(1.0)
}

/// The unmasked bases of the parts after A and B.
pub(crate) fn rest_bases(a: &Sample, b: &Sample) -> usize {
    let (fixed, per) = fit(a, b);
    // the scan at most 5% of a part's CPU
    let floor = 19.0 * fixed / per;
    let size = mem_bases(&[a, b]).min(floor.max(cache_bases() as f64));
    size.max(1.0) as usize
}

/// The unmasked bases of the parts after A when B is not measured: the
/// cache size, within A's memory cap.
pub(crate) fn rest_bases_unmeasured(a: &Sample) -> usize {
    (mem_bases(&[a]).min(cache_bases() as f64)).max(1.0) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fit_recovers_fixed_and_per_base() {
        // w05-like: 0.6 s per part, 4.9 us per base
        let s = |q: usize| Sample { q, cpu: 0.6 + 4.9e-6 * q as f64, bytes: q * 4 };
        let (a, b) = fit(&s(13_000), &s(52_000));
        assert!((a - 0.6).abs() < 1e-6 && (b - 4.9e-6).abs() < 1e-12, "{a} {b}");
        // floor size 19 * 0.6 / 4.9e-6 = 2.33 Mb
        let n = rest_bases(&s(13_000), &s(52_000));
        assert!((2_300_000..2_340_000).contains(&n), "{n}");
    }

    #[test]
    fn fit_is_bounded() {
        // noise: B no dearer than A gives the 5% slope floor, not a negative one
        let (a, b) = fit(&Sample { q: 10_000, cpu: 2.0, bytes: 0 }, &Sample { q: 40_000, cpu: 1.9, bytes: 0 });
        assert!(a > 0.0 && b > 0.0, "{a} {b}");
        // all work, no fixed cost: the cache size
        let s = |q: usize| Sample { q, cpu: 35e-3 * q as f64, bytes: 0 };
        assert_eq!(rest_bases(&s(13_000), &s(52_000)), cache_bases());
        // memory: 87 kB held per base twice caps the size
        let s = |q: usize| Sample { q, cpu: 4.0 + 1.67e-3 * q as f64, bytes: q * 87_000 / 2 };
        let n = rest_bases(&s(3_000), &s(13_000));
        assert!((5_000..7_000).contains(&n), "{n}");
    }
}
