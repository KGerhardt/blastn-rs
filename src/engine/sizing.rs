//! Part size for the default mode, measured during the run.
//!
//! Every part scans the whole database, so a part costs a fixed amount `a`
//! for the scan plus `b` per unmasked query base. Two parts are run alone
//! on all threads first. Part A is a quarter of the cache size, the number
//! of query bases whose lookup table and kernels fit in L2 (about 10 bytes
//! per base). Part B is the full cache size. A line through their CPU times
//! gives `a` and `b`.
//!
//! One-time costs are kept out of the measurement, otherwise part A looks
//! far more expensive than it is. The database pages are touched before A,
//! traceback decodes of shared subjects are subtracted ([`Once`]), and so
//! is output work, since the first batch to reach the output pays for
//! loading all query ids.
//!
//! The remaining parts are cut at `min(memory cap, max(floor, cache size))`
//! unmasked bases, where the floor keeps the scan under 5% of a part's cost
//! (`a <= 0.05 (a + b n)`). Part size never changes the output.

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// One-time costs in CPU ns: traceback decodes of shared subjects and
/// output work. Measured as thread CPU time to match the part measurement;
/// wall time would also count time spent waiting for a core.
#[derive(Default)]
pub(crate) struct Once {
    ns: AtomicU64,
}

impl Once {
    /// Runs `f` and adds its thread CPU time.
    pub(crate) fn timed<R>(&self, f: impl FnOnce() -> R) -> R {
        let t = clock(libc::CLOCK_THREAD_CPUTIME_ID);
        let r = f();
        if let (Some(a), Some(b)) = (t, clock(libc::CLOCK_THREAD_CPUTIME_ID)) {
            self.ns.fetch_add(((b - a).max(0.0) * 1e9) as u64, Relaxed);
        }
        r
    }

    pub(crate) fn secs(&self) -> f64 {
        self.ns.load(Relaxed) as f64 * 1e-9
    }
}

/// Reads the searched subjects into memory before the measured parts, so
/// that a cold database is not charged to them.
pub(crate) fn touch(run: &super::setup::Run, tgt: &crate::db::target::Target, oids: &[usize]) {
    let t = std::time::Instant::now();
    let read = super::bigdb::Read::get();
    super::bigdb::bring_in(tgt, &super::bigdb::all_ranges(tgt, oids), read, Some(run));
    if super::timing::on() {
        eprintln!("timing touch {:.3} s", t.elapsed().as_secs_f64());
    }
}

/// Query bases whose lookup table and kernels fit in L2, at 10 bytes per
/// base. L2 size comes from sysfs (1 MB if unknown); override with
/// BLAST_RS_PART_CACHE_BASES.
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

pub(crate) fn first_bases() -> usize {
    (cache_bases() / 4).max(1)
}

pub(crate) fn second_bases() -> usize {
    cache_bases()
}

/// Bytes of hit lists a part may hold until commit: 512 MB, or
/// BLAST_RS_PART_BYTES.
fn part_bytes() -> f64 {
    std::env::var("BLAST_RS_PART_BYTES").ok().and_then(|v| v.parse::<f64>().ok()).unwrap_or(512.0 * 1024.0 * 1024.0)
}

fn clock(id: libc::clockid_t) -> Option<f64> {
    let mut t = libc::timespec { tv_sec: 0, tv_nsec: 0 };
    // SAFETY: `t` is a valid timespec for the call to fill
    let ok = unsafe { libc::clock_gettime(id, &mut t) } == 0;
    ok.then_some(t.tv_sec as f64 + t.tv_nsec as f64 * 1e-9)
}

/// Process CPU seconds over all threads. Uses clock_gettime for ns
/// resolution rather than the 10 ms ticks in /proc.
pub(crate) fn cpu_secs() -> Option<f64> {
    clock(libc::CLOCK_PROCESS_CPUTIME_ID)
}

/// One measured part. `cpu` excludes one-time costs.
#[derive(Clone, Copy, Debug)]
pub(crate) struct Sample {
    pub q: usize,
    pub cpu: f64,
    pub bytes: usize,
}

/// Returns (fixed cost per part, cost per unmasked base) in CPU seconds.
/// The slope is clamped to between 5% and 100% of B's mean rate so that
/// noise cannot make it negative.
pub(crate) fn fit(a: &Sample, b: &Sample) -> (f64, f64) {
    let (qa, qb) = (a.q.max(1) as f64, b.q.max(1) as f64);
    let mean_b = b.cpu.max(1e-6) / qb;
    let slope = if qb >= 1.5 * qa { (b.cpu - a.cpu) / (qb - qa) } else { mean_b };
    let per = slope.clamp(0.05 * mean_b, mean_b);
    let fixed = (((a.cpu - per * qa) + (b.cpu - per * qb)) / 2.0).max(0.0);
    (fixed, per)
}

/// Unmasked bases whose hit lists fit a part's memory share, at the
/// highest measured rate. The factor 2 covers the lists plus their traced
/// copies.
fn mem_bases(s: &[&Sample]) -> f64 {
    let rate = s.iter().map(|s| s.bytes as f64 / s.q.max(1) as f64).fold(0.0, f64::max);
    part_bytes() / (2.0 * rate).max(1.0)
}

/// Size of the parts after A and B, in unmasked bases.
pub(crate) fn rest_bases(a: &Sample, b: &Sample) -> usize {
    let (fixed, per) = fit(a, b);
    // Keep the scan at most 5% of a part's CPU.
    let floor = 19.0 * fixed / per;
    let size = mem_bases(&[a, b]).min(floor.max(cache_bases() as f64));
    size.max(1.0) as usize
}

/// Part size when B was not measured: the cache size, within A's memory cap.
pub(crate) fn rest_bases_unmeasured(a: &Sample) -> usize {
    (mem_bases(&[a]).min(cache_bases() as f64)).max(1.0) as usize
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn fit_recovers_fixed_and_per_base() {
        // 0.6 s per part, 4.9 us per base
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
