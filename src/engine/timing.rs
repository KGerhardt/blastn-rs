//! Wall time per engine phase (`BLAST_RS_TIMING=1`): where a run's time goes,
//! to find what stays serial under threads (docs/plan.md M9).

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

pub(crate) const PHASES: [&str; 8] =
    ["read queries", "open target", "setup", "lookup", "units", "traceback", "output", "total"];
static NS: [AtomicU64; 8] = [const { AtomicU64::new(0) }; 8];

/// Add the time since `t0` to phase `i`; returns now.
pub(crate) fn add(i: usize, t0: Instant) -> Instant {
    let now = Instant::now();
    NS[i].fetch_add((now - t0).as_nanos() as u64, Relaxed);
    now
}

/// The scheduler's counts so far: items the caller ran, items helpers ran
/// (of those run by a waiting caller), waits, helper jobs spawned, items
/// merged into a preceding caller run (measurement tools).
pub fn sched_counts() -> [u64; 6] {
    crate::seq::sched::recorded()
}

/// Zero the phase times (measurement tools timing one part of a process).
pub fn reset() {
    for x in &NS {
        x.store(0, Relaxed);
    }
}

/// The phases on stderr when `BLAST_RS_TIMING` is set.
pub fn report() {
    if std::env::var_os("BLAST_RS_TIMING").is_none() {
        return;
    }
    // the library API (run_on) records no total: the phases' sum stands in
    let sum: u64 = NS[..7].iter().map(|x| x.load(Relaxed)).sum();
    let total = (if NS[7].load(Relaxed) == 0 { sum } else { NS[7].load(Relaxed) }).max(1) as f64;
    for (i, name) in PHASES.iter().enumerate() {
        let ns = if i == 7 { total } else { NS[i].load(Relaxed) as f64 };
        eprintln!("timing {name:13} {:8.3} s {:5.1}%", ns / 1e9, 100.0 * ns / total);
    }
    let cf = crate::seq::sched::recorded();
    eprintln!("timing scheduled items caller {} (+{} merged) helpers {} (caller {}) waits {} helper jobs {}", cf[0], cf[5],
              cf[1], cf[2], cf[3], cf[4]);
}
