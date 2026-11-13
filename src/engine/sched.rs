//! The scheduler (docs/plan.md M9): work items run on the pool, results
//! applied in item order. Up to `window` items are in flight; each result
//! goes to the calling thread, which keeps a reorder buffer, commits
//! whenever the head item is done, and starts the next item as each commit
//! frees a slot. No thread waits at a barrier; the calling thread only
//! commits. Output therefore never depends on the thread count or on which
//! item finishes first.

use std::collections::BTreeMap;
use std::sync::mpsc;

/// Run `work(i)` for `i` in `0..n` on `pool`, at most `window` at a time,
/// and `commit(i, result)` in order on the calling thread. The first error
/// from `commit` stops new work and is returned (items already started
/// finish and are dropped).
pub(crate) fn ordered<T, W, C>(pool: &rayon::ThreadPool, n: usize, window: usize, work: W, mut commit: C)
                               -> Result<(), String>
where
    T: Send,
    W: Fn(usize) -> T + Sync,
    C: FnMut(usize, T) -> Result<(), String>,
{
    if n == 0 {
        return Ok(());
    }
    let window = window.max(1);
    let (tx, rx) = mpsc::channel::<(usize, T)>();
    let work = &work;
    pool.in_place_scope(|s| {
        let spawn = |i: usize| {
            let tx = tx.clone();
            s.spawn(move |_| {
                let r = work(i);
                let _ = tx.send((i, r));
            });
        };
        let mut next = 0;
        while next < n && next < window {
            spawn(next);
            next += 1;
        }
        let mut pending: BTreeMap<usize, T> = BTreeMap::new();
        let mut head = 0;
        while head < n {
            let (i, r) = rx.recv().map_err(|e| e.to_string())?;
            pending.insert(i, r);
            while let Some(r) = pending.remove(&head) {
                commit(head, r)?;
                head += 1;
                if next < n {
                    spawn(next);
                    next += 1;
                }
            }
        }
        Ok(())
    })
}

// ---------------------------------------------------------------------------
// caller-first (docs/parallel_proposals/scheduling.md, plan M9 step 6)

const FREE: u8 = 0;
const REAL: u8 = 1;
const SPEC: u8 = 2;
const DONE: u8 = 3;
const FAILED: u8 = 4;

struct Slot<X> {
    state: std::sync::atomic::AtomicU8,
    out: std::sync::Mutex<Option<X>>,
}

struct Shared<X> {
    slots: Box<[Slot<X>]>,
    /// the item the caller is on
    head: std::sync::atomic::AtomicUsize,
    window: usize,
    /// no more claims (the stream ended or failed)
    closed: std::sync::atomic::AtomicBool,
    /// helper jobs spawned and not yet exited
    live: std::sync::atomic::AtomicUsize,
    park: (std::sync::Mutex<()>, std::sync::Condvar),
}

impl<X> Shared<X> {
    /// Claim a free item in the window for a speculative run: the highest
    /// (helpers, keeping away from the caller) or the lowest past the head
    /// (the caller helping while it waits).
    fn claim(&self, highest: bool) -> Option<usize> {
        use std::sync::atomic::Ordering::*;
        if self.closed.load(Acquire) {
            return None;
        }
        let h = self.head.load(Acquire);
        let end = self.slots.len().min(h + 1 + self.window);
        let try_k = |k: usize| self.slots[k].state.compare_exchange(FREE, SPEC, AcqRel, Relaxed).is_ok();
        if highest { (h + 1..end).rev().find(|&k| try_k(k)) } else { (h + 1..end).find(|&k| try_k(k)) }
    }

    /// Run item `k` speculatively (claimed SPEC) and publish the result.
    fn run_spec<F: Fn(usize) -> X>(&self, k: usize, spec: &F) {
        use std::sync::atomic::Ordering::*;
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| spec(k)));
        let st = match r {
            Ok(x) => {
                *self.slots[k].out.lock().unwrap_or_else(|e| e.into_inner()) = Some(x);
                DONE
            }
            Err(_) => FAILED,
        };
        self.slots[k].state.store(st, Release);
        let _g = self.park.0.lock().unwrap_or_else(|e| e.into_inner());
        self.park.1.notify_all();
    }
}

/// Which free item a helper claims.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Claim {
    /// the highest in the window: helpers keep away from the caller, which
    /// runs the items at the front for real (validation free or cheap)
    Far,
    /// the lowest past the head: helpers run the items the caller needs
    /// next, so the caller mostly validates. For the diagonal hash: a unit
    /// run far ahead assumes staler state (the one-hit counts, the two-hit
    /// table), so it fails validation more often, and failures rerun
    /// serially on the caller
    Near,
}

/// Counts of how a stream's items were run (`BLAST_RS_TIMING`).
#[derive(Default, Debug, Clone, Copy)]
pub(crate) struct CfStats {
    /// items the caller ran for real
    pub(crate) real: u64,
    /// items a helper (or the waiting caller) ran speculatively and the
    /// caller then took
    pub(crate) spec: u64,
    /// of those, run by the caller while it waited for the head item
    pub(crate) caller_spec: u64,
    /// times the caller parked on a running head item
    pub(crate) waits: u64,
    /// helper jobs spawned
    pub(crate) jobs: u64,
}

/// Run items `0..n`, the calling thread first (docs/parallel_proposals/
/// scheduling.md §2): the caller walks the items in order and calls
/// `step(k, None)` to run item k for real (on the true serial state) and
/// commit it, or `step(k, Some(x))` with a speculative result to validate
/// (rerunning it for real if it fails) and commit. Up to `helpers` helper
/// jobs on `pool` run items ahead of the caller, within `window` of it,
/// in `claim` order, with `spec(k)`; a job that no idle worker picks up never
/// runs, and with no helpers this is the serial loop. Item 0 is always the
/// caller's. When the caller reaches an item a helper is still running, it
/// runs another free item speculatively while it waits (no idle caller).
/// The first error from `step` stops the stream; helpers then stop
/// claiming. A helper that panics leaves its item to the caller.
///
/// Spawns are scoped, so `spec` may borrow the caller's frame: from a pool
/// worker they go to its own deque (only idle workers steal them, and at
/// the end the caller pops its own unstarted ones); from outside the pool
/// they go to the pool's injector.
#[allow(clippy::too_many_arguments)]
pub(crate) fn caller_first<X, F, C>(pool: Option<&rayon::ThreadPool>, helpers: usize, n: usize, window: usize,
                                    claim: Claim, spec: F, mut step: C) -> Result<CfStats, String>
where
    X: Send,
    F: Fn(usize) -> X + Sync,
    C: FnMut(usize, Option<X>) -> Result<(), String>,
{
    use std::sync::atomic::Ordering::*;
    let mut stats = CfStats::default();
    let pool = pool.filter(|_| helpers > 0 && n > 1);
    let Some(pool) = pool else {
        for k in 0..n {
            stats.real += 1;
            step(k, None)?;
        }
        return Ok(stats);
    };
    let sh: Shared<X> = Shared {
        slots: (0..n).map(|_| Slot { state: FREE.into(), out: std::sync::Mutex::new(None) }).collect(),
        head: 0.into(),
        window: window.max(1),
        closed: false.into(),
        live: 0.into(),
        park: Default::default(),
    };
    sh.slots[0].state.store(REAL, Relaxed);
    let (sh, spec) = (&sh, &spec);
    let helper = move || {
        while let Some(k) = sh.claim(claim == Claim::Far) {
            sh.run_spec(k, spec);
        }
        sh.live.fetch_sub(1, AcqRel);
    };
    let out = pool.in_place_scope(|s| {
        let spawn_up_to = |stats: &mut CfStats| {
            while sh.live.load(Acquire) < helpers {
                let h = sh.head.load(Relaxed);
                let end = n.min(h + 1 + sh.window);
                if !(h + 1..end).any(|k| sh.slots[k].state.load(Relaxed) == FREE) {
                    break;
                }
                sh.live.fetch_add(1, AcqRel);
                stats.jobs += 1;
                s.spawn(move |_| helper());
            }
        };
        spawn_up_to(&mut stats);
        let r = (|| {
            for k in 0..n {
                sh.head.store(k, Release);
                let x = loop {
                    let slot = &sh.slots[k];
                    match slot.state.load(Acquire) {
                        REAL => break None,
                        FREE => {
                            if slot.state.compare_exchange(FREE, REAL, AcqRel, Relaxed).is_ok() {
                                break None;
                            }
                        }
                        DONE => break slot.out.lock().unwrap_or_else(|e| e.into_inner()).take(),
                        FAILED => break None,
                        _ => {
                            // a helper runs the head item: run another one meanwhile
                            if let Some(j) = sh.claim(false) {
                                stats.caller_spec += 1;
                                sh.run_spec(j, spec);
                                continue;
                            }
                            stats.waits += 1;
                            let mut g = sh.park.0.lock().unwrap_or_else(|e| e.into_inner());
                            while slot.state.load(Acquire) == SPEC {
                                g = sh.park.1.wait(g).unwrap_or_else(|e| e.into_inner());
                            }
                        }
                    }
                };
                if x.is_some() { stats.spec += 1 } else { stats.real += 1 }
                step(k, x)?;
                spawn_up_to(&mut stats);
            }
            Ok(())
        })();
        sh.closed.store(true, Release);
        r
    });
    out.map(|()| stats)
}

/// The one-core chaos schedule (`BLAST_RS_SCHED=chaos`): a pseudo-random
/// half of items 1.. run speculatively in a pseudo-random order first, then
/// every item is stepped in order as [`caller_first`] would.
pub(crate) fn chaos<X, F, C>(seed: u64, n: usize, spec: F, mut step: C) -> Result<CfStats, String>
where
    F: Fn(usize) -> X,
    C: FnMut(usize, Option<X>) -> Result<(), String>,
{
    let mut x = seed | 1;
    let mut rnd = move || {
        x ^= x << 13;
        x ^= x >> 7;
        x ^= x << 17;
        x
    };
    let mut order: Vec<usize> = (1..n).filter(|_| rnd() & 1 == 0).collect();
    for i in (1..order.len()).rev() {
        order.swap(i, (rnd() % (i as u64 + 1)) as usize);
    }
    let mut done: Vec<Option<X>> = (0..n).map(|_| None).collect();
    for &k in &order {
        done[k] = Some(spec(k));
    }
    let mut stats = CfStats::default();
    for (k, d) in done.into_iter().enumerate() {
        if d.is_some() { stats.spec += 1 } else { stats.real += 1 }
        step(k, d)?;
    }
    Ok(stats)
}

static CF: [std::sync::atomic::AtomicU64; 5] = [const { std::sync::atomic::AtomicU64::new(0) }; 5];

/// Add a stream's counts to the run's (`BLAST_RS_TIMING`).
pub(crate) fn record(s: &CfStats) {
    use std::sync::atomic::Ordering::Relaxed;
    for (c, v) in CF.iter().zip([s.real, s.spec, s.caller_spec, s.waits, s.jobs]) {
        c.fetch_add(v, Relaxed);
    }
}

/// The run's caller-first counts: real, spec, caller_spec, waits, jobs.
pub(crate) fn recorded() -> [u64; 5] {
    std::array::from_fn(|i| CF[i].load(std::sync::atomic::Ordering::Relaxed))
}

#[cfg(test)]
mod tests {
    #[test]
    fn commits_in_order_whatever_finishes_first() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        let mut seen = Vec::new();
        super::ordered(&pool, 200, 7, |i| {
            // later items finish first now and then
            std::thread::sleep(std::time::Duration::from_micros(((200 - i) % 13) as u64 * 50));
            i * 3
        }, |i, v| {
            assert_eq!(v, i * 3);
            seen.push(i);
            Ok(())
        })
        .unwrap();
        assert_eq!(seen, (0..200).collect::<Vec<_>>());
    }

    #[test]
    fn caller_first_commits_every_item_in_order() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for helpers in [0, 1, 3] {
            for window in [1, 4, 50] {
                let mut seen = Vec::new();
                let claim = if window == 4 { super::Claim::Near } else { super::Claim::Far };
                let st = super::caller_first(Some(&pool), helpers, 300, window, claim, |k| {
                    std::thread::sleep(std::time::Duration::from_micros(((300 - k) % 11) as u64 * 40));
                    if k % 97 == 13 {
                        panic!("a helper panic leaves the item to the caller");
                    }
                    k * 7
                }, |k, x| {
                    if let Some(v) = x {
                        assert_eq!(v, k * 7);
                    }
                    seen.push(k);
                    Ok(())
                })
                .unwrap();
                assert_eq!(seen, (0..300).collect::<Vec<_>>());
                assert_eq!(st.real + st.spec, 300);
                if helpers == 0 {
                    assert_eq!(st.spec, 0);
                }
            }
        }
    }

    #[test]
    fn caller_first_stops_at_the_first_error() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let mut seen = Vec::new();
        let r = super::caller_first(Some(&pool), 2, 100, 8, super::Claim::Near, |k| k, |k, _| {
            seen.push(k);
            if k == 40 { Err("stop".into()) } else { Ok(()) }
        });
        assert_eq!(r.unwrap_err(), "stop");
        assert_eq!(seen, (0..=40).collect::<Vec<_>>());
    }
}
