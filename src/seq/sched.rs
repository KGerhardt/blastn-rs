//! The scheduler (docs/plan.md M9, docs/parallel_proposals/scheduling.md):
//! the calling thread walks the work items in order and commits each, so
//! output never depends on the thread count or on which item finishes
//! first; helper jobs on the pool run items ahead of it and the caller
//! takes (or validates) their results. No thread waits at a barrier, and
//! with no idle worker the caller simply runs the serial loop.

// ---------------------------------------------------------------------------
// caller-first (docs/parallel_proposals/scheduling.md, plan M9 step 6)

thread_local! {
    /// How many items of parallel streams this thread is running inside.
    static IN_ITEM: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}

/// Marks this thread as running an item of a stream that has helpers.
struct ItemGuard;

impl ItemGuard {
    fn enter() -> Self {
        IN_ITEM.with(|c| c.set(c.get() + 1));
        ItemGuard
    }
}

impl Drop for ItemGuard {
    fn drop(&mut self) {
        IN_ITEM.with(|c| c.set(c.get() - 1));
    }
}

/// Whether this thread is inside an item that runs alongside others (a
/// stream with helpers). Join-based parallelism (`par_iter`, parallel
/// sorts) must not start there: a thread waiting in a join runs other
/// queued work, which may be another item's whole search, and stalls its
/// own item behind it. See [`crate::seq::pool::join_ok`].
pub(crate) fn in_item() -> bool {
    IN_ITEM.with(|c| c.get() > 0)
}

const FREE: u8 = 0;
const REAL: u8 = 1;
const SPEC: u8 = 2;
const DONE: u8 = 3;
const FAILED: u8 = 4;
/// done and committed ahead of the caller ([`caller_first_unordered`])
const TAKEN: u8 = 5;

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
    /// some helper job has started: the pool has had an idle worker
    started: std::sync::atomic::AtomicBool,
    park: (std::sync::Mutex<()>, std::sync::Condvar),
}

impl<X> Shared<X> {
    /// Claim a free item in the window to run ahead of the caller: the highest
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

    /// Run item `k` ahead of the caller (claimed SPEC) and publish the
    /// result.
    fn run_spec<F: Fn(usize) -> X>(&self, k: usize, spec: &F) {
        use std::sync::atomic::Ordering::*;
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _g = ItemGuard::enter();
            spec(k)
        }));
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

/// Counts of how a stream's items were run (`BLAST_RS_TIMING`).
#[derive(Default, Debug, Clone, Copy)]
pub(crate) struct CfStats {
    /// items the caller ran for real
    pub(crate) real: u64,
    /// items a helper (or the waiting caller) ran ahead and the caller then
    /// took
    pub(crate) spec: u64,
    /// of those, run by the caller while it waited for the head item
    pub(crate) caller_spec: u64,
    /// times the caller parked on a running head item
    pub(crate) waits: u64,
    /// helper jobs spawned
    pub(crate) jobs: u64,
    /// items the caller ran merged into a preceding real run
    pub(crate) merged: u64,
    /// nanoseconds the caller spent parked on a head item a helper ran
    pub(crate) wait_ns: u64,
}

/// Run items `0..n`, the calling thread first (docs/parallel_proposals/
/// scheduling.md §2): the caller walks the items in order and calls
/// `step(k..m, None)` to run items k..m itself as one piece and commit
/// them, or `step(k..k+1, Some(x))` with item k's result from a helper to
/// commit. Item boundaries never change output: a merged range is what the
/// items run in order would give. Up to `helpers` helper
/// jobs on `pool` run items ahead of the caller, within `window` of it,
/// highest first (away from the caller, which runs the front), with
/// `spec(k)`; a job that no idle worker picks up never
/// runs, and with no helpers this is the serial loop. Item 0 is always the
/// caller's. When the caller reaches an item a helper is still running, it
/// runs another free item ahead while it waits (no idle caller).
/// Run merging (§2.4): once item 0 is done, if no helper job has started
/// (no idle worker: a busy pool), the caller claims the free items after
/// the one it is on, up to the window, and runs them as one piece; small
/// items cut for threads that never came then cost what one item costs.
/// The first error from `step` stops the stream; helpers then stop
/// claiming. A helper that panics leaves its item to the caller.
///
/// Spawns are scoped, so `spec` may borrow the caller's frame: from a pool
/// worker they go to its own deque (only idle workers steal them, and at
/// the end the caller pops its own unstarted ones); from outside the pool
/// they go to the pool's injector.
#[allow(clippy::too_many_arguments)]
pub(crate) fn caller_first<X, F, C>(pool: Option<&rayon::ThreadPool>, helpers: usize, n: usize, window: usize,
                                    spec: F, step: C) -> Result<CfStats, String>
where
    X: Send,
    F: Fn(usize) -> X + Sync,
    C: FnMut(std::ops::Range<usize>, Option<X>) -> Result<(), String>,
{
    caller_first_in(pool, helpers, n, window, false, spec, step)
}

/// [`caller_first`] for a consumer that takes items in any order: a
/// helper's finished item is committed (`step(k..k+1, Some(x))`) as soon
/// as the caller is between pieces or parked, not when the caller reaches
/// it, and helpers claim anywhere ahead of the caller (no window). The
/// caller's own pieces still run and commit as in [`caller_first`]; every
/// item is committed exactly once.
pub(crate) fn caller_first_unordered<X, F, C>(pool: Option<&rayon::ThreadPool>, helpers: usize, n: usize, spec: F,
                                              step: C) -> Result<CfStats, String>
where
    X: Send,
    F: Fn(usize) -> X + Sync,
    C: FnMut(std::ops::Range<usize>, Option<X>) -> Result<(), String>,
{
    caller_first_in(pool, helpers, n, n, true, spec, step)
}

#[allow(clippy::too_many_arguments)]
fn caller_first_in<X, F, C>(pool: Option<&rayon::ThreadPool>, helpers: usize, n: usize, window: usize, eager: bool,
                            spec: F, mut step: C) -> Result<CfStats, String>
where
    X: Send,
    F: Fn(usize) -> X + Sync,
    C: FnMut(std::ops::Range<usize>, Option<X>) -> Result<(), String>,
{
    use std::sync::atomic::Ordering::*;
    let mut stats = CfStats::default();
    // A thread outside the pool, inside an item of a stream with helpers
    // (the caller's own part): its spawns would go to the injector, which
    // busy workers look at only when they run out of their own work, and
    // the scope's end would wait until each was taken. Its nested streams
    // run serially instead (the pool's workers are on the other items).
    let pool = pool.filter(|p| helpers > 0 && n > 1 && (p.current_thread_index().is_some() || !in_item()));
    let Some(pool) = pool else {
        // one thread: one piece
        if n > 0 {
            stats.real += 1;
            stats.merged += n as u64 - 1;
            step(0..n, None)?;
        }
        return Ok(stats);
    };
    let sh: Shared<X> = Shared {
        slots: (0..n).map(|_| Slot { state: FREE.into(), out: std::sync::Mutex::new(None) }).collect(),
        head: 0.into(),
        window: window.max(1),
        closed: false.into(),
        live: 0.into(),
        started: false.into(),
        park: Default::default(),
    };
    sh.slots[0].state.store(REAL, Relaxed);
    let (sh, spec) = (&sh, &spec);
    let helper = move || {
        sh.started.store(true, Release);
        while let Some(k) = sh.claim(true) {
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
        // eager: commit every finished helper item ahead of the caller
        let any_done = |k: usize| (k + 1..n.min(k + 1 + sh.window)).any(|j| sh.slots[j].state.load(Acquire) == DONE);
        let drain = |k: usize, stats: &mut CfStats, step: &mut C| -> Result<(), String> {
            for j in k + 1..n.min(k + 1 + sh.window) {
                let slot = &sh.slots[j];
                if slot.state.load(Acquire) == DONE && slot.state.compare_exchange(DONE, TAKEN, AcqRel, Relaxed).is_ok() {
                    let x = slot.out.lock().unwrap_or_else(|e| e.into_inner()).take();
                    stats.spec += 1;
                    let _g = ItemGuard::enter();
                    step(j..j + 1, x)?;
                }
            }
            Ok(())
        };
        let r = (|| {
            let mut k = 0;
            while k < n {
                sh.head.store(k, Release);
                if eager {
                    drain(k, &mut stats, &mut step)?;
                    if sh.slots[k].state.load(Acquire) == TAKEN {
                        k += 1;
                        continue;
                    }
                }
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
                            let t = std::time::Instant::now();
                            loop {
                                let mut g = sh.park.0.lock().unwrap_or_else(|e| e.into_inner());
                                while slot.state.load(Acquire) == SPEC && !(eager && any_done(k)) {
                                    g = sh.park.1.wait(g).unwrap_or_else(|e| e.into_inner());
                                }
                                drop(g);
                                if slot.state.load(Acquire) != SPEC {
                                    break;
                                }
                                // eager: commit what finished meanwhile
                                drain(k, &mut stats, &mut step)?;
                            }
                            stats.wait_ns += t.elapsed().as_nanos() as u64;
                        }
                    }
                };
                let mut m = k + 1;
                if x.is_some() {
                    stats.spec += 1;
                } else {
                    stats.real += 1;
                    if k > 0 && !sh.started.load(Acquire) {
                        // no helper has started (the pool is busy): one
                        // more item with this one, then look again (a
                        // whole window taken here ran serially on the
                        // caller after the pool had freed up)
                        let end = n.min(k + 2);
                        while m < end && sh.slots[m].state.compare_exchange(FREE, REAL, AcqRel, Relaxed).is_ok() {
                            m += 1;
                        }
                        stats.merged += (m - k - 1) as u64;
                    }
                }
                {
                    let _g = ItemGuard::enter();
                    step(k..m, x)?;
                }
                k = m;
                spawn_up_to(&mut stats);
            }
            Ok(())
        })();
        sh.closed.store(true, Release);
        r
    });
    out.map(|()| stats)
}

/// What a [`stream`]'s source gives: jobs, nothing yet, or the end.
pub(crate) enum More<J> {
    Jobs(Vec<J>),
    Later,
    End,
}

/// Runs jobs that arrive while earlier ones run (the parts of a query file
/// read in windows), unordered: each job hands its results on itself.
/// The caller asks `more(block)` for jobs whenever fewer than `low` wait
/// (`block`: it has nothing else to run, so the source may wait for them),
/// and runs waiting jobs in arrival order; up to `helpers` helper jobs on
/// `pool` take waiting jobs too, in that order, and leave when none waits
/// (the caller spawns them again with the next jobs). No barrier between
/// arrivals. The first error stops the stream: no job starts after it.
pub(crate) fn stream<J, M, R>(pool: Option<&rayon::ThreadPool>, helpers: usize, low: usize, mut more: M, run: R)
                              -> Result<CfStats, String>
where
    J: Send,
    M: FnMut(bool) -> Result<More<J>, String>,
    R: Fn(J) -> Result<(), String> + Sync,
{
    use std::sync::atomic::Ordering::*;
    let mut stats = CfStats::default();
    let pool = pool.filter(|p| helpers > 0 && (p.current_thread_index().is_some() || !in_item()));
    let Some(pool) = pool else {
        // one thread: the jobs in order
        loop {
            match more(true)? {
                More::Jobs(v) => {
                    for j in v {
                        stats.real += 1;
                        run(j)?;
                    }
                }
                More::Later => {}
                More::End => return Ok(stats),
            }
        }
    };
    struct Sh<J> {
        queue: std::sync::Mutex<std::collections::VecDeque<J>>,
        stop: std::sync::atomic::AtomicBool,
        err: std::sync::Mutex<Option<String>>,
        live: std::sync::atomic::AtomicUsize,
        spec: std::sync::atomic::AtomicU64,
    }
    let sh: Sh<J> = Sh { queue: Default::default(), stop: false.into(), err: Default::default(), live: 0.into(),
                         spec: 0.into() };
    let (sh, run) = (&sh, &run);
    let pop = move || if sh.stop.load(Acquire) { None } else { sh.queue.lock().unwrap_or_else(|e| e.into_inner()).pop_front() };
    let fail = move |e: String| {
        sh.err.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert(e);
        sh.stop.store(true, Release);
    };
    let one = move |j: J| {
        let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| {
            let _g = ItemGuard::enter();
            run(j)
        }));
        match r {
            Ok(Ok(())) => {}
            Ok(Err(e)) => fail(e),
            Err(_) => fail("a search thread panicked".into()),
        }
    };
    let helper = move || {
        while let Some(j) = pop() {
            sh.spec.fetch_add(1, Relaxed);
            one(j);
        }
        sh.live.fetch_sub(1, AcqRel);
    };
    pool.in_place_scope(|s| {
        let waiting = || sh.queue.lock().unwrap_or_else(|e| e.into_inner()).len();
        let spawn_up_to = |stats: &mut CfStats| {
            let n = waiting();
            while sh.live.load(Acquire) < helpers.min(n) {
                sh.live.fetch_add(1, AcqRel);
                stats.jobs += 1;
                s.spawn(move |_| helper());
            }
        };
        let mut ended = false;
        loop {
            if sh.stop.load(Acquire) {
                break;
            }
            if !ended && waiting() < low {
                // nothing waiting: the source may block
                match more(waiting() == 0) {
                    Ok(More::Jobs(v)) => {
                        sh.queue.lock().unwrap_or_else(|e| e.into_inner()).extend(v);
                        spawn_up_to(&mut stats);
                        continue;
                    }
                    Ok(More::Later) => {}
                    Ok(More::End) => ended = true,
                    Err(e) => {
                        fail(e);
                        break;
                    }
                }
            }
            match pop() {
                Some(j) => {
                    stats.real += 1;
                    one(j);
                }
                None if ended => break,
                None => {}
            }
        }
        // the helpers finish their jobs before the scope ends
        sh.stop.store(true, Release);
    });
    stats.spec += sh.spec.load(Relaxed);
    match sh.err.lock().unwrap_or_else(|e| e.into_inner()).take() {
        Some(e) => Err(e),
        None => Ok(stats),
    }
}

/// `f(i)` for every `i` in `0..n`, in order, on the caller plus up to
/// `helpers` helper jobs ([`caller_first`] over blocks of items, so a busy
/// pool costs the caller nothing but its own work).
pub(crate) fn fill<T: Send>(pool: Option<&rayon::ThreadPool>, helpers: usize, n: usize,
                            f: impl Fn(usize) -> T + Sync) -> Vec<T> {
    let blocks = if helpers == 0 || pool.is_none() { 1 } else { n.min(8 * (helpers + 1)) };
    if blocks <= 1 {
        return (0..n).map(f).collect();
    }
    let range = |b: usize| b * n / blocks..(b + 1) * n / blocks;
    let mut out = Vec::with_capacity(n);
    let block = |b: usize| range(b).map(&f).collect::<Vec<T>>();
    let r = caller_first(pool, helpers, blocks, 2 * (helpers + 1), block, |bs, x| {
        match x {
            Some(v) => out.extend(v),
            None => out.extend((range(bs.start).start..range(bs.end - 1).end).map(&f)),
        }
        Ok(())
    });
    debug_assert!(r.is_ok());
    out
}

/// The one-core chaos schedule (`BLAST_RS_SCHED=chaos`): a pseudo-random
/// half of items 1.. run as helpers would, in a pseudo-random order first, then
/// every item is stepped in order as [`caller_first`] would, the others in
/// merged runs of pseudo-random length.
pub(crate) fn chaos<X, F, C>(seed: u64, n: usize, spec: F, mut step: C) -> Result<CfStats, String>
where
    F: Fn(usize) -> X,
    C: FnMut(std::ops::Range<usize>, Option<X>) -> Result<(), String>,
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
    let mut k = 0;
    while k < n {
        if let Some(d) = done[k].take() {
            stats.spec += 1;
            step(k..k + 1, Some(d))?;
            k += 1;
            continue;
        }
        // a merged caller run: up to the next helper-run item, at most a
        // pseudo-random length
        let cap = 1 + (rnd() % 4) as usize;
        let mut m = k + 1;
        while m < n && m - k < cap && done[m].is_none() {
            m += 1;
        }
        stats.real += 1;
        stats.merged += (m - k - 1) as u64;
        step(k..m, None)?;
        k = m;
    }
    Ok(stats)
}

static CF: [std::sync::atomic::AtomicU64; 7] = [const { std::sync::atomic::AtomicU64::new(0) }; 7];

/// Add a stream's counts to the run's (`BLAST_RS_TIMING`).
pub(crate) fn record(s: &CfStats) {
    use std::sync::atomic::Ordering::Relaxed;
    for (c, v) in CF.iter().zip([s.real, s.spec, s.caller_spec, s.waits, s.jobs, s.merged, s.wait_ns]) {
        c.fetch_add(v, Relaxed);
    }
}

/// The run's caller-first counts: real, spec, caller_spec, waits, jobs,
/// merged, and the caller's parked time (ns).
pub(crate) fn recorded() -> [u64; 7] {
    std::array::from_fn(|i| CF[i].load(std::sync::atomic::Ordering::Relaxed))
}

#[cfg(test)]
mod tests {
    #[test]
    fn caller_first_commits_every_item_in_order() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for helpers in [0, 1, 3] {
            for window in [1, 4, 50] {
                let mut seen = Vec::new();
                let st = super::caller_first(Some(&pool), helpers, 300, window, |k| {
                    std::thread::sleep(std::time::Duration::from_micros(((300 - k) % 11) as u64 * 40));
                    if k % 97 == 13 {
                        panic!("a helper panic leaves the item to the caller");
                    }
                    k * 7
                }, |ks, x| {
                    if let Some(v) = x {
                        assert_eq!(ks.len(), 1);
                        assert_eq!(v, ks.start * 7);
                    }
                    seen.extend(ks);
                    Ok(())
                })
                .unwrap();
                assert_eq!(seen, (0..300).collect::<Vec<_>>());
                assert_eq!(st.real + st.merged + st.spec, 300);
                if helpers == 0 {
                    assert_eq!(st.spec, 0);
                }
            }
        }
    }

    #[test]
    fn caller_first_unordered_commits_every_item_once() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for helpers in [0, 1, 3] {
            let mut seen = Vec::new();
            let st = super::caller_first_unordered(Some(&pool), helpers, 300, |k| {
                std::thread::sleep(std::time::Duration::from_micros(((300 - k) % 11) as u64 * 40));
                if k % 97 == 13 {
                    panic!("a helper panic leaves the item to the caller");
                }
                k * 7
            }, |ks, x| {
                if let Some(v) = x {
                    assert_eq!(ks.len(), 1);
                    assert_eq!(v, ks.start * 7);
                }
                seen.extend(ks);
                Ok(())
            })
            .unwrap();
            seen.sort_unstable();
            assert_eq!(seen, (0..300).collect::<Vec<_>>());
            assert_eq!(st.real + st.merged + st.spec, 300);
        }
    }

    #[test]
    fn fill_is_in_order() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(4).build().unwrap();
        for n in [0, 1, 5, 33, 1000] {
            for h in [0, 3] {
                assert_eq!(super::fill(Some(&pool), h, n, |i| i * i), (0..n).map(|i| i * i).collect::<Vec<_>>());
            }
        }
    }

    #[test]
    fn caller_first_stops_at_the_first_error() {
        let pool = rayon::ThreadPoolBuilder::new().num_threads(3).build().unwrap();
        let mut seen = Vec::new();
        let r = super::caller_first(Some(&pool), 2, 100, 8, |k| k, |ks, _| {
            let stop = ks.contains(&40);
            seen.extend(ks);
            if stop { Err("stop".into()) } else { Ok(()) }
        });
        assert_eq!(r.unwrap_err(), "stop");
        assert!(seen.len() >= 41 && seen == (0..seen.len()).collect::<Vec<_>>());
    }
}
