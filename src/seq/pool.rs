//! Worker pools, one per process per thread count (docs/plan.md M9 step 5):
//! the engine, the tabular writer and the masks of a run share it, and
//! repeated runs in one process (the rmblastn library API) reuse it instead
//! of starting threads per call.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

/// The process's pool of `threads` workers, built on first use; None for
/// one thread (the calling thread does everything).
pub fn get(threads: usize) -> Result<Option<Arc<rayon::ThreadPool>>, String> {
    if threads <= 1 {
        return Ok(None);
    }
    static POOLS: OnceLock<Mutex<HashMap<usize, Arc<rayon::ThreadPool>>>> = OnceLock::new();
    let mut m = POOLS.get_or_init(Default::default).lock().map_err(|e| e.to_string())?;
    if let Some(p) = m.get(&threads) {
        return Ok(Some(p.clone()));
    }
    let p = Arc::new(rayon::ThreadPoolBuilder::new().num_threads(threads).build().map_err(|e| e.to_string())?);
    m.insert(threads, p.clone());
    Ok(Some(p))
}

/// Pin rayon's global pool to one thread (the binaries call this first).
/// blast-rs never runs work there: every parallel step uses the run's pool
/// or runs serially. Should a step slip outside that rule, it then costs
/// one thread instead of one thread (and its per-thread buffers) per CPU.
pub fn pin_global() {
    let _ = rayon::ThreadPoolBuilder::new().num_threads(1).build_global();
}

/// Whether join-based parallelism (`par_iter`, parallel sorts) may start
/// here: on a worker of a pool, and not inside an item that runs alongside
/// other items (`seq::sched::in_item`).
pub fn join_ok() -> bool {
    rayon::current_thread_index().is_some() && !crate::seq::sched::in_item()
}

/// The threads a run may use: the pool helper jobs go to (the process's
/// or a caller's) and how many may help at once besides the calling
/// thread. One thread: no pool, no helpers.
#[derive(Clone)]
pub struct Threads<'p> {
    pool: Option<PoolRef<'p>>,
    helpers: usize,
}

#[derive(Clone)]
enum PoolRef<'p> {
    Process(Arc<rayon::ThreadPool>),
    Caller(&'p rayon::ThreadPool),
}

impl Threads<'static> {
    /// `threads` threads on the process's pool of that size ([`get`]).
    pub fn process(threads: usize) -> Result<Self, String> {
        Ok(Threads { pool: get(threads)?.map(PoolRef::Process), helpers: threads.max(1) - 1 })
    }
}

impl<'p> Threads<'p> {
    /// Up to `threads` threads with helpers from the caller's `pool`: at
    /// most `threads - 1` helpers, and no more than the pool has workers
    /// besides the calling thread (when that is one of them).
    pub fn in_pool(pool: &'p rayon::ThreadPool, threads: usize) -> Self {
        let others = pool.current_num_threads() - usize::from(pool.current_thread_index().is_some());
        let helpers = (threads.max(1) - 1).min(others);
        Threads { pool: (helpers > 0).then_some(PoolRef::Caller(pool)), helpers }
    }

    /// The pool helpers come from (None: one thread).
    pub fn pool(&self) -> Option<&rayon::ThreadPool> {
        match self.pool.as_ref()? {
            PoolRef::Process(p) => Some(p),
            PoolRef::Caller(p) => Some(p),
        }
    }

    /// Helpers besides the calling thread.
    pub fn helpers(&self) -> usize {
        if self.pool.is_some() { self.helpers } else { 0 }
    }

    /// The calling thread plus its helpers.
    pub fn count(&self) -> usize {
        self.helpers() + 1
    }
}
