//! Worker pools, one per thread count per process. Everything in a run
//! shares the pool, and repeated library calls reuse it instead of starting
//! threads each time.

use std::collections::HashMap;
use std::sync::{Arc, Mutex, OnceLock};

/// Returns the process's pool of `threads` workers, building it on first
/// use. Returns None for one thread.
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

/// Limits rayon's global pool to one thread. No work is meant to run there,
/// so if something does by mistake it costs one thread rather than one per
/// CPU. The binaries call this first.
pub fn pin_global() {
    let _ = rayon::ThreadPoolBuilder::new().num_threads(1).build_global();
}

/// Whether join-based parallelism (par_iter, parallel sorts) may start
/// here: only on a pool worker that is not inside a scheduled item.
pub fn join_ok() -> bool {
    rayon::current_thread_index().is_some() && !crate::seq::sched::in_item()
}

/// The threads a run may use: a pool (the process's or the caller's) and
/// how many helpers may run besides the calling thread.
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
    /// `threads` threads on the process pool of that size.
    pub fn process(threads: usize) -> Result<Self, String> {
        Ok(Threads { pool: get(threads)?.map(PoolRef::Process), helpers: threads.max(1) - 1 })
    }
}

impl<'p> Threads<'p> {
    /// Up to `threads` threads using the caller's pool. Helpers are capped
    /// by the pool's other workers.
    pub fn in_pool(pool: &'p rayon::ThreadPool, threads: usize) -> Self {
        let others = pool.current_num_threads() - usize::from(pool.current_thread_index().is_some());
        let helpers = (threads.max(1) - 1).min(others);
        Threads { pool: (helpers > 0).then_some(PoolRef::Caller(pool)), helpers }
    }

    /// None when running on one thread.
    pub fn pool(&self) -> Option<&rayon::ThreadPool> {
        match self.pool.as_ref()? {
            PoolRef::Process(p) => Some(p),
            PoolRef::Caller(p) => Some(p),
        }
    }

    pub fn helpers(&self) -> usize {
        if self.pool.is_some() { self.helpers } else { 0 }
    }

    pub fn count(&self) -> usize {
        self.helpers() + 1
    }
}
