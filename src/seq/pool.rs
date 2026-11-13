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
