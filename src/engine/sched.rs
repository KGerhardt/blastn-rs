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
}
