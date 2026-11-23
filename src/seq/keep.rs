//! Kept buffers: the big per-setup vectors (lookup words and chains, the
//! query kernels' copies) handed back when a setup is done and taken again
//! by the next setup on the same thread, so a thread faults its working
//! set once per run instead of once per part. With 64 threads in one
//! process, every first touch of a freed-and-purged page is a page fault
//! that serializes on the process's mmap lock (kernels without per-VMA
//! fault locks, e.g. EL8 4.18): Anvil 2026-11-22, 100M reads at T64, 268M
//! minor faults, 8.6 of 64 cores busy.
//!
//! What is kept is bounded by the last use: a buffer whose capacity is
//! more than [`SLACK`] times what its last user filled (plus
//! [`MIN_BYTES`]) is freed instead of kept, so one outsized setup's
//! high-water mark is not held for the rest of the run, and a type keeps
//! at most [`PER_TYPE`] buffers. Per thread that is at most what one setup
//! of that thread used at once (the lookup's words, sort buffer and
//! chains, the kernels' copies; see `engine::setup::Run::keep`). Buffers
//! below [`MIN_BYTES`] are never kept (the allocator's caches serve them).
//! Kept buffers never change a result: a taken buffer is empty (length
//! 0) and its user fills it as it would a new one.

use std::any::{Any, TypeId};

/// Smaller buffers go back to the allocator.
pub const MIN_BYTES: usize = 1 << 20;
/// A buffer more than this many times larger than its last use is freed.
pub const SLACK: usize = 4;
/// A new buffer gets `1 / HEADROOM` more room than asked for (setups of
/// one run are about the same size, never exactly).
pub const HEADROOM: usize = 8;
/// Buffers kept per element type.
pub const PER_TYPE: usize = 8;

/// One thread's kept buffers, per element type.
#[derive(Default)]
pub struct Keep {
    /// per element type: its kept vectors (a `Vec<Vec<T>>`) and their
    /// bytes held
    lists: Vec<(TypeId, Box<dyn Any + Send>, fn(&(dyn Any + Send)) -> usize)>,
}

impl Keep {
    fn list<T: Copy + Send + 'static>(&mut self) -> &mut Vec<Vec<T>> {
        let id = TypeId::of::<T>();
        let i = match self.lists.iter().position(|(t, _, _)| *t == id) {
            Some(i) => i,
            None => {
                self.lists.push((id, Box::new(Vec::<Vec<T>>::new()), held::<T>));
                self.lists.len() - 1
            }
        };
        self.lists[i].1.downcast_mut::<Vec<Vec<T>>>().expect("kept list type")
    }

    /// An empty vector with room for at least `n` elements: the smallest
    /// kept one that fits, else `alloc(n)`. When none fits, the largest kept
    /// one (too small) is freed: its successor is the new one.
    pub fn take<T: Copy + Send + 'static>(&mut self, n: usize, alloc: impl FnOnce(usize) -> Vec<T>) -> Vec<T> {
        if n.saturating_mul(size_of::<T>().max(1)) < MIN_BYTES / 2 {
            return alloc(n);
        }
        let l = self.list::<T>();
        // never a buffer far larger than asked for (it would be freed on
        // its return, and a later request of its size would miss it)
        let size = size_of::<T>().max(1);
        let fits = |c: usize| c >= n && c * size <= SLACK * n * size + MIN_BYTES;
        let fit = l.iter().enumerate().filter(|(_, v)| fits(v.capacity())).min_by_key(|(_, v)| v.capacity()).map(|(i, _)| i);
        match fit {
            Some(i) => {
                let mut v = l.swap_remove(i);
                v.clear();
                v
            }
            None => {
                // the largest kept one too small for this: its successor
                // is the new one
                if let Some(i) = l.iter().enumerate().filter(|(_, v)| v.capacity() < n).max_by_key(|(_, v)| v.capacity()).map(|(i, _)| i) {
                    l.swap_remove(i);
                }
                // headroom, so the next setup's slightly larger request fits
                alloc(n + n / HEADROOM)
            }
        }
    }

    /// Hand `v` back. Its length is what its user filled: a buffer more
    /// than [`SLACK`] times that (plus [`MIN_BYTES`]) is freed, as are
    /// small ones; past [`PER_TYPE`] the smallest kept buffer is freed.
    pub fn give<T: Copy + Send + 'static>(&mut self, v: Vec<T>) {
        let size = size_of::<T>().max(1);
        let cap = v.capacity() * size;
        if cap < MIN_BYTES || cap > SLACK * v.len() * size + MIN_BYTES {
            return;
        }
        self.give_kept(v);
    }

    /// Hand back a buffer [`Self::take`] gave and nobody used (its last
    /// use still stands): kept without the [`SLACK`] test.
    pub fn put_back<T: Copy + Send + 'static>(&mut self, v: Vec<T>) {
        if v.capacity() * size_of::<T>().max(1) < MIN_BYTES {
            return;
        }
        self.give_kept(v);
    }

    fn give_kept<T: Copy + Send + 'static>(&mut self, mut v: Vec<T>) {
        v.clear();
        let l = self.list::<T>();
        l.push(v);
        if l.len() > PER_TYPE {
            if let Some(i) = l.iter().enumerate().min_by_key(|(_, v)| v.capacity()).map(|(i, _)| i) {
                l.swap_remove(i);
            }
        }
    }

    /// Bytes held.
    pub fn bytes(&self) -> usize {
        self.lists.iter().map(|(_, b, f)| f(b.as_ref())).sum()
    }
}

fn held<T: 'static>(b: &(dyn Any + Send)) -> usize {
    b.downcast_ref::<Vec<Vec<T>>>().map_or(0, |l| l.iter().map(|v| v.capacity() * size_of::<T>()).sum())
}

/// Run-scoped kept buffers, one [`Keep`] per thread of the run's pool and
/// one for threads outside it, freed with the run.
pub struct Slots {
    slots: Vec<std::sync::Mutex<Keep>>,
}

impl Slots {
    /// Slots for a pool of `threads` workers (and one more).
    pub fn new(threads: usize) -> Self {
        Slots { slots: (0..threads.max(1) + 1).map(|_| Default::default()).collect() }
    }

    /// The calling thread's [`Keep`] (a worker's own, else the last slot);
    /// a fresh one, freed when dropped, when that slot is in use (a nested
    /// setup on the same thread) or there are no slots.
    pub fn get(&self) -> KeepGuard<'_> {
        let n = self.slots.len();
        let i = rayon::current_thread_index().map_or(n.wrapping_sub(1), |i| i % n.max(1));
        match self.slots.get(i).and_then(|m| m.try_lock().ok()) {
            Some(g) => KeepGuard::Slot(g),
            None => KeepGuard::Own(Keep::default()),
        }
    }

    /// Bytes held over all slots not in use.
    pub fn bytes(&self) -> usize {
        self.slots.iter().filter_map(|m| m.try_lock().ok()).map(|k| k.bytes()).sum()
    }
}

impl Drop for Slots {
    fn drop(&mut self) {
        if crate::engine::timing::on() {
            let used = self.slots.iter().filter(|m| m.try_lock().is_ok_and(|k| k.bytes() > 0)).count();
            eprintln!("timing kept buffers at run end {:.1} MB in {used} of {} slots", self.bytes() as f64 / 1e6,
                      self.slots.len());
        }
    }
}

/// A thread's [`Keep`] for one setup.
pub enum KeepGuard<'a> {
    Slot(std::sync::MutexGuard<'a, Keep>),
    Own(Keep),
}

impl std::ops::Deref for KeepGuard<'_> {
    type Target = Keep;
    fn deref(&self) -> &Keep {
        match self {
            KeepGuard::Slot(g) => g,
            KeepGuard::Own(k) => k,
        }
    }
}

impl std::ops::DerefMut for KeepGuard<'_> {
    fn deref_mut(&mut self) -> &mut Keep {
        match self {
            KeepGuard::Slot(g) => g,
            KeepGuard::Own(k) => k,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn reuse_and_bounds() {
        let mut k = Keep::default();
        let n = 1 << 20; // 4 MiB of u32
        let mut v = k.take::<u32>(n, Vec::with_capacity);
        v.resize(n, 7);
        let p = v.as_ptr();
        k.give(v);
        let w = k.take::<u32>(n / 2, Vec::with_capacity);
        assert_eq!(w.as_ptr(), p, "kept buffer reused");
        assert!(w.is_empty());
        // used far below its capacity: freed, not kept
        let mut w = w;
        w.push(1);
        k.give(w);
        assert_eq!(k.bytes(), 0);
        // small requests never use kept buffers
        let s = k.take::<u8>(16, Vec::with_capacity);
        assert!(s.capacity() < MIN_BYTES);
        // too small kept buffer is dropped when a larger one is needed
        let mut a = k.take::<u64>(1 << 18, Vec::with_capacity);
        a.resize(1 << 18, 0);
        k.give(a);
        let b = k.take::<u64>(1 << 20, Vec::with_capacity);
        assert_eq!(k.bytes(), 0);
        drop(b);
    }
}
