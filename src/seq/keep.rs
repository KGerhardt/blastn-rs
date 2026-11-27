//! Reuse of large per-setup buffers (lookup tables, query copies) across
//! setups on the same thread. Each thread then faults its working set in
//! once per run rather than once per part. On kernels without per-VMA
//! fault locks, page faults serialize on the mmap lock and many threads
//! stall on them.
//!
//! A returned buffer is freed instead of kept when its capacity exceeds
//! [`SLACK`] times what its last user filled (plus [`MIN_BYTES`]), so one
//! unusually large setup does not pin memory for the rest of the run. At
//! most [`PER_TYPE`] buffers are kept per element type, and buffers below
//! [`MIN_BYTES`] are left to the allocator. A taken buffer is always empty,
//! so reuse cannot change results.

use std::any::{Any, TypeId};

/// Smaller buffers go back to the allocator.
pub const MIN_BYTES: usize = 1 << 20;
/// A buffer more than this many times larger than its last use is freed.
pub const SLACK: usize = 4;
/// New buffers get `1 / HEADROOM` extra room, since setups in a run are
/// similar in size but not equal.
pub const HEADROOM: usize = 8;
/// Buffers kept per element type.
pub const PER_TYPE: usize = 8;

/// One thread's kept buffers.
#[derive(Default)]
pub struct Keep {
    /// Per element type, a boxed `Vec<Vec<T>>` and a function giving its
    /// bytes held.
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

    /// Returns an empty vector with room for `n` elements, reusing the
    /// smallest kept one that fits. When none fits, the largest kept one is
    /// dropped, since the new allocation replaces it.
    pub fn take<T: Copy + Send + 'static>(&mut self, n: usize, alloc: impl FnOnce(usize) -> Vec<T>) -> Vec<T> {
        if n.saturating_mul(size_of::<T>().max(1)) < MIN_BYTES / 2 {
            return alloc(n);
        }
        let l = self.list::<T>();
        // Skip buffers far larger than asked for. They would be freed on
        // return and lost to a later request of their own size.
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
                if let Some(i) = l.iter().enumerate().filter(|(_, v)| v.capacity() < n).max_by_key(|(_, v)| v.capacity()).map(|(i, _)| i) {
                    l.swap_remove(i);
                }
                alloc(n + n / HEADROOM)
            }
        }
    }

    /// Returns `v` for reuse. Its length should be what its user filled,
    /// since that decides whether it is kept.
    pub fn give<T: Copy + Send + 'static>(&mut self, v: Vec<T>) {
        let size = size_of::<T>().max(1);
        let cap = v.capacity() * size;
        if cap < MIN_BYTES || cap > SLACK * v.len() * size + MIN_BYTES {
            return;
        }
        self.give_kept(v);
    }

    /// Returns a buffer from [`Self::take`] that was never used. It skips
    /// the [`SLACK`] test because its previous use still applies.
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

    pub fn bytes(&self) -> usize {
        self.lists.iter().map(|(_, b, f)| f(b.as_ref())).sum()
    }
}

fn held<T: 'static>(b: &(dyn Any + Send)) -> usize {
    b.downcast_ref::<Vec<Vec<T>>>().map_or(0, |l| l.iter().map(|v| v.capacity() * size_of::<T>()).sum())
}

/// Kept buffers for one run: one [`Keep`] per pool thread plus one for
/// threads outside the pool.
pub struct Slots {
    slots: Vec<std::sync::Mutex<Keep>>,
}

impl Slots {
    pub fn new(threads: usize) -> Self {
        Slots { slots: (0..threads.max(1) + 1).map(|_| Default::default()).collect() }
    }

    /// The calling thread's [`Keep`]. If that slot is busy (a nested setup
    /// on the same thread), a temporary empty one is returned instead.
    pub fn get(&self) -> KeepGuard<'_> {
        let n = self.slots.len();
        let i = rayon::current_thread_index().map_or(n.wrapping_sub(1), |i| i % n.max(1));
        match self.slots.get(i).and_then(|m| m.try_lock().ok()) {
            Some(g) => KeepGuard::Slot(g),
            None => KeepGuard::Own(Keep::default()),
        }
    }

    /// Bytes held by slots not currently in use.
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
