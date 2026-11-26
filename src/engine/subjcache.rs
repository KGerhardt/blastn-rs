//! The traceback's shared decoded subjects: each long subject decoded whole
//! once (1 byte per base, `Target::blastna_search`), mid-sized ones packed
//! into partitions of consecutive OIDs decoded together, shared by every
//! traceback group and part of a run that reads them, and freed when no
//! group in flight holds them. The run's decoded bytes stay within a
//! budget; a subject that does not fit when a group needs it is read in
//! that group's own windows instead (never a wait). Which subjects are
//! shared never changes a result: a shared subject is the whole-subject
//! reference that `BLAST_RS_WINDOW_CHECK` compares windows against.

use std::collections::HashMap;
use std::sync::atomic::{AtomicU64, AtomicUsize, Ordering::Relaxed};
use std::sync::{Arc, Mutex, OnceLock, Weak};

use crate::db::target::Target;

/// Subjects at least this long are shared whole.
pub(crate) const WHOLE_MIN: usize = 1 << 20;
/// Subjects from this length up to [`WHOLE_MIN`] are shared in partitions;
/// shorter ones are decoded whole per group, in the worker's arena (they
/// cost about what their windows would).
pub(crate) const PART_MIN: usize = crate::engine::tback::WHOLE_BELOW;
/// A partition's decoded bytes (consecutive mid-sized subjects up to this).
pub(crate) const PART_BYTES: usize = 64 << 20;
/// The default budget: decoded bytes per working thread, 128 MB (2026-11-20:
/// measured to cost no wall time, from 1.33 GiB down to 128 MB per thread,
/// in one-thread partition-shaped runs on gator HiFi reads and probes and at
/// 62 MB per thread on 8 threads; below the budget, subjects are read in
/// windows, costing only system time), never more than half the machine's
/// physical memory. It is a ceiling, not an allocation: only subjects the
/// traceback touches are decoded (at most the database's size).
/// `-subject-memory GB` (else `BLAST_RS_TB_SUBJECT_BYTES`, bytes) sets the
/// run's total (0: no sharing, every subject in windows).
pub(crate) const BYTES_PER_THREAD: usize = 128 << 20;

/// Half the machine's physical memory (None where it can't be read).
fn half_physical() -> Option<usize> {
    #[cfg(unix)]
    {
        // SAFETY: sysconf reads system constants
        let (pages, size) = unsafe { (libc::sysconf(libc::_SC_PHYS_PAGES), libc::sysconf(libc::_SC_PAGESIZE)) };
        if pages > 0 && size > 0 {
            return Some((pages as u128 * size as u128 / 2).min(usize::MAX as u128) as usize);
        }
    }
    None
}

/// The run's budget: the option, else the environment, else the default rule.
pub(crate) fn budget(threads: usize, option: Option<usize>) -> usize {
    option
        .or_else(|| std::env::var("BLAST_RS_TB_SUBJECT_BYTES").ok().and_then(|v| v.parse().ok()))
        .unwrap_or_else(|| {
            let d = BYTES_PER_THREAD.saturating_mul(threads.max(1));
            half_physical().map_or(d, |h| d.min(h))
        })
}

/// How a subject is read in the traceback.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub(crate) enum Kind {
    /// in the group's windows (or whole, below [`PART_MIN`]), in the
    /// worker's arena
    Win,
    /// shared whole, if it fits when its group runs
    Whole,
    /// shared in partition `p`, at byte offset `off` (its sb, sentinels
    /// included)
    Part(u32, usize),
}

/// A shared decoded subject or partition: its bytes count against the
/// budget until the last holder drops it.
pub(crate) struct Entry {
    buf: OnceLock<Vec<u8>>,
    bytes: usize,
    held: Arc<AtomicUsize>,
}

impl Drop for Entry {
    fn drop(&mut self) {
        self.held.fetch_sub(self.bytes, Relaxed);
    }
}

impl Entry {
    /// The decoded bytes (decoded by `f` if no holder has yet).
    pub(crate) fn bytes(&self, f: impl FnOnce() -> Vec<u8>) -> &[u8] {
        self.buf.get_or_init(|| {
            let v = f();
            COUNTS[2].fetch_add(1, Relaxed);
            COUNTS[3].fetch_add(v.len() as u64, Relaxed);
            v
        })
    }
}

/// Counters (`BLAST_RS_TIMING`): requests, fallbacks to windows (budget
/// full), decodes, decoded bytes, peak bytes held.
pub(crate) static COUNTS: [AtomicU64; 5] = [const { AtomicU64::new(0) }; 5];

/// A partition: its subjects (OID, byte offset) and decoded length.
struct Partition {
    subjects: Vec<(u32, usize)>,
    bytes: usize,
}

pub(crate) struct SubjCache {
    budget: usize,
    held: Arc<AtomicUsize>,
    /// key: OID (whole) or `1 << 32 | partition`
    map: Mutex<(HashMap<u64, Weak<Entry>>, usize)>,
    /// per mid-sized subject (OID ascending): (OID, partition, offset)
    part_of: Vec<(u32, u32, usize)>,
    parts: Vec<Partition>,
    /// entries no piece needs any more, kept (least recently released
    /// first out) while the budget has room: dropped when an admission
    /// needs their bytes. `BLAST_RS_TB_SUBJECT_LINGER=0`: none kept (an
    /// entry is freed with its last holder).
    idle: Mutex<Idle>,
    linger: bool,
}

#[derive(Default)]
struct Idle {
    order: std::collections::VecDeque<(u64, u64)>,
    last: HashMap<u64, (u64, Arc<Entry>)>,
    seq: u64,
}

impl SubjCache {
    pub(crate) fn new(tgt: &Target, threads: usize, option: Option<usize>) -> Self {
        let budget = budget(threads, option);
        let (mut part_of, mut parts) = (Vec::new(), Vec::<Partition>::new());
        if budget > 0 {
            // lengths from the .nin alone (`plan_len`, at most 4 bases
            // over): the exact one reads each subject's last .nsq byte, for
            // nt a random read of the whole file before the search. A slot
            // is then at least the subject (decode_part pads to it); which
            // subjects are shared never changes a result
            for oid in tgt.oids().iter() {
                let n = tgt.plan_len(*oid);
                if !(PART_MIN..WHOLE_MIN).contains(&n) {
                    continue;
                }
                if parts.last().is_none_or(|p| p.bytes + n + 2 > PART_BYTES) {
                    parts.push(Partition { subjects: Vec::new(), bytes: 0 });
                }
                let (pi, p) = (parts.len() - 1, parts.last_mut().unwrap());
                part_of.push((*oid as u32, pi as u32, p.bytes));
                p.subjects.push((*oid as u32, p.bytes));
                p.bytes += n + 2;
            }
        }
        part_of.sort_unstable();
        let linger = std::env::var("BLAST_RS_TB_SUBJECT_LINGER").map_or(true, |v| v != "0");
        SubjCache { budget, held: Default::default(), map: Default::default(), part_of, parts, idle: Default::default(), linger }
    }

    /// How subject `oid` is read (its length alone decides).
    pub(crate) fn kind(&self, tgt: &Target, oid: u32) -> Kind {
        let n = tgt.len(oid as usize);
        if self.budget == 0 || n < PART_MIN {
            return Kind::Win;
        }
        if n >= WHOLE_MIN {
            return if n + 2 <= self.budget { Kind::Whole } else { Kind::Win };
        }
        match self.part_of.binary_search_by_key(&oid, |x| x.0) {
            Ok(i) if self.parts[self.part_of[i].1 as usize].bytes <= self.budget => {
                Kind::Part(self.part_of[i].1, self.part_of[i].2)
            }
            _ => Kind::Win,
        }
    }

    /// The shared entry for a subject of kind `k` (`Whole` or `Part`): held
    /// by the caller until dropped. `None` when it is not held by anyone
    /// and does not fit in the budget now (the caller reads windows).
    pub(crate) fn get(&self, tgt: &Target, oid: u32, k: Kind) -> Option<Arc<Entry>> {
        let (key, bytes) = match k {
            Kind::Win => return None,
            Kind::Whole => (Self::key(oid, k), tgt.len(oid as usize) + 2),
            Kind::Part(p, _) => (Self::key(oid, k), self.parts[p as usize].bytes),
        };
        COUNTS[0].fetch_add(1, Relaxed);
        let mut g = self.map.lock().unwrap_or_else(|e| e.into_inner());
        if let Some(e) = g.0.get(&key).and_then(Weak::upgrade) {
            return Some(e);
        }
        // reserve the bytes (idle entries dropped for room), or fall back
        let mut cur = self.held.load(Relaxed);
        loop {
            if cur + bytes > self.budget {
                if self.evict_one() {
                    cur = self.held.load(Relaxed);
                    continue;
                }
                COUNTS[1].fetch_add(1, Relaxed);
                return None;
            }
            match self.held.compare_exchange(cur, cur + bytes, Relaxed, Relaxed) {
                Ok(_) => break,
                Err(c) => cur = c,
            }
        }
        COUNTS[4].fetch_max((cur + bytes) as u64, Relaxed);
        let e = Arc::new(Entry { buf: OnceLock::new(), bytes, held: self.held.clone() });
        g.0.insert(key, Arc::downgrade(&e));
        if g.0.len() >= g.1.max(64) {
            g.0.retain(|_, w| w.strong_count() > 0);
            g.1 = 2 * g.0.len();
        }
        Some(e)
    }

    /// Entries a piece has finished with: kept idle (if lingering).
    pub(crate) fn release(&self, es: impl Iterator<Item = (u64, Arc<Entry>)>) {
        if !self.linger {
            return;
        }
        let mut g = self.idle.lock().unwrap_or_else(|e| e.into_inner());
        let g = &mut *g;
        for (k, e) in es {
            g.seq += 1;
            g.last.insert(k, (g.seq, e));
            g.order.push_back((k, g.seq));
        }
        if g.order.len() > 4 * g.last.len() + 64 {
            let last = &g.last;
            g.order.retain(|(k, n)| last.get(k).is_some_and(|e| e.0 == *n));
        }
    }

    /// Drops the least recently released idle entry; false when none.
    fn evict_one(&self) -> bool {
        let mut g = self.idle.lock().unwrap_or_else(|e| e.into_inner());
        while let Some((k, n)) = g.order.pop_front() {
            if g.last.get(&k).is_some_and(|e| e.0 == n) {
                g.last.remove(&k);
                return true;
            }
        }
        false
    }

    /// The map key of a subject of kind `k`.
    pub(crate) fn key(oid: u32, k: Kind) -> u64 {
        match k {
            Kind::Part(p, _) => 1 << 32 | p as u64,
            _ => oid as u64,
        }
    }

    /// Partition `p` decoded: each subject's `blastna_search` at its offset.
    pub(crate) fn decode_part(&self, tgt: &Target, p: u32) -> Vec<u8> {
        let part = &self.parts[p as usize];
        let mut v = Vec::with_capacity(part.bytes);
        for &(oid, off) in &part.subjects {
            // slots are planned from `plan_len` (at least the subject)
            debug_assert!(v.len() <= off);
            v.resize(off, 0);
            v.extend_from_slice(&tgt.blastna_search(oid as usize));
        }
        v
    }
}

#[cfg(test)]
mod tests {
    #[test]
    fn budget_rule() {
        assert_eq!(budget(8, Some(3 << 30)), 3 << 30);
        assert_eq!(budget(8, Some(0)), 0);
        if std::env::var("BLAST_RS_TB_SUBJECT_BYTES").is_err() {
            let half = half_physical().unwrap_or(usize::MAX);
            assert_eq!(budget(4, None), (4 * BYTES_PER_THREAD).min(half));
            assert!(budget(100_000, None) <= half);
        }
    }

    use super::*;

    #[test]
    fn budget_counts_held_entries_and_frees_on_drop() {
        let held = Arc::new(AtomicUsize::new(0));
        let c = SubjCache { budget: 100, held: held.clone(), map: Default::default(), part_of: vec![(5, 0, 0), (6, 0, 50)],
                            parts: vec![Partition { subjects: vec![(5, 0), (6, 50)], bytes: 60 }], idle: Default::default(), linger: false };
        let tgt = Target::Subjects(Vec::new());
        let a = c.get(&tgt, 5, Kind::Part(0, 0)).unwrap();
        // the same partition again: shared, not counted twice
        let b = c.get(&tgt, 6, Kind::Part(0, 50)).unwrap();
        assert!(Arc::ptr_eq(&a, &b));
        assert_eq!(held.load(Relaxed), 60);
        assert_eq!(a.bytes(|| vec![1; 60]).len(), 60);
        assert_eq!(b.bytes(|| unreachable!()).len(), 60);
        drop(a);
        assert_eq!(held.load(Relaxed), 60);
        // a second partition would pass the budget: none (windows)
        let c2 = SubjCache { budget: 100, held: held.clone(), map: Default::default(), part_of: vec![],
                             parts: vec![Partition { subjects: vec![], bytes: 50 }], idle: Default::default(), linger: false };
        assert!(c2.get(&tgt, 9, Kind::Part(0, 0)).is_none());
        drop(b);
        assert_eq!(held.load(Relaxed), 0);
        let x = c2.get(&tgt, 9, Kind::Part(0, 0)).unwrap();
        assert_eq!(held.load(Relaxed), 50);
        drop(x);
        assert_eq!(held.load(Relaxed), 0);
    }

    #[test]
    fn idle_entries_linger_until_their_bytes_are_needed() {
        let held = Arc::new(AtomicUsize::new(0));
        let c = SubjCache { budget: 100, held: held.clone(), map: Default::default(), part_of: vec![],
                            parts: vec![Partition { subjects: vec![], bytes: 60 }, Partition { subjects: vec![], bytes: 60 }],
                            idle: Default::default(), linger: true };
        let tgt = Target::Subjects(Vec::new());
        let a = c.get(&tgt, 1, Kind::Part(0, 0)).unwrap();
        a.bytes(|| vec![7; 60]);
        let w = Arc::downgrade(&a);
        c.release(std::iter::once((SubjCache::key(1, Kind::Part(0, 0)), a)));
        // idle: still decoded, found again
        assert_eq!(held.load(Relaxed), 60);
        let a2 = c.get(&tgt, 1, Kind::Part(0, 0)).unwrap();
        assert!(a2.buf.get().is_some());
        // held by a piece: not evictable, so the second partition falls back
        assert!(c.get(&tgt, 2, Kind::Part(1, 0)).is_none());
        assert_eq!(held.load(Relaxed), 60);
        c.release(std::iter::once((SubjCache::key(1, Kind::Part(0, 0)), a2)));
        // idle only: dropped to admit the second
        let b = c.get(&tgt, 2, Kind::Part(1, 0)).unwrap();
        assert!(w.upgrade().is_none());
        assert_eq!(held.load(Relaxed), 60);
        drop(b);
    }
}
