//! Exact-mode ungapped stage: which word hits get extended, the extension
//! itself, and which extensions are kept, as rmblastn does it
//! (`na_ungapped.c`, `blast_extend.c`; BLAST 2.17 with the RMBlast patch).
//!
//! For each hit, in seeding order (one-hit mode: `window_size` 0):
//! 1. Skip it if its diagonal was already explored past it: the subject
//!    offset (plus a per-subject offset) is below the diagonal's `last_hit`.
//!    Queries over 8000 bases keep `last_hit` in a small hash table that
//!    reuses stale cells, so a diagonal can forget; shorter ones use a
//!    power-of-two array indexed by diagonal modulo its size, so diagonals
//!    can collide. Both are emulated as they are.
//! 2. Small lookup tables with `lut < word_size` re-check the word against
//!    the query table (`s_TypeOfWord`), which can reject it or move it right.
//! 3. Extend with `s_NuclUngappedExtendExact` and the context's X-drop; keep
//!    the extension if its score reaches the context's cutoff.
//! 4. Record `last_hit`: the extension's end if kept, else the word's end.

use crate::seq::packed::base_at;
use crate::query::Query;

/// `s_NuclUngappedExtendExact`: X-drop extension left, then right, from
/// (q_off, s_off), one base at a time with the full matrix. `x` is the
/// positive X-drop. Returns (q_start, s_start, length, score).
pub fn extend_exact(q: &Query, packed: &[u8], s_len: usize, m: &[[i32; 16]; 16],
                    q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
    let x = -x;
    let code = |p: usize| q.buf[p + 1] as usize;
    let (mut score, mut sum) = (0i32, 0i32);

    // left: subject positions s_off-1 down to max(0, s_off - q_off); the
    // query side can reach its leading sentinel, scored by the matrix
    let low = s_off.saturating_sub(q_off);
    let mut q_beg = q_off;
    let mut k = 1;
    while s_off >= low + k {
        sum += m[q.buf[q_off + 1 - k] as usize][base_at(packed, s_off - k) as usize];
        if sum > 0 {
            q_beg = q_off - k;
            score += sum;
            sum = 0;
        } else if sum < x {
            break;
        }
        k += 1;
    }
    let q_start = q_beg as i32;
    let s_start = s_off as i32 - (q_off as i32 - q_start);

    // right: subject positions s_off .. min(s_off + q_avail, s_len)
    let q_avail = q.blast_len() - q_off;
    let end = if q_avail < s_len - s_off { s_off + q_avail } else { s_len };
    let mut q_end = q_off;
    let mut x_cur = x;
    sum = 0;
    for (i, s) in (s_off..end).enumerate() {
        sum += m[code(q_off + i)][base_at(packed, s) as usize];
        if sum > 0 {
            q_end = q_off + i + 1;
            score += sum;
            x_cur = if -score > x { -score } else { x };
            sum = 0;
        } else if sum < x_cur {
            break;
        }
    }
    (q_start, s_start, (q_end - q_beg) as i32, score)
}

/// The query as the kernel reads it: for each position of the query buffer
/// (leading sentinel at index 0, so q_off k is row k + 1), the score against
/// each subject base, `m[code][s]`.
pub struct Profile {
    pub rows: Vec<[i32; 4]>,
    /// BLAST's `query->length`
    pub qlen: usize,
}

impl Profile {
    pub fn new(q: &Query, m: &[[i32; 16]; 16]) -> Self {
        let rows = q.buf.iter().map(|&c| {
            let r = &m[c as usize];
            [r[0], r[1], r[2], r[3]]
        }).collect();
        Profile { rows, qlen: q.blast_len() }
    }
}

/// `s_NuclUngappedExtendExact` on a query profile and an unpacked subject;
/// same result as [`extend_exact`].
#[inline]
pub fn extend_profile(p: &Profile, sb: &[u8], q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
    let x = -x;
    let (mut score, mut sum) = (0i32, 0i32);
    let rows = &p.rows;

    // left: rows q_off .. down (row k+1 is q_off k), subject s_off-1 .. down
    let steps = s_off.min(q_off);
    let mut q_beg = q_off;
    for k in 1..=steps {
        sum += rows[q_off + 1 - k][sb[s_off - k] as usize];
        if sum > 0 {
            q_beg = q_off - k;
            score += sum;
            sum = 0;
        } else if sum < x {
            break;
        }
    }
    let q_start = q_beg as i32;
    let s_start = s_off as i32 - (q_off as i32 - q_start);

    let n = (p.qlen - q_off).min(sb.len() - s_off);
    let mut q_end = q_off;
    let mut x_cur = x;
    sum = 0;
    for i in 0..n {
        sum += rows[q_off + 1 + i][sb[s_off + i] as usize];
        if sum > 0 {
            q_end = q_off + i + 1;
            score += sum;
            x_cur = if -score > x { -score } else { x };
            sum = 0;
        } else if sum < x_cur {
            break;
        }
    }
    (q_start, s_start, (q_end - q_beg) as i32, score)
}

/// Store as a 31-bit signed bitfield (`DiagStruct.last_hit`,
/// `DiagHashCell.level`).
#[inline]
fn bits31(v: i32) -> i32 {
    (v << 1) >> 1
}

/// `kQueryLenForHashTable`
const QUERY_LEN_FOR_HASH: usize = 8000;

/// The lookup table as the word finder asks it (`s_IsSeedMasked`'s lookup
/// callback): is query offset `q_pos` listed under the `lut`-long word
/// `code`?
pub trait WordTable {
    fn listed(&self, code: u64, q_pos: usize) -> bool;
}

impl WordTable for crate::seed::scan::Lookup {
    fn listed(&self, code: u64, q_pos: usize) -> bool {
        crate::seed::scan::Lookup::listed(self, code, q_pos)
    }
}

/// One subject (chunk) as the word finder reads it: always the packed 2-bit
/// bases; when the caller has them, unpacked bases (profile kernel) and the
/// padded unpacked buffer with its start (SIMD kernel) for exact extensions.
pub struct SubjectView<'s> {
    pub packed: &'s [u8],
    pub len: usize,
    pub bases: Option<&'s [u8]>,
    pub padded: Option<(&'s [u8], usize)>,
}

impl<'s> SubjectView<'s> {
    /// Packed bases only.
    pub fn packed(packed: &'s [u8], len: usize) -> Self {
        SubjectView { packed, len, bases: None, padded: None }
    }
}

/// What the word finder needs from the lookup table and the options.
#[derive(Clone, Copy, Debug)]
pub struct NaWordParams {
    /// the word length the extender passes (full word size; template length
    /// for discontiguous tables)
    pub word_length: i32,
    /// the lookup table's word length (= `word_length` for discontiguous)
    pub lut_word_length: i32,
    /// two-hit window (`-window_size`; 0 = one-hit)
    pub window: i32,
    /// `-off_diagonal_range`
    pub scan_range: i32,
    /// the table has `masked_locations` (word size > lut, and SmallNa or
    /// soft masking): `s_TypeOfWord` re-checks the word's ends and inside
    pub masked_locations: bool,
    /// the extender's `check_masks` (true except MB tables with a stride)
    pub check_masks: bool,
    /// `s_NuclUngappedExtendExact` instead of the 4-base approximation
    /// (`matrix_only_scoring || word_length < 11`)
    pub exact_extension: bool,
}

/// Each context's ungapped X-drop (positive), cutoff and reduced cutoff.
#[derive(Clone, Debug)]
pub struct NaCutoffs {
    pub x_dropoff: Vec<i32>,
    pub cutoff: Vec<i32>,
    pub reduced: Vec<i32>,
}

/// One ungapped extension as `s_DgExt` records it (q_off/s_off after the
/// word check moved them; `saved` = `hit_ready`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct NaExtension {
    pub q_off: i32,
    pub s_off: i32,
    pub saved: bool,
    pub q_start: i32,
    pub s_start: i32,
    pub length: i32,
    pub score: i32,
}

/// `nucl_score_table` (`BlastInitialWordParametersNew`): the score of four
/// packed bases from the XOR of their 2-bit codes.
pub fn nucl_score_table(reward: i32, penalty: i32) -> [i32; 256] {
    let mut t = [0i32; 256];
    for (i, v) in t.iter_mut().enumerate() {
        *v = (0..4).map(|k| if (i >> (2 * k)) & 3 != 0 { penalty } else { reward }).sum();
    }
    t
}

/// `s_NuclUngappedExtend`: an approximate extension four bases at a time
/// (subject bytes against query bytes packed from blastna codes, ambiguity
/// codes aliasing as BLAST's shifts make them), recomputed exactly when its
/// score reaches `reduced_cutoff`. `x` is the positive X-drop.
#[allow(clippy::too_many_arguments)]
pub fn extend_approx(q: &Query, packed: &[u8], s_len: usize, m: &[[i32; 16]; 16], table: &[i32; 256],
                     q_off: usize, s_match_end: usize, s_off: usize, x: i32, reduced_cutoff: i32)
                     -> (i32, i32, i32, i32) {
    let r = extend_approx_score(q, packed, s_len, table, q_off, s_match_end, s_off, x);
    if r.3 >= reduced_cutoff { extend_exact(q, packed, s_len, m, q_off, s_off, x) } else { r }
}

/// The approximate pass of `s_NuclUngappedExtend` alone: (q_start,
/// s_start, length, score) as it records them when the score stays below
/// the reduced cutoff.
#[allow(clippy::too_many_arguments)]
pub fn extend_approx_score(q: &Query, packed: &[u8], s_len: usize, table: &[i32; 256], q_off: usize,
                           s_match_end: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
    let xneg = -x;
    let qb = |k: isize| q.buf[(k + 1) as usize] as u32; // q_off k
    let pack = |a: u32, b: u32, c: u32, d: u32| ((a << 6) | (b << 4) | (c << 2) | d) as u8;
    let len0 = (4 - s_off % 4) % 4;
    let (q_ext, s_ext) = (q_off + len0, s_off + len0);
    // left
    let mut qp = q_ext as isize; // q points at q_off qp
    let mut sp = (s_ext / 4) as isize; // s points at byte sp
    let len = q_ext.min(s_ext) / 4;
    let (mut score, mut sum) = (0i32, 0i32);
    let mut new_q = qp;
    for _ in 0..len {
        let s_byte = packed[(sp - 1) as usize];
        let q_byte = pack(qb(qp - 4), qb(qp - 3), qb(qp - 2), qb(qp - 1));
        sum += table[(q_byte ^ s_byte) as usize];
        if sum > 0 {
            new_q = qp - 4;
            score += sum;
            sum = 0;
        }
        if sum < xneg {
            break;
        }
        sp -= 1;
        qp -= 4;
    }
    let q_start = new_q as i32;
    let s_start = s_ext as i32 - (q_ext as i32 - q_start);
    // right
    let mut qp = q_ext as isize;
    let mut sp = (s_ext / 4) as isize;
    let len = (q.blast_len() - q_ext).min(s_len - s_ext) / 4;
    sum = 0;
    let mut new_q = qp;
    for _ in 0..len {
        let s_byte = packed[sp as usize];
        let q_byte = pack(qb(qp), qb(qp + 1), qb(qp + 2), qb(qp + 3));
        sum += table[(q_byte ^ s_byte) as usize];
        if sum > 0 {
            new_q = qp + 3;
            score += sum;
            sum = 0;
        }
        if sum < xneg {
            break;
        }
        sp += 1;
        qp += 4;
    }
    let length = (s_match_end as i32 - s_start).max(new_q as i32 - q_start + 1);
    (q_start, s_start, length, score)
}

#[derive(Clone, Copy, Default)]
struct HashCell2 {
    diag: i32,
    level: i32,
    hit_saved: bool,
    hit_len: i32,
    next: u32,
}

/// `BLAST_DiagHash` with every field (two-hit needs `hit_len`, `hit_saved`).
///
/// Measurement only (`spec`, M9 design): the table as a unit run
/// speculatively sees it, every bucket's chain an unlimited supply of
/// stale cells left by earlier units (taken in order, never a push);
/// `spec_old[b]` holds the ones taken so far. `reads` folds every lookup
/// and its result when `count_reads` is set.
struct DiagHash2 {
    backbone: Vec<u32>,
    cells: Vec<HashCell2>,
    spec: bool,
    spec_old: Vec<Vec<HashCell2>>,
    count_reads: bool,
    reads: std::cell::Cell<u64>,
    /// counted mode (one-hit units, docs/parallel_proposals/replay_cost.md
    /// Theorem C): the table as `counts[b]` stale old cells per bucket
    /// (interchangeable: an old cell decides like a miss), then this unit's
    /// own cells; exact when the counts are the real ones
    counted: Option<Box<Counted>>,
}

/// A counted-mode table: per bucket the old cells assumed (`s`), those taken
/// over so far (in chain order) and the cells pushed at the head (in push
/// order; the walk reads them newest first).
struct Counted {
    s: Vec<u32>,
    old: Vec<Vec<HashCell2>>,
    pushed: Vec<Vec<HashCell2>>,
    /// the table was cleared (offset wrap) during the unit
    cleared: bool,
    /// the committed counts, re-read when a bucket runs out of assumed old
    /// cells (they only grow, so they stay a lower bound of the real ones)
    committed: Option<Committed>,
    /// per bucket, once it ran out: its state then (old, pushed) and every
    /// later operation on it, so the commit can replay just that bucket
    /// with the real count
    snap: Vec<Option<(Vec<HashCell2>, Vec<HashCell2>)>>,
    tail: Vec<Vec<TailOp>>,
}

/// The committed counts a speculative unit may re-read, valid only once at
/// least `min_head` units have committed (before that an offset wrap that
/// clears the table lies between them and this unit: zero is the bound).
#[derive(Clone)]
pub struct Committed {
    pub counts: std::sync::Arc<Vec<std::sync::atomic::AtomicU32>>,
    pub head: std::sync::Arc<std::sync::atomic::AtomicUsize>,
    pub min_head: usize,
}

impl Committed {
    /// The current lower bound for bucket `b`.
    pub fn bound(&self, b: usize) -> u32 {
        use std::sync::atomic::Ordering::Acquire;
        if self.head.load(Acquire) >= self.min_head { self.counts[b].load(Acquire) } else { 0 }
    }
}

/// An operation on a bucket after it ran out of assumed old cells.
#[derive(Clone, Copy)]
enum TailOp {
    /// the diagonal's lookup and its skip decision (one-hit: the only one)
    Get { diag: i32, s_off_pos: i32, skip: bool },
    Ins { cell: HashCell2, s_off: i32, window: i32 },
}

/// A counted unit's table result (`WordFinder::take_counted`).
pub struct CountedOut {
    s: Vec<u32>,
    pushed: Vec<u32>,
    snap: Vec<Option<(Vec<HashCell2>, Vec<HashCell2>)>>,
    tail: Vec<Vec<TailOp>>,
    cleared: bool,
}

/// One bucket's insert in counted mode with capacity `cap` old cells.
fn counted_insert(old: &mut Vec<HashCell2>, pushed: &mut Vec<HashCell2>, cap: u32, cell: HashCell2, s_off: i32,
                  window: i32) {
    for c in pushed.iter_mut().rev().chain(old.iter_mut()) {
        if c.diag == cell.diag || s_off - c.level > window {
            *c = cell;
            return;
        }
    }
    if (old.len() as u32) < cap {
        old.push(cell);
    } else {
        pushed.push(cell);
    }
}

fn counted_get(old: &[HashCell2], pushed: &[HashCell2], diag: i32) -> Option<(i32, i32, bool)> {
    pushed.iter().rev().chain(old.iter()).find(|c| c.diag == diag).map(|c| (c.level, c.hit_len, c.hit_saved))
}

impl CountedOut {
    /// For a unit run with the real counts: the counts after it (the cells
    /// pushed added to `real`, or, if an offset wrap cleared the table,
    /// those pushed since).
    pub fn exact_counts(&self, real: &[u32]) -> Vec<u32> {
        if self.cleared { self.pushed.clone() } else { (0..512).map(|b| real[b] + self.pushed[b]).collect() }
    }

    /// Validate against the real counts `real` (in order): per bucket, the
    /// cells it pushes past them, or None when a decision would differ
    /// (rerun the unit). A bucket that never ran out is valid (it used no
    /// more old cells than assumed, at most the real count); one that ran
    /// out with the real count assumed is valid as is; otherwise its tail is
    /// replayed from the snapshot with the real count.
    pub fn validate(&self, real: &[u32]) -> Option<Vec<u32>> {
        // assumed counts above the real ones (possible across an offset
        // wrap, which clears the table) are not a lower bound: rerun
        if self.cleared || (0..512).any(|b| self.s[b] > real[b]) {
            return None;
        }
        let mut out = self.pushed.clone();
        for b in 0..512 {
            let Some((old, pushed)) = &self.snap[b] else { continue };
            if self.s[b] == real[b] {
                continue;
            }
            let (mut old, mut pushed) = (old.clone(), pushed.clone());
            for op in &self.tail[b] {
                match *op {
                    TailOp::Get { diag, s_off_pos, skip } => {
                        let (lh, _, _) = counted_get(&old, &pushed, diag).unwrap_or((0, 0, false));
                        if (s_off_pos < lh) != skip {
                            return None;
                        }
                    }
                    TailOp::Ins { cell, s_off, window } => {
                        counted_insert(&mut old, &mut pushed, real[b], cell, s_off, window);
                    }
                }
            }
            out[b] = pushed.len() as u32;
        }
        Some(out)
    }
}

impl Counted {
    #[inline]
    fn get(&self, b: usize, diag: i32) -> Option<(i32, i32, bool)> {
        counted_get(&self.old[b], &self.pushed[b], diag)
    }

    fn insert(&mut self, b: usize, cell: HashCell2, s_off: i32, window: i32) {
        if self.snap[b].is_some() {
            self.tail[b].push(TailOp::Ins { cell, s_off, window });
            counted_insert(&mut self.old[b], &mut self.pushed[b], self.s[b], cell, s_off, window);
            return;
        }
        let taken = self.pushed[b].iter().rev().chain(self.old[b].iter())
            .any(|c| c.diag == cell.diag || s_off - c.level > window);
        if !taken && self.old[b].len() as u32 >= self.s[b] {
            // out of assumed old cells: a later commit may have raised the
            // lower bound; else from here this bucket is logged
            if let Some(c) = &self.committed {
                let now = c.bound(b);
                if now > self.s[b] {
                    self.s[b] = now;
                }
            }
            if self.old[b].len() as u32 >= self.s[b] {
                self.snap[b] = Some((self.old[b].clone(), self.pushed[b].clone()));
                self.tail[b].push(TailOp::Ins { cell, s_off, window });
            }
        }
        counted_insert(&mut self.old[b], &mut self.pushed[b], self.s[b], cell, s_off, window);
    }

    /// Log a lookup's skip decision when its bucket is being logged.
    #[inline]
    fn log_get(&mut self, diag: i32, s_off_pos: i32, skip: bool) {
        let b = DiagHash2::bucket(diag);
        if self.snap[b].is_some() {
            self.tail[b].push(TailOp::Get { diag, s_off_pos, skip });
        }
    }
}

impl DiagHash2 {
    fn new() -> Self {
        DiagHash2 { backbone: vec![0; 512], cells: vec![HashCell2::default()], spec: false, spec_old: Vec::new(),
                    count_reads: false, reads: std::cell::Cell::new(0), counted: None }
    }
    fn clear(&mut self) {
        self.backbone.fill(0);
        self.cells.truncate(1);
        for v in self.spec_old.iter_mut() {
            v.clear();
        }
        if let Some(c) = self.counted.as_mut() {
            c.s.fill(0);
            c.old.iter_mut().for_each(Vec::clear);
            c.pushed.iter_mut().for_each(Vec::clear);
            c.snap.iter_mut().for_each(|x| *x = None);
            c.tail.iter_mut().for_each(Vec::clear);
            c.cleared = true;
        }
    }
    /// Start a speculative unit (measurement).
    fn spec_reset(&mut self) {
        self.spec = true;
        self.spec_old = vec![Vec::new(); 512];
    }
    /// Per bucket: cells in the real chain (measurement).
    fn chain_lengths(&self) -> Vec<u32> {
        (0..512)
            .map(|b| {
                let (mut n, mut i) = (0u32, self.backbone[b]);
                while i != 0 {
                    n += 1;
                    i = self.cells[i as usize].next;
                }
                n
            })
            .collect()
    }
    #[inline]
    fn note_read(&self, diag: i32, r: Option<(i32, i32, bool)>) {
        if self.count_reads {
            let v = r.map_or(0x5555u64, |(l, n, s)| (l as u32 as u64) << 32 ^ (n as u32 as u64) << 1 ^ s as u64);
            let h = (self.reads.get() ^ (diag as u32 as u64) ^ v.rotate_left(17)).wrapping_mul(0x0000_0100_0000_01B3);
            self.reads.set(h);
        }
    }
    #[inline]
    fn bucket(diag: i32) -> usize {
        ((diag as u32).wrapping_mul(0x9E37_0001) % 512) as usize
    }
    /// `s_BlastDiagHashRetrieve`: (level, hit_len, hit_saved)
    fn get(&self, diag: i32) -> Option<(i32, i32, bool)> {
        let r = self.get_inner(diag);
        self.note_read(diag, r);
        r
    }
    #[inline]
    fn get_inner(&self, diag: i32) -> Option<(i32, i32, bool)> {
        if let Some(c) = &self.counted {
            return c.get(Self::bucket(diag), diag);
        }
        if self.spec {
            return self.spec_old[Self::bucket(diag)]
                .iter()
                .find(|c| c.diag == diag)
                .map(|c| (c.level, c.hit_len, c.hit_saved));
        }
        let mut i = self.backbone[Self::bucket(diag)];
        while i != 0 {
            let c = &self.cells[i as usize];
            if c.diag == diag {
                return Some((c.level, c.hit_len, c.hit_saved));
            }
            i = c.next;
        }
        None
    }
    /// `s_BlastDiagHashInsert`
    fn insert(&mut self, diag: i32, level: i32, len: i32, hit_saved: bool, s_off: i32, window: i32) {
        let b = Self::bucket(diag);
        if let Some(c) = self.counted.as_mut() {
            c.insert(b, HashCell2 { diag, level: bits31(level), hit_len: len, hit_saved, next: 0 }, s_off, window);
            return;
        }
        if self.spec {
            for c in self.spec_old[b].iter_mut() {
                if c.diag == diag || s_off - c.level > window {
                    c.diag = diag;
                    c.level = bits31(level);
                    c.hit_len = len;
                    c.hit_saved = hit_saved;
                    return;
                }
            }
            // the next stale placeholder of the old region
            self.spec_old[b].push(HashCell2 { diag, level: bits31(level), hit_len: len, hit_saved, next: 0 });
            return;
        }
        let mut i = self.backbone[b];
        while i != 0 {
            let c = &mut self.cells[i as usize];
            if c.diag == diag || s_off - c.level > window {
                c.diag = diag;
                c.level = bits31(level);
                c.hit_len = len;
                c.hit_saved = hit_saved;
                return;
            }
            i = c.next;
        }
        self.cells.push(HashCell2 { diag, level: bits31(level), hit_len: len, hit_saved, next: self.backbone[b] });
        self.backbone[b] = (self.cells.len() - 1) as u32;
    }

    /// `insert` on the real table, returning how to undo it.
    fn insert_undo(&mut self, diag: i32, level: i32, len: i32, hit_saved: bool, s_off: i32, window: i32) -> Undo {
        let b = Self::bucket(diag);
        let mut i = self.backbone[b];
        while i != 0 {
            let c = self.cells[i as usize];
            if c.diag == diag || s_off - c.level > window {
                self.insert(diag, level, len, hit_saved, s_off, window);
                return Undo::Over(i, c);
            }
            i = c.next;
        }
        let head = self.backbone[b];
        self.insert(diag, level, len, hit_saved, s_off, window);
        Undo::Push(b as u32, head)
    }

    fn undo(&mut self, u: Undo) {
        match u {
            Undo::Over(i, c) => self.cells[i as usize] = c,
            Undo::Push(b, head) => {
                self.cells.pop();
                self.backbone[b as usize] = head;
            }
        }
    }
}

/// How to undo one real-table insert (a speculative unit's replay that
/// fails is rolled back).
enum Undo {
    Over(u32, HashCell2),
    Push(u32, u32),
}

/// One logged diagonal-hash operation of a speculative unit (docs/plan.md
/// M9 T3): every lookup with the decisions it fed, and every insert. A unit
/// is valid when its log replayed against the real table makes the same
/// decisions: inserts depend on lookups only through them, so the unit's
/// output is then exactly the real run's.
#[derive(Clone, Copy, Debug)]
pub enum HashOp {
    /// the diagonal's own lookup: skip the seed (`s_off_pos < last_hit`),
    /// and (two-hit) take the word check (`hit_saved || s_end_pos >
    /// last_hit + window`)
    Main { diag: i32, s_off_pos: i32, s_end_pos: i32, window: i32, two_hits: bool, skip: bool, enter: bool },
    /// the off-diagonal lookups at one delta (two-hit): whether each counts
    Off { diag: i32, delta: i32, s_a: i32, s_b: i32, plus: bool, minus: bool },
    Ins { diag: i32, level: i32, len: i32, saved: bool, s_off_pos: i32, window: i32 },
    /// the table cleared (offset wrap at INT4_MAX / 4)
    Clear,
}

enum Diags2 {
    /// `BLAST_DiagTable`: `last_hit` (31 bits), `flag`, `hit_len` (Uint1)
    Array { last_hit: Vec<i32>, flag: Vec<bool>, hit_len: Vec<u8>, len: i32 },
    Hash(DiagHash2),
    /// not BLAST's: every diagonal kept exactly (no aliasing, no stale-cell
    /// takeover), cleared per subject; for measuring what BLAST's
    /// containers change
    Exact(ExactDiags),
}

/// Exact per-diagonal state (perf mode): open addressing on the diagonal,
/// a multiplicative hash, linear probing, and a generation stamp per slot
/// so `clear` (after every subject) costs nothing.
#[derive(Default)]
pub(crate) struct ExactDiags {
    keys: Vec<i32>,
    vals: Vec<(i32, i32, bool)>,
    stamp: Vec<u32>,
    generation: u32,
    used: usize,
}

impl ExactDiags {
    #[inline]
    fn slot(&self, k: i32) -> usize {
        ((k as u32).wrapping_mul(0x9E37_79B9) as usize) & (self.keys.len() - 1)
    }

    #[inline]
    fn get(&self, k: &i32) -> Option<&(i32, i32, bool)> {
        if self.used == 0 {
            return None;
        }
        let mask = self.keys.len() - 1;
        let mut i = self.slot(*k);
        while self.stamp[i] == self.generation {
            if self.keys[i] == *k {
                return Some(&self.vals[i]);
            }
            i = (i + 1) & mask;
        }
        None
    }

    fn insert(&mut self, k: i32, v: (i32, i32, bool)) {
        if (self.used + 1) * 2 > self.keys.len() {
            self.grow();
        }
        let mask = self.keys.len() - 1;
        let mut i = self.slot(k);
        while self.stamp[i] == self.generation {
            if self.keys[i] == k {
                self.vals[i] = v;
                return;
            }
            i = (i + 1) & mask;
        }
        self.stamp[i] = self.generation;
        self.keys[i] = k;
        self.vals[i] = v;
        self.used += 1;
    }

    fn grow(&mut self) {
        let old: Vec<(i32, (i32, i32, bool))> = (0..self.keys.len())
            .filter(|&i| self.stamp[i] == self.generation && self.used > 0)
            .map(|i| (self.keys[i], self.vals[i]))
            .collect();
        let n = (self.keys.len() * 2).max(1024);
        self.keys = vec![0; n];
        self.vals = vec![(0, 0, false); n];
        self.stamp = vec![0; n];
        self.generation = 1;
        self.used = 0;
        for (k, v) in old {
            self.insert(k, v);
        }
    }

    fn clear(&mut self) {
        if self.used == 0 {
            return;
        }
        self.used = 0;
        self.generation = self.generation.wrapping_add(1);
        if self.generation == 0 {
            // stamps wrapped: start over
            self.stamp.fill(0);
            self.generation = 1;
        }
    }
}

/// The exact ungapped-extension kernels over one setup's query: SIMD when
/// the CPU has it, else the profile. A pure function of (query, matrix,
/// per-context X-drop), read-only; built once per setup and shared by every
/// worker's [`WordFinder`].
pub struct QueryKernels {
    simd: Option<crate::extend::xdrop_simd::SimdQuery>,
    prof: Option<Profile>,
}

impl QueryKernels {
    pub fn new(q: &Query, matrix: &[[i32; 16]; 16], x_dropoff: &[i32]) -> Self {
        let simd = crate::extend::xdrop_simd::SimdQuery::new(&q.buf, q.blast_len(), matrix, x_dropoff);
        let prof = simd.is_none().then(|| Profile::new(q, matrix));
        QueryKernels { simd, prof }
    }
}

/// `BlastNaWordFinder`'s diagonal stage for one query setup, subject chunk
/// after subject chunk (the state carries over as in BLAST).
pub struct WordFinder<'a> {
    q: &'a Query,
    lookup: &'a (dyn WordTable + Sync),
    wp: NaWordParams,
    matrix: [[i32; 16]; 16],
    table: [i32; 256],
    cut: NaCutoffs,
    diags: Diags2,
    offset: i32,
    /// the setup's exact-extension kernels, shared by every worker
    kern: &'a QueryKernels,
    /// the diagonal-hash log of a speculative unit (M9 T3)
    oplog: Option<Vec<HashOp>>,
}

impl<'a> WordFinder<'a> {
    /// `qlen`-based container choice (`kQueryLenForHashTable`: the last
    /// context's end > 8000 → hash) and sizing (array: the power of two ≥
    /// `query->length + window`).
    /// `kern`: [`QueryKernels::new`] of the same query, matrix and X-drops.
    #[allow(clippy::too_many_arguments)]
    pub fn new(q: &'a Query, lookup: &'a (dyn WordTable + Sync), kern: &'a QueryKernels, wp: NaWordParams,
               matrix: [[i32; 16]; 16], reward: i32, penalty: i32, cut: NaCutoffs) -> Self {
        let last = q.contexts.last().map_or(0, |c| c.start + c.len);
        let diags = if last > QUERY_LEN_FOR_HASH {
            Diags2::Hash(DiagHash2::new())
        } else {
            let mut len = 1i32;
            while len < q.blast_len() as i32 + wp.window {
                len <<= 1;
            }
            Diags2::Array {
                last_hit: vec![0; len as usize],
                flag: vec![false; len as usize],
                hit_len: vec![0; len as usize],
                len,
            }
        };
        WordFinder { oplog: None, q, lookup, wp, matrix, table: nucl_score_table(reward, penalty), cut, diags, offset: wp.window,
                     kern }
    }

    /// Measurement (M9 design, `BLAST_RS_HASHSTAT`): whether the word
    /// finder keeps BLAST's diagonal hash.
    pub fn hash_mode(&self) -> bool {
        matches!(self.diags, Diags2::Hash(_))
    }

    /// The offset after a subject chunk of `s_len` (`Blast_ExtendWordExit`):
    /// for computing each unit's starting offset ahead of time.
    pub fn next_offset(offset: i32, s_len: i32, window: i32) -> i32 {
        if offset >= i32::MAX / 4 { window } else { offset + s_len + window }
    }

    /// The offset the next subject chunk starts at.
    pub fn offset(&self) -> i32 {
        self.offset
    }

    pub fn set_offset(&mut self, offset: i32) {
        self.offset = offset;
    }

    /// One-hit diagonal hash (window 0): units validate by per-bucket counts.
    pub fn one_hit_hash(&self) -> bool {
        matches!(self.diags, Diags2::Hash(_)) && self.wp.window == 0
    }

    /// Start a counted unit (one-hit hash, M9 step 4) at `offset`, assuming
    /// `counts[b]` old cells in bucket b (exact when they are the real
    /// counts).
    /// `committed`: the committed counts to re-read when a bucket runs out
    /// (speculative units); None for a unit run with the real counts.
    pub fn begin_counted_unit(&mut self, offset: i32, counts: &[u32],
                              committed: Option<Committed>) {
        self.offset = offset;
        if let Diags2::Hash(h) = &mut self.diags {
            match h.counted.as_mut() {
                Some(c) => {
                    c.s.copy_from_slice(counts);
                    c.old.iter_mut().for_each(Vec::clear);
                    c.pushed.iter_mut().for_each(Vec::clear);
                    c.snap.iter_mut().for_each(|x| *x = None);
                    c.tail.iter_mut().for_each(Vec::clear);
                    c.cleared = false;
                    c.committed = committed;
                }
                None => {
                    h.counted = Some(Box::new(Counted { s: counts.to_vec(), old: vec![Vec::new(); 512],
                                                        pushed: vec![Vec::new(); 512], cleared: false, committed,
                                                        snap: vec![None; 512], tail: vec![Vec::new(); 512] }));
                }
            }
        }
    }

    /// A counted unit's table result (the logs move out).
    pub fn take_counted(&mut self) -> CountedOut {
        match &mut self.diags {
            Diags2::Hash(DiagHash2 { counted: Some(c), .. }) => CountedOut {
                s: c.s.clone(),
                pushed: c.pushed.iter().map(|v| v.len() as u32).collect(),
                snap: std::mem::replace(&mut c.snap, vec![None; 512]),
                tail: std::mem::replace(&mut c.tail, vec![Vec::new(); 512]),
                cleared: c.cleared,
            },
            _ => CountedOut { s: vec![0; 512], pushed: vec![0; 512], snap: vec![None; 512], tail: vec![Vec::new(); 512],
                              cleared: false },
        }
    }

    /// Start a speculative unit (M9 T3) at `offset`: the diagonal hash as
    /// if earlier units had left unlimited stale cells, every operation
    /// logged.
    pub fn begin_spec_unit(&mut self, offset: i32) {
        self.offset = offset;
        if let Diags2::Hash(h) = &mut self.diags {
            h.spec_reset();
        }
        self.oplog = Some(self.oplog.take().map(|mut v| {
            v.clear();
            v
        }).unwrap_or_default());
    }

    /// The speculative unit's log (logging stops).
    pub fn take_oplog(&mut self) -> Vec<HashOp> {
        self.oplog.take().unwrap_or_default()
    }

    /// Replay a speculative unit's log against this (real) table: apply its
    /// inserts and re-make its decisions. True: every decision matched and
    /// the table now holds the real state after the unit. False: a decision
    /// differs; the table is rolled back to its state before the call.
    pub fn replay(&mut self, ops: &[HashOp]) -> bool {
        let Diags2::Hash(h) = &mut self.diags else { return false };
        let mut undo: Vec<Undo> = Vec::new();
        let mut cleared = false;
        let mut ok = true;
        for op in ops {
            match *op {
                HashOp::Main { diag, s_off_pos, s_end_pos, window, two_hits, skip, enter } => {
                    let (lh, _, hs) = h.get(diag).unwrap_or((0, 0, false));
                    let sk = s_off_pos < lh;
                    let en = !sk && two_hits && (hs || s_end_pos > lh + window);
                    if sk != skip || en != enter {
                        ok = false;
                        break;
                    }
                }
                HashOp::Off { diag, delta, s_a, s_b, plus, minus } => {
                    let p = h.get(diag + delta).map(|(l, n, _)| (l, n));
                    let m = h.get(diag - delta).map(|(l, n, _)| (l, n));
                    if off_plus(p, delta, s_a, s_b) != plus || off_minus(m, delta, s_a, s_b) != minus {
                        ok = false;
                        break;
                    }
                }
                HashOp::Ins { diag, level, len, saved, s_off_pos, window } => {
                    undo.push(h.insert_undo(diag, level, len, saved, s_off_pos, window));
                }
                HashOp::Clear => {
                    // rare (offset wrap): no undo across a clear; validate
                    // by recomputing instead
                    cleared = true;
                    ok = false;
                    break;
                }
            }
        }
        if !ok {
            let _ = cleared;
            while let Some(u) = undo.pop() {
                h.undo(u);
            }
        }
        ok
    }

    /// Measurement: whether the word finder keeps exact diagonals (perf mode).
    pub fn exact_mode(&self) -> bool {
        matches!(self.diags, Diags2::Exact(_))
    }

    /// Measurement: fold every hash lookup into `reads()`.
    pub fn count_reads(&mut self) {
        if let Diags2::Hash(h) = &mut self.diags {
            h.count_reads = true;
        }
    }

    /// Measurement: the folded hash lookups so far.
    pub fn reads(&self) -> u64 {
        if let Diags2::Hash(h) = &self.diags { h.reads.get() } else { 0 }
    }

    /// Measurement: restart `reads()`.
    pub fn reset_reads(&mut self) {
        if let Diags2::Hash(h) = &mut self.diags {
            h.reads.set(0);
        }
    }

    /// Measurement: start a speculative unit (see `DiagHash2`).
    pub fn spec_unit(&mut self) {
        if let Diags2::Hash(h) = &mut self.diags {
            h.spec_reset();
        }
    }

    /// Measurement: per bucket, old cells a speculative unit took.
    pub fn spec_taken(&self) -> Vec<u32> {
        if let Diags2::Hash(h) = &self.diags { h.spec_old.iter().map(|v| v.len() as u32).collect() } else { vec![] }
    }

    /// Measurement: per bucket, cells in the real chain.
    pub fn chain_lengths(&self) -> Vec<u32> {
        if let Diags2::Hash(h) = &self.diags { h.chain_lengths() } else { vec![] }
    }

    /// Switch to exact per-diagonal state (an experiment, not BLAST's).
    pub fn exact_diagonals(&mut self) {
        self.diags = Diags2::Exact(Default::default());
    }

    /// `s_NuclUngappedExtendExact` on the fastest kernel the subject view
    /// allows (all give the same result).
    fn extend_exact_any(&self, subj: &SubjectView, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        if let (Some(v), Some((buf, s0))) = (&self.kern.simd, subj.padded) {
            return v.extend(buf, s0, subj.len, q_off, s_off, x);
        }
        if let (Some(p), Some(b)) = (&self.kern.prof, subj.bases) {
            return extend_profile(p, b, q_off, s_off, x);
        }
        extend_exact(self.q, subj.packed, subj.len, &self.matrix, q_off, s_off, x)
    }

    /// `Blast_ExtendWordExit` after a subject chunk of `s_len` bases.
    pub fn subject_done(&mut self, s_len: usize) {
        self.subject_done_len(s_len as i32)
    }

    /// [`Self::subject_done`] with BLAST's signed length (a hard-masked
    /// chunk can have a negative one).
    /// The state a new word finder starts in (an empty diagonal table at
    /// the first offset), without rebuilding the query kernels: for a unit
    /// of subjects that carries no state from earlier ones (array and exact
    /// tables, docs/plan.md M9 T0).
    pub fn reset_unit(&mut self) {
        self.offset = self.wp.window;
        match &mut self.diags {
            Diags2::Array { last_hit, flag, hit_len, .. } => {
                last_hit.fill(0);
                flag.fill(false);
                hit_len.fill(0);
            }
            Diags2::Hash(h) => h.clear(),
            Diags2::Exact(t) => t.clear(),
        }
    }

    pub fn subject_done_len(&mut self, s_len: i32) {
        if self.offset >= i32::MAX / 4 {
            self.offset = self.wp.window;
            match &mut self.diags {
                Diags2::Array { last_hit, flag, .. } => {
                    last_hit.fill(0);
                    flag.fill(false);
                }
                Diags2::Hash(h) => {
                    h.clear();
                    if let Some(log) = self.oplog.as_mut() {
                        log.push(HashOp::Clear);
                    }
                }
                Diags2::Exact(t) => t.clear(),
            }
        } else {
            self.offset += s_len + self.wp.window;
            // earlier subjects' entries end before this offset and can never
            // matter again
            if let Diags2::Exact(t) = &mut self.diags {
                t.clear();
            }
        }
    }

    /// `s_IsSeedMasked`: the `lut`-long subject word at `s_pos` is *not*
    /// listed at query offset `q_pos`.
    fn seed_masked(&self, packed: &[u8], s_pos: i32, q_pos: i32) -> bool {
        let lut = self.wp.lut_word_length as usize;
        let s_pos = s_pos as usize;
        let code = (0..lut).fold(0u64, |c, k| c << 2 | base_at(packed, s_pos + k) as u64);
        !self.lookup.listed(code, q_pos as usize)
    }

    /// `s_TypeOfWord`: 0 (no word), 1 (single) or 2 (double), moving
    /// q_off/s_off and returning how far the end moved.
    fn type_of_word(&self, packed: &[u8], q_off: &mut i32, s_off: &mut i32, s_range: i32, check_double: bool,
                    extended: &mut i32) -> i32 {
        let (wl, lut) = (self.wp.word_length, self.wp.lut_word_length);
        let mut q_end = *q_off + wl;
        let mut s_end = *s_off + wl;
        *extended = 0;
        if wl == lut {
            return 1;
        }
        let ctx = context_at(self.q, q_end as usize);
        let c = &self.q.contexts[ctx];
        let q_range = (c.start + c.len) as i32;
        let locations = self.wp.masked_locations;
        if locations {
            if self.seed_masked(packed, s_end - lut, q_end - lut) {
                return 0;
            }
            while self.seed_masked(packed, *s_off, *q_off) {
                *s_off += 1;
                *q_off += 1;
            }
        }
        let mut ext_to = wl - (q_end - *q_off);
        let mut ext_max = (q_range - q_end).min(s_range - s_end);
        if ext_to != 0 || locations {
            if ext_to > ext_max {
                return 0;
            }
            q_end += ext_to;
            s_end += ext_to;
            let (mut s_pos, mut q_pos) = (s_end - lut, q_end - lut);
            while s_pos > *s_off {
                if self.seed_masked(packed, s_pos, q_pos) {
                    return 0;
                }
                s_pos -= lut;
                q_pos -= lut;
            }
            *extended = ext_to;
        }
        if !check_double {
            return 1;
        }
        ext_to += wl;
        ext_max = ext_max.min(ext_to);
        let (mut s_pos, mut q_pos) = (s_end, q_end);
        while *extended + lut <= ext_max {
            if self.seed_masked(packed, s_pos, q_pos) {
                break;
            }
            s_pos += lut;
            q_pos += lut;
            *extended += lut;
        }
        s_pos -= lut - 1;
        q_pos -= lut - 1;
        while *extended < ext_max {
            if self.seed_masked(packed, s_pos, q_pos) {
                return 1;
            }
            *extended += 1;
            s_pos += 1;
            q_pos += 1;
        }
        if ext_max == ext_to { 2 } else { 1 }
    }

    /// One hit (`s_BlastnDiagTableExtendInitialHit` /
    /// `s_BlastnDiagHashExtendInitialHit`): returns the extension it ran, if
    /// any. `packed`/`s_len`: the subject chunk; `s_range`: the scan range's
    /// open end.
    pub fn hit(&mut self, subj: &SubjectView, q_off: u32, s_off: u32, s_range: u32) -> Option<NaExtension> {
        let (packed, s_len) = (subj.packed, subj.len);
        let wp = self.wp;
        let (mut q_off, mut s_off) = (q_off as i32, s_off as i32);
        let window = wp.window;
        let two_hits = window > 0;
        let delta_raw = wp.scan_range.min(window - wp.word_length);
        let mut hit_ready = true;
        let mut off_found = false;
        let mut s_end = s_off + wp.word_length;
        let s_off_pos = s_off + self.offset;
        let mut s_end_pos = s_end + self.offset;
        let (last_hit, hit_saved, key) = match &self.diags {
            Diags2::Array { last_hit, flag, len, .. } => {
                let real = ((s_off + len - q_off) & (len - 1)) as usize;
                (last_hit[real], flag[real], real as i32)
            }
            Diags2::Hash(h) => {
                let diag = s_off - q_off;
                let (lh, _, hs) = h.get(diag).unwrap_or((0, 0, false));
                (lh, hs, diag)
            }
            Diags2::Exact(t) => {
                let diag = s_off - q_off;
                let (lh, _, hs) = t.get(&diag).copied().unwrap_or((0, 0, false));
                (lh, hs, diag)
            }
        };
        if let Diags2::Hash(DiagHash2 { counted: Some(c), .. }) = &mut self.diags {
            c.log_get(key, s_off_pos, s_off_pos < last_hit);
        }
        if let (Some(log), Diags2::Hash(_)) = (self.oplog.as_mut(), &self.diags) {
            let skip = s_off_pos < last_hit;
            let enter = !skip && two_hits && (hit_saved || s_end_pos > last_hit + window);
            log.push(HashOp::Main { diag: key, s_off_pos, s_end_pos, window, two_hits, skip, enter });
        }
        if s_off_pos < last_hit {
            return None;
        }
        let mut extended = 0;
        if two_hits && (hit_saved || s_end_pos > last_hit + window) {
            let word_type = self.type_of_word(packed, &mut q_off, &mut s_off, s_range as i32, true, &mut extended);
            if word_type == 0 {
                return None;
            }
            s_end += extended;
            s_end_pos += extended;
            if word_type == 1 {
                let s_a = s_off_pos + wp.word_length - window;
                let s_b = s_end_pos - 2 * wp.word_length;
                let delta_max = delta_raw.max(0);
                for delta in 1..=delta_max {
                    let (plus, minus) = match &self.diags {
                        Diags2::Array { last_hit, hit_len, len, .. } => {
                            let orig = key + len;
                            let a = ((orig + delta) & (len - 1)) as usize;
                            let b = ((orig - delta) & (len - 1)) as usize;
                            (Some((last_hit[a], hit_len[a] as i32)), Some((last_hit[b], hit_len[b] as i32)))
                        }
                        Diags2::Hash(h) => (
                            h.get(key + delta).map(|(l, n, _)| (l, n)),
                            h.get(key - delta).map(|(l, n, _)| (l, n)),
                        ),
                        Diags2::Exact(t) => (
                            t.get(&(key + delta)).map(|&(l, n, _)| (l, n)),
                            t.get(&(key - delta)).map(|&(l, n, _)| (l, n)),
                        ),
                    };
                    if let (Some(log), Diags2::Hash(_)) = (self.oplog.as_mut(), &self.diags) {
                        log.push(HashOp::Off {
                            diag: key, delta, s_a, s_b,
                            plus: off_plus(plus, delta, s_a, s_b),
                            minus: off_minus(minus, delta, s_a, s_b),
                        });
                    }
                    if let Some((off_s_end, off_s_l)) = plus
                        && off_s_l != 0
                        && off_s_end - delta >= s_a
                        && off_s_end - off_s_l <= s_b
                    {
                        off_found = true;
                        break;
                    }
                    if let Some((off_s_end, off_s_l)) = minus
                        && off_s_l != 0
                        && off_s_end >= s_a
                        && off_s_end - off_s_l + delta <= s_b
                    {
                        off_found = true;
                        break;
                    }
                }
                if !off_found {
                    hit_ready = false;
                }
            }
        } else if wp.check_masks {
            if self.type_of_word(packed, &mut q_off, &mut s_off, s_range as i32, false, &mut extended) == 0 {
                return None;
            }
            s_end += extended;
            s_end_pos += extended;
        }
        let mut ext = None;
        if hit_ready {
            let ctx = context_at(self.q, q_off as usize);
            let x = self.cut.x_dropoff[ctx];
            let (q_start, s_start, length, score) = if wp.exact_extension {
                self.extend_exact_any(subj, q_off as usize, s_off as usize, x)
            } else {
                let r = extend_approx_score(self.q, packed, s_len, &self.table, q_off as usize, s_end as usize,
                                            s_off as usize, x);
                if r.3 >= self.cut.reduced[ctx] { self.extend_exact_any(subj, q_off as usize, s_off as usize, x) } else { r }
            };
            if off_found || score >= self.cut.cutoff[ctx] {
                s_end_pos = length + s_start + self.offset;
            } else {
                hit_ready = false;
            }
            ext = Some(NaExtension { q_off, s_off, saved: hit_ready, q_start, s_start, length, score });
        }
        match &mut self.diags {
            Diags2::Array { last_hit, flag, hit_len, .. } => {
                let k = key as usize;
                last_hit[k] = bits31(s_end_pos);
                flag[k] = hit_ready;
                if two_hits {
                    hit_len[k] = if hit_ready { 0 } else { (s_end_pos - s_off_pos) as u8 };
                }
            }
            Diags2::Hash(h) => {
                let len = if hit_ready { 0 } else { s_end_pos - s_off_pos };
                h.insert(key, s_end_pos, len, hit_ready, s_off_pos, window + delta_raw + 1);
                if let Some(log) = self.oplog.as_mut() {
                    log.push(HashOp::Ins { diag: key, level: s_end_pos, len, saved: hit_ready, s_off_pos,
                                           window: window + delta_raw + 1 });
                }
            }
            Diags2::Exact(t) => {
                let len = if hit_ready { 0 } else { s_end_pos - s_off_pos };
                t.insert(key, (bits31(s_end_pos), len, hit_ready));
            }
        }
        ext
    }
}

/// An off-diagonal lookup at `key + delta` counts as a second hit.
#[inline]
fn off_plus(v: Option<(i32, i32)>, delta: i32, s_a: i32, s_b: i32) -> bool {
    matches!(v, Some((e, l)) if l != 0 && e - delta >= s_a && e - l <= s_b)
}

/// An off-diagonal lookup at `key - delta` counts as a second hit.
#[inline]
fn off_minus(v: Option<(i32, i32)>, delta: i32, s_a: i32, s_b: i32) -> bool {
    matches!(v, Some((e, l)) if l != 0 && e >= s_a && e - l + delta <= s_b)
}

/// `BSearchContextInfo`: the context holding q_off (the last one starting
/// at or before it, so an empty context sharing an offset loses).
#[inline]
fn context_at(q: &Query, q_off: usize) -> usize {
    q.context_at(q_off)
}
