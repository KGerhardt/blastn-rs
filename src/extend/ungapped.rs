//! Ungapped stage: which word hits get extended, the extension itself, and
//! which extensions are kept. Follows na_ungapped.c and blast_extend.c from
//! BLAST 2.17 with the RMBlast patch.
//!
//! For each hit, in seeding order (`window_size` 0 means one-hit mode):
//! 1. Skip it if its diagonal's `last_hit` is already past it. Queries over
//!    8000 bases keep `last_hit` in a small hash table that reuses stale
//!    cells, so a diagonal can forget. Shorter ones use an array indexed by
//!    diagonal modulo its size, so diagonals can collide. Both behaviours
//!    are reproduced.
//! 2. Small lookup tables with `lut < word_size` re-check the word
//!    (`s_TypeOfWord`), which can reject it or move it right.
//! 3. Extend with the context's X-drop and keep the extension if its score
//!    reaches the context's cutoff.
//! 4. Set `last_hit` to the extension's end if kept, else the word's end.

use crate::seq::packed::base_at;
use crate::query::Query;

/// `s_NuclUngappedExtendExact`. X-drop extension left, then right, one base
/// at a time with the full matrix. `x` is the positive X-drop. Returns
/// (q_start, s_start, length, score).
pub fn extend_exact(q: &Query, packed: &[u8], s_len: usize, m: &[[i32; 16]; 16],
                    q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
    let x = -x;
    let code = |p: usize| q.buf[p + 1] as usize;
    let (mut score, mut sum) = (0i32, 0i32);

    // Left: subject s_off-1 down to max(0, s_off - q_off). The query side
    // can reach its leading sentinel, which the matrix scores.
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

    // Right: subject s_off up to min(s_off + q_avail, s_len).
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

/// Query profile: for each query buffer position, the score against each
/// subject base. The leading sentinel is row 0, so q_off k is row k + 1.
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

/// [`extend_exact`] on a query profile and an unpacked subject.
#[inline]
pub fn extend_profile(p: &Profile, sb: &[u8], q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
    let x = -x;
    let (mut score, mut sum) = (0i32, 0i32);
    let rows = &p.rows;

    // Left: rows from q_off down, subject from s_off-1 down.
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

/// Truncates to a 31-bit signed bitfield, as `DiagStruct.last_hit` and
/// `DiagHashCell.level` do.
#[inline]
fn bits31(v: i32) -> i32 {
    (v << 1) >> 1
}

/// `kQueryLenForHashTable`
const QUERY_LEN_FOR_HASH: usize = 8000;

/// Lookup table query used by `s_IsSeedMasked`: is query offset `q_pos`
/// listed under word `code`?
pub trait WordTable {
    fn listed(&self, code: u64, q_pos: usize) -> bool;
}

impl WordTable for crate::seed::scan::Lookup {
    fn listed(&self, code: u64, q_pos: usize) -> bool {
        crate::seed::scan::Lookup::listed(self, code, q_pos)
    }
}

/// A subject chunk as packed 2-bit bases, plus the decoded bytes and the
/// index of base 0 in them when the caller has decoded it. The decoded
/// buffer has readable padding on both sides (`seq::packed::PAD`).
pub struct SubjectView<'s> {
    pub packed: &'s [u8],
    pub len: usize,
    pub decoded: Option<(&'s [u8], usize)>,
}

impl<'s> SubjectView<'s> {
    pub fn packed(packed: &'s [u8], len: usize) -> Self {
        SubjectView { packed, len, decoded: None }
    }
}

/// Word finder settings from the lookup table and options.
#[derive(Clone, Copy, Debug)]
pub struct NaWordParams {
    /// Full word size, or the template length for discontiguous tables.
    pub word_length: i32,
    /// Lookup table word length; equal to `word_length` for discontiguous.
    pub lut_word_length: i32,
    /// Two-hit window (`-window_size`), 0 for one-hit.
    pub window: i32,
    /// `-off_diagonal_range`
    pub scan_range: i32,
    /// The table has `masked_locations`, so `s_TypeOfWord` re-checks words.
    pub masked_locations: bool,
    /// The extender's `check_masks`; false only for MB tables with a stride.
    pub check_masks: bool,
    /// Use exact extension instead of the 4-base approximation, as BLAST
    /// does for `matrix_only_scoring || word_length < 11`.
    pub exact_extension: bool,
}

/// Per-context ungapped X-drop (positive), cutoff and reduced cutoff.
#[derive(Clone, Debug)]
pub struct NaCutoffs {
    pub x_dropoff: Vec<i32>,
    pub cutoff: Vec<i32>,
    pub reduced: Vec<i32>,
}

/// One ungapped extension as `s_DgExt` records it. q_off/s_off are after
/// the word check; `saved` is `hit_ready`.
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

/// `nucl_score_table` from `BlastInitialWordParametersNew`: the score of
/// four packed bases, indexed by the XOR of their 2-bit codes.
pub fn nucl_score_table(reward: i32, penalty: i32) -> [i32; 256] {
    let mut t = [0i32; 256];
    for (i, v) in t.iter_mut().enumerate() {
        *v = (0..4).map(|k| if (i >> (2 * k)) & 3 != 0 { penalty } else { reward }).sum();
    }
    t
}

/// `s_NuclUngappedExtend`. Approximate extension four bases at a time,
/// redone exactly when the score reaches `reduced_cutoff`. Ambiguity codes
/// alias in the packed query bytes the same way BLAST's shifts make them.
/// `x` is the positive X-drop.
#[allow(clippy::too_many_arguments)]
pub fn extend_approx(q: &Query, packed: &[u8], s_len: usize, m: &[[i32; 16]; 16], table: &[i32; 256],
                     q_off: usize, s_match_end: usize, s_off: usize, x: i32, reduced_cutoff: i32)
                     -> (i32, i32, i32, i32) {
    let r = extend_approx_score(q, packed, s_len, table, q_off, s_match_end, s_off, x, (0, q.blast_len()));
    if r.3 >= reduced_cutoff { extend_exact(q, packed, s_len, m, q_off, s_off, x) } else { r }
}

/// The approximate pass of `s_NuclUngappedExtend` alone. BLAST bounds it
/// only by the query buffer, so it reads through sentinels into neighbouring
/// queries. `frame` is either the whole buffer, as BLAST, or by default the
/// hit's own query, as if searched alone.
#[allow(clippy::too_many_arguments)]
pub fn extend_approx_score(q: &Query, packed: &[u8], s_len: usize, table: &[i32; 256], q_off: usize,
                           s_match_end: usize, s_off: usize, x: i32, frame: (usize, usize))
                           -> (i32, i32, i32, i32) {
    let qb = |k: isize| q.buf[(k + 1) as usize] as u32; // q_off k
    let pack = |a: u32, b: u32, c: u32, d: u32| ((a << 6) | (b << 4) | (c << 2) | d) as u8;
    approx_score_with(|k| pack(qb(k), qb(k + 1), qb(k + 2), qb(k + 3)), packed, s_len, table, q_off, s_match_end,
                      s_off, x, frame)
}

/// The query's four-base bytes as [`extend_approx_score`] packs them, one
/// per buffer index. Codes above 3 spill into neighbouring bits exactly as
/// the shifts make them. Similar to BLAST's `compressed_nuc_seq`, built once
/// per setup.
pub fn approx_query_bytes(q: &Query) -> Vec<u8> {
    approx_query_bytes_into(q, Vec::new())
}

/// [`approx_query_bytes`] reusing `v`.
fn approx_query_bytes_into(q: &Query, mut v: Vec<u8>) -> Vec<u8> {
    let b = &q.buf;
    v.clear();
    v.extend((0..b.len()).map(|i| {
        if i + 3 < b.len() {
            ((b[i] as u32) << 6 | (b[i + 1] as u32) << 4 | (b[i + 2] as u32) << 2 | b[i + 3] as u32) as u8
        } else {
            0
        }
    }));
    v
}

/// [`extend_approx_score`] using precomputed [`approx_query_bytes`].
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn extend_approx_score_pk(qbytes: &[u8], packed: &[u8], s_len: usize, table: &[i32; 256], q_off: usize,
                              s_match_end: usize, s_off: usize, x: i32, frame: (usize, usize))
                              -> (i32, i32, i32, i32) {
    // The byte for q_offs k..k+4 is at buffer index k + 1.
    approx_score_with(|k| qbytes[(k + 1) as usize], packed, s_len, table, q_off, s_match_end, s_off, x, frame)
}

/// The approximate pass. `qbyte(k)` gives the query byte for q_offs k..k+4.
#[allow(clippy::too_many_arguments)]
#[inline(always)]
fn approx_score_with(qbyte: impl Fn(isize) -> u8, packed: &[u8], s_len: usize, table: &[i32; 256], q_off: usize,
                     s_match_end: usize, s_off: usize, x: i32, (lo, hi): (usize, usize)) -> (i32, i32, i32, i32) {
    let xneg = -x;
    let len0 = (4 - s_off % 4) % 4;
    let (q_ext, s_ext) = (q_off + len0, s_off + len0);
    // left
    let mut qp = q_ext as isize; // q points at q_off qp
    let mut sp = (s_ext / 4) as isize; // s points at byte sp
    let len = (q_ext - lo).min(s_ext) / 4;
    let (mut score, mut sum) = (0i32, 0i32);
    let mut new_q = qp;
    for _ in 0..len {
        let s_byte = packed[(sp - 1) as usize];
        let q_byte = qbyte(qp - 4);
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
    let len = (hi - q_ext).min(s_len - s_ext) / 4;
    sum = 0;
    let mut new_q = qp;
    for _ in 0..len {
        let s_byte = packed[sp as usize];
        let q_byte = qbyte(qp);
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

/// `DiagHashCell`, 16 bytes like BLAST's. `level` (31 bits) and
/// `hit_saved` share a word.
#[derive(Clone, Copy, Default)]
struct HashCell2 {
    diag: i32,
    level_saved: u32,
    hit_len: i32,
    next: u32,
}

impl HashCell2 {
    #[inline(always)]
    fn level(&self) -> i32 {
        bits31(self.level_saved as i32)
    }
    #[inline(always)]
    fn saved(&self) -> bool {
        self.level_saved >> 31 != 0
    }
    #[inline(always)]
    fn pack(level: i32, saved: bool) -> u32 {
        (level as u32 & 0x7fff_ffff) | (saved as u32) << 31
    }
}

/// `BLAST_DiagHash` with all fields, since two-hit needs `hit_len` and
/// `hit_saved`.
struct DiagHash2 {
    backbone: Vec<u32>,
    cells: Vec<HashCell2>,
}

impl DiagHash2 {
    fn new() -> Self {
        DiagHash2 { backbone: vec![0; 512], cells: vec![HashCell2::default()] }
    }
    fn clear(&mut self) {
        self.backbone.fill(0);
        self.cells.truncate(1);
    }
    #[inline]
    fn bucket(diag: i32) -> usize {
        ((diag as u32).wrapping_mul(0x9E37_0001) % 512) as usize
    }
    /// `s_BlastDiagHashRetrieve`. Returns (level, hit_len, hit_saved).
    #[inline]
    fn get(&self, diag: i32) -> Option<(i32, i32, bool)> {
        let mut i = self.backbone[Self::bucket(diag)];
        while i != 0 {
            let c = &self.cells[i as usize];
            if c.diag == diag {
                return Some((c.level(), c.hit_len, c.saved()));
            }
            i = c.next;
        }
        None
    }
    /// [`Self::get`] plus the cell `insert` would write, in one
    /// walk. The slot is the first cell holding `diag` or a stale one, or 0
    /// for a new cell.
    #[inline]
    fn probe(&self, diag: i32, s_off: i32, window: i32) -> (Option<(i32, i32, bool)>, u32) {
        let mut i = self.backbone[Self::bucket(diag)];
        let mut slot = 0;
        while i != 0 {
            let c = &self.cells[i as usize];
            if c.diag == diag {
                if slot == 0 {
                    slot = i;
                }
                return (Some((c.level(), c.hit_len, c.saved())), slot);
            }
            if slot == 0 && s_off - c.level() > window {
                slot = i;
            }
            i = c.next;
        }
        (None, slot)
    }
    /// `insert` into the slot [`Self::probe`] found.
    #[inline]
    fn put(&mut self, slot: u32, diag: i32, level: i32, len: i32, hit_saved: bool) {
        if slot != 0 {
            let c = &mut self.cells[slot as usize];
            c.diag = diag;
            c.level_saved = HashCell2::pack(level, hit_saved);
            c.hit_len = len;
        } else {
            let b = Self::bucket(diag);
            self.cells.push(HashCell2 { diag, level_saved: HashCell2::pack(level, hit_saved), hit_len: len, next: self.backbone[b] });
            self.backbone[b] = (self.cells.len() - 1) as u32;
        }
    }
    /// `s_BlastDiagHashInsert`, the test reference for `probe` + `put`.
    #[cfg(test)]
    fn insert(&mut self, diag: i32, level: i32, len: i32, hit_saved: bool, s_off: i32, window: i32) {
        let b = Self::bucket(diag);
        let mut i = self.backbone[b];
        while i != 0 {
            let c = &mut self.cells[i as usize];
            if c.diag == diag || s_off - c.level() > window {
                c.diag = diag;
                c.level_saved = HashCell2::pack(level, hit_saved);
                c.hit_len = len;
                return;
            }
            i = c.next;
        }
        self.cells.push(HashCell2 { diag, level_saved: HashCell2::pack(level, hit_saved), hit_len: len, next: self.backbone[b] });
        self.backbone[b] = (self.cells.len() - 1) as u32;
    }
}

enum Diags2 {
    /// `BLAST_DiagTable`.
    Array { last_hit: Vec<i32>, flag: Vec<bool>, hit_len: Vec<u8>, len: i32 },
    Hash(DiagHash2),
    /// Not in BLAST. Every diagonal is kept exactly and keyed per query, so
    /// each query sees the state it would have if searched alone. This is
    /// the default.
    Exact(ExactDiags),
}

/// Exact per-diagonal state keyed by [`exact_key`]. Laid out like BLAST's
/// diagonal hash, with cells appended in insertion order so recent
/// diagonals share cache lines. Unlike BLAST's hash it stores full keys and
/// only reuses a cell once its entry can no longer matter
/// ([`ExactDiags::horizon`]). Cleared per subject.
pub(crate) struct ExactDiags {
    backbone: Vec<u32>,
    cells: Vec<ExactCell>,
    /// An entry whose last hit ends more than `horizon` before the current
    /// hit's start behaves like no entry, so its cell may be reused. Hits
    /// come in scan order and the extender moves a start back by less than
    /// `word_length`, so later hits start after `now - word_length`. With
    /// `horizon = window + 2 * word_length + 1`, such an entry cannot stop a
    /// hit, passes the two-hit test like a new diagonal, and as a neighbour
    /// ends before `s_off_pos + word_length - window`. The test
    /// `setup_queries_as_if_alone` checks this against no reuse.
    horizon: i32,
}

/// 20 bytes. The key is split in two words to keep 4-byte alignment, and
/// `level_saved` packs like BLAST's cell.
#[derive(Clone, Copy, Default)]
struct ExactCell {
    query: u32,
    diag: i32,
    level_saved: u32,
    len: i32,
    next: u32,
}

impl ExactCell {
    #[inline(always)]
    fn key(&self) -> u64 {
        exact_key(self.query, self.diag)
    }
    #[inline(always)]
    fn value(&self) -> (i32, i32, bool) {
        (bits31(self.level_saved as i32), self.len, self.level_saved >> 31 != 0)
    }
    #[inline(always)]
    fn set(&mut self, k: u64, v: (i32, i32, bool)) {
        (self.query, self.diag) = ((k >> 32) as u32, k as u32 as i32);
        self.level_saved = HashCell2::pack(v.0, v.2);
        self.len = v.1;
    }
}

impl ExactDiags {
    const BUCKETS: usize = 1024;

    fn new(horizon: i32) -> Self {
        ExactDiags { backbone: vec![0; Self::BUCKETS], cells: vec![ExactCell::default()], horizon }
    }

    #[inline(always)]
    fn bucket(k: u64) -> usize {
        (k.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 54) as usize
    }

    #[inline]
    fn get(&self, k: &u64) -> Option<(i32, i32, bool)> {
        let mut i = self.backbone[Self::bucket(*k)];
        while i != 0 {
            let c = &self.cells[i as usize];
            if c.key() == *k {
                return Some(c.value());
            }
            i = c.next;
        }
        None
    }

    /// The value under `k` and the cell [`Self::put`] should write: its own,
    /// else a dead one in the bucket, else 0 for a new cell. `now` is the
    /// current hit's start.
    #[inline]
    fn probe(&self, k: u64, now: i32) -> (Option<(i32, i32, bool)>, usize) {
        let mut i = self.backbone[Self::bucket(k)];
        let mut dead = 0;
        while i != 0 {
            let c = &self.cells[i as usize];
            if c.key() == k {
                return (Some(c.value()), i as usize);
            }
            if dead == 0 && c.value().0 < now - self.horizon {
                dead = i as usize;
            }
            i = c.next;
        }
        (None, dead)
    }

    #[inline]
    fn put(&mut self, at: usize, k: u64, v: (i32, i32, bool)) {
        if at != 0 {
            self.cells[at].set(k, v);
        } else {
            let b = Self::bucket(k);
            let mut c = ExactCell { next: self.backbone[b], ..Default::default() };
            c.set(k, v);
            self.cells.push(c);
            self.backbone[b] = (self.cells.len() - 1) as u32;
        }
    }

    fn clear(&mut self) {
        if self.cells.len() > 1 {
            self.backbone.fill(0);
            self.cells.truncate(1);
        }
    }
}

/// Query index in the high word, diagonal in the low word, so queries never
/// share diagonal state.
#[inline(always)]
fn exact_key(query: u32, diag: i32) -> u64 {
    (query as u64) << 32 | diag as u32 as u64
}

/// Exact ungapped-extension kernels for one query setup, SIMD when
/// available, else the profile. Read-only, built once per setup and shared
/// by every worker's [`WordFinder`].
pub struct QueryKernels {
    simd: Option<crate::extend::xdrop_simd::SimdQuery>,
    prof: Option<Profile>,
    /// First q_off of every query but the first. Empty for one query.
    starts: Vec<u32>,
    /// Per block of `1 << BLOCK_SHIFT` q_offs, how many `starts` lie at or
    /// before the block's first offset.
    blocks: Vec<u32>,
    /// [`approx_query_bytes`], built on first use so exact-extension
    /// searches never allocate them (1 byte per buffer position).
    qbytes: std::sync::OnceLock<Vec<u8>>,
    /// Recycled buffer for `qbytes`.
    qbytes_buf: std::sync::Mutex<Vec<u8>>,
}

impl QueryKernels {
    const BLOCK_SHIFT: u32 = 9;

    pub fn new(q: &Query, matrix: &[[i32; 16]; 16], x_dropoff: &[i32]) -> Self {
        Self::new_in(q, matrix, x_dropoff, &mut crate::seq::keep::Keep::default())
    }

    /// [`Self::new`] using buffers from `keep`. [`Self::recycle`] returns
    /// them.
    pub fn new_in(q: &Query, matrix: &[[i32; 16]; 16], x_dropoff: &[i32], keep: &mut crate::seq::keep::Keep) -> Self {
        use crate::extend::xdrop_simd::{Kernel, SimdQuery};
        let simd = Kernel::available()
            .first()
            .and_then(|&k| SimdQuery::new_in(k, &q.buf, q.blast_len(), matrix, x_dropoff, keep));
        let prof = simd.is_none().then(|| Profile::new(q, matrix));
        // Two contexts per query; a query's offsets run up to the next
        // query's first context.
        let starts: Vec<u32> = (1..q.contexts.len() / 2).map(|k| q.contexts[2 * k].start as u32).collect();
        let blocks = if starts.is_empty() {
            Vec::new()
        } else {
            (0..q.buf.len().div_ceil(1 << Self::BLOCK_SHIFT))
                .map(|b| starts.partition_point(|&x| x as usize <= b << Self::BLOCK_SHIFT) as u32)
                .collect()
        };
        // Not touched, so it costs no memory, until the approximate pass runs.
        let qbytes_buf = std::sync::Mutex::new(keep.take(q.buf.len(), Vec::with_capacity));
        QueryKernels { simd, prof, starts, blocks, qbytes: std::sync::OnceLock::new(), qbytes_buf }
    }

    /// Returns the large buffers to `keep`.
    pub fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        if let Some(s) = self.simd {
            s.recycle(keep);
        }
        if let Some(b) = self.qbytes.into_inner() {
            keep.give(b);
        }
        if let Ok(b) = self.qbytes_buf.into_inner() {
            // Taken from `keep` but unused.
            keep.put_back(b);
        }
    }

    /// q_off range of query `k`'s frame, as [`Query::query_frame`].
    #[inline(always)]
    fn frame_of(&self, k: u32, blast_len: usize) -> (usize, usize) {
        let lo = if k == 0 { 0 } else { self.starts[k as usize - 1] as usize };
        let hi = self.starts.get(k as usize).map_or(blast_len, |&n| n as usize - 1);
        (lo, hi)
    }

    /// The query holding `q_off`.
    #[inline(always)]
    fn query_at(&self, q_off: i32) -> u32 {
        // Block count, then a short scan inside the block. This stays in
        // cache and branches predictably, unlike a per-offset table or a
        // binary search.
        if self.starts.is_empty() {
            return 0;
        }
        let q = q_off as u32;
        let mut k = self.blocks[(q >> Self::BLOCK_SHIFT) as usize] as usize;
        while k < self.starts.len() && self.starts[k] <= q {
            k += 1;
        }
        k as u32
    }
}

/// `BlastNaWordFinder`'s diagonal stage for one query setup. State carries
/// over from one subject chunk to the next, as in BLAST.
pub struct WordFinder<'a> {
    q: &'a Query,
    lookup: &'a (dyn WordTable + Sync),
    wp: NaWordParams,
    matrix: [[i32; 16]; 16],
    table: [i32; 256],
    cut: NaCutoffs,
    diags: Diags2,
    offset: i32,
    kern: &'a QueryKernels,
    exact_calls: u64,
    /// Last exact extension as (query, diagonal, result), for kstats.
    last_exact: (u32, i32, (i32, i32, i32, i32)),
}

impl<'a> WordFinder<'a> {
    /// Uses BLAST's diagonal hash when the last context ends past
    /// `kQueryLenForHashTable`, else an array sized to the next power of two
    /// of `query->length + window`. `kern` must be built from the same
    /// query, matrix and X-drops.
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
        WordFinder { q, lookup, wp, matrix, table: nucl_score_table(reward, penalty), cut, diags, offset: wp.window,
                     kern, exact_calls: 0, last_exact: (u32::MAX, 0, (0, 0, 0, 0)) }
    }

    /// Exact ungapped extensions run so far.
    pub fn exact_calls(&self) -> u64 {
        self.exact_calls
    }

    /// Whether exact extensions need the subject decoded to bytes, which is
    /// the case when only the profile kernel is available.
    pub fn needs_bytes(&self) -> bool {
        self.wp.exact_extension && self.kern.simd.is_none() && self.kern.prof.is_some()
    }

    /// Whether the word finder keeps BLAST's diagonal hash.
    pub fn hash_mode(&self) -> bool {
        matches!(self.diags, Diags2::Hash(_))
    }

    /// Switches to exact per-query, per-diagonal state. This is the default;
    /// `-warts-and-all` keeps BLAST's array or hash.
    pub fn exact_diagonals(&mut self) {
        let horizon = self.wp.window.max(0) + 2 * self.wp.word_length + 1;
        self.diags = Diags2::Exact(ExactDiags::new(horizon));
    }

    /// Exact state that never reuses a cell, as a test reference.
    #[cfg(test)]
    pub(crate) fn exact_no_reuse(&mut self) {
        self.diags = Diags2::Exact(ExactDiags::new(i32::MAX / 2));
    }

    /// `s_NuclUngappedExtendExact` on the fastest kernel available. All
    /// kernels give the same result.
    fn extend_exact_any(&self, subj: &SubjectView, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        if let Some(v) = &self.kern.simd {
            return match subj.decoded {
                Some((buf, s0)) => v.extend(buf, s0, subj.len, q_off, s_off, x),
                // The SIMD kernel reads packed bases directly.
                None => v.extend_packed(subj.packed, subj.len, q_off, s_off, x),
            };
        }
        if let (Some(p), Some((buf, s0))) = (&self.kern.prof, subj.decoded) {
            return extend_profile(p, &buf[s0..s0 + subj.len], q_off, s_off, x);
        }
        extend_exact(self.q, subj.packed, subj.len, &self.matrix, q_off, s_off, x)
    }

    /// `Blast_ExtendWordExit` after a subject chunk of `s_len` bases.
    pub fn subject_done(&mut self, s_len: usize) {
        self.subject_done_len(s_len as i32)
    }

    /// Resets to a fresh word finder's state without rebuilding the query
    /// kernels, for a group of subjects that must not see earlier state.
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

    /// [`Self::subject_done`] with BLAST's signed length, which can be
    /// negative for a hard-masked chunk.
    pub fn subject_done_len(&mut self, s_len: i32) {
        if self.offset >= i32::MAX / 4 {
            self.offset = self.wp.window;
            match &mut self.diags {
                Diags2::Array { last_hit, flag, .. } => {
                    last_hit.fill(0);
                    flag.fill(false);
                }
                Diags2::Hash(h) => h.clear(),
                Diags2::Exact(t) => t.clear(),
            }
        } else {
            self.offset += s_len + self.wp.window;
            // Earlier subjects' entries end before this offset and can no
            // longer matter.
            if let Diags2::Exact(t) = &mut self.diags {
                t.clear();
            }
        }
    }

    /// `s_IsSeedMasked`: true if the subject word at `s_pos` is not listed
    /// at query offset `q_pos`.
    fn seed_masked(&self, packed: &[u8], s_pos: i32, q_pos: i32) -> bool {
        let lut = self.wp.lut_word_length as usize;
        let s_pos = s_pos as usize;
        let code = (0..lut).fold(0u64, |c, k| c << 2 | base_at(packed, s_pos + k) as u64);
        !self.lookup.listed(code, q_pos as usize)
    }

    /// `s_TypeOfWord`. Returns 0 (no word), 1 (single) or 2 (double), may
    /// move q_off/s_off, and sets `extended` to how far the end moved.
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

    /// Handles one hit, as `s_BlastnDiagTableExtendInitialHit` and
    /// `s_BlastnDiagHashExtendInitialHit`. Returns the extension it ran, if
    /// any. `s_range` is the exclusive end of the scan range.
    #[inline(always)]
    pub fn hit(&mut self, subj: &SubjectView, q_off: u32, s_off: u32, s_range: u32) -> Option<NaExtension> {
        use crate::kstats::{bump, C};
        bump(C::Seeds, 1);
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
        // Slots for the final write, found by the first probe.
        let mut slot = 0;
        let mut eslot = 0usize;
        let qi = match &self.diags {
            Diags2::Exact(_) => self.kern.query_at(q_off),
            _ => 0,
        };
        let (last_hit, hit_saved, key) = match &self.diags {
            Diags2::Array { last_hit, flag, len, .. } => {
                let real = ((s_off + len - q_off) & (len - 1)) as usize;
                (last_hit[real], flag[real], real as i32)
            }
            Diags2::Hash(h) => {
                let diag = s_off - q_off;
                let (found, at) = h.probe(diag, s_off_pos, window + delta_raw + 1);
                slot = at;
                let (lh, _, hs) = found.unwrap_or((0, 0, false));
                (lh, hs, diag)
            }
            Diags2::Exact(t) => {
                let diag = s_off - q_off;
                let (found, at) = t.probe(exact_key(qi, diag), s_off_pos);
                eslot = at;
                let (lh, _, hs) = found.unwrap_or((0, 0, false));
                (lh, hs, diag)
            }
        };
        if s_off_pos < last_hit {
            bump(C::DiagSkip, 1);
            return None;
        }
        let mut extended = 0;
        if two_hits && (hit_saved || s_end_pos > last_hit + window) {
            // When the lookup word is the whole word there is nothing to
            // check.
            let word_type = if wp.word_length == wp.lut_word_length {
                1
            } else {
                self.type_of_word(packed, &mut q_off, &mut s_off, s_range as i32, true, &mut extended)
            };
            if word_type == 0 {
                bump(C::WordReject, 1);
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
                            t.get(&exact_key(qi, key + delta)).map(|(l, n, _)| (l, n)),
                            t.get(&exact_key(qi, key - delta)).map(|(l, n, _)| (l, n)),
                        ),
                    };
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
                    bump(C::TwoHitWait, 1);
                }
            }
        } else if wp.check_masks && wp.word_length != wp.lut_word_length {
            if self.type_of_word(packed, &mut q_off, &mut s_off, s_range as i32, false, &mut extended) == 0 {
                bump(C::WordReject, 1);
                return None;
            }
            s_end += extended;
            s_end_pos += extended;
        }
        let mut ext = None;
        if hit_ready {
            let ctx = context_at(self.q, q_off as usize);
            let x = self.cut.x_dropoff[ctx];
            let calls0 = self.exact_calls;
            let (q_start, s_start, length, score) = if wp.exact_extension {
                self.exact_calls += 1;
                self.extend_exact_any(subj, q_off as usize, s_off as usize, x)
            } else {
                // By default, bounded by the hit's own query.
                let frame = match &self.diags {
                    Diags2::Exact(_) => self.kern.frame_of(qi, self.q.blast_len()),
                    _ => (0, self.q.blast_len()),
                };
                let qbytes = self.kern.qbytes.get_or_init(|| {
                    let buf = self.kern.qbytes_buf.lock().map(|mut b| std::mem::take(&mut *b)).unwrap_or_default();
                    approx_query_bytes_into(self.q, buf)
                });
                let r = extend_approx_score_pk(qbytes, packed, s_len, &self.table, q_off as usize, s_end as usize,
                                            s_off as usize, x, frame);
                if r.3 >= self.cut.reduced[ctx] {
                    self.exact_calls += 1;
                    self.extend_exact_any(subj, q_off as usize, s_off as usize, x)
                } else {
                    r
                }
            };
            if crate::kstats::ON {
                if self.exact_calls > calls0 {
                    bump(C::ExactCalls, 1);
                    let r = (q_start, s_start, length, score);
                    let here = (qi, key);
                    if (self.last_exact.0, self.last_exact.1) == here && self.last_exact.2 == r {
                        bump(C::SameRunRepeat, 1);
                    }
                    self.last_exact = (here.0, here.1, r);
                } else {
                    bump(C::ApproxReject, 1);
                }
            }
            if off_found || score >= self.cut.cutoff[ctx] {
                s_end_pos = length + s_start + self.offset;
                bump(C::Saved, 1);
                bump(C::SavedOffFound, u64::from(off_found && score < self.cut.cutoff[ctx]));
            } else {
                hit_ready = false;
                bump(C::UnsavedExact, u64::from(self.exact_calls > calls0));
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
                h.put(slot, key, s_end_pos, len, hit_ready);
            }
            Diags2::Exact(t) => {
                let len = if hit_ready { 0 } else { s_end_pos - s_off_pos };
                t.put(eslot, exact_key(qi, key), (bits31(s_end_pos), len, hit_ready));
            }
        }
        ext
    }
}

/// `BSearchContextInfo`: the last context starting at or before q_off, so
/// an empty context sharing that offset loses.
#[inline]
fn context_at(q: &Query, q_off: usize) -> usize {
    q.context_at(q_off)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The approximate pass gives the same result with precomputed query
    /// bytes as with per-step packing, including ambiguity codes and
    /// sentinels.
    #[test]
    fn approx_query_bytes_match_packing() {
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        let mut next = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        let table = nucl_score_table(1, -3);
        for _ in 0..400 {
            let nq = 1 + next(3) as usize;
            let seqs: Vec<Vec<u8>> = (0..nq)
                .map(|_| (0..20 + next(200)).map(|_| if next(20) == 0 { 4 + next(11) as u8 } else { next(4) as u8 }).collect())
                .collect();
            let q = Query::from_seqs(&seqs);
            let qb = approx_query_bytes(&q);
            let s_len = 64 + next(500) as usize;
            let mut packed = vec![0u8; s_len.div_ceil(4)];
            for i in 0..s_len {
                packed[i / 4] |= (next(4) as u8) << (6 - 2 * (i % 4));
            }
            for _ in 0..200 {
                let ctx = next(q.contexts.len() as u64) as usize;
                let frame = if next(2) == 0 {
                    (0, q.blast_len())
                } else {
                    let (b, l) = q.query_frame(ctx);
                    (b as usize, (b + l) as usize)
                };
                if frame.1 <= frame.0 + 12 {
                    continue;
                }
                let q_off = frame.0 + 4 + next((frame.1 - frame.0 - 8) as u64) as usize;
                let s_off = next(s_len as u64 - 8) as usize;
                let s_end = (s_off + 8).min(s_len);
                let xd = 1 + next(40) as i32;
                assert_eq!(extend_approx_score(&q, &packed, s_len, &table, q_off, s_end, s_off, xd, frame),
                           extend_approx_score_pk(&qb, &packed, s_len, &table, q_off, s_end, s_off, xd, frame));
            }
        }
    }

    /// `probe` + `put` leave the diagonal hash exactly as `get` + `insert`
    /// do, with colliding diagonals and stale cells.
    #[test]
    fn diag_hash_probe_put_matches_insert() {
        let mut x = 0x853c49e6748fea9bu64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for round in 0..20 {
            let (mut a, mut b) = (DiagHash2::new(), DiagHash2::new());
            let window = 10 + (round % 5) as i32 * 20;
            let mut s_off = 0i32;
            for _ in 0..20000 {
                s_off += (rnd() % 4) as i32;
                let diag = (rnd() % 3000) as i32 - 1500;
                let level = s_off + (rnd() % 30) as i32;
                let len = (rnd() % 20) as i32;
                let saved = rnd() % 3 == 0;
                let want = a.get(diag);
                a.insert(diag, level, len, saved, s_off, window);
                let (got, slot) = b.probe(diag, s_off, window);
                assert_eq!(got, want);
                b.put(slot, diag, level, len, saved);
            }
            assert_eq!(a.backbone, b.backbone);
            assert_eq!(a.cells.len(), b.cells.len());
            for (c, d) in a.cells.iter().zip(&b.cells) {
                assert_eq!((c.diag, c.level_saved, c.hit_len, c.next), (d.diag, d.level_saved, d.hit_len, d.next));
            }
        }
    }
}
