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
/// bases; when the caller decoded the chunk, the decoded buffer and the
/// index of base 0 in it (readable padding on both sides, `seq::packed::PAD`)
/// for the byte kernels of exact extensions.
pub struct SubjectView<'s> {
    pub packed: &'s [u8],
    pub len: usize,
    pub decoded: Option<(&'s [u8], usize)>,
}

impl<'s> SubjectView<'s> {
    /// Packed bases only.
    pub fn packed(packed: &'s [u8], len: usize) -> Self {
        SubjectView { packed, len, decoded: None }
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
    let r = extend_approx_score(q, packed, s_len, table, q_off, s_match_end, s_off, x, (0, q.blast_len()));
    if r.3 >= reduced_cutoff { extend_exact(q, packed, s_len, m, q_off, s_off, x) } else { r }
}

/// The approximate pass of `s_NuclUngappedExtend` alone: (q_start,
/// s_start, length, score) as it records them when the score stays below
/// the reduced cutoff. BLAST bounds it by the query buffer only (it reads
/// through sentinels, into neighbouring queries of a batch): `(lo, hi)`
/// is that buffer's q_off range, the setup's, or (the default mode) the
/// hit's query's own frame, as the query alone.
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
/// per buffer index: `b[i] = (buf[i] << 6 | buf[i+1] << 4 | buf[i+2] << 2 |
/// buf[i+3]) as u8`, codes above 3 spilling into their neighbours' bits as
/// the shifts make them (BLAST's `compressed_nuc_seq` idea, built once per
/// setup; kernel agenda S7).
pub fn approx_query_bytes(q: &Query) -> Vec<u8> {
    approx_query_bytes_into(q, Vec::new())
}

/// [`approx_query_bytes`] in `v` (emptied first).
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

/// [`extend_approx_score`] reading the precomputed query bytes
/// ([`approx_query_bytes`]): the same result.
#[allow(clippy::too_many_arguments)]
#[inline]
pub fn extend_approx_score_pk(qbytes: &[u8], packed: &[u8], s_len: usize, table: &[i32; 256], q_off: usize,
                              s_match_end: usize, s_off: usize, x: i32, frame: (usize, usize))
                              -> (i32, i32, i32, i32) {
    // the bytes of q_offs k..k+4 start at buffer index k + 1
    approx_score_with(|k| qbytes[(k + 1) as usize], packed, s_len, table, q_off, s_match_end, s_off, x, frame)
}

/// The approximate pass, the query byte of q_offs `k..k + 4` from `qbyte(k)`.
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

/// `DiagHashCell`, 16 bytes as BLAST's: `level` (31 bits) and `hit_saved`
/// share a word.
#[derive(Clone, Copy, Default)]
struct HashCell2 {
    diag: i32,
    /// level in the low 31 bits, hit_saved in the top bit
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

/// `BLAST_DiagHash` with every field (two-hit needs `hit_len`, `hit_saved`).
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
    /// `s_BlastDiagHashRetrieve`: (level, hit_len, hit_saved)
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
    /// [`Self::get`] and the cell [`Self::insert`] would write, in one walk
    /// (the table does not change in between): the first cell holding
    /// `diag` or stale (`s_off - level > window`), 0 for a new cell.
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
    /// [`Self::insert`] into the cell [`Self::probe`] found.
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
    /// `s_BlastDiagHashInsert` (the reference for `probe` + `put`)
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
    /// `BLAST_DiagTable`: `last_hit` (31 bits), `flag`, `hit_len` (Uint1)
    Array { last_hit: Vec<i32>, flag: Vec<bool>, hit_len: Vec<u8>, len: i32 },
    Hash(DiagHash2),
    /// not BLAST's: every diagonal kept exactly (no aliasing, no stale-cell
    /// takeover), cleared per subject, keyed per query (the query's index
    /// in the setup and the diagonal): the default mode's state, as stock
    /// gives each query searched alone (docs/plans/parts_parallel.md C3–C5)
    Exact(ExactDiags),
}

/// Exact per-diagonal state, keyed by [`exact_key`] (query and diagonal),
/// laid out as BLAST's diagonal hash (a small bucket array and cells
/// appended in insertion order, so the cells of recent diagonals sit
/// together in cache), but with full keys and a cell taken over only when
/// its entry is dead ([`ExactDiags::horizon`]): every live diagonal keeps
/// its exact state, unlike BLAST's hash, whose takeover window is the
/// two-hit window. Cleared per subject.
pub(crate) struct ExactDiags {
    backbone: Vec<u32>,
    cells: Vec<ExactCell>,
    /// an entry whose last hit ends more than this before the current
    /// hit's start can never act differently from no entry, so its cell
    /// may be reused. Hits come in scan order and the extender moves a
    /// hit's start back from its scan position by less than
    /// `word_length`, so every later hit starts after `now - word_length`.
    /// An entry ending at `last < now - horizon` (`horizon = window +
    /// 2·word_length + 1`) then reads as no entry for every later hit: it
    /// cannot stop the hit (`s_off_pos < last_hit`), the two-hit test
    /// passes as for a new diagonal (`s_end_pos > last_hit + window`), and
    /// as a neighbour it ends before `s_a = s_off_pos + word_length -
    /// window` (unit test `setup_queries_as_if_alone` compares it with no reuse).
    horizon: i32,
}

/// 20 bytes: the key as two words (4-byte alignment), `last` in 31 bits
/// with `saved` on top (as BLAST's cell).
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

    /// The value under `k`, and the cell [`Self::put`] writes: its own,
    /// else a dead one in its bucket, else 0 (a new cell). `now`: the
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

    /// Write `v` under `k` in the cell [`Self::probe`] returned.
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

/// An exact-state key: the query (its index in the setup) in the high
/// word, the diagonal in the low one, so two queries never share a
/// diagonal (each query's state is what it would be searched alone).
#[inline(always)]
fn exact_key(query: u32, diag: i32) -> u64 {
    (query as u64) << 32 | diag as u32 as u64
}

/// The exact ungapped-extension kernels over one setup's query: SIMD when
/// the CPU has it, else the profile. A pure function of (query, matrix,
/// per-context X-drop), read-only; built once per setup and shared by every
/// worker's [`WordFinder`].
pub struct QueryKernels {
    simd: Option<crate::extend::xdrop_simd::SimdQuery>,
    prof: Option<Profile>,
    /// the first q_off of every query but the first (exact keys); empty
    /// for a setup of one query
    starts: Vec<u32>,
    /// per block of `1 << BLOCK_SHIFT` q_offs, how many of `starts` lie
    /// at or before the block's first offset
    blocks: Vec<u32>,
    /// the approximate extension's query bytes ([`approx_query_bytes`]),
    /// built on first use: searches that never run the approximate pass
    /// (exact-extension modes) never allocate them (about 1 byte per buffer
    /// position)
    qbytes: std::sync::OnceLock<Vec<u8>>,
    /// a kept buffer for `qbytes` ([`Self::new_in`])
    qbytes_buf: std::sync::Mutex<Vec<u8>>,
}

impl QueryKernels {
    const BLOCK_SHIFT: u32 = 9;

    pub fn new(q: &Query, matrix: &[[i32; 16]; 16], x_dropoff: &[i32]) -> Self {
        Self::new_in(q, matrix, x_dropoff, &mut crate::seq::keep::Keep::default())
    }

    /// [`Self::new`] in buffers from `keep` (the SIMD kernel's query copies,
    /// a buffer for the approximate pass's bytes); [`Self::recycle`] hands
    /// them back.
    pub fn new_in(q: &Query, matrix: &[[i32; 16]; 16], x_dropoff: &[i32], keep: &mut crate::seq::keep::Keep) -> Self {
        use crate::extend::xdrop_simd::{Kernel, SimdQuery};
        let simd = Kernel::available()
            .first()
            .and_then(|&k| SimdQuery::new_in(k, &q.buf, q.blast_len(), matrix, x_dropoff, keep));
        let prof = simd.is_none().then(|| Profile::new(q, matrix));
        // two contexts per query; a query's offsets run up to the next
        // query's first context
        let starts: Vec<u32> = (1..q.contexts.len() / 2).map(|k| q.contexts[2 * k].start as u32).collect();
        let blocks = if starts.is_empty() {
            Vec::new()
        } else {
            (0..q.buf.len().div_ceil(1 << Self::BLOCK_SHIFT))
                .map(|b| starts.partition_point(|&x| x as usize <= b << Self::BLOCK_SHIFT) as u32)
                .collect()
        };
        // a buffer for the bytes (untouched, so no memory, until the
        // approximate pass first runs)
        let qbytes_buf = std::sync::Mutex::new(keep.take(q.buf.len(), Vec::with_capacity));
        QueryKernels { simd, prof, starts, blocks, qbytes: std::sync::OnceLock::new(), qbytes_buf }
    }

    /// Hand the big buffers to `keep`.
    pub fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        if let Some(s) = self.simd {
            s.recycle(keep);
        }
        if let Some(b) = self.qbytes.into_inner() {
            keep.give(b);
        }
        if let Ok(b) = self.qbytes_buf.into_inner() {
            // taken from `keep` and not used this time
            keep.put_back(b);
        }
    }

    /// The q_off range of query `k`'s frame ([`Query::query_frame`]: its
    /// first offset to its `query->length` alone) in a setup of
    /// `blast_len`.
    #[inline(always)]
    fn frame_of(&self, k: u32, blast_len: usize) -> (usize, usize) {
        let lo = if k == 0 { 0 } else { self.starts[k as usize - 1] as usize };
        let hi = self.starts.get(k as usize).map_or(blast_len, |&n| n as usize - 1);
        (lo, hi)
    }

    /// The query holding `q_off` (exact keys).
    #[inline(always)]
    fn query_at(&self, q_off: i32) -> u32 {
        // the block's count, then the few starts inside the block: small
        // tables (cached) and predictable branches, where a per-offset
        // table misses the cache and a binary search mispredicts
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
    /// exact ungapped extensions run so far
    exact_calls: u64,
    /// the last exact extension: (query, diagonal, result) (`kstats`, M3)
    last_exact: (u32, i32, (i32, i32, i32, i32)),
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
        WordFinder { q, lookup, wp, matrix, table: nucl_score_table(reward, penalty), cut, diags, offset: wp.window,
                     kern, exact_calls: 0, last_exact: (u32::MAX, 0, (0, 0, 0, 0)) }
    }

    /// Whether exact extensions need the subject decoded to bytes (no SIMD
    /// kernel here: the profile kernel reads bytes).
    /// Exact ungapped extensions run so far (in-run measurement: how much
    /// of a subject chunk the extensions have walked).
    pub fn exact_calls(&self) -> u64 {
        self.exact_calls
    }

    pub fn needs_bytes(&self) -> bool {
        self.wp.exact_extension && self.kern.simd.is_none() && self.kern.prof.is_some()
    }

    /// Whether the word finder keeps BLAST's diagonal hash.
    pub fn hash_mode(&self) -> bool {
        matches!(self.diags, Diags2::Hash(_))
    }

    /// Switch to exact per-query, per-diagonal state (the default mode;
    /// `-warts-and-all` keeps BLAST's array or hash).
    pub fn exact_diagonals(&mut self) {
        let horizon = self.wp.window.max(0) + 2 * self.wp.word_length + 1;
        self.diags = Diags2::Exact(ExactDiags::new(horizon));
    }

    /// Exact state that never reuses a cell (tests: the reference for
    /// the dead-cell reuse).
    #[cfg(test)]
    pub(crate) fn exact_no_reuse(&mut self) {
        self.diags = Diags2::Exact(ExactDiags::new(i32::MAX / 2));
    }

    /// `s_NuclUngappedExtendExact` on the fastest kernel the subject view
    /// allows (all give the same result).
    fn extend_exact_any(&self, subj: &SubjectView, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        if let Some(v) = &self.kern.simd {
            return match subj.decoded {
                Some((buf, s0)) => v.extend(buf, s0, subj.len, q_off, s_off, x),
                // the SIMD kernel reads the packed bases directly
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
                Diags2::Hash(h) => h.clear(),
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
        // the hash cell the final insert writes (found by the first walk)
        let mut slot = 0;
        // the exact table's slot the final write uses
        let mut eslot = 0usize;
        // the exact state's query (its diagonals are its own)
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
            // the whole word is the lookup word (discontiguous, megablast
            // with lut = word size): a single word, nothing to check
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
                // the default mode: bounded by the query's own frame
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

/// `BSearchContextInfo`: the context holding q_off (the last one starting
/// at or before it, so an empty context sharing an offset loses).
#[inline]
fn context_at(q: &Query, q_off: usize) -> usize {
    q.context_at(q_off)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The approximate pass on the precomputed query bytes equals the
    /// per-step packing, ambiguity codes and sentinels included, over random
    /// queries, subjects, frames, X-drops and hit positions.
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

    /// `probe` + `put` leave the diagonal hash as `get` + `insert` do
    /// (same cells taken over, same chains), over random hit streams with
    /// colliding diagonals and stale cells.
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
