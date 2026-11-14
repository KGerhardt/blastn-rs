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
    /// exact ungapped extensions run so far
    exact_calls: u64,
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
                     kern, exact_calls: 0 }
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

    /// Switch to exact per-diagonal state (an experiment, not BLAST's).
    pub fn exact_diagonals(&mut self) {
        self.diags = Diags2::Exact(Default::default());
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
                let (lh, _, hs) = t.get(&diag).copied().unwrap_or((0, 0, false));
                (lh, hs, diag)
            }
        };
        if s_off_pos < last_hit {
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
        } else if wp.check_masks && wp.word_length != wp.lut_word_length {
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
                self.exact_calls += 1;
                self.extend_exact_any(subj, q_off as usize, s_off as usize, x)
            } else {
                let r = extend_approx_score(self.q, packed, s_len, &self.table, q_off as usize, s_end as usize,
                                            s_off as usize, x);
                if r.3 >= self.cut.reduced[ctx] {
                    self.exact_calls += 1;
                    self.extend_exact_any(subj, q_off as usize, s_off as usize, x)
                } else {
                    r
                }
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
                h.put(slot, key, s_end_pos, len, hit_ready);
            }
            Diags2::Exact(t) => {
                let len = if hit_ready { 0 } else { s_end_pos - s_off_pos };
                t.insert(key, (bits31(s_end_pos), len, hit_ready));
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
