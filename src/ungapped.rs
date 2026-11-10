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

use crate::blastdb::{NuclDb, base_at};
use crate::query::{AMBIGUOUS, Query};
use crate::seed::{Extender, Hit, LutType, SeedParams};

/// Search parameters for one batch: the blastna matrix (`m[q][s]`) and each
/// context's X-drop and ungapped cutoff.
pub struct UngappedParams {
    pub matrix: [[i32; 16]; 16],
    pub x_dropoff: Vec<i32>,
    pub cutoff: Vec<i32>,
}

/// One extension, as the RMB_DIGEST ext hash sees it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Extension {
    pub oid: u32,
    pub q_off: i32,
    pub s_off: i32,
    pub saved: bool,
    pub q_start: i32,
    pub s_start: i32,
    pub length: i32,
    pub score: i32,
}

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

/// `BLAST_DiagHash`: 512 buckets of chained cells; cell 0 is the null link.
struct DiagHash {
    backbone: [u32; 512],
    cells: Vec<HashCell>,
}

#[derive(Clone, Copy)]
struct HashCell {
    diag: i32,
    level: i32,
    next: u32,
}

impl DiagHash {
    fn new() -> Self {
        DiagHash { backbone: [0; 512], cells: vec![HashCell { diag: 0, level: 0, next: 0 }] }
    }
    fn clear(&mut self) {
        self.backbone = [0; 512];
        self.cells.truncate(1);
    }
    #[inline]
    fn bucket(diag: i32) -> usize {
        ((diag as u32).wrapping_mul(0x9E37_0001) % 512) as usize
    }
    /// `s_BlastDiagHashRetrieve`
    fn get(&self, diag: i32) -> Option<i32> {
        let mut i = self.backbone[Self::bucket(diag)];
        while i != 0 {
            let c = &self.cells[i as usize];
            if c.diag == diag {
                return Some(c.level);
            }
            i = c.next;
        }
        None
    }
    /// `s_BlastDiagHashInsert`: update the diagonal's cell, or take over the
    /// first stale cell on the chain (`s_off - level > window`), or push a
    /// new cell at the chain's head.
    fn insert(&mut self, diag: i32, level: i32, s_off: i32, window: i32) {
        let b = Self::bucket(diag);
        let mut i = self.backbone[b];
        while i != 0 {
            let c = &mut self.cells[i as usize];
            if c.diag == diag || s_off - c.level > window {
                c.diag = diag;
                c.level = bits31(level);
                return;
            }
            i = c.next;
        }
        self.cells.push(HashCell { diag, level: bits31(level), next: self.backbone[b] });
        self.backbone[b] = (self.cells.len() - 1) as u32;
    }
}

enum Diagonals {
    /// `BLAST_DiagTable`: `last_hit` per (diagonal mod length)
    Array { last_hit: Vec<i32>, len: i32 },
    Hash(DiagHash),
    /// not BLAST's: every diagonal's `last_hit` kept exactly (no aliasing,
    /// no stale-cell takeover), for measuring what BLAST's tables change
    Exact(std::collections::HashMap<i32, i32>),
}

/// `kQueryLenForHashTable`
const QUERY_LEN_FOR_HASH: usize = 8000;

/// The query-table test behind `s_IsSeedMasked` for small tables: the
/// `lut`-long subject word at `s_pos` is listed at query offset `q_pos`.
fn in_query_table(q: &Query, p: &SeedParams, packed: &[u8], s_pos: usize, q_pos: usize) -> bool {
    let c = &q.contexts[q.contexts.partition_point(|c| c.start <= q_pos) - 1];
    if c.len < p.word_size || q_pos + p.lut > c.start + c.len {
        return false;
    }
    (0..p.lut).all(|k| {
        let b = q.at(q_pos + k);
        b & AMBIGUOUS == 0 && b == base_at(packed, s_pos + k)
    })
}

/// `s_TypeOfWord` (single-word check) for a small table with `lut <
/// word_size`: None if the word is rejected, else its possibly shifted
/// (q_off, s_off) and how far its end moved.
fn type_of_word(q: &Query, p: &SeedParams, packed: &[u8], s_len: usize,
                q_off: usize, s_off: usize) -> Option<(usize, usize, usize)> {
    let lut = p.lut;
    let (mut q_off, mut s_off) = (q_off, s_off);
    let (mut q_end, mut s_end) = (q_off + p.word_size, s_off + p.word_size);
    let c = &q.contexts[q.contexts.partition_point(|c| c.start <= q_end) - 1];
    let q_range = c.start + c.len;
    if !in_query_table(q, p, packed, s_end - lut, q_end - lut) {
        return None;
    }
    while !in_query_table(q, p, packed, s_off, q_off) {
        s_off += 1;
        q_off += 1;
    }
    let ext_to = p.word_size - (q_end - q_off);
    let ext_max = (q_range as isize - q_end as isize).min(s_len as isize - s_end as isize);
    if ext_to as isize > ext_max {
        return None;
    }
    q_end += ext_to;
    s_end += ext_to;
    let (mut s_pos, mut q_pos) = (s_end as isize - lut as isize, q_end as isize - lut as isize);
    while s_pos > s_off as isize {
        if !in_query_table(q, p, packed, s_pos as usize, q_pos as usize) {
            return None;
        }
        s_pos -= lut as isize;
        q_pos -= lut as isize;
    }
    Some((q_off, s_off, ext_to))
}

/// Run the ungapped stage over one batch's hits (in BLAST's order). Returns
/// every extension performed, in order.
pub fn run_batch(db: &NuclDb, q: &Query, sp: &SeedParams, up: &UngappedParams, hits: &[Hit]) -> Vec<Extension> {
    let mut out = Vec::new();
    Ungapped::new(q, sp, up).run(db, 0..db.num_seqs(), hits, &mut out);
    out
}

/// The ungapped stage of one query batch, run over the library's subjects
/// in order, a range of them at a time (the diagonal table and subject
/// offset carry from one range to the next, as from one subject to the
/// next).
pub struct Ungapped<'a> {
    q: &'a Query,
    sp: &'a SeedParams,
    up: &'a UngappedParams,
    diags: Diagonals,
    offset: i32,
    prof: Profile,
    simd: Option<crate::xdrop_simd::SimdQuery>,
    next_oid: usize,
}

impl<'a> Ungapped<'a> {
    pub fn new(q: &'a Query, sp: &'a SeedParams, up: &'a UngappedParams) -> Self {
        Self::with_diagonals(q, sp, up, false)
    }

    /// `exact`: keep every diagonal exactly instead of BLAST's table (an
    /// experiment; not rmblastn's behaviour).
    pub fn with_diagonals(q: &'a Query, sp: &'a SeedParams, up: &'a UngappedParams, exact: bool) -> Self {
        let qlen = q.blast_len();
        let diags = if exact {
            Diagonals::Exact(Default::default())
        } else if qlen > QUERY_LEN_FOR_HASH {
            Diagonals::Hash(DiagHash::new())
        } else {
            let len = (qlen as u32).max(1).next_power_of_two() as i32;
            Diagonals::Array { last_hit: vec![0; len as usize], len }
        };
        let prof = Profile::new(q, &up.matrix);
        let simd = crate::xdrop_simd::SimdQuery::new(&q.buf, qlen, &up.matrix, &up.x_dropoff);
        Ungapped { q, sp, up, diags, offset: 0, prof, simd, next_oid: 0 }
    }

    /// Extend `hits` (BLAST's order, all within `oids`), appending every
    /// extension performed to `out`. Ranges must follow on from the last.
    pub fn run(&mut self, db: &NuclDb, oids: std::ops::Range<usize>, hits: &[Hit], out: &mut Vec<Extension>) {
        assert_eq!(oids.start, self.next_oid, "subject ranges must be consecutive");
        self.next_oid = oids.end;
        let (q, sp, up) = (self.q, self.sp, self.up);
        let check_word = sp.table == LutType::SmallNa && sp.extender != Extender::Direct;
        let w = sp.word_size as i32;
        // stale-cell window of the hash insert: window_size + Delta + 1, with
        // Delta = MIN(scan_range 0, window_size 0 - word_size)
        let stale_window = 1 - w;
        let context_of = |q_off: usize| q.contexts.partition_point(|c| c.start <= q_off) - 1;
        let (diags, prof, simd) = (&mut self.diags, &self.prof, &self.simd);
        let mut offset = self.offset;
        let mut h = 0;
        for oid in oids {
            let (packed, s_len, sb) = (db.packed(oid), db.len(oid), db.bases(oid));
            while h < hits.len() && hits[h].oid as usize == oid {
                let (q0, s0) = (hits[h].q_off as usize, hits[h].s_off as usize);
                h += 1;
                let s_off_pos = s0 as i32 + offset;
                let mut s_end_pos = s_off_pos + w;
                let diag = s0 as i32 - q0 as i32;
                let last_hit = match &*diags {
                    Diagonals::Array { last_hit, len } => last_hit[((diag + len) & (len - 1)) as usize],
                    Diagonals::Hash(t) => t.get(diag).unwrap_or(0),
                    Diagonals::Exact(t) => t.get(&diag).copied().unwrap_or(0),
                };
                if s_off_pos < last_hit {
                    continue;
                }
                let (mut q_off, mut s_off) = (q0, s0);
                if check_word {
                    let Some((qo, so, extended)) = type_of_word(q, sp, packed, s_len, q0, s0) else { continue };
                    (q_off, s_off) = (qo, so);
                    s_end_pos += extended as i32;
                }
                let ctx = context_of(q_off);
                let (q_start, s_start, length, score) = match simd {
                    Some(v) => {
                        let (buf, s0) = db.bases_padded(oid);
                        v.extend(buf, s0, s_len, q_off, s_off, up.x_dropoff[ctx])
                    }
                    None => extend_profile(prof, sb, q_off, s_off, up.x_dropoff[ctx]),
                };
                let saved = score >= up.cutoff[ctx];
                if saved {
                    s_end_pos = length + s_start + offset;
                }
                match diags {
                    Diagonals::Array { last_hit, len } => {
                        last_hit[((diag + *len) & (*len - 1)) as usize] = bits31(s_end_pos)
                    }
                    Diagonals::Hash(t) => t.insert(diag, s_end_pos, s_off_pos, stale_window),
                    Diagonals::Exact(t) => {
                        t.insert(diag, bits31(s_end_pos));
                    }
                }
                out.push(Extension {
                    oid: oid as u32,
                    q_off: q_off as i32,
                    s_off: s_off as i32,
                    saved,
                    q_start,
                    s_start,
                    length,
                    score,
                });
            }
            // Blast_ExtendWordExit
            if offset >= i32::MAX / 4 {
                offset = 0;
                match diags {
                    Diagonals::Array { last_hit, .. } => last_hit.fill(0),
                    Diagonals::Hash(t) => t.clear(),
                    Diagonals::Exact(t) => t.clear(),
                }
            } else {
                offset += s_len as i32;
                // earlier subjects' entries end before this offset and can
                // never skip a hit again
                if let Diagonals::Exact(t) = diags {
                    t.clear();
                }
            }
        }
        assert_eq!(h, hits.len(), "hits outside the subject range");
        self.offset = offset;
    }
}

// ---------------------------------------------------------------------------
// The general blastn word finder (M4): every task, one-hit and two-hit, both
// diagonal containers, `s_TypeOfWord` against the real lookup table, and both
// ungapped extensions. Seeds come from `scan::Lookup::scan` in BLAST's order.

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
    if score >= reduced_cutoff {
        extend_exact(q, packed, s_len, m, q_off, s_off, x)
    } else {
        let length = (s_match_end as i32 - s_start).max(new_q as i32 - q_start + 1);
        (q_start, s_start, length, score)
    }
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
    fn get(&self, diag: i32) -> Option<(i32, i32, bool)> {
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
}

enum Diags2 {
    /// `BLAST_DiagTable`: `last_hit` (31 bits), `flag`, `hit_len` (Uint1)
    Array { last_hit: Vec<i32>, flag: Vec<bool>, hit_len: Vec<u8>, len: i32 },
    Hash(DiagHash2),
}

/// `BlastNaWordFinder`'s diagonal stage for one query setup, subject chunk
/// after subject chunk (the state carries over as in BLAST).
pub struct WordFinder<'a> {
    q: &'a Query,
    lookup: &'a crate::scan::Lookup,
    wp: NaWordParams,
    matrix: [[i32; 16]; 16],
    table: [i32; 256],
    cut: NaCutoffs,
    diags: Diags2,
    offset: i32,
}

impl<'a> WordFinder<'a> {
    /// `qlen`-based container choice (`kQueryLenForHashTable`: the last
    /// context's end > 8000 → hash) and sizing (array: the power of two ≥
    /// `query->length + window`).
    pub fn new(q: &'a Query, lookup: &'a crate::scan::Lookup, wp: NaWordParams, matrix: [[i32; 16]; 16],
               reward: i32, penalty: i32, cut: NaCutoffs) -> Self {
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
        WordFinder { q, lookup, wp, matrix, table: nucl_score_table(reward, penalty), cut, diags, offset: wp.window }
    }

    /// `Blast_ExtendWordExit` after a subject chunk of `s_len` bases.
    pub fn subject_done(&mut self, s_len: usize) {
        if self.offset >= i32::MAX / 4 {
            self.offset = self.wp.window;
            match &mut self.diags {
                Diags2::Array { last_hit, flag, .. } => {
                    last_hit.fill(0);
                    flag.fill(false);
                }
                Diags2::Hash(h) => h.clear(),
            }
        } else {
            self.offset += s_len as i32 + self.wp.window;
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
    pub fn hit(&mut self, packed: &[u8], s_len: usize, q_off: u32, s_off: u32, s_range: u32) -> Option<NaExtension> {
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
        };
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
                extend_exact(self.q, packed, s_len, &self.matrix, q_off as usize, s_off as usize, x)
            } else {
                extend_approx(self.q, packed, s_len, &self.matrix, &self.table, q_off as usize, s_end as usize,
                              s_off as usize, x, self.cut.reduced[ctx])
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
            }
        }
        ext
    }
}

/// `BSearchContextInfo`: the context holding q_off (the last one starting
/// at or before it, so an empty context sharing an offset loses).
#[inline]
fn context_at(q: &Query, q_off: usize) -> usize {
    q.contexts.partition_point(|c| c.start <= q_off) - 1
}
