//! Exact-mode seeding: the word hits rmblastn's `BlastNaWordFinder` passes to
//! the diagonal logic, in the same order, found by merging sorted k-mer
//! tables (FastGA's approach) instead of scanning with a query lookup table.
//!
//! BLAST 2.17 (`lookup_wrap.c`, `blast_nalookup.c`, `blast_lookup.c`,
//! `blast_nascan.c`, `na_ungapped.c`) builds one of three query lookup
//! tables. For all three:
//! - The table holds every `lut`-long word of each context with no
//!   ambiguous base (contexts shorter than the word size are skipped).
//! - The subject is scanned at positions 0, step, 2*step, ... up to
//!   `len - lut`, where `step = word_size - lut + 1`.
//! - When `lut < word_size`, each hit must extend to a full exact word
//!   before it is reported; see [`Extender`].
//!
//! They differ in the order of hits at one scan position (megablast:
//! decreasing q_off, its chains run from the last inserted offset back;
//! small and standard: increasing) and in how words are extended.
//!
//! The library side is indexed once: every position sorted by its next 16
//! bases, so one index serves any `lut <= 16`.

use crate::seq::packed::base_at;
use crate::query::{Context, Query};

/// Lookup table kinds, as `BlastChooseNaLookupTable` picks them.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum LutType {
    SmallNa,
    Na,
    Mb,
}

/// How a lookup hit is extended to a full word (`BlastChooseNaExtend`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Extender {
    /// `lut == word_size`: the hit is the word (`s_BlastNaExtendDirect`).
    Direct,
    /// Megablast and standard tables: exact matches against the blastna
    /// query, left first, then right for the rest (`s_BlastNaExtend`;
    /// `s_BlastNaExtendAligned` counts the same bases).
    Exact,
    /// Small table, lut and step multiples of 4, at most 4 bases to add:
    /// one byte left, one byte right (`s_BlastSmallNaExtendAlignedOneByte`).
    SmallOneByte,
    /// Small table otherwise (`s_BlastSmallNaExtend`): runs left and right of
    /// the next 4-aligned subject offset must total the word size.
    Small,
}

/// `BlastChooseNaLookupTable` for contiguous blastn. Returns the type and the
/// table width.
pub fn choose_lookup(word_size: usize, approx_entries: usize, max_q_off: usize) -> (LutType, usize) {
    use LutType::*;
    let e = approx_entries;
    let (t, w) = match word_size {
        4..=6 => (SmallNa, word_size),
        7 => (SmallNa, if e < 250 { 6 } else { 7 }),
        8 => (SmallNa, if e < 8500 { 7 } else { 8 }),
        9 => match e {
            _ if e < 1250 => (SmallNa, 7),
            _ if e < 21000 => (SmallNa, 8),
            _ => (Mb, 9),
        },
        10 => match e {
            _ if e < 1250 => (SmallNa, 7),
            _ if e < 8500 => (SmallNa, 8),
            _ if e < 18000 => (Mb, 9),
            _ => (Mb, 10),
        },
        11 => match e {
            _ if e < 12000 => (SmallNa, 8),
            _ if e < 180000 => (Mb, 10),
            _ => (Mb, 11),
        },
        12 => match e {
            _ if e < 8500 => (SmallNa, 8),
            _ if e < 18000 => (Mb, 9),
            _ if e < 60000 => (Mb, 10),
            _ if e < 900000 => (Mb, 11),
            _ => (Mb, 12),
        },
        _ => match e {
            _ if e < 8500 => (SmallNa, 8),
            _ if e < 300000 => (Mb, 11),
            _ => (Mb, 12),
        },
    };
    if t == SmallNa && (e >= 32767 || max_q_off >= 32768) { (Na, w) } else { (t, w) }
}

#[derive(Debug)]
pub struct SeedParams {
    pub table: LutType,
    pub extender: Extender,
    pub word_size: usize,
    pub lut: usize,
    pub step: usize,
}

/// `s_BlastNaExtend`: from a `lut`-long exact match at (q_off, s_off), find
/// `word_size - lut` more exact matches against the blastna query (whose
/// sentinels and ambiguity codes never match), left first. Returns the
/// word's start.
#[inline]
pub fn extend_exact(q: &Query, packed: &[u8], s_len: usize, q_off: usize, s_off: usize, p: &SeedParams) -> Option<(usize, usize)> {
    let ext_to = p.word_size - p.lut;
    let mut left = 0;
    // q.buf[k + 1] is q_off k
    while left < ext_to.min(s_off) && base_at(packed, s_off - left - 1) == q.buf[q_off - left] {
        left += 1;
    }
    if left < ext_to {
        let need = ext_to - left;
        let (s0, q0) = (s_off + p.lut, q_off + p.lut);
        if s0 + need > s_len || !(0..need).all(|k| base_at(packed, s0 + k) == q.buf[q0 + k + 1]) {
            return None;
        }
    }
    Some((q_off - left, s_off - left))
}

/// Bases a word-wise check reads at once: a big-endian `u64` of packed
/// bases shifted to its start holds at least 29.
const WORD_BASES: usize = 29;

/// The `n <= WORD_BASES` bases of a 2-bit packed sequence starting at base
/// `start`, first base in the high bits of the result's top `2 * n` bits
/// (the bits below are garbage). Bytes past `p` read as 0.
#[inline(always)]
fn bases_at(p: &[u8], start: usize) -> u64 {
    let i = start / 4;
    let x = match p.get(i..i + 8) {
        Some(b) => u64::from_be_bytes(b.try_into().unwrap()),
        None => (0..8).fold(0u64, |x, k| x << 8 | p.get(i + k).copied().unwrap_or(0) as u64),
    };
    x << (2 * (start % 4))
}

/// `extend_exact`'s query side word-wise: the blastna buffer 2-bit packed
/// (base `k` = `buf[k]`) and a bitmap of the buffer indexes that never
/// match (sentinels and ambiguity codes, read as 0 in the packed copy).
/// Each side's check is then one XOR and a zero count instead of a loop
/// over bases.
pub struct PackedQuery {
    packed: Vec<u8>,
    never: Vec<u64>,
}

impl PackedQuery {
    pub fn new(q: &Query) -> Self {
        Self::new_in(q, &mut crate::seq::keep::Keep::default())
    }

    /// [`Self::new`] in buffers from `keep` ([`Self::recycle`] hands them
    /// back).
    pub fn new_in(q: &Query, keep: &mut crate::seq::keep::Keep) -> Self {
        let n = q.buf.len();
        // 8 bytes / one word of slack: every read stays in bounds
        let mut packed = keep.take(n.div_ceil(4) + 8, crate::seed::sparse::huge_vec::<u8>);
        packed.resize(n.div_ceil(4) + 8, 0);
        let mut never = keep.take(n.div_ceil(64) + 1, crate::seed::sparse::huge_vec::<u64>);
        never.resize(n.div_ceil(64) + 1, 0);
        // branch-free: a never-matching code packs as 0
        for (b, four) in packed.iter_mut().zip(q.buf.chunks(4)) {
            *b = four.iter().enumerate().fold(0u8, |b, (k, &c)| b | (c & (((c < 4) as u8).wrapping_neg() & 3)) << (6 - 2 * k));
        }
        for (w, word) in never.iter_mut().zip(q.buf.chunks(64)) {
            *w = word.iter().enumerate().fold(0u64, |w, (k, &c)| w | ((c > 3) as u64) << k);
        }
        PackedQuery { packed, never }
    }

    pub fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        keep.give(self.packed);
        keep.give(self.never);
    }

    /// The never-match bits of buffer indexes `start..start + n` (`n <=
    /// 64`), index `start + k` at bit `k`.
    #[inline(always)]
    fn never_bits(&self, start: usize, n: usize) -> u64 {
        let (w, o) = (start / 64, start % 64);
        let lo = self.never[w] >> o;
        let hi = if o == 0 { 0 } else { self.never.get(w + 1).copied().unwrap_or(0) << (64 - o) };
        (lo | hi) & (u64::MAX >> (64 - n))
    }

    /// Prefetch what `extend` reads for a hit at `q_off` (the packed bytes
    /// and never-match words around both sides).
    #[inline(always)]
    pub fn prefetch(&self, q_off: usize, p: &SeedParams) {
        use crate::seed::sparse::prefetch;
        let ext_to = p.word_size - p.lut;
        let (l, r) = ((q_off + 1).wrapping_sub(ext_to), q_off + p.lut + 1);
        prefetch(self.packed.as_ptr().wrapping_add(l / 4));
        prefetch(self.packed.as_ptr().wrapping_add(r / 4));
        prefetch(self.never.as_ptr().wrapping_add(l / 64));
    }

    /// [`extend_exact`], same result: up to `word_size - lut` (at most
    /// [`WORD_BASES`]) exact matches left of the `lut`-long match at
    /// (q_off, s_off), then the rest right.
    #[inline(always)]
    pub fn extend(&self, q: &Query, packed: &[u8], s_len: usize, q_off: usize, s_off: usize, p: &SeedParams)
                  -> Option<(usize, usize)> {
        let ext_to = p.word_size - p.lut;
        if ext_to == 0 {
            return Some((q_off, s_off));
        }
        // the left window: subject s_off - ext_to.., buffer q_off + 1 -
        // ext_to..=q_off (q_off k is buf[k + 1]); near either start the
        // base loop
        if ext_to > WORD_BASES || s_off < ext_to || q_off + 1 < ext_to {
            return extend_exact(q, packed, s_len, q_off, s_off, p);
        }
        let n = ext_to;
        let ql = q_off + 1 - n;
        let x = (bases_at(packed, s_off - n) ^ bases_at(&self.packed, ql)) >> (64 - 2 * n);
        let mut left = if x == 0 { n } else { x.trailing_zeros() as usize / 2 };
        let bad = self.never_bits(ql, n);
        if bad != 0 {
            // the highest never-match index caps the run from the right
            left = left.min(n - 1 - (63 - bad.leading_zeros() as usize));
        }
        if left < ext_to {
            let need = ext_to - left;
            let (s0, q0) = (s_off + p.lut, q_off + p.lut + 1);
            if s0 + need > s_len {
                return None;
            }
            let x = (bases_at(packed, s0) ^ bases_at(&self.packed, q0)) >> (64 - 2 * need);
            if x != 0 || self.never_bits(q0, need) != 0 {
                return None;
            }
        }
        Some((q_off - left, s_off - left))
    }
}

/// The query as `BlastCompressBlastnaSequence` sees it: each blastna code
/// masked to two bits (so N, code 14, reads as G), and 0 outside the buffer.
/// The small-table extenders read it past a context's ends (the sentinel
/// as a base, a neighbouring query's bases, 0 past the buffer) and skip a
/// check at the buffer's end, so in a batch a query's seeds depend on its
/// neighbours. `per_query` (the default mode) reads each query's own
/// buffer, as alone: [`Self::frame`].
pub struct CompressedQuery<'a> {
    q: &'a Query,
    len: isize,
    per_query: bool,
    /// `compressed_nuc_seq` precomputed (kernel agenda S7): q_off p's byte
    /// of bases p..p+4 (codes masked to two bits), for every p whose four
    /// bases lie in the buffer; [`Self::byte`] reads it when they also lie
    /// in the frame, where it equals the per-base fold. Built on first use
    /// (about 1 byte per query position): only the small-table extenders
    /// read it, so other searches never allocate it
    bytes: std::sync::OnceLock<Vec<u8>>,
}

impl<'a> CompressedQuery<'a> {
    pub fn new(q: &'a Query) -> Self {
        CompressedQuery { q, len: q.blast_len() as isize, per_query: false, bytes: std::sync::OnceLock::new() }
    }

    /// `compressed_nuc_seq` for every q_off whose four bases lie in the buffer
    #[cold]
    fn build_bytes(q: &Query) -> Vec<u8> {
        let len = q.blast_len();
        (0..len)
            .map(|p| if p + 4 <= len { (0..4).fold(0u8, |b, k| b << 2 | (q.buf[p + k + 1] & 3)) } else { 0 })
            .collect()
    }

    /// Each query read in its own frame (the query searched alone).
    pub fn per_query(q: &'a Query) -> Self {
        CompressedQuery { per_query: true, ..Self::new(q) }
    }

    /// The buffer the extenders see for a hit in context `ctx`: (first
    /// q_off, length) — the setup's, or with `per_query` the context's
    /// query's ([`Query::query_frame`]).
    #[inline]
    fn frame(&self, ctx: usize) -> (isize, isize) {
        if self.per_query {
            let (b, l) = self.q.query_frame(ctx);
            (b as isize, l as isize)
        } else {
            (0, self.len)
        }
    }

    #[inline]
    fn base(&self, (lo, len): (isize, isize), p: isize) -> u8 {
        if p < lo || p >= lo + len { 0 } else { self.q.buf[p as usize + 1] & 3 }
    }
    /// `compressed_nuc_seq[p]`: bases p..p+4, base p in the high bits
    #[inline]
    fn byte(&self, f: (isize, isize), p: isize) -> u8 {
        if p >= f.0 && p + 4 <= f.0 + f.1 && p + 4 <= self.len {
            return self.bytes.get_or_init(|| Self::build_bytes(self.q))[p as usize];
        }
        self.byte_slow(f, p)
    }
    /// [`Self::byte`] base by base (the frame's edges; the reference)
    #[inline]
    fn byte_slow(&self, f: (isize, isize), p: isize) -> u8 {
        (0..4).fold(0, |b, k| b << 2 | self.base(f, p + k))
    }
}

/// Subject byte `i` (four bases); the database's final count byte is in
/// range, anything past it reads as 0.
#[inline]
fn s_byte(packed: &[u8], i: usize) -> u8 {
    packed.get(i).copied().unwrap_or(0)
}

/// `s_ExactMatchExtendLeft`: matching bases at the low (right) end of a byte
/// XOR.
#[inline]
fn matches_left(x: u8) -> usize {
    if x == 0 { 4 } else { x.trailing_zeros() as usize / 2 }
}

/// `s_ExactMatchExtendRight`: matching bases at the high (left) end.
#[inline]
fn matches_right(x: u8) -> usize {
    if x == 0 { 4 } else { x.leading_zeros() as usize / 2 }
}

/// The context holding `q_off`, and the compressed query's frame for it.
fn context_of<'q>(q: &'q Query, cq: &CompressedQuery, q_off: usize) -> (&'q Context, (isize, isize)) {
    let k = q.context_at(q_off);
    (&q.contexts[k], cq.frame(k))
}

/// `s_BlastSmallNaExtendAlignedOneByte`: the hit starts on a byte boundary in
/// the subject; look one byte left and, if still short, one byte right.
#[inline]
pub fn extend_small_one_byte(q: &Query, cq: &CompressedQuery, packed: &[u8], s_len: usize,
                         q_off: usize, s_off: usize, p: &SeedParams) -> Option<(usize, usize)> {
    let ext_to = p.word_size - p.lut;
    let (c, f) = context_of(q, cq, q_off);
    let (q_start, q_range) = (c.start, c.start + c.len);
    let mut left = 0;
    if s_off > 0 && q_off as isize > f.0 {
        let x = cq.byte(f, q_off as isize - 4) ^ s_byte(packed, s_off / 4 - 1);
        left = matches_left(x).min(ext_to).min(q_off - q_start);
    }
    // BLAST skips the right check when the word ends at the query's end
    if left < ext_to && ((q_off + p.lut) as isize) < f.0 + f.1 {
        let x = cq.byte(f, (q_off + p.lut) as isize) ^ s_byte(packed, (s_off + p.lut) / 4);
        let right = matches_right(x).min(s_len - (s_off + p.lut)).min(q_range - (q_off + p.lut));
        if left + right < ext_to {
            return None;
        }
    }
    Some((q_off - left, s_off - left))
}

/// `s_BlastSmallNaExtend`: from the first 4-aligned subject offset right of
/// the hit's start, count exact matches left (at most `word_size - lut`
/// past the hit, and not before the subject or the context start) and right
/// (not past the subject or the context end); they must total the word size.
#[inline]
pub fn extend_small(q: &Query, cq: &CompressedQuery, packed: &[u8], s_len: usize,
                q_off: usize, s_off: usize, p: &SeedParams) -> Option<(usize, usize)> {
    let (c, f) = context_of(q, cq, q_off);
    let (q_start, q_range) = (c.start, c.start + c.len);
    let rsdl = 4 - s_off % 4;
    let (s0, q0) = (s_off + rsdl, q_off + rsdl);
    let max_left = (p.word_size - p.lut).min(s_off).min(q_off - q_start) + rsdl;
    let mut left = 0;
    while left < max_left && cq.base(f, (q0 - 1 - left) as isize) == base_at(packed, s0 - 1 - left) {
        left += 1;
    }
    let max_right = (p.word_size - left).min(s_len - s0).min(q_range - q0);
    let mut right = 0;
    while right < max_right && cq.base(f, (q0 + right) as isize) == base_at(packed, s0 + right) {
        right += 1;
    }
    (left + right >= p.word_size).then(|| (q0 - left, s0 - left))
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The precomputed compressed bytes equal the per-base fold at every
    /// position (outside the buffer and across frame edges included), in
    /// the batch's frame and each query's own.
    #[test]
    fn compressed_bytes_match_fold() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut next = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        for _ in 0..300 {
            let nq = 1 + next(4) as usize;
            let seqs: Vec<Vec<u8>> = (0..nq)
                .map(|_| (0..1 + next(60)).map(|_| if next(15) == 0 { 4 + next(11) as u8 } else { next(4) as u8 }).collect())
                .collect();
            let q = Query::from_seqs(&seqs);
            for cq in [CompressedQuery::new(&q), CompressedQuery::per_query(&q)] {
                for ctx in 0..q.contexts.len() {
                    let f = cq.frame(ctx);
                    for p in -6..q.blast_len() as isize + 6 {
                        assert_eq!(cq.byte(f, p), cq.byte_slow(f, p), "ctx {ctx} p {p}");
                    }
                }
            }
        }
    }

    /// The small-table extenders on a setup of several queries with a
    /// per-query compressed query give, at every word match, what they give
    /// on each query alone (shifted), with words at both ends of every
    /// context; BLAST's batch reading (`CompressedQuery::new`) differs
    /// there.
    #[test]
    fn small_extenders_per_query_as_alone() {
        let mut x = 0x243f6a8885a308d3u64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut differs_in_batch = 0;
        for round in 0..30 {
            let n = 3 + (rnd() % 4) as usize;
            let seqs: Vec<Vec<u8>> = (0..n).map(|_| (0..20 + rnd() % 60).map(|_| (rnd() % 4) as u8).collect()).collect();
            let (plus, minus) = [(true, true), (true, false), (false, true)][round % 3];
            let q = Query::from_seqs_strands(&seqs, plus, minus);
            // subject: every context's bases, each copy with random
            // flanks and a mutation or two
            let mut sb: Vec<u8> = Vec::new();
            for c in &q.contexts {
                for _ in 0..1 + rnd() % 3 {
                    sb.push((rnd() % 4) as u8);
                }
                for k in 0..c.len {
                    let b = q.buf[c.start + 1 + k];
                    sb.push(if rnd() % 12 == 0 { (rnd() % 4) as u8 } else { b });
                }
                sb.extend((0..rnd() % 5).map(|_| (rnd() % 4) as u8));
            }
            let packed: Vec<u8> = sb.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
            for (ws, lut) in [(11usize, 8usize), (12, 8), (10, 7), (9, 8)] {
                let step = ws - lut + 1;
                let p = SeedParams { table: LutType::SmallNa, extender: Extender::Small, word_size: ws, lut, step };
                let (cq, cq_batch) = (CompressedQuery::per_query(&q), CompressedQuery::new(&q));
                for k in 0..n {
                    let alone = Query::from_seqs_strands(&seqs[k..k + 1], plus, minus);
                    let acq = CompressedQuery::new(&alone);
                    let (base, _) = q.query_frame(2 * k);
                    for ci in 0..2 {
                        let c = &q.contexts[2 * k + ci];
                        for qo in c.start..(c.start + c.len).saturating_sub(lut - 1) {
                            for so in 0..sb.len().saturating_sub(lut - 1) {
                                if (0..lut).any(|i| q.buf[qo + 1 + i] != sb[so + i]) {
                                    continue;
                                }
                                let aq = qo - base as usize;
                                let one = lut % 4 == 0 && step % 4 == 0 && so % 4 == 0;
                                let (got, batch, want) = if one {
                                    (extend_small_one_byte(&q, &cq, &packed, sb.len(), qo, so, &p),
                                     extend_small_one_byte(&q, &cq_batch, &packed, sb.len(), qo, so, &p),
                                     extend_small_one_byte(&alone, &acq, &packed, sb.len(), aq, so, &p))
                                } else {
                                    (extend_small(&q, &cq, &packed, sb.len(), qo, so, &p),
                                     extend_small(&q, &cq_batch, &packed, sb.len(), qo, so, &p),
                                     extend_small(&alone, &acq, &packed, sb.len(), aq, so, &p))
                                };
                                let want = want.map(|(a, b)| (a + base as usize, b));
                                assert_eq!(got, want, "round {round} ws {ws} query {k} q_off {qo} s_off {so}");
                                differs_in_batch += (batch != want) as usize;
                            }
                        }
                    }
                }
            }
        }
        // the batch reading does differ somewhere (the test sees the case)
        assert!(differs_in_batch > 0);
    }

    /// `PackedQuery::extend` agrees with `extend_exact` at every hit
    /// position, for word sizes whose extension is word-wise and beyond,
    /// with ambiguity codes, sentinels and both buffer ends in play.
    #[test]
    fn packed_extend_matches_exact() {
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for &(ws, lut) in &[(28usize, 12usize), (28, 11), (16, 11), (20, 12), (12, 10), (11, 10), (40, 11), (64, 12)] {
            // low-entropy sequences so long matches are common
            let seqs: Vec<Vec<u8>> = (0..3)
                .map(|_| (0..400).map(|_| if rnd() % 97 == 0 { 14 } else { (rnd() % 2) as u8 }).collect())
                .collect();
            let q = Query::from_seqs(&seqs);
            let pq = PackedQuery::new(&q);
            // the subject: the query's bases (q_off k at k) with mutations
            let slen = q.buf.len() - 2;
            let subj: Vec<u8> = (0..slen).map(|k| if rnd() % 50 == 0 { (rnd() % 4) as u8 } else { q.buf[k + 1] & 3 }).collect();
            let mut packed = vec![0u8; slen.div_ceil(4)];
            for (i, &c) in subj.iter().enumerate() {
                packed[i / 4] |= c << (6 - 2 * (i % 4));
            }
            let p = SeedParams { table: LutType::Mb, extender: Extender::Exact, word_size: ws, lut, step: 1 };
            let qlen = q.buf.len() - 2;
            let mut found = 0;
            for _ in 0..20000 {
                let q_off = rnd() as usize % (qlen - lut);
                let s_off = if rnd() % 4 == 0 { rnd() as usize % (slen - lut) } else { q_off };
                let s_len = slen - rnd() as usize % 40;
                if s_off + lut > s_len {
                    continue;
                }
                let a = extend_exact(&q, &packed, s_len, q_off, s_off, &p);
                found += a.is_some() as usize;
                assert_eq!(pq.extend(&q, &packed, s_len, q_off, s_off, &p), a, "ws {ws} lut {lut} q {q_off} s {s_off}");
            }
            assert!(found > 1000, "ws {ws}: {found}");
        }
    }
}
