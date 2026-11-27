//! Lookup table choice and word extension for contiguous blastn, following
//! BLAST 2.17 (lookup_wrap.c, blast_nalookup.c, blast_nascan.c,
//! na_ungapped.c).
//!
//! BLAST builds one of three query lookup tables. Each holds every `lut`-long
//! word with no ambiguous base, and the subject is scanned every
//! `word_size - lut + 1` positions. When `lut < word_size` a hit must extend
//! to a full exact word (see `Extender`). The tables differ in how words are
//! extended and in hit order at one position: megablast gives decreasing
//! query offsets, the small and standard tables increasing ones.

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
    /// `lut == word_size`, no extension (`s_BlastNaExtendDirect`).
    Direct,
    /// Megablast and standard tables (`s_BlastNaExtend`; the aligned variant
    /// gives the same result).
    Exact,
    /// Small table with byte-aligned lut and step and at most 4 bases to add
    /// (`s_BlastSmallNaExtendAlignedOneByte`).
    SmallOneByte,
    /// Other small-table cases (`s_BlastSmallNaExtend`).
    Small,
}

/// `BlastChooseNaLookupTable` for contiguous blastn. Returns (type, lut).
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

/// `s_BlastNaExtend`: extends a `lut` match to `word_size`, left first.
/// Sentinels and ambiguity codes never match. Returns the word's start.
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

/// Bases checkable from one u64 read at any alignment.
const WORD_BASES: usize = 29;

/// Packed bases from `start`, first base in the top bits. Only the top
/// 2 * WORD_BASES bits are valid. Bytes past the end read as 0.
#[inline(always)]
fn bases_at(p: &[u8], start: usize) -> u64 {
    let i = start / 4;
    let x = match p.get(i..i + 8) {
        Some(b) => u64::from_be_bytes(b.try_into().unwrap()),
        None => (0..8).fold(0u64, |x, k| x << 8 | p.get(i + k).copied().unwrap_or(0) as u64),
    };
    x << (2 * (start % 4))
}

/// Query packed 2 bits per base, plus a bitmap of positions that never
/// match (sentinels and ambiguity codes). Lets `extend` compare a whole
/// side with one XOR instead of a loop over bases.
pub struct PackedQuery {
    packed: Vec<u8>,
    never: Vec<u64>,
}

impl PackedQuery {
    pub fn new(q: &Query) -> Self {
        Self::new_in(q, &mut crate::seq::keep::Keep::default())
    }

    /// Like `new`, reusing buffers from `keep`.
    pub fn new_in(q: &Query, keep: &mut crate::seq::keep::Keep) -> Self {
        let n = q.buf.len();
        // 8 bytes and one word of slack keep every read in bounds
        let mut packed = keep.take(n.div_ceil(4) + 8, crate::seed::sparse::huge_vec::<u8>);
        packed.resize(n.div_ceil(4) + 8, 0);
        let mut never = keep.take(n.div_ceil(64) + 1, crate::seed::sparse::huge_vec::<u64>);
        never.resize(n.div_ceil(64) + 1, 0);
        // never-matching codes pack as 0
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

    /// Never-match bits for indexes `start..start + n`, n <= 64.
    #[inline(always)]
    fn never_bits(&self, start: usize, n: usize) -> u64 {
        let (w, o) = (start / 64, start % 64);
        let lo = self.never[w] >> o;
        let hi = if o == 0 { 0 } else { self.never.get(w + 1).copied().unwrap_or(0) << (64 - o) };
        (lo | hi) & (u64::MAX >> (64 - n))
    }

    /// Prefetches what `extend` will read for a hit at `q_off`.
    #[inline(always)]
    pub fn prefetch(&self, q_off: usize, p: &SeedParams) {
        use crate::seed::sparse::prefetch;
        let ext_to = p.word_size - p.lut;
        let (l, r) = ((q_off + 1).wrapping_sub(ext_to), q_off + p.lut + 1);
        prefetch(self.packed.as_ptr().wrapping_add(l / 4));
        prefetch(self.packed.as_ptr().wrapping_add(r / 4));
        prefetch(self.never.as_ptr().wrapping_add(l / 64));
    }

    /// Word-wise `extend_exact`, same result.
    #[inline(always)]
    pub fn extend(&self, q: &Query, packed: &[u8], s_len: usize, q_off: usize, s_off: usize, p: &SeedParams)
                  -> Option<(usize, usize)> {
        let ext_to = p.word_size - p.lut;
        if ext_to == 0 {
            return Some((q_off, s_off));
        }
        // fall back to the base loop near either start or for long extensions
        if ext_to > WORD_BASES || s_off < ext_to || q_off + 1 < ext_to {
            return extend_exact(q, packed, s_len, q_off, s_off, p);
        }
        let n = ext_to;
        let ql = q_off + 1 - n;
        let x = (bases_at(packed, s_off - n) ^ bases_at(&self.packed, ql)) >> (64 - 2 * n);
        let mut left = if x == 0 { n } else { x.trailing_zeros() as usize / 2 };
        let bad = self.never_bits(ql, n);
        if bad != 0 {
            // the rightmost never-match position caps the run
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

/// The query as `BlastCompressBlastnaSequence` sees it: codes masked to two
/// bits (so N reads as G) and 0 outside the buffer.
///
/// BLAST's small-table extenders read past a context's ends into sentinels
/// and neighbouring queries, so a query's seeds depend on its batch
/// neighbours. With `per_query` (our default) each query is read in its own
/// frame, as if searched alone.
pub struct CompressedQuery<'a> {
    q: &'a Query,
    len: isize,
    per_query: bool,
    /// Precomputed `compressed_nuc_seq`, one byte per query position. Built
    /// lazily because only the small-table extenders use it.
    bytes: std::sync::OnceLock<Vec<u8>>,
}

impl<'a> CompressedQuery<'a> {
    pub fn new(q: &'a Query) -> Self {
        CompressedQuery { q, len: q.blast_len() as isize, per_query: false, bytes: std::sync::OnceLock::new() }
    }

    #[cold]
    fn build_bytes(q: &Query) -> Vec<u8> {
        let len = q.blast_len();
        (0..len)
            .map(|p| if p + 4 <= len { (0..4).fold(0u8, |b, k| b << 2 | (q.buf[p + k + 1] & 3)) } else { 0 })
            .collect()
    }

    /// Reads each query in its own frame, as if searched alone.
    pub fn per_query(q: &'a Query) -> Self {
        CompressedQuery { per_query: true, ..Self::new(q) }
    }

    /// (first offset, length) of the buffer the extenders see for `ctx`.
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
    /// `compressed_nuc_seq[p]`: bases p..p+4, base p highest.
    #[inline]
    fn byte(&self, f: (isize, isize), p: isize) -> u8 {
        if p >= f.0 && p + 4 <= f.0 + f.1 && p + 4 <= self.len {
            return self.bytes.get_or_init(|| Self::build_bytes(self.q))[p as usize];
        }
        self.byte_slow(f, p)
    }
    /// Base-by-base `byte`, used at frame edges.
    #[inline]
    fn byte_slow(&self, f: (isize, isize), p: isize) -> u8 {
        (0..4).fold(0, |b, k| b << 2 | self.base(f, p + k))
    }
}

/// Subject byte `i`; anything past the end reads as 0.
#[inline]
fn s_byte(packed: &[u8], i: usize) -> u8 {
    packed.get(i).copied().unwrap_or(0)
}

/// `s_ExactMatchExtendLeft`: matching bases at the low end of a byte XOR.
#[inline]
fn matches_left(x: u8) -> usize {
    if x == 0 { 4 } else { x.trailing_zeros() as usize / 2 }
}

/// `s_ExactMatchExtendRight`: matching bases at the high end.
#[inline]
fn matches_right(x: u8) -> usize {
    if x == 0 { 4 } else { x.leading_zeros() as usize / 2 }
}

fn context_of<'q>(q: &'q Query, cq: &CompressedQuery, q_off: usize) -> (&'q Context, (isize, isize)) {
    let k = q.context_at(q_off);
    (&q.contexts[k], cq.frame(k))
}

/// `s_BlastSmallNaExtendAlignedOneByte`: checks one byte left, then one byte
/// right if still short.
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

/// `s_BlastSmallNaExtend`: counts matches left and right of the next
/// 4-aligned subject offset; together they must reach the word size.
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

    /// Precomputed bytes match the per-base fold everywhere, in both frame
    /// modes.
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

    /// With per-query frames the small-table extenders give the same result
    /// as each query searched alone. BLAST's batch frame does not.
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
            // subject: each context with random flanks and a few mutations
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
        // make sure the test hits a case where the batch frame differs
        assert!(differs_in_batch > 0);
    }

    /// `PackedQuery::extend` agrees with `extend_exact`.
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
            // subject: the query's bases with mutations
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
