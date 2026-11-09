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

use crate::blastdb::{NuclDb, base_at};
use crate::query::{AMBIGUOUS, Context, Query};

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

/// Library side: every position of every sequence, keyed by the 16 bases
/// starting there (zero-padded past the end), in blocks of whole
/// sequences, each block sorted by key. Seeding one block at a time keeps
/// a search's seed hits to one block's worth; blocks come in OID order, so
/// block by block is BLAST's subject order.
pub struct LibIndex {
    /// `key << 32 | global position`
    entries: Vec<u64>,
    /// global position of each sequence's first base, plus the total
    starts: Vec<u64>,
    blocks: Vec<Block>,
}

/// A run of whole sequences and their index entries.
#[derive(Clone, Debug)]
pub struct Block {
    pub oids: std::ops::Range<usize>,
    entries: std::ops::Range<usize>,
}

pub const INDEX_K: usize = 16;

/// Blocks: about this many per library, but none under `MIN_BLOCK_BASES`
/// (each block's seeding walks all of the query's words once).
const TARGET_BLOCKS: u64 = 64;
const MIN_BLOCK_BASES: u64 = 256 * 1024;

impl LibIndex {
    pub fn build(db: &NuclDb) -> Self {
        let mut starts = Vec::with_capacity(db.num_seqs() + 1);
        let mut total = 0u64;
        for oid in 0..db.num_seqs() {
            starts.push(total);
            total += db.len(oid) as u64;
        }
        starts.push(total);
        assert!(total < 1 << 32, "library over 4 Gbp");
        let block_bases = (total / TARGET_BLOCKS).max(MIN_BLOCK_BASES);

        let mut entries = Vec::with_capacity(total as usize);
        let mut blocks = Vec::new();
        let (mut first_oid, mut first_entry) = (0, 0);
        for oid in 0..db.num_seqs() {
            let (packed, len) = (db.packed(oid), db.len(oid));
            let mut key = 0u32;
            // prime with the first 15 bases, then emit one key per position
            for p in 0..len + INDEX_K - 1 {
                let b = if p < len { base_at(packed, p) as u32 } else { 0 };
                key = (key << 2) | b;
                if p + 1 >= INDEX_K {
                    let pos = p + 1 - INDEX_K;
                    entries.push((key as u64) << 32 | (starts[oid] + pos as u64));
                }
            }
            if starts[oid + 1] - starts[first_oid] >= block_bases || oid + 1 == db.num_seqs() {
                entries[first_entry..].sort_unstable();
                blocks.push(Block { oids: first_oid..oid + 1, entries: first_entry..entries.len() });
                (first_oid, first_entry) = (oid + 1, entries.len());
            }
        }
        LibIndex { entries, starts, blocks }
    }

    pub fn blocks(&self) -> &[Block] {
        &self.blocks
    }

    fn locate(&self, gpos: u64) -> (usize, usize) {
        let oid = self.starts.partition_point(|&s| s <= gpos) - 1;
        (oid, (gpos - self.starts[oid]) as usize)
    }
}

/// One word hit handed to the diagonal logic.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hit {
    pub oid: u32,
    pub q_off: u32,
    pub s_off: u32,
}

#[derive(Debug)]
pub struct SeedParams {
    pub table: LutType,
    pub extender: Extender,
    pub word_size: usize,
    pub lut: usize,
    pub step: usize,
}

impl SeedParams {
    /// The lookup table and word extension BLAST would use for this query
    /// batch (`LookupTableWrapInit`, `BlastChooseNaExtend`).
    pub fn for_query(q: &Query, word_size: usize) -> Self {
        // EstimateNumTableEntries: sum of (right - left) over lookup segments
        let entries: usize = q.contexts.iter().map(|c| c.len.saturating_sub(1)).sum();
        let max_q_off = q.contexts.iter().map(|c| c.start + c.len - 1).max().unwrap_or(0);
        let (mut table, lut) = choose_lookup(word_size, entries, max_q_off);
        // the small table stores overflow offsets as Int2; when a chain
        // layout would need 32768 or more cells, BLAST falls back to the
        // standard table (s_BlastSmallNaLookupFinalize)
        if table == LutType::SmallNa && small_overflow_cells(q, word_size, lut) >= 32768 {
            table = LutType::Na;
        }
        let step = word_size - lut + 1;
        let extender = if lut == word_size {
            Extender::Direct
        } else if table != LutType::SmallNa {
            Extender::Exact
        } else if lut % 4 == 0 && step % 4 == 0 && word_size - lut <= 4 {
            Extender::SmallOneByte
        } else {
            Extender::Small
        };
        SeedParams { table, extender, word_size, lut, step }
    }
}

/// Overflow cells the small table would need: 2, plus (hits + 1) for every
/// word with more than one query offset.
fn small_overflow_cells(q: &Query, word_size: usize, lut: usize) -> usize {
    let w = query_words(q, word_size, lut);
    let mut cells = 2;
    let mut i = 0;
    while i < w.len() {
        let n = w[i..].partition_point(|&x| x >> 32 == w[i] >> 32);
        if n > 1 {
            cells += n + 1;
        }
        i += n;
    }
    cells
}

/// Every `lut`-long, unambiguous query word: `code << 32 | q_off`, sorted.
fn query_words(q: &Query, word_size: usize, lut: usize) -> Vec<u64> {
    let mask = (1u64 << (2 * lut)) - 1;
    let mut out = Vec::new();
    for c in &q.contexts {
        if c.len < word_size {
            continue;
        }
        let (mut code, mut run) = (0u64, 0usize);
        for i in 0..c.len {
            let b = q.at(c.start + i);
            if b & AMBIGUOUS != 0 {
                run = 0;
                continue;
            }
            code = ((code << 2) | b as u64) & mask;
            run += 1;
            if run >= lut {
                out.push(code << 32 | (c.start + i + 1 - lut) as u64);
            }
        }
    }
    out.sort_unstable();
    out
}

/// BLAST's hits for one query batch against the library, in BLAST's order.
pub fn find_hits(db: &NuclDb, idx: &LibIndex, q: &Query, p: &SeedParams) -> Vec<Hit> {
    let words = QueryWords::new(q, p);
    let mut hits = Vec::new();
    let mut scratch = Vec::new();
    for b in idx.blocks() {
        find_hits_block(db, idx, q, p, &words, b, &mut scratch, &mut hits);
    }
    hits
}

/// A query batch's lookup words, made once per batch.
pub struct QueryWords(Vec<u64>);

impl QueryWords {
    pub fn new(q: &Query, p: &SeedParams) -> Self {
        QueryWords(query_words(q, p.word_size, p.lut))
    }
}

/// BLAST's hits in one block of the library, in BLAST's order, appended to
/// `hits`; `scratch` is reusable memory.
#[allow(clippy::too_many_arguments)]
pub fn find_hits_block(db: &NuclDb, idx: &LibIndex, q: &Query, p: &SeedParams, words: &QueryWords, block: &Block,
                       scratch: &mut Vec<(u32, u32, u32, Hit)>, hits: &mut Vec<Hit>) {
    let qw = &words.0;
    let shift = 32 + 2 * (INDEX_K - p.lut);
    let cq = CompressedQuery::new(q);

    // (oid, scan position, query lookup offset) of each accepted hit, plus
    // the reported offsets; sorted into BLAST's order at the end
    scratch.clear();
    let (mut i, mut j) = (0, 0);
    let lib = &idx.entries[block.entries.clone()];
    while i < qw.len() && j < lib.len() {
        let (qk, lk) = (qw[i] >> 32, lib[j] >> shift);
        if qk < lk {
            i += 1;
            continue;
        }
        if lk < qk {
            j += 1;
            continue;
        }
        let i_end = i + qw[i..].partition_point(|&w| w >> 32 == qk);
        let j_end = j + lib[j..].partition_point(|&e| e >> shift == lk);
        for &e in &lib[j..j_end] {
            let (oid, s) = idx.locate(e & 0xffff_ffff);
            let len = db.len(oid);
            if s % p.step != 0 || s + p.lut > len {
                continue;
            }
            let packed = db.packed(oid);
            for &w in &qw[i..i_end] {
                let qo = (w & 0xffff_ffff) as usize;
                let word = match p.extender {
                    Extender::Direct => Some((qo, s)),
                    Extender::Exact => extend_exact(q, packed, len, qo, s, p),
                    Extender::SmallOneByte => extend_small_one_byte(q, &cq, packed, len, qo, s, p),
                    Extender::Small => extend_small(q, &cq, packed, len, qo, s, p),
                };
                if let Some((qw_off, sw_off)) = word {
                    scratch.push((
                        oid as u32,
                        s as u32,
                        qo as u32,
                        Hit { oid: oid as u32, q_off: qw_off as u32, s_off: sw_off as u32 },
                    ));
                }
            }
        }
        i = i_end;
        j = j_end;
    }
    if p.table == LutType::Mb {
        scratch.sort_unstable_by(|a, b| (a.0, a.1, b.2).cmp(&(b.0, b.1, a.2)));
    } else {
        scratch.sort_unstable_by_key(|h| (h.0, h.1, h.2));
    }
    hits.extend(scratch.iter().map(|h| h.3));
}

/// `s_BlastNaExtend`: from a `lut`-long exact match at (q_off, s_off), find
/// `word_size - lut` more exact matches against the blastna query (whose
/// sentinels and ambiguity codes never match), left first. Returns the
/// word's start.
#[inline]
pub(crate) fn extend_exact(q: &Query, packed: &[u8], s_len: usize, q_off: usize, s_off: usize, p: &SeedParams) -> Option<(usize, usize)> {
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

/// The query as `BlastCompressBlastnaSequence` sees it: each blastna code
/// masked to two bits (so N, code 14, reads as G), and 0 outside the buffer.
pub(crate) struct CompressedQuery<'a> {
    buf: &'a [u8],
    len: isize,
}

impl<'a> CompressedQuery<'a> {
    pub(crate) fn new(q: &'a Query) -> Self {
        CompressedQuery { buf: &q.buf, len: q.blast_len() as isize }
    }
    #[inline]
    fn base(&self, p: isize) -> u8 {
        if p < 0 || p >= self.len { 0 } else { self.buf[p as usize + 1] & 3 }
    }
    /// `compressed_nuc_seq[p]`: bases p..p+4, base p in the high bits
    #[inline]
    fn byte(&self, p: isize) -> u8 {
        (0..4).fold(0, |b, k| b << 2 | self.base(p + k))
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

fn context_of(q: &Query, q_off: usize) -> &Context {
    &q.contexts[q.contexts.partition_point(|c| c.start <= q_off) - 1]
}

/// `s_BlastSmallNaExtendAlignedOneByte`: the hit starts on a byte boundary in
/// the subject; look one byte left and, if still short, one byte right.
#[inline]
pub(crate) fn extend_small_one_byte(q: &Query, cq: &CompressedQuery, packed: &[u8], s_len: usize,
                         q_off: usize, s_off: usize, p: &SeedParams) -> Option<(usize, usize)> {
    let ext_to = p.word_size - p.lut;
    let c = context_of(q, q_off);
    let (q_start, q_range) = (c.start, c.start + c.len);
    let mut left = 0;
    if s_off > 0 && q_off > 0 {
        let x = cq.byte(q_off as isize - 4) ^ s_byte(packed, s_off / 4 - 1);
        left = matches_left(x).min(ext_to).min(q_off - q_start);
    }
    // BLAST skips the right check when the word ends at the query's end
    if left < ext_to && q_off + p.lut < cq.len as usize {
        let x = cq.byte((q_off + p.lut) as isize) ^ s_byte(packed, (s_off + p.lut) / 4);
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
pub(crate) fn extend_small(q: &Query, cq: &CompressedQuery, packed: &[u8], s_len: usize,
                q_off: usize, s_off: usize, p: &SeedParams) -> Option<(usize, usize)> {
    let c = context_of(q, q_off);
    let (q_start, q_range) = (c.start, c.start + c.len);
    let rsdl = 4 - s_off % 4;
    let (s0, q0) = (s_off + rsdl, q_off + rsdl);
    let max_left = (p.word_size - p.lut).min(s_off).min(q_off - q_start) + rsdl;
    let mut left = 0;
    while left < max_left && cq.base((q0 - 1 - left) as isize) == base_at(packed, s0 - 1 - left) {
        left += 1;
    }
    let max_right = (p.word_size - left).min(s_len - s0).min(q_range - q0);
    let mut right = 0;
    while right < max_right && cq.base((q0 + right) as isize) == base_at(packed, s0 + right) {
        right += 1;
    }
    (left + right >= p.word_size).then(|| (q0 - left, s0 - left))
}
