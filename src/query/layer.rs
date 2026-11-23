//! The query layer (docs/spec/query_layer.md, M2): `-query` records as blastn
//! reads them, and a batch of them as the engine sees it: the blastna
//! buffer with its contexts (`-strand`, empty and `-query_loc` ranges), the
//! per-query masks (every `-mask-algo` masker and lower case, restricted to
//! the range), the lookup segments, and hard masking with the unmasked
//! copy (`-soft_masking false`).
//!
//! Batching is `batch.rs` (BLAST's mixer chain); splitting long queries is
//! `plan_chunks` / `build_chunk` here, with per-chunk masks.

use std::ops::Range;

use crate::query::Strand;
use crate::query::mask::MaskConfig;
use crate::query::{BLASTNA_COMPLEMENT, Query, encode};
use crate::{seq::fasta, db::subjects};

/// One `-query` record.
#[derive(Clone, Debug)]
pub struct QueryRecord {
    /// 1-based record number over every record, empty and dropped ones too
    /// (`Query_<n>`)
    pub n: usize,
    /// the defline after `>`
    pub title: Vec<u8>,
    /// upper-case IUPAC, the whole record
    pub residues: Vec<u8>,
    /// lower-case runs, inclusive, whole-record coordinates
    pub lcase: Vec<(u32, u32)>,
    /// the part the engine searches (`-query_loc`, else everything); `None`
    /// when `-query_loc` starts past the end (BLAST drops the record
    /// silently, its number used up)
    pub range: Option<Range<usize>>,
}

impl QueryRecord {
    /// The reported id without `-parse_deflines`: the title's first token,
    /// or `Query_<n>` for an empty title.
    pub fn id(&self) -> String {
        match self.title.split(|c| c.is_ascii_whitespace()).find(|t| !t.is_empty()) {
            Some(t) => String::from_utf8_lossy(t).into_owned(),
            None => format!("Query_{}", self.n),
        }
    }

    /// The searched length (0 for an empty record or range).
    pub fn len(&self) -> usize {
        self.range.as_ref().map_or(0, |r| r.len())
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }
}

/// `-query_loc` on one record of `len` bases (docs/spec/query_layer.md §1):
/// `to` clipped to the end; `from == len` gives an empty range; `from >
/// len` drops the record.
pub fn cut(len: usize, loc: Option<crate::query::Range>) -> Option<Range<usize>> {
    let Some(l) = loc else { return Some(0..len) };
    let from = l.from as usize;
    if from > len {
        return None;
    }
    if from == len {
        return Some(from..from);
    }
    Some(from..(l.to as usize).min(len - 1) + 1)
}

/// Reads `-query` (`-` = standard input) with NCBI's nucleotide FASTA rules
/// (the reader `-subject` uses) and applies `-query_loc`.
pub fn read(path: &str, loc: Option<crate::query::Range>) -> Result<(Vec<QueryRecord>, subjects::ReadReport), String> {
    let raw = if path == "-" {
        use std::io::Read;
        let mut b = Vec::new();
        std::io::stdin().read_to_end(&mut b).map_err(|e| e.to_string())?;
        fasta::read_bytes(&b)?
    } else {
        fasta::read_file(std::path::Path::new(path))?
    };
    records(&raw, loc)
}

/// [`read`] on FASTA text already in memory.
pub fn read_bytes(text: &[u8], loc: Option<crate::query::Range>) -> Result<(Vec<QueryRecord>, subjects::ReadReport), String> {
    records(&fasta::read_bytes(text)?, loc)
}

/// RMBlast's rmblastn query reader: every non-white-space character of a
/// sequence line is a residue, `U` read as `T` and anything outside the
/// IUPAC codes as `N` (`x`, `*`, digits, `-`: verified against rmblastn
/// 2.17.1), unlike blastn's FASTA reader, which drops invalid residues.
/// Lower case is kept as the record's lower-case runs.
pub fn read_bytes_rmblast(text: &[u8], loc: Option<crate::query::Range>) -> Vec<QueryRecord> {
    let mut out: Vec<QueryRecord> = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if let Some(t) = line.strip_prefix(b">") {
            out.push(QueryRecord { n: out.len() + 1, title: t.to_vec(), residues: Vec::new(), lcase: Vec::new(),
                                   range: None });
            continue;
        }
        let Some(r) = out.last_mut() else { continue };
        rmblast_line(r, line);
    }
    for r in &mut out {
        r.range = cut(r.residues.len(), loc);
    }
    out
}

/// One sequence line of [`read_bytes_rmblast`]'s record `r`.
pub(crate) fn rmblast_line(r: &mut QueryRecord, line: &[u8]) {
    for &c in line.iter().filter(|c| !c.is_ascii_whitespace()) {
        let at = r.residues.len() as u32;
        if c.is_ascii_lowercase() {
            match r.lcase.last_mut() {
                Some(m) if m.1 + 1 == at => m.1 = at,
                _ => r.lcase.push((at, at)),
            }
        }
        let u = match c.to_ascii_uppercase() {
            b'U' => b'T',
            x if b"ACGTRYMKWSBDHVN".contains(&x) => x,
            _ => b'N',
        };
        r.residues.push(u);
    }
}

fn records(raw: &[fasta::RawRecord], loc: Option<crate::query::Range>)
           -> Result<(Vec<QueryRecord>, subjects::ReadReport), String> {
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(raw, &mut rep)?;
    let out = recs
        .into_iter()
        .enumerate()
        .map(|(i, r)| QueryRecord {
            n: i + 1,
            range: cut(r.residues.len(), loc),
            title: r.defline,
            residues: r.residues,
            lcase: r.masks,
        })
        .collect();
    Ok((out, rep))
}

/// What the engine needs from the command line to lay out a batch.
#[derive(Clone, Debug)]
pub struct LayerOptions {
    pub masking: MaskConfig,
    pub lcase_masking: bool,
    pub strand: Strand,
    /// `-soft_masking` (mask at hash); false = hard masking
    pub soft_masking: bool,
}

/// A batch as the engine sees it.
pub struct QueryBatch {
    /// the records' indexes (into the slice given to [`build`])
    pub records: Vec<usize>,
    /// blastna contexts of the searched ranges; hard-masked under
    /// `-soft_masking false`
    pub query: Query,
    /// the unmasked buffer when hard masking changed it
    /// (`sequence_start_nomask`: identities and positives only)
    pub nomask: Option<Vec<u8>>,
    /// per query: the masks in range coordinates, inclusive, sorted,
    /// disjoint (both strands, plus-strand coordinates)
    pub masks: Vec<Vec<(u32, u32)>>,
    /// `BLAST_ComplementMaskLocations` over the valid contexts
    pub segments: Vec<(i64, i64)>,
}

impl QueryBatch {
    /// Hand the big buffers (query, unmasked copy, segments) to `keep`.
    pub fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        self.query.recycle(keep);
        if let Some(v) = self.nomask {
            keep.give(v);
        }
        keep.give(self.segments);
    }
}

/// One query's masks (docs/spec/query_layer.md §3 steps 1–4): every selected
/// masker on the searched range, plus lower case with `-lcase_masking`,
/// merged, restricted to the range and shifted to it.
pub fn query_masks(rec: &QueryRecord, o: &LayerOptions) -> Result<Vec<(u32, u32)>, String> {
    let Some(r) = rec.range.clone().filter(|r| !r.is_empty()) else { return Ok(Vec::new()) };
    let lcase = o.lcase_masking.then_some(&rec.lcase[..]);
    let from = r.start as u32;
    let m = o.masking.final_masks(&rec.residues, r, o.strand == Strand::Minus, lcase)?;
    Ok(m.into_iter().map(|x| (x.start - from, x.end - 1 - from)).collect())
}

/// Lays out `recs` as one batch.
pub fn build(recs: &[&QueryRecord], o: &LayerOptions) -> Result<QueryBatch, String> {
    let stored: Vec<Vec<(u32, u32)>> = recs.iter().map(|r| stored_masks(r, o)).collect::<Result<_, _>>()?;
    build_masked(recs, &stored, o)
}

/// [`build`] with each record's [`stored_masks`] already computed (they are
/// computed once per record and shared with the chunk setups).
pub fn build_masked(recs: &[&QueryRecord], stored: &[Vec<(u32, u32)>], o: &LayerOptions) -> Result<QueryBatch, String> {
    build_masked_in(recs, stored, o, &mut crate::seq::keep::Keep::default())
}

/// [`build_masked`] in buffers from `keep` (the query buffer and its
/// unmasked copy); [`QueryBatch::recycle`] hands them back.
pub fn build_masked_in(recs: &[&QueryRecord], stored: &[Vec<(u32, u32)>], o: &LayerOptions,
                       keep: &mut crate::seq::keep::Keep) -> Result<QueryBatch, String> {
    let seqs: Vec<Vec<u8>> = recs
        .iter()
        .map(|r| match &r.range {
            Some(x) => r.residues[x.clone()].iter().map(|&c| encode(c)).collect(),
            None => Vec::new(),
        })
        .collect();
    let mut query = Query::from_seqs_strands_in(&seqs, o.strand != Strand::Minus, o.strand != Strand::Plus, keep);
    // query_masks: the stored masks shifted to the searched range
    let masks: Vec<Vec<(u32, u32)>> = recs
        .iter()
        .zip(stored)
        .map(|(r, m)| {
            let from = r.range.as_ref().map_or(0, |x| x.start as u32);
            m.iter().map(|&(a, b)| (a - from, b - from)).collect()
        })
        .collect();
    let segments = lookup_segments(&query, &masks);
    let mut nomask = None;
    if !o.soft_masking && masks.iter().any(|m| !m.is_empty()) {
        let mut v = keep.take(query.buf.len(), Vec::with_capacity);
        v.extend_from_slice(&query.buf);
        nomask = Some(v);
        hard_mask(&mut query, &masks);
    }
    Ok(QueryBatch { records: (0..recs.len()).collect(), query, nomask, masks, segments })
}

/// `EstimateNumTableEntries` over one record laid out alone (its lookup
/// segments from its [`stored_masks`]): (approx entries, max q_off), what
/// the table choice reads (`seed::choose_lookup`).
pub fn query_estimate(rec: &QueryRecord, stored: &[(u32, u32)], o: &LayerOptions) -> (usize, usize) {
    let len = rec.len();
    let from = rec.range.as_ref().map_or(0, |x| x.start as u32);
    let masks: Vec<(u32, u32)> = stored.iter().map(|&(a, b)| (a - from, b - from)).collect();
    // the contexts `Query::from_seqs_strands` lays out, without the bases
    let mut contexts = Vec::with_capacity(2);
    let mut at = 0usize;
    for on in [o.strand != Strand::Minus, o.strand != Strand::Plus] {
        if !on || len == 0 {
            contexts.push(crate::query::Context { start: at, len: 0 });
            continue;
        }
        contexts.push(crate::query::Context { start: at, len });
        at += len + 1;
    }
    let q = Query { buf: Vec::new(), contexts };
    crate::seed::scan::estimate(&lookup_segments(&q, &[masks]))
}

/// A record's searched bases outside its [`stored_masks`].
pub fn unmasked_len(rec: &QueryRecord, stored: &[(u32, u32)]) -> usize {
    let masked: usize = stored.iter().map(|&(a, b)| (b - a + 1) as usize).sum();
    rec.len().saturating_sub(masked)
}

/// `BlastSetUp_MaskQuery`: N (14) over every valid context's masked bases,
/// mirrored for the minus context.
fn hard_mask(q: &mut Query, masks: &[Vec<(u32, u32)>]) {
    const N: u8 = 14;
    for (ci, c) in q.contexts.iter().enumerate() {
        if c.len == 0 {
            continue;
        }
        for &(l, r) in &masks[ci / 2] {
            let (l, r) = (l as usize, r as usize);
            let (a, b) = if ci % 2 == 1 { (c.len - 1 - r, c.len - 1 - l) } else { (l, r) };
            for k in a..=b {
                q.buf[c.start + 1 + k] = N;
            }
        }
    }
}

// ---------------------------------------------------------------------------
// Query splitting (docs/spec/query_layer.md §5)

/// `SplitQuery_GetOverlapChunkSize`: `$OVERLAP_CHUNK_SIZE` or 100.
pub fn overlap_size() -> Result<i64, String> {
    match std::env::var("OVERLAP_CHUNK_SIZE") {
        Ok(v) if !v.trim().is_empty() => crate::seq::cmath::parse_decimal(&v)
            .and_then(|x| i32::try_from(x).ok())
            .map(|x| x as i64)
            .ok_or_else(|| format!("OVERLAP_CHUNK_SIZE: not an integer: {v:?}")),
        _ => Ok(100),
    }
}

/// One query's part of a chunk: the batch query index and its interval
/// within the searched range (inclusive).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct ChunkPart {
    pub query: usize,
    pub from: usize,
    pub to: usize,
}

/// One chunk: its bounds in the concatenated (one-strand) batch, half-open,
/// and the queries it holds.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chunk {
    pub bounds: (u64, u64),
    pub parts: Vec<ChunkPart>,
}

/// `CQuerySplitter`: the chunks of a batch whose searched lengths are
/// `lens`, or `None` when it isn't split (one chunk, or `-ungapped`:
/// SB-1082). `chunk_size` and `overlap` are `size_t`s in BLAST: negative
/// values wrap.
pub fn plan_chunks(lens: &[usize], chunk_size: i64, overlap: i64, gapped: bool) -> Option<Vec<Chunk>> {
    if !gapped {
        return None;
    }
    let t: u64 = lens.iter().map(|&l| l as u64).sum();
    let (c, o) = (chunk_size as u64, overlap as u64);
    // SplitQuery_CalculateNumChunks
    let n = if c > o { (t / (c - o)) as u32 } else { 0 };
    if n <= 1 {
        return None;
    }
    let n64 = n as u64;
    let mut cs = (t.wrapping_add((n64 - 1).wrapping_mul(o))) / n64;
    if n64 < cs.wrapping_sub(o) {
        cs += 1;
    }
    // x_ComputeChunkRanges
    let mut bounds = Vec::new();
    let mut start = 0u64;
    for k in 0..n {
        let mut end = start.wrapping_add(cs);
        if end >= t || k + 1 == n {
            end = t;
        }
        bounds.push((start, end));
        start = start.wrapping_add(cs.wrapping_sub(o));
        if start > t || end == t {
            break;
        }
    }
    // x_ComputeQueryRangesForChunks: query i occupies [Σ lens before, + len)
    let mut qstart = Vec::with_capacity(lens.len());
    let mut acc = 0u64;
    for &l in lens {
        qstart.push(acc);
        acc += l as u64;
    }
    let chunks = bounds
        .into_iter()
        .map(|(cf, ce)| {
            let parts = lens
                .iter()
                .enumerate()
                .filter(|&(i, &l)| l > 0 && qstart[i] < ce && cf < qstart[i] + l as u64)
                .map(|(i, &l)| {
                    let (qf, qe) = (qstart[i], qstart[i] + l as u64);
                    // s_SetSplitQuerySeqInterval
                    let from = cf.saturating_sub(qf) as usize;
                    let to = (if ce >= qe { qe - qf } else { ce - qf }) as usize - 1;
                    ChunkPart { query: i, from, to }
                })
                .collect();
            Chunk { bounds: (cf, ce), parts }
        })
        .collect();
    Some(chunks)
}

/// Per chunk, per chunk-local context (`2·part + strand`): the absolute
/// context in the full batch and the offset that maps the chunk context's
/// coordinates onto it, or `None` for a strand not searched
/// (`x_ComputeQueryContextsForChunks` with
/// `x_ComputeContextOffsets_NonTranslatedQueries`, split_query_cxx.cpp).
/// `lens`: the batch queries' searched lengths. The arithmetic is BLAST's
/// (`size_t`, the result cast to `int`):
/// - plus: `Σ_{c=k}^{SC+1} clen(c−1) − min(min(O, clen(c)), clen(c−1))`;
/// - minus: `L − Σ_{c=k}^{SC} clen(c) − min(min(O, clen(c)), clen(c−1))`,
///
/// with `SC` the first of the consecutive chunks holding the context before
/// `k`, `clen(c)` its length in chunk `c` (0 when absent).
pub fn chunk_contexts(chunks: &[Chunk], lens: &[usize], strand: Strand, overlap: i64)
                      -> Vec<Vec<Option<(i32, i32)>>> {
    let o = overlap as u64;
    // chunk -> query -> its part's length
    let clen = |c: isize, q: usize| -> u64 {
        if c < 0 {
            return 0;
        }
        chunks[c as usize].parts.iter().find(|p| p.query == q).map_or(0, |p| (p.to - p.from + 1) as u64)
    };
    let holds = |c: usize, q: usize| chunks[c].parts.iter().any(|p| p.query == q);
    chunks
        .iter()
        .enumerate()
        .map(|(k, ch)| {
            let mut v = Vec::with_capacity(2 * ch.parts.len());
            for p in &ch.parts {
                for j in 0..2 {
                    let searched = if j == 0 { strand != Strand::Minus } else { strand != Strand::Plus };
                    if !searched {
                        v.push(None);
                        continue;
                    }
                    let q = p.query;
                    let mut sc = k;
                    while sc > 0 && holds(sc - 1, q) {
                        sc -= 1;
                    }
                    let corr = if j == 0 {
                        let mut corr = 0u64;
                        for c in (sc + 1..=k).rev() {
                            let (prev, curr) = (clen(c as isize - 1, q), clen(c as isize, q));
                            let ov = o.min(curr);
                            corr = corr.wrapping_add(prev - ov.min(prev));
                        }
                        corr
                    } else {
                        let mut sub = 0u64;
                        for c in (sc..=k).rev() {
                            let (prev, curr) = (clen(c as isize - 1, q), clen(c as isize, q));
                            let ov = o.min(curr);
                            sub = sub.wrapping_add(curr - ov.min(prev));
                        }
                        (lens[q] as u64).wrapping_sub(sub)
                    };
                    v.push(Some((2 * q as i32 + j, corr as i32)));
                }
            }
            v
        })
        .collect()
}

/// The masks BLAST stores in the query vector after the full setup (DUST
/// and the other maskers, with lower case), full-record coordinates,
/// inclusive.
pub fn stored_masks(rec: &QueryRecord, o: &LayerOptions) -> Result<Vec<(u32, u32)>, String> {
    let Some(r) = rec.range.clone().filter(|r| !r.is_empty()) else { return Ok(Vec::new()) };
    let lcase = o.lcase_masking.then_some(&rec.lcase[..]);
    let m = o.masking.final_masks(&rec.residues, r, o.strand == Strand::Minus, lcase)?;
    Ok(m.into_iter().map(|x| (x.start, x.end - 1)).collect())
}

/// One chunk part's masks, chunk-local, inclusive, as the chunk's setup
/// sees them (docs/spec/query_layer.md §5 "Masks"):
/// 1. the stored full masks restricted to the chunk interval;
/// 2. BLAST's own maskers re-run on the chunk interval (DUST with a fresh
///    `CRandom`, and WindowMasker), unioned with (1) when DUST found
///    something; the other `-mask-algo` maskers keep their whole-query
///    masks (1). Not under a `-mask-combine` vote: a lone re-run masker
///    would bring back what the vote rejected, so every masker keeps its
///    whole-query vote (1);
/// 3. restricted to the chunk's Seq-loc and shifted (`BlastSeqLoc_
///    RestrictToInterval`), then `BlastSeqLocCombine`.
///
/// Under `-warts-and-all`, BLAST's restriction in step 1 exactly:
/// `TMaskedQueryRegions::RestrictToSeqInt` with the chunk interval
/// *without* the `-query_loc` offset (`s_SetSplitQuerySeqInterval(…, 0,
/// …)`; the masks are in full-record coordinates), its inclusive end read
/// as exclusive and the clipped exclusive end written back as inclusive (a
/// mask ending inside the chunk grows by one base), and WindowMasker's
/// replacement. By default: the proper intersection with the chunk's
/// Seq-loc, and the union.
pub fn chunk_masks(rec: &QueryRecord, stored: &[(u32, u32)], part: &ChunkPart, o: &LayerOptions)
                   -> Result<Vec<(u32, u32)>, String> {
    use crate::query::mask::{Algo, dust::dust_query, merge_abutting};
    let lf = rec.range.as_ref().map_or(0, |r| r.start);
    let (cf, ct) = (lf + part.from, lf + part.to); // the chunk Seq-loc, full coords, inclusive
    let warts = o.masking.warts_and_all;
    let minus = o.strand == Strand::Minus;
    // 1. restrict the stored masks
    let restricted: Vec<(u32, u32)> = if warts {
        let (a0, b0) = (part.from as i64, part.to as i64 - 1); // [from, to) of the range-relative interval
        stored
            .iter()
            .filter_map(|&(a, b)| {
                let (x, y) = ((a as i64).max(a0), (b as i64).min(b0));
                (x <= y).then_some((x as u32, (y + 1) as u32))
            })
            .collect()
    } else {
        stored
            .iter()
            .filter_map(|&(a, b)| {
                let (x, y) = ((a as usize).max(cf), (b as usize).min(ct));
                (x <= y).then_some((x as u32, y as u32))
            })
            .collect()
    };
    // 2. BLAST's maskers on the chunk interval (not under a vote)
    let mut list = restricted;
    let rerun = o.masking.min_votes <= 1;
    if rerun && o.masking.algos.contains(&Algo::Dust) {
        let d = dust_query(&o.masking.dust, &rec.residues, cf..ct + 1, minus);
        if !d.is_empty() {
            let mut all: Vec<Range<u32>> = list.iter().map(|&(a, b)| a..b + 1).collect();
            all.extend(d);
            list = merge_abutting(all).into_iter().map(|r| (r.start, r.end - 1)).collect();
        }
    }
    if rerun && o.masking.algos.contains(&Algo::WindowMasker) {
        let wm = o.masking.winmask.as_ref().ok_or("windowmasker needs a counts file")?;
        let w = wm.mask_query_blast(&rec.residues, cf..ct + 1, minus && warts);
        if warts {
            list = w.into_iter().map(|r| (r.start, r.end - 1)).collect();
        } else {
            let mut all: Vec<Range<u32>> = list.iter().map(|&(a, b)| a..b + 1).collect();
            all.extend(w);
            list = merge_abutting(all).into_iter().map(|r| (r.start, r.end - 1)).collect();
        }
    }
    // 3. BlastSeqLoc_RestrictToInterval(cf, ct), then BlastSeqLocCombine(0)
    let mut v: Vec<(i64, i64)> = if cf == 0 && ct == 0 {
        list.iter().map(|&(a, b)| (a as i64, b as i64)).collect()
    } else {
        list.iter()
            .map(|&(a, b)| (0i64.max(a as i64 - cf as i64), (b as i64).min(ct as i64) - cf as i64))
            .filter(|&(l, r)| l <= r)
            .collect()
    };
    v.sort_by_key(|&(l, _)| l);
    let mut out: Vec<(i64, i64)> = Vec::with_capacity(v.len());
    for (l, r) in v {
        match out.last_mut() {
            Some(t) if t.1 > l => t.1 = t.1.max(r),
            _ => out.push((l, r)),
        }
    }
    Ok(out.into_iter().map(|(l, r)| (l as u32, r as u32)).collect())
}

/// One chunk laid out as a batch (its own buffer, masks, segments, hard
/// masking).
pub fn build_chunk(recs: &[&QueryRecord], stored: &[Vec<(u32, u32)>], chunk: &Chunk, o: &LayerOptions)
                   -> Result<QueryBatch, String> {
    let seqs: Vec<Vec<u8>> = chunk
        .parts
        .iter()
        .map(|p| {
            let r = recs[p.query];
            let lf = r.range.as_ref().map_or(0, |x| x.start);
            r.residues[lf + p.from..=lf + p.to].iter().map(|&c| encode(c)).collect()
        })
        .collect();
    let mut query = Query::from_seqs_strands(&seqs, o.strand != Strand::Minus, o.strand != Strand::Plus);
    let masks: Vec<Vec<(u32, u32)>> = chunk
        .parts
        .iter()
        .map(|p| chunk_masks(recs[p.query], &stored[p.query], p, o))
        .collect::<Result<_, _>>()?;
    let segments = lookup_segments(&query, &masks);
    let mut nomask = None;
    if !o.soft_masking && masks.iter().any(|m| !m.is_empty()) {
        nomask = Some(query.buf.clone());
        hard_mask(&mut query, &masks);
    }
    Ok(QueryBatch { records: chunk.parts.iter().map(|p| p.query).collect(), query, nomask, masks, segments })
}

/// The reverse complement of a blastna slice (for tests and reports).
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| BLASTNA_COMPLEMENT[b as usize]).collect()
}

/// `BLAST_ComplementMaskLocations` (docs/spec/query_layer.md §3.5): the lookup
/// segments `[left, right]` (q_off, inclusive) of each valid context, given
/// each query's masks (plus-strand coordinates, sorted, merged; applied to
/// both strands). A fully masked context gives the inverted `[e+1, e]`.
pub fn lookup_segments(q: &Query, masks: &[Vec<(u32, u32)>]) -> Vec<(i64, i64)> {
    // one per context and one more per mask on each strand: sized once
    let mut out = Vec::with_capacity(q.contexts.len() + 2 * masks.iter().map(|m| m.len()).sum::<usize>());
    for (ci, c) in q.contexts.iter().enumerate() {
        if c.len == 0 {
            continue;
        }
        let (s, e) = (c.start as i64, (c.start + c.len) as i64 - 1);
        let list = masks.get(ci / 2).map(|m| m.as_slice()).unwrap_or(&[]);
        if list.is_empty() {
            out.push((s, e));
            continue;
        }
        let minus = ci % 2 == 1;
        let mapped: Vec<(i64, i64)> = if minus {
            list.iter().rev().map(|&(l, r)| (e - r as i64, e - l as i64)).collect()
        } else {
            list.iter().map(|&(l, r)| (s + l as i64, s + r as i64)).collect()
        };
        let (mut first, mut open, mut left) = (true, true, s);
        for (fs, fe) in mapped {
            if first {
                first = false;
                if fs > s {
                    left = s;
                } else {
                    left = fe + 1;
                    continue;
                }
            }
            out.push((left, fs - 1));
            if fe >= e {
                open = false;
                break;
            }
            left = fe + 1;
        }
        if open {
            out.push((left, e));
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn query_loc_rules() {
        let r = |f, t| Some(crate::query::Range { from: f, to: t });
        assert_eq!(cut(50, None), Some(0..50));
        assert_eq!(cut(50, r(60, 199)), None); // from > len: dropped
        assert_eq!(cut(50, r(50, 199)), Some(50..50)); // from == len: empty
        assert_eq!(cut(50, r(49, 199)), Some(49..50)); // 1 base
        assert_eq!(cut(300, r(39, 399)), Some(39..300)); // to clipped
        assert_eq!(cut(0, None), Some(0..0));
    }

    #[test]
    fn chunk_plans() {
        // docs/spec/query_layer.md §5 [verified]: T=3000, C=1200 -> [0,1551) [1451,3000)
        let c = plan_chunks(&[3000], 1200, 100, true).unwrap();
        assert_eq!(c.iter().map(|x| x.bounds).collect::<Vec<_>>(), vec![(0, 1551), (1451, 3000)]);
        assert_eq!(c[1].parts, vec![ChunkPart { query: 0, from: 1451, to: 2999 }]);
        // T=9000, C=3300: contexts of 4551 and 4549
        let c = plan_chunks(&[9000], 3300, 100, true).unwrap();
        assert_eq!(c.iter().map(|x| x.bounds.1 - x.bounds.0).collect::<Vec<_>>(), vec![4551, 4549]);
        // no split: one chunk's worth, or ungapped
        assert!(plan_chunks(&[2000], 1200, 100, true).is_none());
        assert!(plan_chunks(&[3000], 1200, 100, false).is_none());
        // a query straddling a chunk edge, and an empty one in no chunk
        let c = plan_chunks(&[1000, 0, 2000], 1200, 100, true).unwrap();
        assert!(c[0].parts.iter().all(|p| p.query != 1));
        assert_eq!(c[0].parts[0], ChunkPart { query: 0, from: 0, to: 999 });
        assert_eq!(c[0].parts[1].query, 2);
    }

    #[test]
    fn context_offsets() {
        // T=3000, C=1200: chunk 0 [0,1551), chunk 1 [1451,3000)
        let c = plan_chunks(&[3000], 1200, 100, true).unwrap();
        let x = chunk_contexts(&c, &[3000], Strand::Both, 100);
        assert_eq!(x[0], vec![Some((0, 0)), Some((1, 1449))]);
        assert_eq!(x[1], vec![Some((0, 1451)), Some((1, 0))]);
        let x = chunk_contexts(&c, &[3000], Strand::Plus, 100);
        assert_eq!(x[1], vec![Some((0, 1451)), None]);
        // three chunks: the minus offset is the chunk's start from the right
        let c = plan_chunks(&[5000], 1800, 100, true).unwrap();
        let x = chunk_contexts(&c, &[5000], Strand::Minus, 100);
        for (k, ch) in c.iter().enumerate() {
            let p = ch.parts[0];
            assert_eq!(x[k][0], None);
            assert_eq!(x[k][1], Some((1, (5000 - 1 - p.to) as i32)));
        }
        // a query whose earlier-chunk part lies inside the overlap
        let c = plan_chunks(&[1500, 50, 1500], 1200, 100, true).unwrap();
        let k = c.iter().position(|ch| ch.parts.iter().any(|p| p.query == 1)).unwrap();
        if k + 1 < c.len() && c[k + 1].parts.iter().any(|p| p.query == 1) {
            let x = chunk_contexts(&c, &[1500, 50, 1500], Strand::Both, 100);
            let i = c[k + 1].parts.iter().position(|p| p.query == 1).unwrap();
            assert_eq!(x[k + 1][2 * i], Some((2, 0)));
        }
    }

    #[test]
    fn chunks_keep_the_whole_query_vote() {
        use crate::query::mask::Algo;
        // random-looking sequence with two tandem stretches, one cut by the
        // chunk boundary
        let mut x: u32 = 12345;
        let mut seq: Vec<u8> = (0..1200)
            .map(|_| {
                x = x.wrapping_mul(1103515245).wrapping_add(12345);
                b"ACGT"[(x >> 16) as usize & 3]
            })
            .collect();
        for i in 300..420 {
            seq[i] = b"CA"[i & 1];
        }
        for i in 560..700 {
            seq[i] = b"TTG"[i % 3];
        }
        let rec = QueryRecord { n: 1, title: b"q".to_vec(), residues: seq, lcase: vec![], range: Some(0..1200) };
        let o = LayerOptions {
            masking: MaskConfig { algos: vec![Algo::Dust, Algo::Sdust], min_votes: 2, ..Default::default() },
            lcase_masking: false,
            strand: Strand::Both,
            soft_masking: true,
        };
        let stored = stored_masks(&rec, &o).unwrap();
        assert!(!stored.is_empty());
        for part in [ChunkPart { query: 0, from: 350, to: 640 }, ChunkPart { query: 0, from: 0, to: 599 }] {
            let want: Vec<(u32, u32)> = stored
                .iter()
                .filter_map(|&(a, b)| {
                    let (l, r) = (a.max(part.from as u32), b.min(part.to as u32));
                    (l <= r).then(|| (l - part.from as u32, r - part.from as u32))
                })
                .collect();
            assert_eq!(chunk_masks(&rec, &stored, &part, &o).unwrap(), want);
        }
    }

    #[test]
    fn hard_masking_mirrors_minus() {
        let rec = QueryRecord { n: 1, title: b"q".to_vec(), residues: b"ACGTACGTAC".to_vec(), lcase: vec![(1, 2)], range: Some(0..10) };
        let mut o = LayerOptions {
            masking: MaskConfig { algos: vec![], ..Default::default() },
            lcase_masking: true,
            strand: Strand::Both,
            soft_masking: false,
        };
        let b = build(&[&rec], &o).unwrap();
        assert_eq!(b.masks, vec![vec![(1, 2)]]);
        let q = &b.query;
        // plus context: q_off 1..=2 masked
        assert_eq!(&q.buf[1..11], &[0, 14, 14, 3, 0, 1, 2, 3, 0, 1]);
        // minus context: positions len-1-2 ..= len-1-1 = 7..=8
        let m = &q.buf[q.contexts[1].start + 1..q.contexts[1].start + 11];
        assert_eq!(m[7], 14);
        assert_eq!(m[8], 14);
        assert!(b.nomask.is_some());
        o.soft_masking = true;
        assert!(build(&[&rec], &o).unwrap().nomask.is_none());
    }
}
