//! The query layer (docs/query_layer.md, M2): `-query` records as blastn
//! reads them, and a batch of them as the engine sees it: the blastna
//! buffer with its contexts (`-strand`, empty and `-query_loc` ranges), the
//! per-query masks (every `-mask-algo` masker and lower case, restricted to
//! the range), the lookup segments, and hard masking with the unmasked
//! copy (`-soft_masking false`).
//!
//! Not here yet: batching (`batch.rs` generalised), query splitting with
//! per-chunk re-masking, KA-driven context invalidation (M3's
//! `params::derive_batch` supplies it), `masked_locations` (M4).

use std::ops::Range;

use super::frontend::{self, Strand};
use crate::mask::MaskConfig;
use crate::query::{BLASTNA_COMPLEMENT, Query, encode};
use crate::{fasta, scan, subjects};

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

/// `-query_loc` on one record of `len` bases (docs/query_layer.md §1):
/// `to` clipped to the end; `from == len` gives an empty range; `from >
/// len` drops the record.
pub fn cut(len: usize, loc: Option<frontend::Range>) -> Option<Range<usize>> {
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
pub fn read(path: &str, loc: Option<frontend::Range>) -> Result<(Vec<QueryRecord>, subjects::ReadReport), String> {
    let raw = if path == "-" {
        use std::io::Read;
        let mut b = Vec::new();
        std::io::stdin().read_to_end(&mut b).map_err(|e| e.to_string())?;
        fasta::read_bytes(&b)?
    } else {
        fasta::read_file(std::path::Path::new(path))?
    };
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep)?;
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

impl LayerOptions {
    pub fn from_resolved(r: &frontend::Resolved) -> Self {
        LayerOptions {
            masking: r.masking.clone(),
            lcase_masking: r.lcase_masking,
            strand: r.strand,
            soft_masking: r.core.mask_at_hash,
        }
    }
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

/// One query's masks (docs/query_layer.md §3 steps 1–4): every selected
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
    let seqs: Vec<Vec<u8>> = recs
        .iter()
        .map(|r| match &r.range {
            Some(x) => r.residues[x.clone()].iter().map(|&c| encode(c)).collect(),
            None => Vec::new(),
        })
        .collect();
    let mut query = Query::from_seqs_strands(&seqs, o.strand != Strand::Minus, o.strand != Strand::Plus);
    let masks: Vec<Vec<(u32, u32)>> = recs.iter().map(|r| query_masks(r, o)).collect::<Result<_, _>>()?;
    let segments = scan::lookup_segments(&query, &masks);
    let mut nomask = None;
    if !o.soft_masking && masks.iter().any(|m| !m.is_empty()) {
        nomask = Some(query.buf.clone());
        hard_mask(&mut query, &masks);
    }
    Ok(QueryBatch { records: (0..recs.len()).collect(), query, nomask, masks, segments })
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

/// The reverse complement of a blastna slice (for tests and reports).
pub fn revcomp(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&b| BLASTNA_COMPLEMENT[b as usize]).collect()
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn query_loc_rules() {
        let r = |f, t| Some(frontend::Range { from: f, to: t });
        assert_eq!(cut(50, None), Some(0..50));
        assert_eq!(cut(50, r(60, 199)), None); // from > len: dropped
        assert_eq!(cut(50, r(50, 199)), Some(50..50)); // from == len: empty
        assert_eq!(cut(50, r(49, 199)), Some(49..50)); // 1 base
        assert_eq!(cut(300, r(39, 399)), Some(39..300)); // to clipped
        assert_eq!(cut(0, None), Some(0..0));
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
