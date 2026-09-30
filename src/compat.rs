//! Compatibility mode: the search RepeatMasker runs, reproduced in memory.
//!
//! RepeatMasker cuts the genome into batches (`SimpleBatcher`: sequences
//! longer than the fragment length are split into overlapping fragments,
//! one batch each; shorter ones are packed together) and runs one rmblastn
//! per batch and library stage. Here the batches are the same query sets,
//! taken as slices of the in-memory sequences, and every batch's search is
//! exactly that rmblastn call (`search::search_call`), with the batches
//! running in parallel on rayon's pool (the caller's `ThreadPool::install`
//! sets the thread count). No files or processes; results come back in
//! batch order whatever the scheduling.
//!
//! Stages (IS clipping, TRF, the library-by-library masking between
//! searches, refinement) stay with the caller. RepeatMasker masks each
//! batch on its own (the overlap of two fragments can end up masked
//! differently in each), so the caller keeps each batch's query buffers,
//! masks them in memory, and calls `search` again with the next library.

use crate::{
    output::HitList,
    search::{self, Library, SearchParams, Workspace},
};
use rayon::prelude::*;

/// RepeatMasker's defaults (`-frag`, and its fixed overlap).
pub const FRAGMENT_LENGTH: usize = 60_000;
pub const OVERLAP_LENGTH: usize = 2_000;

/// One query of a batch: a whole sequence, or a fragment of one.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Piece {
    /// index of the sequence
    pub seq: usize,
    /// 0-based offset of the piece in the sequence, and its length
    pub start: usize,
    pub len: usize,
    /// 1-based fragment number (`<id>frag-<n>`), for a split sequence
    pub fragment: Option<usize>,
    /// the sequence's last fragment
    pub last: bool,
}

impl Piece {
    /// The query ID RepeatMasker gives the piece (the batch FASTA's
    /// defline ID, which rmblastn reports as qseqid).
    pub fn query_id(&self, seq_id: &[u8]) -> Vec<u8> {
        let mut id = seq_id.to_vec();
        if let Some(n) = self.fragment {
            id.extend_from_slice(format!("frag-{n}").as_bytes());
        }
        id
    }
}

/// One batch: what one rmblastn call gets as its query.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Batch {
    pub pieces: Vec<Piece>,
    /// whole sequences only (packed), not a fragment
    pub complete: bool,
    /// total length of the batch
    pub len: usize,
    /// RepeatMasker's batch GC: `gc / gc_len` (packed batches: G and C
    /// over all bases; fragments: G, C and S over bases other than
    /// X N R Y M K). RepeatMasker picks GC-specific matrices from it.
    pub gc: usize,
    pub gc_len: usize,
}

/// blastna codes
const C: u8 = 1;
const G: u8 = 2;
const S: u8 = 9;
/// R Y M K, and N (X encodes as N)
fn no_gc_len(b: u8) -> bool {
    matches!(b, 4..=7 | 14)
}

/// RepeatMasker's batches (`SimpleBatcher->new`) for `seqs` (blastna, as
/// RepeatMasker's cleaned input holds them), with fragment length `frag`
/// and overlap `overlap`.
pub fn batches(seqs: &[&[u8]], frag: usize, overlap: usize) -> Vec<Batch> {
    assert!(frag >= 2 * overlap, "fragment length must be at least twice the overlap");
    let (frag, overlap) = (frag as i64, overlap as i64);
    let fl = frag as f64;
    let mut out = Vec::new();
    let mut pieces: Vec<Piece> = Vec::new();
    let (mut blen, mut total_gc) = (0i64, 0usize);
    let packed = |pieces: &mut Vec<Piece>, blen: i64, gc: usize| Batch {
        pieces: std::mem::take(pieces),
        complete: true,
        len: blen as usize,
        gc,
        gc_len: blen as usize,
    };
    for (si, s) in seqs.iter().enumerate() {
        let seq_len = s.len() as i64;
        if blen > 0 && (blen + seq_len) as f64 > fl * 1.25 {
            out.push(packed(&mut pieces, blen, total_gc));
            (blen, total_gc) = (0, 0);
        }
        if seq_len > frag {
            if blen > 0 {
                out.push(packed(&mut pieces, blen, total_gc));
                (blen, total_gc) = (0, 0);
            }
            let mut divisor = 2i64;
            while (seq_len + (divisor - 1) * overlap) as f64 / divisor as f64 > fl {
                divisor += 1;
            }
            let tot = seq_len + (divisor - 1) * overlap;
            let size = tot / divisor;
            let fragment = |start: i64, size: i64, n: i64, last: bool| {
                let bases = &s[start as usize..(start + size) as usize];
                let gc = bases.iter().filter(|&&b| matches!(b, C | G | S)).count();
                let gc_len = size as usize - bases.iter().filter(|&&b| no_gc_len(b)).count();
                Batch {
                    pieces: vec![Piece { seq: si, start: start as usize, len: size as usize,
                                         fragment: Some(n as usize), last }],
                    complete: false,
                    len: size as usize,
                    gc,
                    gc_len,
                }
            };
            for i in 0..divisor - 1 {
                out.push(fragment(i * (size - overlap), size, i + 1, false));
            }
            let last_size = size + tot % divisor;
            out.push(fragment(seq_len - last_size, last_size, divisor, true));
        } else {
            pieces.push(Piece { seq: si, start: 0, len: s.len(), fragment: None, last: false });
            total_gc += s.iter().filter(|&&b| matches!(b, C | G)).count();
            blen += seq_len;
        }
    }
    if blen > 0 {
        out.push(packed(&mut pieces, blen, total_gc));
    }
    out
}

impl Batch {
    /// The batch's queries as slices of `seqs` (RepeatMasker's batch file
    /// before any stage has masked it).
    pub fn queries<'a>(&self, seqs: &[&'a [u8]]) -> Vec<&'a [u8]> {
        self.pieces.iter().map(|p| &seqs[p.seq][p.start..p.start + p.len]).collect()
    }
}

/// Every batch's search: `queries[k]` is batch k's query sequences
/// (blastna; `Batch::queries`, or the batch as earlier stages masked it)
/// and `result[k][i]` query i's hit lists, as rmblastn reports them for
/// that batch (coordinates within the query). `params(k)` gives batch k's
/// parameters (RepeatMasker picks matrices by batch GC, for instance).
/// Runs on the current rayon pool.
pub fn search<'p, Q, F>(lib: &Library, queries: &[Vec<Q>], params: F) -> Vec<Vec<Vec<HitList>>>
where
    Q: AsRef<[u8]> + Sync,
    F: Fn(usize) -> &'p SearchParams + Sync,
{
    queries
        .par_iter()
        .enumerate()
        .map_init(Workspace::default, |w, (k, qs)| {
            let qs: Vec<&[u8]> = qs.iter().map(|q| q.as_ref()).collect();
            search::search_call_with(lib, params(k), &qs, w, &mut ())
        })
        .collect()
}

/// rmblastn's tabular output for every batch, concatenated in batch order
/// (what RepeatMasker's per-batch rmblastn calls print, one after
/// another). `ids` are the sequences' IDs.
pub fn write_tabular<Q: AsRef<[u8]>>(out: &mut Vec<u8>, lib: &Library, ids: &[&[u8]], batches: &[Batch],
                                     queries: &[Vec<Q>], hits: &[Vec<Vec<HitList>>]) {
    for ((b, qs), h) in batches.iter().zip(queries).zip(hits) {
        let qids: Vec<Vec<u8>> = b.pieces.iter().map(|p| p.query_id(ids[p.seq])).collect();
        let qids: Vec<&[u8]> = qids.iter().map(|q| &q[..]).collect();
        let qs: Vec<&[u8]> = qs.iter().map(|q| q.as_ref()).collect();
        search::write_tabular(out, lib, &qids, &qs, h);
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Packing and splitting as SimpleBatcher does: short sequences share
    /// a batch until it would pass 1.25 x frag; a long one is cut into
    /// `divisor` overlapping fragments, the last taking the remainder.
    #[test]
    fn geometry() {
        let a = vec![0u8; 30_000];
        let b = vec![1u8; 40_000];
        let long = vec![2u8; 130_000];
        let seqs: Vec<&[u8]> = vec![&a, &b, &long, &a];
        let bs = batches(&seqs, FRAGMENT_LENGTH, OVERLAP_LENGTH);
        // a + b = 70 kb <= 75 kb: one batch
        assert_eq!(bs[0].pieces.len(), 2);
        assert_eq!(bs[0].len, 70_000);
        // 130 kb: (130000 + 2000 (d - 1)) / d <= 60000 first at d = 3
        let frags: Vec<(usize, usize, Option<usize>, bool)> =
            bs[1..4].iter().map(|b| (b.pieces[0].start, b.pieces[0].len, b.pieces[0].fragment, b.pieces[0].last)).collect();
        assert_eq!(frags, vec![(0, 44_666, Some(1), false), (42_666, 44_666, Some(2), false),
                               (130_000 - 44_668, 44_668, Some(3), true)]);
        assert_eq!(bs[4].pieces, vec![Piece { seq: 3, start: 0, len: 30_000, fragment: None, last: false }]);
        assert_eq!(bs[1].gc, 44_666);
        assert_eq!(bs[1].pieces[0].query_id(b"chr1"), b"chr1frag-1");
    }
}
