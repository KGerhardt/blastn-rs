//! The preliminary gapped stage (`BLAST_GetGappedScore`; blast_gapalign.c,
//! blast_itree.c): the shared types here (parameters, initial HSPs, HSPs,
//! tries), the X-drop DP (`dp`), BLAST's interval tree (`tree`), the
//! per-subject replay and the SIMD wave scheduler (`prelim`), the lane
//! engine (`lanes`), the greedy aligner (`greedy`), with HSP ordering and the
//! subject-chunk merge re-exported from `hits::merge`.

pub mod dp;
pub mod greedy;
pub mod lanes;
pub mod prelim;
pub mod tree;

pub use dp::*;
pub use crate::hits::merge::*;
pub use prelim::*;
pub(crate) use tree::*;

use std::cmp::Ordering;

/// Gapped-stage parameters: raw scores, as rmblastn uses them
/// (`matrix_only_scoring`).
pub struct GappedParams {
    /// BLAST's matrix, read here as `dp[s][q]` (the ungapped stage reads
    /// the same array as `m[q][s]`)
    pub dp: [[i32; 16]; 16],
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `-xdrop_gap`
    pub x_dropoff: i32,
    /// per context: `min_raw_gapped_score`
    pub cutoff: Vec<i32>,
    pub min_diag_separation: i32,
    /// greedy extension (megablast's prelim `eGreedyScoreOnly`) with this
    /// scoring instead of DP
    pub greedy: Option<crate::extend::gapped::greedy::GreedyScoring>,
    /// record every extension tried (`Try`): only the digest gates read
    /// them, and they outweigh the kept HSPs
    pub tries: bool,
    /// one containment tree per query, in the query's own coordinates (the
    /// default mode: each query as if searched alone); false: BLAST's one
    /// tree over the setup (`-warts-and-all`)
    pub per_query: bool,
}

impl GappedParams {
    /// From BLAST's matrix (the ungapped stage's `m`) and the call's options.
    pub fn new(m: &[[i32; 16]; 16], gap_open: i32, gap_extend: i32, xdrop_gap: i32,
               min_raw_gapped_score: i32, contexts: usize) -> Self {
        GappedParams { dp: *m, gap_open, gap_extend, x_dropoff: xdrop_gap,
                       cutoff: vec![min_raw_gapped_score; contexts], min_diag_separation: 50, greedy: None,
                       tries: true, per_query: false }
    }
}

/// An initial HSP: a saved ungapped extension, concatenated-query offsets.
#[derive(Clone, Copy, Debug)]
pub struct InitHsp {
    pub q_off: i32,
    pub s_off: i32,
    pub q_start: i32,
    pub s_start: i32,
    pub length: i32,
    pub score: i32,
}

/// `score_compare_match`
pub fn compare_init(a: &InitHsp, b: &InitHsp) -> Ordering {
    b.score.cmp(&a.score)
        .then(a.s_start.cmp(&b.s_start))
        .then(b.length.cmp(&a.length))
        .then(a.q_start.cmp(&b.q_start))
}

/// A gapped HSP, context coordinates (`BlastHSP` fields the stage sets).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hsp {
    pub context: i32,
    pub score: i32,
    pub q_off: i32,
    pub q_end: i32,
    pub s_off: i32,
    pub s_end: i32,
    pub q_gapped_start: i32,
    pub s_gapped_start: i32,
}

/// A gapped extension performed, as the RMB_DIGEST try hash sees it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Try {
    pub index: i32,
    pub context: i32,
    pub q_off: i32,
    pub s_off: i32,
    pub score: i32,
    pub q_start: i32,
    pub q_stop: i32,
    pub s_start: i32,
    pub s_stop: i32,
    pub saved: bool,
}
