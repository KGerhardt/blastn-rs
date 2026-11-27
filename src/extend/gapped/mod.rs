//! Preliminary gapped stage, after `BLAST_GetGappedScore` in blast_gapalign.c
//! and the interval tree in blast_itree.c. Shared types live here. HSP
//! ordering and the subject-chunk merge are re-exported from `hits::merge`.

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

/// Gapped-stage parameters. Scores are raw, as in rmblastn's
/// `matrix_only_scoring`.
pub struct GappedParams {
    /// Read as `dp[s][q]`. The ungapped stage reads the same array as `m[q][s]`.
    pub dp: [[i32; 16]; 16],
    pub gap_open: i32,
    pub gap_extend: i32,
    pub x_dropoff: i32,
    /// `min_raw_gapped_score`, one per context.
    pub cutoff: Vec<i32>,
    pub min_diag_separation: i32,
    /// Use greedy extension instead of DP, as megablast's `eGreedyScoreOnly`.
    pub greedy: Option<crate::extend::gapped::greedy::GreedyScoring>,
    /// Record every extension tried. Only the RMB_DIGEST hash reads these,
    /// and they outnumber the kept HSPs.
    pub tries: bool,
    /// One containment tree per query, so each query behaves as if searched
    /// alone. False gives BLAST's single tree over all queries (`-warts-and-all`).
    pub per_query: bool,
}

impl GappedParams {
    /// Takes the ungapped stage's matrix `m`.
    pub fn new(m: &[[i32; 16]; 16], gap_open: i32, gap_extend: i32, xdrop_gap: i32,
               min_raw_gapped_score: i32, contexts: usize) -> Self {
        GappedParams { dp: *m, gap_open, gap_extend, x_dropoff: xdrop_gap,
                       cutoff: vec![min_raw_gapped_score; contexts], min_diag_separation: 50, greedy: None,
                       tries: true, per_query: false }
    }
}

/// Saved ungapped extension, in concatenated-query offsets.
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

/// Gapped HSP in context coordinates (the `BlastHSP` fields this stage sets).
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

/// One gapped extension attempt, as recorded for the RMB_DIGEST hash.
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
