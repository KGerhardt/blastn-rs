//! Gapped traceback on each surviving HSP, ported from blast_gapalign.c and
//! blast_traceback.c. Covers `BLAST_GappedAlignmentWithTraceback` with
//! `ALIGN_EX`, the start-point search (`BlastGetStartForGappedAlignmentNucl`),
//! subject trimming (`AdjustSubjectRange`) and RMBlast's complexity-adjusted
//! scoring.
//!
//! The query is the DP row sequence (A) and the subject the column sequence
//! (B), scored as `m[q][s]`. The preliminary gapped DP uses the opposite
//! orientation. The subject is read with its real ambiguity codes, not the
//! 2-bit data the earlier stages use.

pub use crate::extend::edit::{Aligned, EditScript, OP_DEL, OP_INS, OP_SUB, Prelim};
pub(crate) use crate::extend::edit::{SCRIPT_EXTEND_GAP_A, SCRIPT_EXTEND_GAP_B};
use crate::extend::edit::{SCRIPT_GAP_IN_A, SCRIPT_GAP_IN_B, SCRIPT_OP_MASK};

pub mod align_ex;
pub mod list;

pub use align_ex::*;
pub use list::*;
pub use crate::hits::reevaluate::*;

use crate::extend::gapped::{qsrc, DpTask, GappedParams, Hsp, QSrc, SrcAt, Tree};
pub use crate::scoring::complexity::complexity_lambda;
pub use crate::scoring::ka::Karlin;
use crate::extend::gapped::lanes::Engine;
use crate::query::Query;

/// Traceback parameters.
pub struct TbParams {
    /// Blastna matrix, `m[q][s]`.
    pub m: [[i32; 16]; 16],
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `-xdrop_gap_final`
    pub x_dropoff: i32,
    /// Hit-saving cutoff per context.
    pub cutoff: Vec<i32>,
    pub min_diag_separation: i32,
    /// RMBlast complexity adjustment as (matrix lambda, base frequencies).
    pub complexity: Option<(f64, [f64; 16])>,
    /// Match reward. 0 for rmblastn.
    pub reward: i32,
    /// `-evalue`
    pub expect: f64,
    /// Gapped Karlin block and effective search space per context.
    pub karlin: Vec<Option<Karlin>>,
    pub eff_searchsp: Vec<i128>,
    /// Compute e-values from the score with its low bit cleared, as the
    /// nucleotide table's `round_down` asks for some reward/penalty pairs.
    pub round_down: bool,
    /// Use greedy traceback (megablast's `eGreedyTbck`) with this scoring
    /// instead of `ALIGN_EX`.
    pub greedy: Option<crate::extend::gapped::greedy::GreedyScoring>,
    /// Record every traceback attempt as a `TbTry`. Only used for digests.
    pub tries: bool,
    /// `-perc_identity`, applied in `s_HSPTest`. 0 never rejects.
    pub percent_identity: f64,
    /// Build containment trees per query, as if each query were searched
    /// alone. False under `-warts-and-all`, which shares the setup's tree.
    pub per_query: bool,
}

/// The `BlastHSP` fields traceback needs.
#[derive(Clone, Debug, PartialEq)]
pub struct TbHsp {
    pub context: i32,
    pub score: i32,
    pub q_off: i32,
    pub q_end: i32,
    pub s_off: i32,
    pub s_end: i32,
    pub q_gs: i32,
    pub s_gs: i32,
    pub num_ident: i32,
    pub edit: Option<EditScript>,
    pub evalue: f64,
    pub bit_score: f64,
}

impl TbHsp {
    pub fn from_prelim(h: &Hsp) -> Self {
        TbHsp { context: h.context, score: h.score, q_off: h.q_off, q_end: h.q_end, s_off: h.s_off, s_end: h.s_end,
                q_gs: h.q_gapped_start, s_gs: h.s_gapped_start, num_ident: 0, edit: None, evalue: 0.0,
                bit_score: 0.0 }
    }
    pub fn coords(&self) -> Hsp {
        Hsp { context: self.context, score: self.score, q_off: self.q_off, q_end: self.q_end, s_off: self.s_off,
              s_end: self.s_end, q_gapped_start: self.q_gs, s_gapped_start: self.s_gs }
    }
}

/// One traceback attempt, as hashed in digests. `done` is `None` when the
/// HSP was contained in one already kept.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TbTry {
    pub index: i32,
    pub done: Option<TbTryDone>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TbTryDone {
    pub kept: bool,
    pub q_start: i32,
    pub s_start: i32,
    pub shift: i32,
    pub raw: i32,
    pub score: i32,
    pub a: Aligned,
}

