//! Exact-mode traceback: the gapped alignment with traceback that
//! rmblastn runs on each surviving HSP (`BLAST_GappedAlignmentWithTraceback`
//! with `ALIGN_EX`, NCBI's traceback aligner, unmodified by RMBlast;
//! blast_gapalign.c), its start-point search
//! (`BlastGetStartForGappedAlignmentNucl`) and subject trimming
//! (`AdjustSubjectRange`), and RMBlast's complexity-adjusted scoring
//! (blast_traceback.c, blast_stat.c).
//!
//! Orientation: here the query is the DP's row sequence (A) and the subject
//! the column sequence (B), scored as `m[q][s]` (the ungapped kernel's
//! orientation; the preliminary gapped DP is the other way round). The
//! subject is read with its true ambiguity codes (`NuclDb::blastna`), not
//! the 2-bit data the earlier stages use.

pub use crate::extend::edit::{Aligned, EditScript, OP_DEL, OP_INS, OP_SUB, Prelim};
pub(crate) use crate::extend::edit::{SCRIPT_EXTEND_GAP_A, SCRIPT_EXTEND_GAP_B};
use crate::extend::edit::{SCRIPT_GAP_IN_A, SCRIPT_GAP_IN_B, SCRIPT_OP_MASK};

pub mod align_ex;
pub mod list;

pub use align_ex::*;
pub use list::*;
pub use crate::hits::reevaluate::*;

// ---- one HSP list (Blast_TracebackFromHSPList, blastn) ----

use crate::extend::gapped::{qsrc, DpTask, GappedParams, Hsp, QSrc, SrcAt, Tree};
pub use crate::scoring::complexity::complexity_lambda;
pub use crate::scoring::ka::Karlin;
use crate::extend::gapped::lanes::Engine;
use crate::query::Query;

/// Traceback parameters (as rmblastn sets them).
pub struct TbParams {
    /// the blastna matrix, `m[q][s]`
    pub m: [[i32; 16]; 16],
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `-xdrop_gap_final`
    pub x_dropoff: i32,
    /// per context: the hit-saving cutoff
    pub cutoff: Vec<i32>,
    pub min_diag_separation: i32,
    /// RMBlast's complexity adjustment: (matrix lambda, base frequencies)
    pub complexity: Option<(f64, [f64; 16])>,
    /// the match reward (rmblastn: 0)
    pub reward: i32,
    /// `-evalue`
    pub expect: f64,
    /// per context: gapped Karlin block (None: no parameters) and effective
    /// search space
    pub karlin: Vec<Option<Karlin>>,
    pub eff_searchsp: Vec<i128>,
    /// e-values from the score with its low bit cleared (the nucleotide
    /// table's `round_down`; gapped reward/penalty searches)
    pub round_down: bool,
    /// greedy traceback (megablast's `eGreedyTbck`) with this scoring
    /// instead of `ALIGN_EX`
    pub greedy: Option<crate::extend::gapped::greedy::GreedyScoring>,
    /// record every traceback tried (`TbTry`, with its alignment): only the
    /// digest gates read them
    pub tries: bool,
    /// `-perc_identity` (`s_HSPTest`; 0 never rejects)
    pub percent_identity: f64,
    /// containment trees in the list's query's own frame (the default
    /// mode: as the query searched alone); false: the setup's
    /// (`-warts-and-all`)
    pub per_query: bool,
}

/// An HSP through traceback (the `BlastHSP` fields that matter here).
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

/// One traceback attempt, as the RMB_DIGEST try hash sees it: `None` when
/// the HSP was contained in a kept one.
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

