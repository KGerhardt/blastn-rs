//! The ungapped stage's per-batch parameters, derived as rmblastn derives them
//! (`blast_setup.c`, `blast_stat.c`, `blast_parameters.c`; BLAST 2.17 with
//! the RMBlast 2.17.1 patch). For each query context:
//!
//! - **Valid** if BLAST can compute ungapped Karlin-Altschul parameters for
//!   it (`Blast_ScoreBlkKbpUngappedCalc`): the score distribution of the
//!   context's composition (N and `-` not counted, being BLAST's ambiguous
//!   residues) against the standard composition (A/C/G/T at 1/4), over
//!   matrix entries above `BLAST_SCORE_MIN`, must have a negative mean, a
//!   negative lowest and a positive highest score. (Newton's method for
//!   lambda converging, and H and K coming out positive, is taken as given.)
//! - **X-drop:** `-xdrop_ungap` as a raw score (RMBlast's matrix-only
//!   scoring skips the bits conversion); 0 for invalid contexts.
//! - **Cutoff:** `INT4_MAX` for invalid contexts. Otherwise at most
//!   `cutoff_score_max` = `min_raw_gapped_score / 2`, and lower when RMBlast
//!   has built-in gapped statistics for this matrix at exactly these gap
//!   costs (`rmblast_ka`): `ceil(ln(K * searchsp / 0.05) / lambda)`, with
//!   `searchsp = min(avg_subject_len, 2 * context_len) * avg_subject_len`
//!   (BLAST_Cutoffs with E = CUTOFF_E_BLASTN, via
//!   `BlastInitialWordParametersUpdate`); `avg_subject_len` is the
//!   database's total length / number of sequences, truncated.

use crate::matrix::{NuclMatrix, SCORE_MIN};
use crate::query::Query;
use crate::rmblast_ka::RMBLAST_KA;

/// What a call's command line says about scoring.
pub struct Scoring<'a> {
    /// matrix file name as given to `-matrix` (for the statistics table)
    pub matrix_name: &'a str,
    pub matrix: &'a NuclMatrix,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub xdrop_ungap: i32,
    pub min_raw_gapped_score: i32,
}

/// Per-context X-drop and cutoff for one batch.
pub struct ContextParams {
    pub valid: Vec<bool>,
    pub x_dropoff: Vec<i32>,
    pub cutoff: Vec<i32>,
}

/// Gapped (lambda, K, H) from RMBlast's table, if this matrix has an entry
/// for these gap costs.
pub fn table_ka(name: &str, gap_open: i32, gap_extend: i32) -> Option<(f64, f64, f64)> {
    RMBLAST_KA
        .iter()
        .find(|e| e.0.eq_ignore_ascii_case(name))
        .filter(|e| e.1 == gap_open && e.2 == gap_extend)
        .map(|e| (e.3, e.4, e.5))
}

/// Whether BLAST's ungapped Karlin-Altschul calculation succeeds for a
/// context with these residues (blastna codes).
pub fn context_valid(m: &NuclMatrix, residues: &[u8]) -> bool {
    let mut comp = [0f64; 16];
    for &c in residues {
        comp[(c & 0x0f) as usize] += 1.0;
    }
    comp[14] = 0.0; // N and '-' are BLAST's ambiguous residues here
    comp[15] = 0.0;
    let sum: f64 = comp.iter().sum();
    if sum == 0.0 {
        return false;
    }
    // score distribution over entries above BLAST_SCORE_MIN, subject side at
    // the standard composition (A/C/G/T only)
    let mut prob: std::collections::BTreeMap<i32, f64> = Default::default();
    for (i, &ci) in comp.iter().enumerate() {
        for j in 0..4 {
            let s = m.m[i][j];
            if s > SCORE_MIN && ci > 0.0 {
                *prob.entry(s).or_default() += (ci / sum) * 0.25;
            }
        }
    }
    let total: f64 = prob.values().sum();
    let (Some(&lo), Some(&hi)) = (prob.keys().next(), prob.keys().last()) else { return false };
    if !(total > 0.0001) {
        return false;
    }
    let avg: f64 = prob.iter().map(|(&s, &p)| s as f64 * p / total).sum();
    avg < 0.0 && lo < 0 && hi > 0
}

pub fn derive(sc: &Scoring, q: &Query, avg_subject_len: i64) -> ContextParams {
    let ka = table_ka(sc.matrix_name, sc.gap_open, sc.gap_extend);
    let cutoff_max = sc.min_raw_gapped_score / 2;
    let (mut valid, mut x_dropoff, mut cutoff) = (Vec::new(), Vec::new(), Vec::new());
    for c in &q.contexts {
        let ok = context_valid(sc.matrix, &q.buf[c.start + 1..c.start + 1 + c.len]);
        valid.push(ok);
        x_dropoff.push(if ok { sc.xdrop_ungap } else { 0 });
        cutoff.push(if !ok {
            i32::MAX
        } else if let Some((lambda, k, _h)) = ka {
            let query_len = 2 * c.len as i64; // blastn counts both strands
            let searchsp = (avg_subject_len.min(query_len) as u64 * avg_subject_len as u64) as f64;
            let s = (((k * searchsp / 0.05).ln()) / lambda).ceil() as i32;
            s.max(1).min(cutoff_max)
        } else {
            cutoff_max
        });
    }
    ContextParams { valid, x_dropoff, cutoff }
}
