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
    context_valid_counts(m, &residue_counts(residues))
}

/// How many of each blastna code (low four bits) `residues` holds.
pub fn residue_counts(residues: &[u8]) -> [u64; 16] {
    let mut n = [0u64; 16];
    for &c in residues {
        n[(c & 0x0f) as usize] += 1;
    }
    n
}

/// `context_valid` from residue counts.
pub fn context_valid_counts(m: &NuclMatrix, counts: &[u64; 16]) -> bool {
    // counts are exact in f64 (as BLAST's repeated += 1.0 is)
    let mut comp = counts.map(|n| n as f64);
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
        let counts = match &q.packed {
            None => residue_counts(&q.buf[c.start + 1..c.start + 1 + c.len]),
            // a packed query: the plus strand's counts, complemented for minus
            Some(seq) => {
                let plus = seq.counts();
                if c.start == 0 {
                    plus
                } else {
                    let mut m = [0u64; 16];
                    for (code, &n) in plus.iter().enumerate() {
                        m[crate::query::BLASTNA_COMPLEMENT[code] as usize] += n;
                    }
                    m
                }
            }
        };
        let (ok, x, cut) = context_params(sc, ka, cutoff_max, &counts, c.len as i64, avg_subject_len);
        valid.push(ok);
        x_dropoff.push(x);
        cutoff.push(cut);
    }
    ContextParams { valid, x_dropoff, cutoff }
}

/// One context's (valid, X-drop, cutoff) from its residue counts and
/// length; `ka` is `table_ka` for the call and `cutoff_max`
/// `min_raw_gapped_score / 2`.
pub fn context_params(sc: &Scoring, ka: Option<(f64, f64, f64)>, cutoff_max: i32, counts: &[u64; 16], len: i64,
                      avg_subject_len: i64) -> (bool, i32, i32) {
    let ok = context_valid_counts(sc.matrix, counts);
    let cutoff = if !ok {
        i32::MAX
    } else if let Some((lambda, k, _h)) = ka {
        let query_len = 2 * len; // blastn counts both strands
        let searchsp = (avg_subject_len.min(query_len) as u64 * avg_subject_len as u64) as f64;
        let s = (((k * searchsp / 0.05).ln()) / lambda).ceil() as i32;
        s.max(1).min(cutoff_max)
    } else {
        cutoff_max
    };
    (ok, if ok { sc.xdrop_ungap } else { 0 }, cutoff)
}

/// Traceback's per-context statistics (step B of traceback): the gapped
/// Karlin block, length adjustment and effective search space.
pub struct TracebackParams {
    pub karlin: Vec<Option<crate::traceback::Karlin>>,
    pub length_adjustment: Vec<i32>,
    pub eff_searchsp: Vec<i64>,
}

/// As RMBlast sets them (`Blast_ScoreBlkKbpGappedCalc`,
/// `BLAST_CalcEffLengths`, both -RMH- patched):
/// - invalid contexts: no Karlin block, search space 0;
/// - Mode 1, RMBlast's table has the matrix at exactly these gap costs:
///   (lambda, K, log K, H) from the table; alpha = lambda / H, beta = 0;
///   length adjustment by `BLAST_ComputeLengthAdjustment` over the whole
///   database; search space (db length - seqs x adjustment, at least 1)
///   x (context length - adjustment);
/// - Mode 3 (no table entry; RepeatMasker passes no -matrix_lambda etc.):
///   all four values -1, adjustment and search space 0.
pub fn derive_traceback(sc: &Scoring, q: &Query, valid: &[bool], db_length: i64, db_num_seqs: i32) -> TracebackParams {
    use crate::traceback::Karlin;
    let ka = table_ka(sc.matrix_name, sc.gap_open, sc.gap_extend);
    let (mut karlin, mut length_adjustment, mut eff_searchsp) = (Vec::new(), Vec::new(), Vec::new());
    for (c, &ok) in q.contexts.iter().zip(valid) {
        if !ok {
            karlin.push(None);
            length_adjustment.push(0);
            eff_searchsp.push(0);
            continue;
        }
        let kb = match ka {
            Some((lambda, k, h)) => Karlin { lambda, k, log_k: k.ln(), h },
            None => Karlin { lambda: -1.0, k: -1.0, log_k: -1.0, h: -1.0 },
        };
        karlin.push(Some(kb));
        let qlen = c.len as i32;
        if kb.lambda <= 0.0 || qlen <= 0 {
            length_adjustment.push(0);
            eff_searchsp.push(0);
            continue;
        }
        let (alpha, beta) = if kb.h > 0.0 && kb.lambda > 0.0 { (kb.lambda / kb.h, 0.0) } else { (0.0, 0.0) };
        let adj = length_adjustment_for(kb.k, kb.log_k, alpha / kb.lambda, beta, qlen, db_length, db_num_seqs);
        let mut eff_db = db_length - db_num_seqs as i64 * adj as i64;
        if eff_db <= 0 {
            eff_db = 1;
        }
        length_adjustment.push(adj);
        eff_searchsp.push(eff_db * (qlen - adj) as i64);
    }
    TracebackParams { karlin, length_adjustment, eff_searchsp }
}

/// `BLAST_ComputeLengthAdjustment`: the integer part of the fixed point of
/// l = alpha/lambda (log K + log((m - l)(n - N l))) + beta, by at most 20
/// bounded iterations, as in BLAST (same operations and order).
pub fn length_adjustment_for(k: f64, log_k: f64, alpha_d_lambda: f64, beta: f64, query_length: i32, db_length: i64,
                             db_num_seqs: i32) -> i32 {
    let (m, n, nn) = (query_length as f64, db_length as f64, db_num_seqs as f64);
    let (a, mb, c) = (nn, m * nn + n, n * m - m.max(n) / k);
    if c < 0.0 {
        return 0;
    }
    let mut ell_max = 2.0 * c / (mb + (mb * mb - 4.0 * a * c).sqrt());
    let (mut ell_min, mut ell_next) = (0.0f64, 0.0f64);
    let mut converged = false;
    for i in 1..=20 {
        let ell = ell_next;
        let ss = (m - ell) * (n - nn * ell);
        let ell_bar = alpha_d_lambda * (log_k + ss.ln()) + beta;
        if ell_bar >= ell {
            ell_min = ell;
            if ell_bar - ell_min <= 1.0 {
                converged = true;
                break;
            }
            if ell_min == ell_max {
                break;
            }
        } else {
            ell_max = ell;
        }
        ell_next = if ell_min <= ell_bar && ell_bar <= ell_max {
            ell_bar
        } else if i == 1 {
            ell_max
        } else {
            (ell_min + ell_max) / 2.0
        };
    }
    if converged {
        let mut adj = ell_min as i32;
        let ell = ell_min.ceil();
        if ell <= ell_max {
            let ss = (m - ell) * (n - nn * ell);
            if alpha_d_lambda * (log_k + ss.ln()) + beta >= ell {
                adj = ell as i32;
            }
        }
        adj
    } else {
        ell_min as i32
    }
}
