//! A batch's search parameters, derived once for every task: the context
//! validity and Karlin-Altschul blocks, effective lengths, the hit-saving
//! cutoffs, the ungapped stage's cutoffs and X-drops, and the gapped
//! X-drops, as BLAST 2.17 (with the RMBlast 2.17.1 patch) derives them in
//! `BlastSetup_ScoreBlkInit`, `BLAST_CalcEffLengths`,
//! `BlastHitSavingParametersUpdate`, `BlastInitialWordParametersNew/Update`
//! and `BlastExtensionParametersNew` (docs/scoring_stats.md §2-4).
//!
//! One derivation serves both scoring systems; they differ only where BLAST
//! makes them differ:
//!
//! - **Reward/penalty** (blastn, and rmblastn without `-matrix`): ungapped
//!   blocks from each context's composition, gapped blocks from the
//!   nucleotide tables (`blastn::stats`); X-drops given in bits.
//! - **Matrix** (rmblastn `-matrix`, RMBlast's `matrix_only_scoring`):
//!   X-drops given as raw scores; gapped blocks from RMBlast's table for the
//!   matrix at exactly these gap costs (mode 1), from `-matrix_lambda` etc.
//!   (mode 2), or the sentinel -1 (mode 3: no statistics); the hit-saving
//!   `cutoff_score_max` is `min_raw_gapped_score / 2`, and the ungapped
//!   cutoff is computed from the gapped block like an ungapped search's.
//!   Validity: the score distribution of the context's composition against
//!   the standard composition, over matrix entries above `BLAST_SCORE_MIN`,
//!   must have a negative mean, a negative lowest and a positive highest
//!   score (Newton's method converging and H, K positive taken as given).

use crate::blastn::stats::{self, EffLenContext, RpMatrix};
use crate::matrix::{NuclMatrix, SCORE_MIN};
use crate::query::Query;
use crate::rmblast_ka::RMBLAST_KA;
pub use crate::traceback::Karlin;

/// `NCBIMATH_LN2`
const LN2: f64 = 0.693_147_180_559_945_3;
/// `CUTOFF_E_BLASTN`: the e-value behind the ungapped cutoff of ungapped
/// (and matrix-only) searches
const CUTOFF_E_BLASTN: f64 = 0.05;

/// How scores are given.
pub enum ScoreMode<'a> {
    /// `-reward` / `-penalty`
    RewardPenalty { reward: i32, penalty: i32 },
    /// `-matrix` (RMBlast). `name` keys RMBlast's statistics table;
    /// `user_ka` is `-matrix_lambda`, `-matrix_k`, `-matrix_alpha`,
    /// `-matrix_beta` when the first three are positive.
    Matrix { name: &'a str, matrix: &'a NuclMatrix, user_ka: Option<(f64, f64, f64, f64)> },
}

/// What a call's options say about scoring and statistics.
pub struct Scoring<'a> {
    pub mode: ScoreMode<'a>,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// false for `-ungapped`
    pub gapped: bool,
    /// `-xdrop_ungap`, `-xdrop_gap`, `-xdrop_gap_final`: bits, or raw
    /// scores under matrix scoring
    pub xdrop_ungap: f64,
    pub xdrop_gap: f64,
    pub xdrop_gap_final: f64,
    /// bits (`BLAST_GAP_TRIGGER_NUCL` = 27)
    pub gap_trigger: f64,
    /// `-min_raw_gapped_score`; 0 = not given
    pub min_raw_gapped_score: i32,
    /// `-evalue`
    pub expect: f64,
}

/// The database as the statistics see it.
#[derive(Clone, Copy, Debug)]
pub struct SearchSpace {
    /// real totals (`BLAST_GetSubjectTotals` / `seqdb::Totals::used_*`)
    pub db_length: i64,
    pub num_seqs: i32,
    /// `BlastSeqSrcGetAvgSeqLen`: total / count, truncated
    pub avg_subject_len: i64,
    /// `-dbsize`; 0 = not given
    pub dbsize: i64,
    /// `-searchsp`; 0 = not given
    pub searchsp: i64,
    /// `-warts-and-all`: BLAST's 64-bit wrap of the search space
    pub warts_and_all: bool,
}

impl SearchSpace {
    pub fn new(db_length: i64, num_seqs: i32) -> Self {
        SearchSpace { db_length, num_seqs, avg_subject_len: db_length / num_seqs.max(1) as i64, dbsize: 0,
                      searchsp: 0, warts_and_all: false }
    }
}

/// One context as the statistics see it: its residues' counts (blastna
/// codes) and its length.
#[derive(Clone, Copy, Debug)]
pub struct ContextIn {
    pub counts: [u64; 16],
    pub len: usize,
}

/// The ungapped stage's per-context values.
pub struct ContextParams {
    pub valid: Vec<bool>,
    pub x_dropoff: Vec<i32>,
    pub cutoff: Vec<i32>,
    /// `reduced_nucl_cutoff_score`: (Int4)(0.8 * cutoff)
    pub reduced_cutoff: Vec<i32>,
}

/// Per-context statistics: the Karlin block e-values use (gapped, or
/// ungapped for an ungapped search), length adjustment and search space.
pub struct TracebackParams {
    pub karlin: Vec<Option<Karlin>>,
    pub length_adjustment: Vec<i32>,
    /// exact by default; BLAST's wrapped `Int8` under `-warts-and-all`
    pub eff_searchsp: Vec<i128>,
}

/// Everything derived for one batch.
pub struct BatchParams {
    pub context: ContextParams,
    pub stats: TracebackParams,
    /// ungapped blocks (`kbp_std`); not computed under matrix scoring
    pub ungapped: Vec<Option<Karlin>>,
    /// hit-saving `cutoff_score` and `cutoff_score_max` per context
    pub hit_cutoff: Vec<i32>,
    pub hit_cutoff_max: Vec<i32>,
    /// gapped X-drops (raw); 0 for an ungapped search
    pub gap_x_dropoff: i32,
    pub gap_x_dropoff_final: i32,
    /// the nucleotide table's `round_down` (gapped reward/penalty searches)
    pub round_down: bool,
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
/// context with these residues (blastna codes), under matrix scoring.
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

/// A query's contexts as the statistics see them.
pub fn query_contexts(q: &Query) -> Vec<ContextIn> {
    q.contexts
        .iter()
        .map(|c| {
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
            ContextIn { counts, len: c.len }
        })
        .collect()
}

/// A double to `Int4` as x86-64's `cvttsd2si` does: truncation, and
/// `INT_MIN` for NaN and out-of-range values.
pub fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x < -2147483648.0 { i32::MIN } else { x as i32 }
}

/// `s_BlastKarlinBlkIsValid`
fn kbp_valid(k: &Karlin) -> bool {
    k.lambda > 0.0 && k.k > 0.0 && k.h > 0.0
}

/// `BLAST_Cutoffs` as blastn calls it (the score passed in is 1; no gap
/// decay applies, blastn having no link parameters): the cutoff score for
/// e-value `e` in search space `searchsp`, at least 1.
pub fn cutoff_score(k: &Karlin, e: f64, searchsp: f64) -> i32 {
    if k.lambda == -1.0 || k.k == -1.0 || k.h == -1.0 {
        return 1;
    }
    let mut es = 1;
    if e > 0.0 {
        // BlastKarlinEtoS_simple
        es = if k.lambda < 0.0 || k.k < 0.0 || k.h < 0.0 {
            SCORE_MIN
        } else {
            c_int(((k.k * searchsp / e.max(1.0e-297)).ln() / k.lambda).ceil())
        };
    }
    es.max(1)
}

/// `BLAST_KarlinStoE_simple` as `Blast_HSPListGetEvalues` calls it for
/// blastn (no gap decay, scale 1): `searchsp * exp(-lambda * S + log K)`,
/// with S's low bit cleared under the table's `round_down` (gapped
/// searches only). No block, or lambda <= 0 (RMBlast's mode 3), gives 1.0
/// (RMBlast's guard; stock BLAST asserts there).
pub fn evalue(k: Option<&Karlin>, score: i32, searchsp: i128, round_down: bool) -> f64 {
    match k {
        Some(k) if k.lambda > 0.0 => {
            if k.lambda < 0.0 || k.k < 0.0 || k.h < 0.0 {
                return -1.0;
            }
            let s = if round_down { score & !1 } else { score };
            searchsp as f64 * ((-k.lambda * s as f64) + k.log_k).exp()
        }
        _ => 1.0,
    }
}

/// `Blast_HSPListGetBitScores`: `(S * lambda - log K) / ln 2` of the raw
/// (unrounded) score; 0 without statistics.
pub fn bit_score(k: Option<&Karlin>, score: i32) -> f64 {
    match k {
        Some(k) if k.lambda > 0.0 => (score as f64 * k.lambda - k.log_k) / LN2,
        _ => 0.0,
    }
}

/// The batch's parameters for these contexts. `Err`: setup fails, with
/// BLAST's message (or the scoring isn't ported). A batch with no valid
/// context is not an error here: BLAST's message for it is the caller's.
pub fn derive_batch(sc: &Scoring, contexts: &[ContextIn], space: &SearchSpace) -> Result<BatchParams, String> {
    derive_batch_searchsp(sc, contexts, space, &[])
}

/// [`derive_batch`] with BLAST's per-context search spaces
/// (`searchsp_eff[]`, `num_searchspaces > 1`): a chunk of a split query
/// reads the full batch's effective search spaces
/// (`SplitQuery_SetEffectiveSearchSpace`) by its *chunk* context index
/// (`s_GetEffectiveSearchSpaceForContext`). Empty = none (then `-searchsp`
/// or the computed value).
pub fn derive_batch_searchsp(sc: &Scoring, contexts: &[ContextIn], space: &SearchSpace, per_context: &[i64])
                             -> Result<BatchParams, String> {
    let n = contexts.len();
    let matrix_only = matches!(sc.mode, ScoreMode::Matrix { .. });

    // validity and the ungapped blocks (BlastSetup_ScoreBlkInit)
    let (valid, ungapped): (Vec<bool>, Vec<Option<Karlin>>) = match &sc.mode {
        ScoreMode::RewardPenalty { reward, penalty } => {
            let mat = RpMatrix::new(*reward, *penalty);
            let std = stats::std_freqs();
            contexts
                .iter()
                .map(|c| {
                    let k = (c.len > 0)
                        .then(|| stats::ungapped(&stats::score_freq(&mat, &stats::residue_freqs_counts(&c.counts), &std)))
                        .flatten();
                    (k.is_some(), k)
                })
                .unzip()
        }
        ScoreMode::Matrix { matrix, .. } => {
            contexts.iter().map(|c| (c.len > 0 && context_valid_counts(matrix, &c.counts), None)).unzip()
        }
    };
    // gapped blocks (Blast_ScoreBlkKbpGappedCalc), or the ungapped ones
    // for an ungapped search: kbp_array
    let mut round_down = false;
    let mut karlin: Vec<Option<Karlin>> = vec![None; n];
    if !sc.gapped && matrix_only {
        return Err("-ungapped with -matrix is not supported yet".into());
    }
    for c in (0..n).filter(|&c| valid[c]) {
        karlin[c] = Some(if !sc.gapped {
            ungapped[c].unwrap()
        } else {
            match &sc.mode {
                ScoreMode::RewardPenalty { reward, penalty } => {
                    let t = stats::nucl_table(*reward, *penalty)?;
                    round_down = t.round_down;
                    stats::gapped(&t, sc.gap_open, sc.gap_extend, ungapped[c].as_ref().unwrap(), *reward, *penalty)?
                }
                ScoreMode::Matrix { name, user_ka, .. } => {
                    match (table_ka(name, sc.gap_open, sc.gap_extend), user_ka) {
                        (Some((lambda, k, h)), _) => Karlin { lambda, k, log_k: k.ln(), h },
                        (None, Some((lambda, k, alpha, _))) => Karlin { lambda: *lambda, k: *k, log_k: k.ln(),
                                                                        h: lambda / alpha },
                        (None, None) => Karlin { lambda: -1.0, k: -1.0, log_k: -1.0, h: -1.0 },
                    }
                }
            }
        });
    }

    // effective lengths (BLAST_CalcEffLengths)
    let alpha_beta: Vec<Option<(f64, f64)>> = (0..n)
        .map(|c| {
            let k = karlin[c]?;
            match &sc.mode {
                ScoreMode::RewardPenalty { reward, penalty } => stats::alpha_beta(*reward, *penalty, sc.gap_open,
                    sc.gap_extend, ungapped[c].as_ref()?, sc.gapped),
                ScoreMode::Matrix { user_ka: Some((_, _, alpha, beta)), .. } => Some((*alpha, *beta)),
                // mode 3's sentinel block skips the calculation anyway
                ScoreMode::Matrix { .. } => (k.h > 0.0 && k.lambda > 0.0).then(|| (k.lambda / k.h, 0.0)),
            }
        })
        .collect();
    let eff_in: Vec<EffLenContext> = (0..n)
        .map(|c| EffLenContext { query_length: contexts[c].len as i32, kbp: karlin[c].as_ref(), alpha_beta: alpha_beta[c] })
        .collect();
    let eff = stats::eff_lengths(&eff_in, space.db_length, space.num_seqs, space.dbsize, space.searchsp,
                                 per_context, space.warts_and_all);

    // hit saving (BlastHitSavingParametersUpdate)
    let (mut hit_cutoff, mut hit_cutoff_max) = (vec![i32::MAX; n], vec![0; n]);
    if sc.min_raw_gapped_score > 0 {
        hit_cutoff.fill(sc.min_raw_gapped_score);
        hit_cutoff_max.fill(if matrix_only { sc.min_raw_gapped_score / 2 } else { sc.min_raw_gapped_score });
    } else {
        for c in (0..n).filter(|&c| valid[c]) {
            let s = cutoff_score(karlin[c].as_ref().unwrap(), sc.expect, eff[c].searchsp as f64);
            hit_cutoff[c] = s;
            hit_cutoff_max[c] = s;
        }
    }

    // the ungapped stage (BlastInitialWordParametersNew / Update)
    let avg = space.avg_subject_len;
    let (mut x_dropoff, mut cutoff, mut reduced_cutoff) = (vec![0; n], vec![i32::MAX; n], vec![0; n]);
    for c in (0..n).filter(|&c| valid[c]) {
        let x_init = if matrix_only {
            c_int(sc.xdrop_ungap)
        } else {
            c_int((sc.xdrop_ungap * LN2 / ungapped[c].unwrap().lambda).ceil())
        };
        let mut new_cutoff = if !sc.gapped || matrix_only {
            let k = karlin[c].unwrap();
            if !matrix_only || kbp_valid(&k) {
                // both strands' length, even with -strand
                let q = 2 * contexts[c].len as u64;
                let searchsp = ((avg as u64).min(q) * avg as u64) as i64;
                cutoff_score(&k, CUTOFF_E_BLASTN, searchsp as f64)
            } else {
                hit_cutoff_max[c]
            }
        } else {
            let k = ungapped[c].unwrap();
            c_int((sc.gap_trigger * LN2 + k.log_k) / k.lambda)
        };
        new_cutoff = new_cutoff.min(hit_cutoff_max[c]);
        cutoff[c] = new_cutoff;
        x_dropoff[c] = if x_init == 0 && !matrix_only { new_cutoff } else { x_init };
        reduced_cutoff[c] = c_int(0.8 * new_cutoff as f64);
    }

    // gapped X-drops (BlastExtensionParametersNew)
    let (gap_x_dropoff, gap_x_dropoff_final) = if matrix_only {
        (c_int(sc.xdrop_gap), c_int(sc.xdrop_gap_final))
    } else if sc.gapped {
        let mut min_lambda = i32::MAX as f64;
        for k in karlin.iter().flatten().filter(|k| kbp_valid(k)) {
            if min_lambda > k.lambda {
                min_lambda = k.lambda;
            }
        }
        let x = c_int(sc.xdrop_gap * LN2 / min_lambda);
        (x, c_int((sc.xdrop_gap_final * LN2 / min_lambda).max(x as f64)))
    } else {
        (0, 0)
    };

    Ok(BatchParams {
        context: ContextParams { valid, x_dropoff, cutoff, reduced_cutoff },
        stats: TracebackParams {
            karlin,
            length_adjustment: eff.iter().map(|e| e.length_adjustment).collect(),
            eff_searchsp: eff.iter().map(|e| e.searchsp).collect(),
        },
        ungapped,
        hit_cutoff,
        hit_cutoff_max,
        gap_x_dropoff,
        gap_x_dropoff_final,
        round_down,
    })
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

impl<'a> Scoring<'a> {
    /// From the front end's resolved options; `matrix`: the `-matrix`
    /// file's name and contents when one was given.
    pub fn from_core(core: &'a crate::blastn::options::CoreOptions, matrix: Option<(&'a str, &'a NuclMatrix)>) -> Self {
        let mode = match matrix {
            Some((name, matrix)) => {
                let user = core.matrix_lambda > 0.0 && core.matrix_k > 0.0 && core.matrix_alpha > 0.0;
                ScoreMode::Matrix { name, matrix,
                                    user_ka: user.then_some((core.matrix_lambda, core.matrix_k, core.matrix_alpha,
                                                             core.matrix_beta)) }
            }
            None => ScoreMode::RewardPenalty { reward: core.reward, penalty: core.penalty },
        };
        Scoring {
            mode,
            gap_open: core.gap_open,
            gap_extend: core.gap_extend,
            gapped: core.gapped_calculation,
            xdrop_ungap: core.x_dropoff,
            xdrop_gap: core.gap_x_dropoff,
            xdrop_gap_final: core.gap_x_dropoff_final,
            gap_trigger: core.gap_trigger,
            min_raw_gapped_score: core.cutoff_score,
            expect: core.expect_value,
        }
    }
}
