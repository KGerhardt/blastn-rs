//! BLAST's core option structs for a blastn search, as the C++ layer fills
//! them before `CBlastOptionsLocal::Validate()`: extension, scoring, lookup
//! table, initial word, hit saving, query setup, effective lengths and
//! database options. [`CoreOptions::dump`] writes them in the format of
//! the `O` line of the instrumented BLAST (`instrument_options.py`), so the
//! front end can be compared with BLAST field by field.

use std::fmt::Write;

/// `EBlastPrelimGapExt` / `EBlastTbackExt` values blastn uses.
pub const DYN_PROG: i32 = 0;
pub const GREEDY: i32 = 1;

/// `ELookupTableType`
pub const MB_LOOKUP: i32 = 0;
pub const NA_LOOKUP: i32 = 2;

/// `EBlastStage` eBoth (= ePrelimSearch | eTracebackSearch)
pub const STAGE_BOTH: i32 = 3;

/// `eBlastTypeBlastn` (megablast and dc-megablast map to it too)
pub const PROGRAM_BLASTN: i32 = 12;

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Dust {
    pub level: i32,
    pub window: i32,
    pub linker: i32,
}

/// `SDustOptionsNew`
pub const DUST_DEFAULT: Dust = Dust { level: 20, window: 64, linker: 1 };

#[derive(Clone, Copy, Debug, PartialEq)]
pub struct BestHit {
    pub overhang: f64,
    pub score_edge: f64,
}

/// `kBestHit_OverhangDflt`, `kBestHit_ScoreEdgeDflt`
pub const BEST_HIT_OVERHANG_DEFAULT: f64 = 0.1;
pub const BEST_HIT_SCORE_EDGE_DEFAULT: f64 = 0.1;

#[derive(Clone, Debug, PartialEq)]
pub struct CoreOptions {
    // BlastExtensionOptions
    pub gap_x_dropoff: f64,
    pub gap_x_dropoff_final: f64,
    pub prelim_gap_ext: i32,
    pub tback_ext: i32,
    // BlastScoringOptions
    /// `-matrix` (blast-rs: custom matrices in blastn mode)
    pub matrix: Option<String>,
    pub reward: i32,
    pub penalty: i32,
    pub gapped_calculation: bool,
    /// `-complexity_adjust` (RMBlast)
    pub complexity_adjusted_scoring: bool,
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `-matrix_lambda`, `-matrix_k`, `-matrix_alpha`, `-matrix_beta`
    /// (RMBlast: user-supplied gapped statistics for a custom matrix)
    pub matrix_lambda: f64,
    pub matrix_k: f64,
    pub matrix_alpha: f64,
    pub matrix_beta: f64,
    // LookupTableOptions
    pub lut_type: i32,
    pub word_size: i32,
    pub mb_template_length: i32,
    pub mb_template_type: i32,
    // BlastInitialWordOptions
    pub gap_trigger: f64,
    pub window_size: i32,
    pub scan_range: i32,
    pub x_dropoff: f64,
    // BlastHitSavingOptions
    pub expect_value: f64,
    pub cutoff_score: i32,
    pub percent_identity: f64,
    pub hitlist_size: i32,
    pub culling_limit: i32,
    pub mask_level: i32,
    /// `-mask_level_algo per_subject` (RMBlast)
    pub per_subject_masklevel: bool,
    /// `-sum_stats` (rmblastn only)
    pub do_sum_stats: bool,
    pub min_diag_separation: i32,
    pub query_cov_hsp_perc: f64,
    pub max_hsps_per_subject: i32,
    pub best_hit: Option<BestHit>,
    /// culling filter's max_hits (set only for a positive limit)
    pub culling: Option<i32>,
    /// `-culling-algo blast` (or `-warts-and-all`): BLAST's culling tree, with
    /// its tree-shape dependence and envelopment markdown (docs/blast_bugs.md
    /// 2.2, 2.3); otherwise the exact dominance test. blast-rs only: not
    /// part of BLAST's option dump.
    pub culling_blast: bool,
    /// subject best-hit filter's max_range_diff
    pub subject_besthit: Option<u32>,
    // QuerySetUpOptions
    pub strand_option: i32,
    pub mask_at_hash: bool,
    pub dust: Option<Dust>,
    /// an (empty) window-masker struct exists: `ClearFilterOptions`
    /// (blastn-short) allocates one with taxid 0 and no database
    pub wmask_struct: bool,
    // BlastEffectiveLengthsOptions
    pub db_length: i64,
    pub searchsp_eff: i64,
}

/// C's `printf("%.17g", x)`.
pub fn fmt_g17(x: f64) -> String {
    if x.is_nan() {
        return if x.is_sign_negative() { "-nan".into() } else { "nan".into() };
    }
    if x.is_infinite() {
        return if x < 0.0 { "-inf".into() } else { "inf".into() };
    }
    if x == 0.0 {
        return if x.is_sign_negative() { "-0".into() } else { "0".into() };
    }
    const P: i32 = 17;
    let e = format!("{:.*e}", (P - 1) as usize, x);
    let (mant, exp) = e.split_once('e').unwrap();
    let exp: i32 = exp.parse().unwrap();
    let neg = mant.starts_with('-');
    let digits: String = mant.chars().filter(|c| c.is_ascii_digit()).collect();
    let mut out = String::new();
    if neg {
        out.push('-');
    }
    if exp < -4 || exp >= P {
        let d = digits.trim_end_matches('0');
        out.push_str(&d[..1]);
        if d.len() > 1 {
            out.push('.');
            out.push_str(&d[1..]);
        }
        write!(out, "e{}{:02}", if exp < 0 { '-' } else { '+' }, exp.abs()).unwrap();
    } else if exp >= 0 {
        let (int, frac) = digits.split_at((exp + 1) as usize);
        out.push_str(int);
        let frac = frac.trim_end_matches('0');
        if !frac.is_empty() {
            out.push('.');
            out.push_str(frac);
        }
    } else {
        out.push_str("0.");
        for _ in 0..(-exp - 1) {
            out.push('0');
        }
        out.push_str(digits.trim_end_matches('0'));
    }
    out
}

impl CoreOptions {
    /// The `O` line (without the newline), field for field as
    /// `instrument_options.py` prints BLAST's structs. Fields blastn never
    /// changes print their constant values.
    pub fn dump(&self) -> String {
        let mut s = String::from("O");
        let mut f = Fields(&mut s);
        f.dbl("ext.gap_x_dropoff", self.gap_x_dropoff);
        f.dbl("ext.gap_x_dropoff_final", self.gap_x_dropoff_final);
        f.int("ext.ePrelimGapExt", self.prelim_gap_ext as i64);
        f.int("ext.eTbackExt", self.tback_ext as i64);
        f.int("ext.compositionBasedStats", 0);
        f.int("ext.unifiedP", 0);
        f.int("ext.max_mismatches", 0);
        f.int("ext.mismatch_window", 0);
        f.int("ext.chaining", 0);
        f.int("ext.program_number", PROGRAM_BLASTN as i64);
        f.str("score.matrix", self.matrix.as_deref());
        f.int("score.reward", self.reward as i64);
        f.int("score.penalty", self.penalty as i64);
        f.int("score.gapped_calculation", self.gapped_calculation as i64);
        f.int("score.complexity_adjusted_scoring", self.complexity_adjusted_scoring as i64);
        f.int("score.gap_open", self.gap_open as i64);
        f.int("score.gap_extend", self.gap_extend as i64);
        f.int("score.is_ooframe", 0);
        f.int("score.shift_pen", 32767);
        f.dbl("score.matrix_lambda", self.matrix_lambda);
        f.dbl("score.matrix_k", self.matrix_k);
        f.dbl("score.matrix_alpha", self.matrix_alpha);
        f.dbl("score.matrix_beta", self.matrix_beta);
        f.dbl("lut.threshold", 0.0);
        f.int("lut.lut_type", self.lut_type as i64);
        f.int("lut.word_size", self.word_size as i64);
        f.int("lut.mb_template_length", self.mb_template_length as i64);
        f.int("lut.mb_template_type", self.mb_template_type as i64);
        f.str("lut.phi_pattern", None);
        f.int("lut.stride", 0);
        f.int("lut.db_filter", 0);
        f.int("lut.max_db_word_count", 0);
        f.dbl("word.gap_trigger", self.gap_trigger);
        f.int("word.window_size", self.window_size as i64);
        f.int("word.scan_range", self.scan_range as i64);
        f.dbl("word.x_dropoff", self.x_dropoff);
        f.dbl("hit.expect_value", self.expect_value);
        f.int("hit.cutoff_score", self.cutoff_score as i64);
        f.int("hit.cutoff_score_fun0", 0);
        f.int("hit.cutoff_score_fun1", 0);
        f.dbl("hit.percent_identity", self.percent_identity);
        f.int("hit.max_edit_distance", 0);
        f.int("hit.hitlist_size", self.hitlist_size as i64);
        f.int("hit.hsp_num_max", 0);
        f.int("hit.total_hsp_limit", 0);
        f.int("hit.culling_limit", self.culling_limit as i64);
        f.int("hit.mask_level", self.mask_level as i64);
        f.int("hit.per_subject_masklevel", self.per_subject_masklevel as i64);
        f.int("hit.do_sum_stats", self.do_sum_stats as i64);
        f.int("hit.longest_intron", 0);
        f.int("hit.min_hit_length", 0);
        f.int("hit.min_diag_separation", self.min_diag_separation as i64);
        f.dbl("hit.low_score_perc", 0.0);
        f.dbl("hit.query_cov_hsp_perc", self.query_cov_hsp_perc);
        f.int("hit.max_hsps_per_subject", self.max_hsps_per_subject as i64);
        f.int("hit.paired", 0);
        f.int("hit.splice", 0);
        match self.best_hit {
            Some(b) => {
                f.dbl("hit.best_hit.overhang", b.overhang);
                f.dbl("hit.best_hit.score_edge", b.score_edge);
                f.int("hit.best_hit.stage", STAGE_BOTH as i64);
            }
            None => f.str("hit.best_hit", None),
        }
        match self.culling {
            Some(m) => {
                f.int("hit.culling.max_hits", m as i64);
                f.int("hit.culling.stage", STAGE_BOTH as i64);
            }
            None => f.str("hit.culling", None),
        }
        match self.subject_besthit {
            Some(d) => f.int("hit.subject_besthit.max_range_diff", d as i64),
            None => f.str("hit.subject_besthit", None),
        }
        f.str("query.filter_string", None);
        f.int("query.strand_option", self.strand_option as i64);
        f.int("query.genetic_code", 1);
        f.int("query.mask_at_hash", self.mask_at_hash as i64);
        match self.dust {
            Some(d) => {
                f.int("query.dust.level", d.level as i64);
                f.int("query.dust.window", d.window as i64);
                f.int("query.dust.linker", d.linker as i64);
            }
            None => f.str("query.dust", None),
        }
        f.str("query.seg", None);
        f.str("query.repeat.database", None);
        if self.wmask_struct {
            f.int("query.wmask.taxid", 0);
            f.str("query.wmask.database", None);
        } else {
            f.str("query.wmask", None);
        }
        f.str("query.readq", None);
        f.int("efflen.db_length", self.db_length);
        f.int("efflen.dbseq_num", 0);
        f.int("efflen.num_searchspaces", 1);
        f.int("efflen.searchsp_eff0", self.searchsp_eff);
        f.int("db.genetic_code", 0);
        s
    }
}

struct Fields<'a>(&'a mut String);

impl Fields<'_> {
    fn int(&mut self, k: &str, v: i64) {
        write!(self.0, "\t{k}={v}").unwrap();
    }
    fn dbl(&mut self, k: &str, v: f64) {
        write!(self.0, "\t{k}={}", fmt_g17(v)).unwrap();
    }
    fn str(&mut self, k: &str, v: Option<&str>) {
        write!(self.0, "\t{k}={}", v.unwrap_or("-")).unwrap();
    }
}

#[cfg(test)]
mod tests {
    use super::fmt_g17;

    #[test]
    fn g17() {
        assert_eq!(fmt_g17(10.0), "10");
        assert_eq!(fmt_g17(0.1), "0.10000000000000001");
        assert_eq!(fmt_g17(1e-5), "1.0000000000000001e-05");
        assert_eq!(fmt_g17(1e-30), "1.0000000000000001e-30");
        assert_eq!(fmt_g17(0.001), "0.001");
        assert_eq!(fmt_g17(0.25), "0.25");
        assert_eq!(fmt_g17(5e9), "5000000000");
        assert_eq!(fmt_g17(1e17), "1e+17");
        assert_eq!(fmt_g17(123456789012345678.0), "1.2345678901234568e+17");
        assert_eq!(fmt_g17(f64::INFINITY), "inf");
        assert_eq!(fmt_g17(0.0), "0");
        assert_eq!(fmt_g17(-2.5), "-2.5");
    }
}

// ---- the scoring parameters from the options (scoring stays independent of the front end)

impl<'a> crate::scoring::params::Scoring<'a> {
    /// From the front end's resolved options; `matrix`: the `-matrix`
    /// file's name and contents when one was given.
    pub fn from_core(core: &'a CoreOptions, matrix: Option<(&'a str, &'a crate::scoring::matrix::NuclMatrix)>) -> Self {
        let mode = match matrix {
            Some((name, matrix)) => {
                let user = core.matrix_lambda > 0.0 && core.matrix_k > 0.0 && core.matrix_alpha > 0.0;
                crate::scoring::params::ScoreMode::Matrix { name, matrix,
                                    user_ka: user.then_some((core.matrix_lambda, core.matrix_k, core.matrix_alpha,
                                                             core.matrix_beta)) }
            }
            None => crate::scoring::params::ScoreMode::RewardPenalty { reward: core.reward, penalty: core.penalty },
        };
        crate::scoring::params::Scoring {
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
