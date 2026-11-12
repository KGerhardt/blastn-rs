//! Scoring and Karlin-Altschul statistics for reward/penalty blastn (M3),
//! a literal port of BLAST 2.17's `blast_stat.c` (docs/spec/scoring_stats.md).
//! The ungapped statistics depend on floating-point operation order, so
//! the loops, operation order and the helpers (`BLAST_Expm1`, `BLAST_Powi`,
//! `BLAST_Nint`) follow the C code exactly; libm's `exp` / `log` are the
//! same glibc functions BLAST calls.

use crate::nucl_ka;

/// blastna code count; code 15 is the gap / strand sentinel.
pub const BLASTNA_SIZE: usize = 16;
/// `BLASTNA_TO_NCBI4NA`
const BLASTNA_TO_NCBI4NA: [u8; 16] = [1, 2, 4, 8, 5, 10, 3, 12, 9, 6, 14, 13, 11, 7, 15, 0];
/// `BLAST_SCORE_MIN` / `BLAST_SCORE_MAX`
const SCORE_MIN: i32 = i16::MIN as i32;
const SCORE_MAX: i32 = i16::MAX as i32;
/// `BLAST_SCORE_RANGE_MAX`
const SCORE_RANGE_MAX: i32 = SCORE_MAX - SCORE_MIN;

/// `BLAST_Nint`: round half away from zero.
pub fn nint(x: f64) -> i64 {
    (x + if x >= 0.0 { 0.5 } else { -0.5 }) as i64
}

/// `BLAST_Expm1` (ncbi_math.c): its own series for |x| <= 0.33.
pub fn expm1(x: f64) -> f64 {
    let absx = x.abs();
    if absx > 0.33 {
        return x.exp() - 1.0;
    }
    if absx < 1.0e-16 {
        return x;
    }
    x * (1.0
        + x * (1.0 / 2.0
            + x * (1.0 / 6.0
                + x * (1.0 / 24.0
                    + x * (1.0 / 120.0
                        + x * (1.0 / 720.0
                            + x * (1.0 / 5040.0
                                + x * (1.0 / 40320.0
                                    + x * (1.0 / 362880.0
                                        + x * (1.0 / 3628800.0
                                            + x * (1.0 / 39916800.0
                                                + x * (1.0 / 479001600.0 + x / 6227020800.0))))))))))))
}

/// `BLAST_Powi`
pub fn powi(mut x: f64, mut n: i32) -> f64 {
    if n == 0 {
        return 1.0;
    }
    if x == 0.0 {
        return if n < 0 { f64::INFINITY } else { 0.0 };
    }
    if n < 0 {
        x = 1.0 / x;
        n = -n;
    }
    let mut y = 1.0;
    while n > 0 {
        if n & 1 != 0 {
            y *= x;
        }
        n /= 2;
        x *= x;
    }
    y
}

/// `BLAST_Gcd`
pub fn gcd(a: i32, b: i32) -> i32 {
    let (mut a, mut b) = (a, b.abs());
    if b > a {
        std::mem::swap(&mut a, &mut b);
    }
    while b != 0 {
        let c = a % b;
        a = b;
        b = c;
    }
    a
}

/// The reward/penalty scoring matrix over blastna codes
/// (`BlastScoreBlkNuclMatrixCreate`) with `loscore` / `hiscore`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct RpMatrix {
    pub m: [[i32; BLASTNA_SIZE]; BLASTNA_SIZE],
    pub loscore: i32,
    pub hiscore: i32,
}

impl RpMatrix {
    pub fn new(reward: i32, penalty: i32) -> Self {
        let mut degeneracy = [0i32; BLASTNA_SIZE];
        for (i, d) in degeneracy.iter_mut().enumerate() {
            *d = if i < 4 {
                1
            } else {
                (0..4).filter(|&j| BLASTNA_TO_NCBI4NA[i] & BLASTNA_TO_NCBI4NA[j] != 0).count() as i32
            };
        }
        let mut m = [[0i32; BLASTNA_SIZE]; BLASTNA_SIZE];
        for i in 0..BLASTNA_SIZE {
            for j in i..BLASTNA_SIZE {
                if BLASTNA_TO_NCBI4NA[i] & BLASTNA_TO_NCBI4NA[j] != 0 {
                    let v = nint(((degeneracy[j] - 1) * penalty + reward) as f64 / degeneracy[j] as f64) as i32;
                    m[i][j] = v;
                    if i != j {
                        m[j][i] = v;
                    }
                } else {
                    m[i][j] = penalty;
                    m[j][i] = penalty;
                }
            }
        }
        for k in 0..BLASTNA_SIZE {
            m[BLASTNA_SIZE - 1][k] = i32::MIN / 2;
            m[k][BLASTNA_SIZE - 1] = i32::MIN / 2;
        }
        // BlastScoreBlkMaxScoreSet
        let (mut lo, mut hi) = (SCORE_MAX, SCORE_MIN);
        for row in &m {
            for &s in row {
                if s <= SCORE_MIN || s >= SCORE_MAX {
                    continue;
                }
                lo = lo.min(s);
                hi = hi.max(s);
            }
        }
        RpMatrix { m, loscore: lo.max(SCORE_MIN), hiscore: hi.min(SCORE_MAX) }
    }
}

/// Score frequencies (`Blast_ScoreFreq`): `sprob[s]` for `s` in
/// `loscore..=hiscore`, the observed range and the average score.
#[derive(Clone, Debug)]
pub struct ScoreFreq {
    /// probabilities for scores `score_min..=score_max`, with zero padding
    /// on both sides (`PAD`) so out-of-range reads see 0
    sprob: Vec<f64>,
    score_min: i32,
    pub obs_min: i32,
    pub obs_max: i32,
    pub score_avg: f64,
}

const PAD: i32 = 1024;

impl ScoreFreq {
    fn idx(&self, s: i32) -> usize {
        (s - self.score_min + PAD) as usize
    }
    pub fn p(&self, s: i32) -> f64 {
        let i = s - self.score_min + PAD;
        if i < 0 || i as usize >= self.sprob.len() { 0.0 } else { self.sprob[i as usize] }
    }
}

/// `Blast_ResFreqString` + `Blast_ResFreqResComp` for a blastna context:
/// counts with N and gap zeroed, then `count / sum`.
pub fn residue_freqs(residues: &[u8]) -> [f64; BLASTNA_SIZE] {
    residue_freqs_counts(&crate::params::residue_counts(residues))
}

/// `residue_freqs` from the context's residue counts.
pub fn residue_freqs_counts(counts: &[u64; BLASTNA_SIZE]) -> [f64; BLASTNA_SIZE] {
    let mut comp = *counts;
    comp[14] = 0; // N
    comp[15] = 0; // gap
    let mut sum = 0.0f64;
    for &c in &comp {
        sum += c as f64;
    }
    let mut p = [0.0f64; BLASTNA_SIZE];
    if sum == 0.0 {
        return p;
    }
    for i in 0..BLASTNA_SIZE {
        p[i] = comp[i] as f64 / sum;
    }
    p
}

/// `Blast_ResFreqStdComp` for nucleotides: A, C, G, T at 25 each, then
/// normalised to 1.
pub fn std_freqs() -> [f64; BLASTNA_SIZE] {
    let mut p = [0.0f64; BLASTNA_SIZE];
    p[..4].fill(25.0);
    let sum: f64 = p.iter().fold(0.0, |s, &x| s + x);
    for x in p.iter_mut() {
        *x /= sum;
        *x *= 1.0;
    }
    p
}

/// `BlastScoreFreqCalc`
pub fn score_freq(mat: &RpMatrix, p1: &[f64; BLASTNA_SIZE], p2: &[f64; BLASTNA_SIZE]) -> ScoreFreq {
    let (score_min, score_max) = (mat.loscore, mat.hiscore);
    let n = (score_max - score_min + 1 + 2 * PAD) as usize;
    let mut sf = ScoreFreq { sprob: vec![0.0; n], score_min, obs_min: 0, obs_max: 0, score_avg: 0.0 };
    for i in 0..BLASTNA_SIZE {
        for j in 0..BLASTNA_SIZE {
            let s = mat.m[i][j];
            if s >= mat.loscore {
                let k = sf.idx(s);
                sf.sprob[k] += p1[i] * p2[j];
            }
        }
    }
    let mut score_sum = 0.0f64;
    let (mut obs_min, mut obs_max) = (SCORE_MIN, SCORE_MIN);
    for s in score_min..=score_max {
        let v = sf.sprob[sf.idx(s)];
        if v > 0.0 {
            score_sum += v;
            obs_max = s;
            if obs_min == SCORE_MIN {
                obs_min = s;
            }
        }
    }
    sf.obs_min = obs_min;
    sf.obs_max = obs_max;
    let mut avg = 0.0f64;
    if score_sum > 0.0001 || score_sum < -0.0001 {
        for s in obs_min..=obs_max {
            let k = sf.idx(s);
            sf.sprob[k] /= score_sum;
            avg += s as f64 * sf.sprob[k];
        }
    }
    sf.score_avg = avg;
    sf
}

/// `BlastScoreChk`
fn score_chk(lo: i32, hi: i32) -> bool {
    !(lo >= 0 || hi <= 0 || lo < SCORE_MIN || hi > SCORE_MAX || hi - lo > SCORE_RANGE_MAX)
}

/// `NlmKarlinLambdaNR`
fn nlm_lambda_nr(sf: &ScoreFreq, d: i32, low: i32, high: i32, lambda0: f64, tolx: f64, itmax: i32, max_newton: i32) -> f64 {
    let (mut a, mut b) = (0.0f64, 1.0f64);
    let mut f = 4.0f64;
    let mut is_newton = false;
    let x0 = (-lambda0).exp();
    let mut x = if 0.0 < x0 && x0 < 1.0 { x0 } else { 0.5 };
    let mut k = 0;
    while k < itmax {
        let fold = f;
        let was_newton = is_newton;
        is_newton = false;
        let mut g = 0.0f64;
        f = sf.p(low);
        let mut i = low + d;
        while i < 0 {
            g = x * g + f;
            f = f * x + sf.p(i);
            i += d;
        }
        g = x * g + f;
        f = f * x + sf.p(0) - 1.0;
        let mut i = d;
        while i <= high {
            g = x * g + f;
            f = f * x + sf.p(i);
            i += d;
        }
        if f > 0.0 {
            a = x;
        } else if f < 0.0 {
            b = x;
        } else {
            break;
        }
        if b - a < 2.0 * a * (1.0 - b) * tolx {
            x = (a + b) / 2.0;
            break;
        }
        if k >= max_newton || (was_newton && f.abs() > 0.9 * fold.abs()) || g >= 0.0 {
            x = (a + b) / 2.0;
        } else {
            let p = -f / g;
            let y = x + p;
            if y <= a || y >= b {
                x = (a + b) / 2.0;
            } else {
                is_newton = true;
                x = y;
                if p.abs() < tolx * x * (1.0 - x) {
                    break;
                }
            }
        }
        k += 1;
    }
    -x.ln() / d as f64
}

/// `Blast_KarlinLambdaNR`
pub fn lambda_nr(sf: &ScoreFreq, lambda0: f64) -> f64 {
    let (low, high) = (sf.obs_min, sf.obs_max);
    if sf.score_avg >= 0.0 || !score_chk(low, high) {
        return -1.0;
    }
    let mut d = -low;
    let mut i = 1;
    while i <= high - low && d > 1 {
        if sf.p(i + low) != 0.0 {
            d = gcd(d, i);
        }
        i += 1;
    }
    nlm_lambda_nr(sf, d, low, high, lambda0, 1.0e-5, 20, 20 + 17)
}

/// `BlastKarlinLtoH`
pub fn lambda_to_h(sf: &ScoreFreq, lambda: f64) -> f64 {
    if lambda < 0.0 {
        return -1.0;
    }
    let (low, high) = (sf.obs_min, sf.obs_max);
    if !score_chk(low, high) {
        return -1.0;
    }
    let etonlam = (-lambda).exp();
    let mut sum = low as f64 * sf.p(low);
    for score in low + 1..=high {
        sum = score as f64 * sf.p(score) + etonlam * sum;
    }
    let scale = powi(etonlam, high);
    if scale > 0.0 { lambda * sum / scale } else { lambda * (lambda * high as f64 + sum.ln()).exp() }
}

/// `BlastKarlinLHtoK`, including its reading of the unscaled score array
/// with scaled offsets when the scores share a divisor.
pub fn lh_to_k(sf: &ScoreFreq, lambda: f64, h: f64) -> f64 {
    if lambda <= 0.0 || h <= 0.0 || sf.score_avg >= 0.0 {
        return -1.0;
    }
    let low0 = sf.obs_min;
    let mut high = sf.obs_max;
    let mut low = low0;
    let mut range = high - low;
    // probArrayStartLow = &sprob[low] (unscaled)
    let start = |t: i32| sf.p(low0 + t);
    let mut divisor = -low;
    let mut i = 1;
    while i <= range && divisor > 1 {
        if start(i) != 0.0 {
            divisor = gcd(divisor, i);
        }
        i += 1;
    }
    high /= divisor;
    low /= divisor;
    let lambda = lambda * divisor as f64;
    range = high - low;
    let mut first_term = h / lambda;
    let exp_minus_lambda = (-lambda).exp();
    if low == -1 && high == 1 {
        let (pl, ph) = (sf.p(low * divisor), sf.p(high * divisor));
        return (pl - ph) * (pl - ph) / pl;
    }
    if low == -1 || high == 1 {
        if high != 1 {
            let score_avg = sf.score_avg / divisor as f64;
            first_term = (score_avg * score_avg) / first_term;
        }
        return first_term * (1.0 - exp_minus_lambda);
    }
    let sumlimit = 0.0001f64;
    let iterlimit = 100i32;
    let mut asp = vec![0.0f64; (iterlimit * range + 1) as usize];
    let mut outer_sum = 0.0f64;
    let (mut low_as, mut high_as) = (0i32, 0i32);
    asp[0] = 1.0;
    let mut inner_sum = 1.0f64;
    let mut iter = 0i32;
    while iter < iterlimit && inner_sum > sumlimit {
        let mut first = range;
        let mut last = range;
        low_as += low;
        high_as += high;
        // dynamic program: ptrP from (high_as - low_as) down to 0
        let mut ptr_p = (high_as - low_as) as isize;
        while ptr_p >= 0 {
            let mut ptr1 = ptr_p - first as isize;
            let ptr1e = ptr_p - last as isize;
            let mut ptr2 = first;
            inner_sum = 0.0;
            while ptr1 >= ptr1e {
                let v1 = if ptr1 >= 0 { asp[ptr1 as usize] } else { 0.0 };
                inner_sum += v1 * start(ptr2);
                ptr1 -= 1;
                ptr2 += 1;
            }
            if first != 0 {
                first -= 1;
            }
            if ptr_p <= range as isize {
                last -= 1;
            }
            asp[ptr_p as usize] = inner_sum;
            ptr_p -= 1;
        }
        // Horner's rule
        ptr_p += 1;
        inner_sum = asp[ptr_p as usize];
        let mut i = low_as + 1;
        while i < 0 {
            ptr_p += 1;
            inner_sum = asp[ptr_p as usize] + inner_sum * exp_minus_lambda;
            i += 1;
        }
        inner_sum *= exp_minus_lambda;
        while i <= high_as {
            ptr_p += 1;
            inner_sum += asp[ptr_p as usize];
            i += 1;
        }
        iter += 1;
        inner_sum /= iter as f64;
        outer_sum += inner_sum;
    }
    -(-2.0 * outer_sum).exp() / (first_term * expm1(-lambda))
}

/// A Karlin-Altschul block (the engine's).
pub use crate::traceback::Karlin;

/// `Blast_KarlinBlkUngappedCalc`: `None` where BLAST fails (the context
/// becomes invalid).
pub fn ungapped(sf: &ScoreFreq) -> Option<Karlin> {
    let lambda = lambda_nr(sf, 0.5);
    if lambda < 0.0 {
        return None;
    }
    let h = lambda_to_h(sf, lambda);
    if h < 0.0 {
        return None;
    }
    let k = lh_to_k(sf, lambda, h);
    if k < 0.0 {
        return None;
    }
    Some(Karlin { lambda, k, log_k: k.ln(), h })
}

/// The `blastn_values_*` table for a reward/penalty pair after gcd
/// scaling (`s_GetNuclValuesArray` + `s_SplitArrayOf8` +
/// `s_AdjustGapParametersByGcd`).
pub struct NuclTable {
    /// the non-affine (0/0) row, if any
    pub linear: Option<[f64; 8]>,
    pub normal: Vec<[f64; 8]>,
    pub gap_open_max: i32,
    pub gap_extend_max: i32,
    pub round_down: bool,
}

/// `Err` with BLAST's message for an unsupported pair.
pub fn nucl_table(reward: i32, penalty: i32) -> Result<NuclTable, String> {
    let divisor = gcd(reward, penalty);
    let (r, p) = if divisor != 1 { (reward / divisor, penalty / divisor) } else { (reward, penalty) };
    let pair = nucl_ka::PAIRS
        .iter()
        .find(|e| e.reward == r && -e.penalty == p)
        .ok_or_else(|| format!("Substitution scores {r} and {p} are not supported"))?;
    let split = pair.rows[0][0] == 0.0 && pair.rows[0][1] == 0.0;
    let mut linear = split.then(|| pair.rows[0]);
    let mut normal: Vec<[f64; 8]> = if split { pair.rows[1..].to_vec() } else { pair.rows.to_vec() };
    let (mut gom, mut gem) = (pair.gap_open_max, pair.gap_extend_max);
    if divisor != 1 {
        gom *= divisor;
        gem *= divisor;
        let d = divisor as f64;
        for row in normal.iter_mut().chain(linear.iter_mut()) {
            row[0] *= d;
            row[1] *= d;
            row[2] /= d;
            row[5] /= d;
        }
    }
    Ok(NuclTable { linear, normal, gap_open_max: gom, gap_extend_max: gem, round_down: pair.round_down })
}

/// `Blast_KarlinBlkNuclGappedCalc` for one context.
pub fn gapped(t: &NuclTable, gap_open: i32, gap_extend: i32, ungapped: &Karlin, reward: i32, penalty: i32)
    -> Result<Karlin, String> {
    let from = |row: &[f64; 8]| Karlin { lambda: row[2], k: row[3], log_k: row[3].ln(), h: row[4] };
    if gap_open == 0 && gap_extend == 0 {
        if let Some(l) = &t.linear {
            return Ok(from(l));
        }
    }
    if let Some(row) = t.normal.iter().find(|r| r[0] == gap_open as f64 && r[1] == gap_extend as f64) {
        return Ok(from(row));
    }
    if gap_open >= t.gap_open_max && gap_extend >= t.gap_extend_max {
        return Ok(*ungapped);
    }
    Err(format!(
        "Gap existence and extension values {gap_open} and {gap_extend} are not supported for substitution scores {reward} and {penalty}"
    ))
}

/// `Blast_GetNuclAlphaBeta`: `None` for an unsupported pair (BLAST then
/// leaves α and β at their initial 0).
pub fn alpha_beta(reward: i32, penalty: i32, gap_open: i32, gap_extend: i32, kbp: &Karlin, gapped: bool)
    -> Option<(f64, f64)> {
    let t = nucl_table(reward, penalty).ok()?;
    if gapped {
        if gap_open == 0 && gap_extend == 0 {
            if let Some(l) = &t.linear {
                return Some((l[5], l[6]));
            }
        } else if let Some(row) = t.normal.iter().find(|r| r[0] == gap_open as f64 && r[1] == gap_extend as f64) {
            return Some((row[5], row[6]));
        }
    }
    let beta = if (reward == 1 && penalty == -1) || (reward == 2 && penalty == -3) { -2.0 } else { 0.0 };
    Some((kbp.lambda / kbp.h, beta))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn matrix_basics() {
        let m = RpMatrix::new(1, -2);
        assert_eq!((m.loscore, m.hiscore), (-2, 1));
        assert_eq!(m.m[0][0], 1);
        assert_eq!(m.m[0][4], -1); // A vs R: nint((1*-2+1)/2) = nint(-0.5) = -1
        assert_eq!(m.m[15][3], i32::MIN / 2);
        let m = RpMatrix::new(3, -2);
        assert_eq!(m.m[4][4], 1); // R/R: nint((-2+3)/2) = nint(0.5) = 1
    }

    #[test]
    fn std_composition() {
        let p = std_freqs();
        assert_eq!(p[0], 0.25);
        assert_eq!(p[4], 0.0);
    }
}

/// One context's effective lengths.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct EffLen {
    pub length_adjustment: i32,
    /// The effective search space. By default the exact product. Under
    /// `-warts-and-all`, BLAST's `Int8` multiply, which wraps (and can go
    /// negative) for huge databases. Where BLAST does not overflow, the
    /// two are equal.
    pub searchsp: i128,
}

/// One context as `BLAST_CalcEffLengths` sees it.
pub struct EffLenContext<'a> {
    pub query_length: i32,
    /// the block the lengths use (`kbp_gap_std` for gapped searches,
    /// `kbp_std` otherwise); `None`: invalid context
    pub kbp: Option<&'a Karlin>,
    /// (alpha, beta) for this context (`Blast_GetNuclAlphaBeta`, or
    /// RMBlast's matrix modes); `None`: BLAST leaves the previous values
    pub alpha_beta: Option<(f64, f64)>,
}

/// `BLAST_CalcEffLengths` for blastn. `db_length` / `num_seqs`: the
/// totals the search uses (`seqdb::Totals::used_*`); `dbsize` (`-dbsize`)
/// overrides the length, `searchsp` (`-searchsp`, 0 = unset) replaces
/// every context's space. A block with lambda <= 0 (RMBlast's mode-3
/// sentinel) gets no adjustment. `warts_and_all`: reproduce BLAST's 64-bit
/// wrap of the search space (docs/decisions.md, "Warts-and-all mode").
pub fn eff_lengths(contexts: &[EffLenContext], db_length: i64, num_seqs: i32, dbsize: i64, searchsp: i64,
                   per_context: &[i64], warts_and_all: bool) -> Vec<EffLen> {
    let db_length = if dbsize > 0 { dbsize } else { db_length };
    // s_GetEffectiveSearchSpaceForContext: one value for all, or one per
    // context index
    let sp_for = |c: usize| if per_context.is_empty() { searchsp } else { per_context[c] };
    let mut out: Vec<EffLen> =
        (0..contexts.len()).map(|c| EffLen { length_adjustment: 0, searchsp: sp_for(c) as i128 }).collect();
    if db_length == 0 && searchsp == 0 && per_context.is_empty() {
        return out;
    }
    let (mut alpha, mut beta) = (0.0f64, 0.0f64);
    for (c, ctx) in contexts.iter().enumerate() {
        let Some(kbp) = ctx.kbp else { continue };
        if ctx.query_length <= 0 {
            continue;
        }
        if let Some((a, b)) = ctx.alpha_beta {
            alpha = a;
            beta = b;
        }
        if kbp.lambda <= 0.0 {
            continue;
        }
        let adj = crate::params::length_adjustment_for(kbp.k, kbp.log_k, alpha / kbp.lambda, beta,
                                                         ctx.query_length, db_length, num_seqs);
        let sp: i128 = if sp_for(c) != 0 {
            sp_for(c) as i128
        } else {
            let mut eff_db = db_length - num_seqs as i64 * adj as i64;
            if eff_db <= 0 {
                eff_db = 1;
            }
            let q = (ctx.query_length - adj) as i64;
            if warts_and_all { eff_db.wrapping_mul(q) as i128 } else { eff_db as i128 * q as i128 }
        };
        out[c] = EffLen { length_adjustment: adj, searchsp: sp };
    }
    out
}
