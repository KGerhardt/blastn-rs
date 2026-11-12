//! RMBlast's complexity-adjusted scoring: the matrix lambda (the score
//! adjustment itself reads an alignment and stays with the traceback).

/// RMBlast's matrix lambda for complexity-adjusted scoring (Phil Green's,
/// from cross_match; blast_stat.c): the root of sum f_i f_j exp(l m_ij) = 1
/// over the bases with a frequency, found by doubling from 0.5, then
/// bisecting to an interval under 1e-5. Same loop order as the C code, and
/// the same glibc `exp`, so the same bits.
pub fn complexity_lambda(m: &[[i32; 16]; 16], freqs: &[f64; 16]) -> f64 {
    let sum_at = |lambda: f64| {
        let mut sum = 0.0f64;
        for i in 0..16 {
            for j in 0..16 {
                if freqs[i] != 0.0 && freqs[j] != 0.0 {
                    sum += freqs[i] * freqs[j] * (lambda * m[i][j] as f64).exp();
                }
            }
        }
        sum
    };
    let (mut lower, mut lambda) = (0.0f64, 0.5f64);
    loop {
        let sum = sum_at(lambda);
        if sum < 1.0 {
            lower = lambda;
            lambda *= 2.0;
        } else {
            break;
        }
    }
    let mut upper = lambda;
    while upper - lower > 0.00001 {
        lambda = (lower + upper) / 2.0;
        if sum_at(lambda) >= 1.0 {
            upper = lambda;
        } else {
            lower = lambda;
        }
    }
    lambda
}
