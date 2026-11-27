//! Matrix lambda for RMBlast's complexity-adjusted scoring. The score
//! adjustment itself lives with the traceback.

/// Solves sum f_i f_j exp(lambda m_ij) = 1 the way RMBlast does (Phil Green's
/// code from cross_match, in blast_stat.c): double from 0.5, then bisect to
/// within 1e-5. The loop order matches the C code so the result is bit-equal.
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
