//! Number formatting as BLAST's tabular output prints it: e-values and bit
//! scores (C's `%.Ne` and fixed widths).

/// C's `%.Ne`: Rust's mantissa (same half-to-even rounding of the exact
/// binary value), with C's signed, at-least-two-digit exponent.
fn c_exp(x: f64, digits: usize) -> String {
    let s = format!("{x:.digits$e}");
    let (m, e) = s.split_once('e').unwrap();
    let e: i32 = e.parse().unwrap();
    format!("{m}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

/// A tabular e-value (`CBlastTabularInfo::SetScores`; docs/spec/traceback_output.md §3.4).
pub fn tabular_evalue(e: f64) -> String {
    if e < 1.0e-180 {
        "0.0".into()
    } else if e < 0.0009 {
        c_exp(e, 2)
    } else if e < 0.1 {
        format!("{e:4.3}")
    } else if e < 1.0 {
        format!("{e:3.2}")
    } else if e < 10.0 {
        format!("{e:2.1}")
    } else {
        format!("{e:2.0}")
    }
}

/// A tabular bit score (docs/spec/traceback_output.md §3.4).
pub fn tabular_bit_score(b: f64) -> String {
    if b > 99999.0 {
        c_exp(b, 3)
    } else if b > 99.9 {
        format!("{:3}", b as i64)
    } else {
        format!("{b:4.1}")
    }
}
