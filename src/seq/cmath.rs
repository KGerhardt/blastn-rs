//! C and NCBI-toolkit number semantics the ports must reproduce exactly:
//! `(int)` conversion, `BLAST_Nint`/`Expm1`/`Powi`/`Gcd` (ncbi_math.c), and
//! `NStr`'s number and boolean parsing as CArgs uses it.

/// `(int)x` as x86-64 compiles it (`cvttsd2si`): out of range or NaN gives
/// INT_MIN.
pub fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x < -2147483648.0 { i32::MIN } else { x as i32 }
}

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

/// `NStr::StringToInt8` as CArgs calls it: sign, then decimal or 0x-hex.
pub fn parse_int(s: &str) -> Option<i64> {
    let (neg, rest) = match s.as_bytes().first()? {
        b'+' => (false, &s[1..]),
        b'-' => (true, &s[1..]),
        _ => (false, s),
    };
    let mag: i128 = if let Some(h) = rest.strip_prefix("0x").or_else(|| rest.strip_prefix("0X")) {
        if h.is_empty() || !h.bytes().all(|b| b.is_ascii_hexdigit()) || h.len() > 17 {
            return None;
        }
        i128::from_str_radix(h, 16).ok()?
    } else {
        if rest.is_empty() || !rest.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let t = rest.trim_start_matches('0');
        if t.len() > 20 {
            return None;
        }
        if t.is_empty() { 0 } else { t.parse().ok()? }
    };
    let v = if neg { -mag } else { mag };
    i64::try_from(v).ok()
}

/// `NStr::StringToInt` with the default radix: optional sign, decimal
/// digits only (as `-dust`, ranges and `-outfmt` are parsed).
pub fn parse_decimal(s: &str) -> Option<i64> {
    let rest = s.strip_prefix(['+', '-']).unwrap_or(s);
    if rest.is_empty() || !rest.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse::<i64>().ok().or_else(|| s.strip_prefix('+').and_then(|t| t.parse().ok()))
}

/// A C99 hexadecimal float without its sign (`0x1.8p1`), wholly consumed.
fn parse_hex_real(s: &str) -> Option<f64> {
    let h = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X"))?;
    let (mant, exp) = match h.find(['p', 'P']) {
        Some(k) => (&h[..k], Some(&h[k + 1..])),
        None => (h, None),
    };
    let (int, frac) = mant.split_once('.').unwrap_or((mant, ""));
    if int.len() + frac.len() == 0 || !int.chars().chain(frac.chars()).all(|c| c.is_ascii_hexdigit()) {
        return None;
    }
    let mut v = 0f64;
    for c in int.chars().chain(frac.chars()) {
        v = v * 16.0 + c.to_digit(16).unwrap() as f64;
    }
    let mut e2: i64 = -4 * frac.len() as i64;
    if let Some(e) = exp {
        let digits = e.strip_prefix(['+', '-']).unwrap_or(e);
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        e2 += e.parse::<i64>().ok()?;
    }
    Some(v * 2f64.powi(e2.clamp(-2200, 2200) as i32))
}

/// `NStr::StringToDouble` as CArgs calls it: decimal (an exponent marker
/// without digits is accepted: `1e` is 1), or a C99 hexadecimal float
/// (`0x1p3`).
pub fn parse_real(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    if let Some(v) = parse_hex_real(&s[i..]) {
        return Some(if b[0] == b'-' { -v } else { v });
    }
    let d0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - d0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        digits += i - f0;
    }
    if digits == 0 {
        return None;
    }
    let mut mant_end = i;
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        let signed = i < b.len() && (b[i] == b'+' || b[i] == b'-');
        if signed {
            i += 1;
        }
        let e0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i > e0 {
            mant_end = i;
        } else if signed {
            return None; // "1e+" is rejected
        }
    }
    if i != b.len() {
        return None;
    }
    // "1e" parses as its mantissa
    s[..mant_end].parse::<f64>().ok()
}

/// `NStr::StringToBool`.
pub fn parse_bool(s: &str) -> Option<bool> {
    match s.to_ascii_lowercase().as_str() {
        "true" | "t" | "yes" | "y" | "1" | "on" => Some(true),
        "false" | "f" | "no" | "n" | "0" | "off" => Some(false),
        _ => None,
    }
}
