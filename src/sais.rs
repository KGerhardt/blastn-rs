//! Suffix array construction by induced sorting (SA-IS; Nong, Zhang and
//! Chan, "Two efficient algorithms for linear time suffix array
//! construction", IEEE Trans. Computers 2011).
//!
//! Written here rather than taken from a crate: the pure-Rust SA-IS crates
//! available (`sais` 0.0.2, `sais-rs` 0.0.1, `libsais-rs`, a mechanical
//! translation of the C library) are early releases or `unsafe`-heavy, and
//! the algorithm is short. This version is safe Rust, `u32` indices (texts
//! under 4 G symbols), linear time, and recursion depth logarithmic in
//! practice. Tested against a naive sort below.

const EMPTY: u32 = u32::MAX;

/// The suffix array of `t`, whose symbols are `< k` and whose last symbol
/// is the unique smallest (a sentinel).
pub fn suffix_array<T: Copy + Into<u32>>(t: &[T], k: usize) -> Vec<u32> {
    let n = t.len();
    assert!(n > 0 && n < EMPTY as usize);
    let mut sa = vec![EMPTY; n];
    sais(t, &mut sa, k);
    sa
}

#[inline]
fn at<T: Copy + Into<u32>>(t: &[T], i: usize) -> usize {
    t[i].into() as usize
}

fn buckets<T: Copy + Into<u32>>(t: &[T], k: usize) -> Vec<u32> {
    let mut cnt = vec![0u32; k];
    for i in 0..t.len() {
        cnt[at(t, i)] += 1;
    }
    cnt
}

fn starts(cnt: &[u32]) -> Vec<u32> {
    let mut s = Vec::with_capacity(cnt.len());
    let mut sum = 0;
    for &c in cnt {
        s.push(sum);
        sum += c;
    }
    s
}

fn ends(cnt: &[u32]) -> Vec<u32> {
    let mut s = Vec::with_capacity(cnt.len());
    let mut sum = 0;
    for &c in cnt {
        sum += c;
        s.push(sum);
    }
    s
}

/// Induce L-type then S-type suffixes from the LMS suffixes in `sa`.
fn induce<T: Copy + Into<u32>>(t: &[T], sa: &mut [u32], stype: &[bool], cnt: &[u32]) {
    let n = t.len();
    let mut b = starts(cnt);
    for i in 0..n {
        let j = sa[i];
        if j != EMPTY && j > 0 && !stype[j as usize - 1] {
            let c = at(t, j as usize - 1);
            sa[b[c] as usize] = j - 1;
            b[c] += 1;
        }
    }
    let mut b = ends(cnt);
    for i in (0..n).rev() {
        let j = sa[i];
        if j != EMPTY && j > 0 && stype[j as usize - 1] {
            let c = at(t, j as usize - 1);
            b[c] -= 1;
            sa[b[c] as usize] = j - 1;
        }
    }
}

fn sais<T: Copy + Into<u32>>(t: &[T], sa: &mut [u32], k: usize) {
    let n = t.len();
    if n == 1 {
        sa[0] = 0;
        return;
    }
    // suffix types: S (true) or L
    let mut stype = vec![false; n];
    stype[n - 1] = true;
    for i in (0..n - 1).rev() {
        stype[i] = at(t, i) < at(t, i + 1) || (at(t, i) == at(t, i + 1) && stype[i + 1]);
    }
    let is_lms = |i: usize| i > 0 && stype[i] && !stype[i - 1];
    let cnt = buckets(t, k);

    // 1. sort the LMS substrings: LMS suffixes at bucket ends, then induce
    sa.fill(EMPTY);
    let mut b = ends(&cnt);
    for i in 1..n {
        if is_lms(i) {
            let c = at(t, i);
            b[c] -= 1;
            sa[b[c] as usize] = i as u32;
        }
    }
    induce(t, sa, &stype, &cnt);

    // 2. compact the sorted LMS positions into sa[..m] and name them
    let mut m = 0;
    for i in 0..n {
        let j = sa[i] as usize;
        if is_lms(j) {
            sa[m] = j as u32;
            m += 1;
        }
    }
    sa[m..].fill(EMPTY);
    let lms_eq = |a: usize, b: usize| -> bool {
        let mut d = 0;
        loop {
            if a + d == n || b + d == n {
                return false;
            }
            if at(t, a + d) != at(t, b + d) || stype[a + d] != stype[b + d] {
                return false;
            }
            if d > 0 && (is_lms(a + d) || is_lms(b + d)) {
                return is_lms(a + d) && is_lms(b + d);
            }
            d += 1;
        }
    };
    let mut name = 0u32;
    let mut prev = usize::MAX;
    for i in 0..m {
        let pos = sa[i] as usize;
        if prev == usize::MAX || !lms_eq(prev, pos) {
            name += 1;
            prev = pos;
        }
        // LMS positions are at least 2 apart, so pos / 2 slots are distinct
        sa[m + pos / 2] = name - 1;
    }
    let mut names = Vec::with_capacity(m);
    for i in m..n {
        if sa[i] != EMPTY {
            names.push(sa[i]);
        }
    }

    // 3. sort the LMS suffixes: recurse when names repeat
    let mut sa1 = vec![EMPTY; m];
    if (name as usize) < m {
        sais(&names, &mut sa1, name as usize);
    } else {
        for (i, &x) in names.iter().enumerate() {
            sa1[x as usize] = i as u32;
        }
    }
    drop(names);
    let lms_pos: Vec<u32> = (1..n).filter(|&i| is_lms(i)).map(|i| i as u32).collect();

    // 4. place the sorted LMS suffixes at their bucket ends and induce
    sa.fill(EMPTY);
    let mut b = ends(&cnt);
    for i in (0..m).rev() {
        let j = lms_pos[sa1[i] as usize] as usize;
        let c = at(t, j);
        b[c] -= 1;
        sa[b[c] as usize] = j as u32;
    }
    induce(t, sa, &stype, &cnt);
}

#[cfg(test)]
mod tests {
    use super::*;

    fn naive(t: &[u8]) -> Vec<u32> {
        let mut v: Vec<u32> = (0..t.len() as u32).collect();
        v.sort_by(|&a, &b| t[a as usize..].cmp(&t[b as usize..]));
        v
    }

    #[test]
    fn random_texts() {
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for case in 0..400 {
            let n = 1 + (rnd() % 300) as usize;
            let k = 2 + (case % 5) as u64;
            let mut t: Vec<u8> = (0..n).map(|_| 1 + (rnd() % (k - 1)) as u8).collect();
            // runs and repeats exercise the recursion
            if case % 3 == 0 {
                for i in n / 2..n {
                    t[i] = t[i - n / 2];
                }
            }
            t.push(0);
            assert_eq!(suffix_array(&t, k as usize), naive(&t), "case {case}");
        }
        let t = [1u8, 1, 1, 1, 1, 1, 0];
        assert_eq!(suffix_array(&t, 2), naive(&t));
    }
}
