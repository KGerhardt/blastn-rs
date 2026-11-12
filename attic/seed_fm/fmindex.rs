//! A compact FM-index over DNA segments (BWT + rank blocks + sampled
//! suffix array), built with SA-IS (`crate::sais`).
//!
//! Text: the segments' 2-bit bases, each segment followed by a separator,
//! the last by the sentinel. Symbols: 0 sentinel, 1 separator, 2..=5 the
//! bases A C G T. Patterns are bases only, so they never span a separator.
//!
//! Layout (per row of the BWT, i.e. per text symbol):
//! - rank blocks: 64 rows in 32 bytes (4 × u32 counts before the block,
//!   2 × u64 of 2-bit BWT symbols); special symbols (separator, sentinel)
//!   are stored as A and corrected through the short `special` row list;
//! - suffix-array samples: text positions divisible by `sample`, plus every
//!   segment start (so locate never steps LF through a separator), marked
//!   in a rank bitvector (1 bit + 1/16 u32 per row), values as u32.
//!
//! About 0.5 + 0.19 + 4/sample bytes per base.

use crate::sais::suffix_array;

#[derive(Clone, Copy, Default)]
#[repr(C)]
struct Occ {
    cnt: [u32; 4],
    bits: [u64; 2],
}

const LO: u64 = 0x5555_5555_5555_5555;

/// Symbols equal to `c` among the first `k` (≤ 32) 2-bit symbols of `w`.
#[inline(always)]
fn count_word(w: u64, c: usize, k: usize) -> u32 {
    let x = w ^ (LO * c as u64);
    let y = !(x | (x >> 1)) & LO;
    let mask = if k >= 32 { u64::MAX } else { (1u64 << (2 * k)) - 1 };
    (y & mask).count_ones()
}

pub struct Fm {
    n: usize,
    occ: Vec<Occ>,
    /// rows whose BWT symbol is a separator or the sentinel, ascending
    special: Vec<u32>,
    /// first row of each base's block of rows; c[4] = n
    c: [u32; 5],
    sampled: Vec<u64>,
    sampled_rank: Vec<u32>,
    samples: Vec<u32>,
}

/// Work counters, for the measurements.
#[derive(Default, Clone, Copy, Debug)]
pub struct Stats {
    pub lf_search: u64,
    pub located: u64,
    pub lf_locate: u64,
}

impl Fm {
    /// Index `segs` (bases 0..=3 each).
    pub fn build(segs: &[&[u8]], sample: usize) -> Fm {
        let n: usize = segs.iter().map(|s| s.len() + 1).sum::<usize>().max(1);
        let mut t = Vec::with_capacity(n);
        let mut seg_start = vec![false; n + 1];
        for (i, s) in segs.iter().enumerate() {
            seg_start[t.len()] = true;
            t.extend(s.iter().map(|&b| b + 2));
            t.push(if i + 1 == segs.len() { 0 } else { 1 });
        }
        if t.is_empty() {
            t.push(0);
        }
        let sa = suffix_array(&t, 6);
        let nb = n / 64 + 1;
        let mut occ = vec![Occ::default(); nb];
        let mut special = Vec::new();
        let mut run = [0u32; 4];
        let mut c = [0u32; 5];
        let mut sampled = vec![0u64; n / 64 + 1];
        let mut samples = Vec::new();
        for (r, &p) in sa.iter().enumerate() {
            if r % 64 == 0 {
                occ[r / 64].cnt = run;
            }
            let p = p as usize;
            let prev = t[if p == 0 { n - 1 } else { p - 1 }];
            let sym = if prev >= 2 { prev - 2 } else { 0 };
            if prev < 2 {
                special.push(r as u32);
            } else {
                run[sym as usize] += 1;
            }
            occ[r / 64].bits[(r % 64) / 32] |= (sym as u64) << (2 * (r % 32));
            if t[p] < 2 {
                c[0] += 1; // rows before the A block: separators, sentinel
            }
            if p % sample == 0 || seg_start[p] {
                sampled[r / 64] |= 1 << (r % 64);
                samples.push(p as u32);
            }
        }
        if n % 64 == 0 {
            occ[n / 64].cnt = run;
        }
        for b in 1..5 {
            c[b] = c[b - 1] + run[b - 1];
        }
        let mut sampled_rank = Vec::with_capacity(sampled.len());
        let mut acc = 0;
        for w in &sampled {
            sampled_rank.push(acc);
            acc += w.count_ones();
        }
        Fm { n, occ, special, c, sampled, sampled_rank, samples }
    }

    pub fn rows(&self) -> usize {
        self.n
    }

    /// Bytes held by the index.
    pub fn bytes(&self) -> usize {
        self.occ.len() * 32 + self.special.len() * 4 + self.sampled.len() * 12 + self.samples.len() * 4
    }

    /// Occurrences of base `c` in BWT rows `0..i`.
    #[inline(always)]
    fn occ(&self, c: usize, i: usize) -> u32 {
        let b = &self.occ[i / 64];
        let r = i % 64;
        let mut x = b.cnt[c] + count_word(b.bits[0], c, r.min(32));
        if r > 32 {
            x += count_word(b.bits[1], c, r - 32);
        }
        if c == 0 {
            // specials were stored as A
            let lo = (i / 64 * 64) as u32;
            for &s in &self.special[self.special.partition_point(|&s| s < lo)..] {
                if s >= i as u32 {
                    break;
                }
                x -= 1;
            }
        }
        x
    }

    /// One backward-search step: the rows of `c` + (suffixes in `l..r`).
    #[inline(always)]
    pub fn step(&self, c: usize, l: u32, r: u32) -> (u32, u32) {
        (self.c[c] + self.occ(c, l as usize), self.c[c] + self.occ(c, r as usize))
    }

    /// The rows of all suffixes starting with base `c`.
    pub fn base_rows(&self, c: usize) -> (u32, u32) {
        (self.c[c], self.c[c + 1])
    }

    #[inline(always)]
    fn bwt(&self, r: usize) -> usize {
        ((self.occ[r / 64].bits[(r % 64) / 32] >> (2 * (r % 32))) & 3) as usize
    }

    /// Text position of row `r` (never a special row's successor: segment
    /// starts are sampled).
    #[inline]
    pub fn locate(&self, mut r: usize, st: &mut Stats) -> u32 {
        let mut steps = 0;
        loop {
            let w = self.sampled[r / 64];
            if w >> (r % 64) & 1 == 1 {
                let k = self.sampled_rank[r / 64] + (w & ((1u64 << (r % 64)) - 1)).count_ones();
                st.located += 1;
                st.lf_locate += steps as u64;
                return self.samples[k as usize] + steps;
            }
            let c = self.bwt(r);
            r = (self.c[c] + self.occ(c, r)) as usize;
            steps += 1;
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn find_all() {
        let mut x = 12345u64;
        let mut rnd = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let segs: Vec<Vec<u8>> = (0..5).map(|i| (0..(50 + i * 97)).map(|_| (rnd() % 4) as u8).collect()).collect();
        let refs: Vec<&[u8]> = segs.iter().map(|s| s.as_slice()).collect();
        let fm = Fm::build(&refs, 8);
        let mut text = Vec::new();
        for s in &segs {
            text.extend(s.iter().copied());
            text.push(9);
        }
        let mut st = Stats::default();
        for k in [1usize, 3, 6] {
            for start in 0..text.len().saturating_sub(k) {
                let pat = &text[start..start + k];
                if pat.contains(&9) {
                    continue;
                }
                let (mut l, mut r) = fm.base_rows(pat[k - 1] as usize);
                for &b in pat[..k - 1].iter().rev() {
                    (l, r) = fm.step(b as usize, l, r);
                }
                let mut got: Vec<u32> = (l..r).map(|row| fm.locate(row as usize, &mut st)).collect();
                got.sort();
                let want: Vec<u32> = (0..text.len() - k + 1).filter(|&i| &text[i..i + k] == pat).map(|i| i as u32).collect();
                assert_eq!(got, want);
            }
        }
    }
}
