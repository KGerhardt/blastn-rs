//! DUST masking. One core based on lh3's sdust, used in two modes.
//!
//! `DustCore::pass` is sdust's algorithm over 2-bit codes. The caller picks
//! where the final flush starts, following symdust; sdust's own rule
//! (sdust.c:152) loses intervals.
//!
//! `NcbiDust` reproduces `CSymDustMasker` (algo/dustmask/symdust.cpp): N is
//! replaced from a default-state `CRandom`, a new pass starts after a
//! homopolymer of `window` bases, and intervals are joined with the linker.
//! BLAST's join only extends the last interval (symdust.cpp:197) and loses
//! intervals from restart passes. We take the proper union by default and
//! keep BLAST's behaviour as `DustMerge::BackOnly` for -warts-and-all.
//!
//! `SDust` runs the core on each A/C/G/T run, splitting at anything else.

use std::collections::VecDeque;
use std::ops::Range;

use crate::seq::crandom::CRandom;

/// `CSymDustMasker` defaults (symdust.hpp).
pub const DEFAULT_LEVEL: u32 = 20;
pub const DEFAULT_WINDOW: u32 = 64;
pub const DEFAULT_LINKER: u32 = 1;

#[derive(Clone, Copy, Debug)]
struct Perf {
    start: i32,
    finish: i32,
    r: i32,
    l: i32,
}

/// The SDUST algorithm over 2-bit codes; `level` and `window` already valid.
#[derive(Clone, Copy, Debug)]
pub struct DustCore {
    level: i32,
    window: i32,
}

impl DustCore {
    /// `level` >= 2 (sdust's T), `window` >= 8 (sdust's W).
    pub fn new(level: u32, window: u32) -> Self {
        assert!(level >= 2 && window >= 8);
        DustCore { level: level as i32, window: window as i32 }
    }

    /// One pass over 2-bit `codes`. Pushes inclusive intervals in save order.
    /// The final flush saves from window start `flush_start` upwards.
    pub fn pass(&self, codes: &[u8], flush_start: usize, out: &mut Vec<(u32, u32)>) {
        let (t_, w_) = (self.level, self.window);
        let mut win: VecDeque<u8> = VecDeque::with_capacity(self.window as usize);
        let mut p: Vec<Perf> = Vec::new();
        let (mut rv, mut rw, mut sl) = (0i32, 0i32, 0i32);
        let mut cv = [0i32; 64];
        let mut cw = [0i32; 64];
        let mut t = 0u32;
        for (i, &b) in codes.iter().enumerate() {
            debug_assert!(b < 4);
            let l = i as i32 + 1;
            t = ((t << 2) | b as u32) & 63;
            if l >= 3 {
                let start = (l - w_).max(0);
                save(out, &mut p, start);
                shift_window(t as u8, &mut win, t_, w_, &mut sl, &mut rw, &mut rv, &mut cw, &mut cv);
                if rw * 10 > sl * t_ {
                    find_perfect(&mut p, &win, t_, start, sl, rv, &cv);
                }
            }
        }
        let mut s = flush_start as i32;
        while !p.is_empty() {
            save(out, &mut p, s);
            s += 1;
        }
    }
}

/// sdust.c `shift_window`.
#[allow(clippy::too_many_arguments)]
#[inline]
fn shift_window(
    t: u8,
    w: &mut VecDeque<u8>,
    tt: i32,
    ww: i32,
    l: &mut i32,
    rw: &mut i32,
    rv: &mut i32,
    cw: &mut [i32; 64],
    cv: &mut [i32; 64],
) {
    if w.len() as i32 >= ww - 2 {
        let s = w.pop_front().unwrap() as usize;
        cw[s] -= 1;
        *rw -= cw[s];
        if *l > w.len() as i32 {
            *l -= 1;
            cv[s] -= 1;
            *rv -= cv[s];
        }
    }
    w.push_back(t);
    *l += 1;
    let tu = t as usize;
    *rw += cw[tu];
    cw[tu] += 1;
    *rv += cv[tu];
    cv[tu] += 1;
    if cv[tu] * 10 > tt << 1 {
        loop {
            let s = w[w.len() - *l as usize];
            let su = s as usize;
            cv[su] -= 1;
            *rv -= cv[su];
            *l -= 1;
            if s == t {
                break;
            }
        }
    }
}

/// sdust.c `save_masked_regions` without the merge.
#[inline]
fn save(out: &mut Vec<(u32, u32)>, p: &mut Vec<Perf>, start: i32) {
    match p.last() {
        Some(b) if b.start < start => {
            out.push((b.start as u32, (b.finish - 1) as u32));
            while p.last().is_some_and(|q| q.start < start) {
                p.pop();
            }
        }
        _ => {}
    }
}

/// sdust.c `find_perfect`; `p` is sorted by descending start.
fn find_perfect(p: &mut Vec<Perf>, w: &VecDeque<u8>, tt: i32, start: i32, l: i32, rv: i32, cv: &[i32; 64]) {
    let mut c = *cv;
    let mut r = rv;
    let (mut max_r, mut max_l) = (0i32, 0i32);
    let n = w.len() as i32;
    let mut i = n - l - 1;
    while i >= 0 {
        let t = w[i as usize] as usize;
        r += c[t];
        c[t] += 1;
        let (new_r, new_l) = (r, n - i - 1);
        if new_r * 10 > tt * new_l {
            let mut j = 0usize;
            while j < p.len() && p[j].start >= i + start {
                let q = &p[j];
                if max_r == 0 || q.r * max_l > max_r * q.l {
                    max_r = q.r;
                    max_l = q.l;
                }
                j += 1;
            }
            if max_r == 0 || new_r * max_l >= max_r * new_l {
                max_r = new_r;
                max_l = new_l;
                p.insert(j, Perf { start: i + start, finish: n + 2 + start, r: new_r, l: new_l });
            }
        }
        i -= 1;
    }
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum DustMerge {
    /// BLAST's behaviour: only the last interval is extended (symdust.cpp:194).
    BackOnly,
    /// Proper union, joined with the same linker rule.
    Union,
}

/// `CSymDustMasker` as blastn uses it.
#[derive(Clone, Copy, Debug)]
pub struct NcbiDust {
    core: DustCore,
    window: usize,
    linker: u32,
    merge: DustMerge,
}

impl NcbiDust {
    /// Out-of-range values silently fall back to the defaults, as in
    /// symdust.cpp. Valid ranges are level 2..=64, window 8..=64, linker 1..=32.
    pub fn new(level: u32, window: u32, linker: u32, merge: DustMerge) -> Self {
        let level = if (2..=64).contains(&level) { level } else { DEFAULT_LEVEL };
        let window = if (8..=64).contains(&window) { window } else { DEFAULT_WINDOW };
        let linker = if (1..=32).contains(&linker) { linker } else { DEFAULT_LINKER };
        NcbiDust { core: DustCore::new(level, window), window: window as usize, linker, merge }
    }

    /// The linker after the fall-back to defaults.
    pub fn linker(&self) -> u32 {
        self.linker
    }

    /// Masks upper-case IUPAC `seq`. Each call uses a fresh `CRandom`, as BLAST
    /// does per query.
    pub fn mask(&self, seq: &[u8]) -> Vec<Range<u32>> {
        self.mask_with(seq, &mut CRandom::default_state())
    }

    /// [`Self::mask`] drawing N's replacements from `rng`, which dustmasker
    /// shares across the pieces of one sequence.
    pub fn mask_with(&self, seq: &[u8], rng: &mut CRandom) -> Vec<Range<u32>> {
        let raw = self.raw(seq, rng);
        let raw = match self.merge {
            DustMerge::BackOnly => raw,
            DustMerge::Union => {
                let mut v = raw;
                v.sort_unstable();
                v
            }
        };
        let mut res: Vec<(u32, u32)> = Vec::with_capacity(raw.len());
        for (a, b) in raw {
            match res.last_mut() {
                Some(back) if back.1 + self.linker >= a => back.1 = back.1.max(b),
                _ => res.push((a, b)),
            }
        }
        res.into_iter().map(|(a, b)| a..b + 1).collect()
    }

    fn raw(&self, seq: &[u8], rng: &mut CRandom) -> Vec<(u32, u32)> {
        let mut raw = Vec::new();
        if seq.is_empty() {
            return raw;
        }
        let mut conv = |c: u8| -> u8 {
            match c {
                b'C' => 1,
                b'G' => 2,
                b'T' | b'U' => 3,
                b'N' => (rng.get() & 3) as u8,
                _ => 0,
            }
        };
        let w = self.window;
        let stop = seq.len() - 1;
        let mut start = 0usize;
        let mut codes: Vec<u8> = Vec::with_capacity(seq.len().min(1 << 20));
        let mut pass_out = Vec::new();
        while stop > start + 2 {
            codes.clear();
            let c1 = conv(seq[start]);
            let c2 = conv(seq[start + 1]);
            codes.push(c1);
            codes.push(c2);
            let mut run = if c1 == c2 { 2 } else { 1 };
            let mut homofull = false;
            let mut done = false;
            for &x in &seq[start + 2..=stop] {
                let c = conv(x);
                let last = *codes.last().unwrap();
                if homofull && c != last {
                    // the breaking base is converted (and may draw) but not fed
                    done = true;
                    break;
                }
                run = if c == last { run + 1 } else { 1 };
                codes.push(c);
                if run >= w {
                    homofull = true;
                }
            }
            let n = codes.len();
            let ws = if done { n + 1 - w } else { n.saturating_sub(w) };
            pass_out.clear();
            self.core.pass(&codes, ws, &mut pass_out);
            raw.extend(pass_out.iter().map(|&(a, b)| (a + start as u32, b + start as u32)));
            if ws > 0 {
                start += ws;
            } else {
                break;
            }
        }
        raw
    }
}

/// IUPAC complement. Ambiguity codes other than N must stay non-N so they
/// still convert to 0 rather than drawing a random base.
fn complement(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        b'R' => b'Y',
        b'Y' => b'R',
        b'M' => b'K',
        b'K' => b'M',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    }
}

/// DUST on `seq[loc]` as blastn runs it (`Blast_FindDustFilterLoc`). With
/// `minus` it runs on the reverse complement and maps intervals back.
pub fn dust_query(d: &NcbiDust, seq: &[u8], loc: Range<usize>, minus: bool) -> Vec<Range<u32>> {
    let sub = &seq[loc.clone()];
    let off = loc.start as u32;
    if !minus {
        return d.mask(sub).into_iter().map(|r| r.start + off..r.end + off).collect();
    }
    let rc: Vec<u8> = sub.iter().rev().map(|&c| complement(c)).collect();
    let m = sub.len() as u32;
    let mut v: Vec<Range<u32>> = d.mask(&rc).into_iter().map(|r| m - r.end + off..m - r.start + off).collect();
    v.reverse();
    v
}

#[derive(Clone, Copy, Debug)]
pub struct SDust {
    core: DustCore,
    window: usize,
}

impl SDust {
    /// sdust's defaults are level 20, window 64.
    pub fn new(level: u32, window: u32) -> Self {
        SDust { core: DustCore::new(level, window), window: window as usize }
    }

    pub fn mask(&self, seq: &[u8]) -> Vec<Range<u32>> {
        let mut raw = Vec::new();
        let mut codes = Vec::new();
        let mut i = 0;
        while i < seq.len() {
            let from = i;
            codes.clear();
            while i < seq.len() {
                let c = match seq[i] {
                    b'A' | b'a' => 0,
                    b'C' | b'c' => 1,
                    b'G' | b'g' => 2,
                    b'T' | b't' | b'U' | b'u' => 3,
                    _ => break,
                };
                codes.push(c);
                i += 1;
            }
            if !codes.is_empty() {
                let mut out = Vec::new();
                self.core.pass(&codes, codes.len().saturating_sub(self.window), &mut out);
                raw.extend(out.into_iter().map(|(a, b)| (a + from as u32, b + 1 + from as u32)));
            }
            i += 1;
        }
        // sdust merges overlapping or adjacent (exclusive end) intervals
        super::merge_abutting(raw.into_iter().map(|(a, b)| a..b).collect())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tandem_repeat_is_masked() {
        let mut s = b"ACGTTGCAAGCTTAGCGATCGGATCCTAGCAATGCGTACGATGCATGCCAGT".to_vec();
        s.extend(std::iter::repeat_n(*b"CA", 40).flatten());
        s.extend_from_slice(b"GATTACAGATCCGTAGCTAGGCTAAGCTTCGAGCTCG");
        let d = NcbiDust::new(20, 64, 1, DustMerge::BackOnly);
        let m = d.mask(&s);
        assert_eq!(m.len(), 1);
        assert!(m[0].start <= 52 && m[0].end >= 132, "{m:?}");
        assert_eq!(SDust::new(20, 64).mask(&s), m);
    }

    #[test]
    fn short_and_empty() {
        let d = NcbiDust::new(20, 64, 1, DustMerge::Union);
        assert!(d.mask(b"").is_empty());
        assert!(d.mask(b"AAA").is_empty());
        // a 4-base homopolymer: one triplet pair is enough at level 2
        let d2 = NcbiDust::new(2, 8, 1, DustMerge::Union);
        assert_eq!(d2.mask(b"AAAA"), vec![0..4]);
    }

    #[test]
    fn clamping() {
        let a = NcbiDust::new(1, 7, 0, DustMerge::Union);
        let b = NcbiDust::new(20, 64, 1, DustMerge::Union);
        assert_eq!((a.core.level, a.window, a.linker), (b.core.level, b.window, b.linker));
    }
}
