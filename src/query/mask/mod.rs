//! Query maskers. Each returns sorted, disjoint, half-open ranges. The
//! selected maskers (-mask-algo) are combined by union, or by a vote with
//! -mask-combine.
//!
//! - `dust`: BLAST's DUST (`CSymDustMasker`) and plain SDUST on a shared core.
//! - `longdust`: lh3's longdust via FFI (MIT).
//! - `tantan`: Martin Frith's tantan via FFI (GPL-3), behind the `tantan` feature.
//! - `ultra`: ULTRA via FFI (BSD-3), behind the `ultra` feature.
//! - `winmask`: Rust port of BLAST's WindowMasker.

pub mod dust;
pub mod dustmasker;
pub mod longdust;
pub mod tantan;
pub mod ultra;
pub mod winmask;

use std::ops::Range;

/// Sorts and merges overlapping or abutting ranges, like BLAST's `fMerge_All`.
pub fn merge_abutting(mut v: Vec<Range<u32>>) -> Vec<Range<u32>> {
    v.sort_by_key(|r| (r.start, r.end));
    let mut out: Vec<Range<u32>> = Vec::with_capacity(v.len());
    for r in v {
        match out.last_mut() {
            Some(b) if r.start <= b.end => b.end = b.end.max(r.end),
            _ => out.push(r),
        }
    }
    out
}

/// A -mask-algo entry.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Algo {
    Dust,
    Sdust,
    Longdust,
    Tantan,
    Ultra,
    WindowMasker,
}

impl Algo {
    pub const NAMES: &'static [&'static str] = &["dust", "sdust", "longdust", "tantan", "ultra", "windowmasker"];

    pub fn name(self) -> &'static str {
        Self::NAMES[self as usize]
    }

    fn parse(s: &str) -> Option<Self> {
        Some(match s {
            "dust" => Algo::Dust,
            "sdust" => Algo::Sdust,
            "longdust" => Algo::Longdust,
            "tantan" => Algo::Tantan,
            "ultra" => Algo::Ultra,
            "windowmasker" => Algo::WindowMasker,
            _ => return None,
        })
    }
}

/// Parses the comma-separated -mask-algo list. Duplicates are ignored and
/// "none" selects nothing.
pub fn parse_algos(s: &str) -> Result<Vec<Algo>, String> {
    if s == "none" {
        return Ok(Vec::new());
    }
    let mut v = Vec::new();
    for t in s.split(',') {
        let a = Algo::parse(t.trim())
            .ok_or_else(|| format!("unknown masking algorithm '{t}' (known: none, {})", Algo::NAMES.join(", ")))?;
        if !v.contains(&a) {
            v.push(a);
        }
    }
    Ok(v)
}

/// -mask-combine rule.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Combine {
    Union,
    All,
    /// At least N maskers must agree.
    Min(u32),
}

impl Combine {
    /// Accepts union, all or min:N with N >= 1.
    pub fn parse(s: &str) -> Result<Self, String> {
        let bad = || format!("-mask-combine takes union, all or min:N with N >= 1, got \"{s}\"");
        Ok(match s {
            "union" => Combine::Union,
            "all" => Combine::All,
            _ => match s.strip_prefix("min:").map(str::parse::<u32>) {
                Some(Ok(n)) if n >= 1 => Combine::Min(n),
                _ => return Err(bad()),
            },
        })
    }

    /// Votes a base needs among `m` maskers. min:N with N > m is an error.
    pub fn min_votes(self, m: usize) -> Result<usize, String> {
        match self {
            Combine::Union => Ok(1),
            Combine::All => Ok(m.max(1)),
            Combine::Min(n) if n as usize > m => Err(format!(
                "-mask-combine min:{n} needs at least {n} maskers in -mask-algo, {m} selected"
            )),
            Combine::Min(n) => Ok(n as usize),
        }
    }
}

/// Bases covered by at least `n` of the sets, merged. Each set is merged
/// first so a masker votes only once per base.
pub fn vote(sets: &[Vec<Range<u32>>], n: usize) -> Vec<Range<u32>> {
    let n = n.max(1) as i64;
    let mut ev: Vec<(u32, i64)> = Vec::new();
    for s in sets {
        for r in merge_abutting(s.clone()) {
            if r.start < r.end {
                ev.push((r.start, 1));
                ev.push((r.end, -1));
            }
        }
    }
    ev.sort_unstable();
    let mut out: Vec<Range<u32>> = Vec::new();
    let (mut depth, mut open) = (0i64, None);
    let mut i = 0;
    while i < ev.len() {
        let pos = ev[i].0;
        while i < ev.len() && ev[i].0 == pos {
            depth += ev[i].1;
            i += 1;
        }
        match open {
            None if depth >= n => open = Some(pos),
            Some(a) if depth < n => {
                out.push(a..pos);
                open = None;
            }
            _ => {}
        }
    }
    out
}

#[derive(Clone, Debug)]
pub struct MaskConfig {
    pub algos: Vec<Algo>,
    /// Votes needed to mask a base; 1 means union.
    pub min_votes: usize,
    pub dust: dust::NcbiDust,
    /// Taken from -dust when it gives numbers.
    pub sdust: dust::SDust,
    pub longdust: longdust::LongdustParams,
    pub tantan: tantan::TantanParams,
    pub ultra: ultra::UltraParams,
    /// Counts from -window_masker_db or -window_masker_taxid.
    pub winmask: Option<std::sync::Arc<winmask::WindowMasker>>,
    /// Reproduce BLAST's WindowMasker defects: its masks replace all others,
    /// and minus-strand masks are mirrored.
    pub warts_and_all: bool,
}

impl Default for MaskConfig {
    fn default() -> Self {
        MaskConfig {
            algos: vec![Algo::Dust],
            min_votes: 1,
            dust: dust::NcbiDust::new(20, 64, 1, dust::DustMerge::Union),
            sdust: dust::SDust::new(20, 64),
            longdust: Default::default(),
            tantan: Default::default(),
            ultra: Default::default(),
            winmask: None,
            warts_and_all: false,
        }
    }
}

impl MaskConfig {
    /// Combined masks of the selected maskers over `seq[loc]`, in whole-query
    /// coordinates. With `minus` (minus strand only) BLAST runs DUST on the
    /// reverse complement, so we do too. The other maskers are strand
    /// symmetric and run on the plus strand.
    pub fn query_masks(&self, seq: &[u8], loc: Range<usize>, minus: bool) -> Result<Vec<Range<u32>>, String> {
        let mut sets: Vec<Vec<Range<u32>>> = Vec::with_capacity(self.algos.len());
        let sub = &seq[loc.clone()];
        let off = loc.start as u32;
        let shift = |v: Vec<Range<u32>>| v.into_iter().map(move |r| r.start + off..r.end + off);
        for &a in &self.algos {
            let mut all = Vec::new();
            match a {
                Algo::Dust => all.extend(dust::dust_query(&self.dust, seq, loc.clone(), minus)),
                Algo::Sdust => all.extend(shift(self.sdust.mask(sub))),
                Algo::Longdust => all.extend(shift(longdust::mask(&self.longdust, sub))),
                Algo::Tantan => all.extend(shift(tantan::mask(&self.tantan, sub)?)),
                Algo::Ultra => all.extend(shift(ultra::mask(&self.ultra, sub)?)),
                Algo::WindowMasker => {
                    let wm = self.winmask.as_ref().ok_or("windowmasker needs -window_masker_db or -window_masker_taxid")?;
                    all.extend(wm.mask_query_blast(seq, loc.clone(), minus && self.warts_and_all))
                }
            }
            sets.push(all);
        }
        if self.min_votes > 1 {
            return Ok(vote(&sets, self.min_votes));
        }
        Ok(merge_abutting(sets.concat()))
    }

    /// `query_masks` plus lower-case runs when `lcase` is given. Lower case is
    /// added after any vote since it is the user's own mask. Under
    /// -warts-and-all, WindowMasker's masks alone are used, even when empty,
    /// as BLAST's `SetMaskedRegions` does.
    pub fn final_masks(
        &self,
        seq: &[u8],
        loc: Range<usize>,
        minus: bool,
        lcase: Option<&[(u32, u32)]>,
    ) -> Result<Vec<Range<u32>>, String> {
        if self.warts_and_all && self.algos.contains(&Algo::WindowMasker) {
            let wm = self.winmask.as_ref().ok_or("windowmasker needs a counts file")?;
            return Ok(merge_abutting(wm.mask_query_blast(seq, loc, minus)));
        }
        let mut m = self.query_masks(seq, loc.clone(), minus)?;
        for &(a, b) in lcase.unwrap_or(&[]) {
            let (a, b) = ((a as usize).max(loc.start), (b as usize + 1).min(loc.end));
            if a < b {
                m.push(a as u32..b as u32);
            }
        }
        Ok(merge_abutting(m))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn r(v: &[(u32, u32)]) -> Vec<Range<u32>> {
        v.iter().map(|&(a, b)| a..b).collect()
    }

    #[test]
    fn vote_one_is_the_union() {
        let sets = vec![r(&[(0, 10), (30, 40)]), r(&[(10, 20), (35, 50)]), r(&[(60, 61)])];
        let union = merge_abutting(sets.concat());
        assert_eq!(vote(&sets, 1), union);
        assert_eq!(union, r(&[(0, 20), (30, 50), (60, 61)]));
    }

    #[test]
    fn vote_overlaps_and_touching() {
        // touching ranges of two maskers share no base
        assert_eq!(vote(&[r(&[(0, 10)]), r(&[(10, 20)])], 2), r(&[]));
        // overlaps: the common bases
        assert_eq!(vote(&[r(&[(0, 10)]), r(&[(5, 20)])], 2), r(&[(5, 10)]));
        // two votes then two others at the same position: one merged range
        assert_eq!(vote(&[r(&[(0, 10)]), r(&[(0, 10)]), r(&[(10, 20)]), r(&[(10, 20)])], 2), r(&[(0, 20)]));
        // a masker's own overlapping or abutting ranges vote once
        assert_eq!(vote(&[r(&[(0, 10), (5, 15), (15, 18)]), r(&[(20, 30)])], 2), r(&[]));
        // empty ranges vote for nothing
        assert_eq!(vote(&[r(&[(5, 5)]), r(&[(0, 10)])], 2), r(&[]));
    }

    #[test]
    fn vote_min_n_of_m() {
        let sets = vec![r(&[(0, 100)]), r(&[(20, 60), (80, 120)]), r(&[(50, 90)])];
        assert_eq!(vote(&sets, 2), r(&[(20, 100)])); // 60..80: the first and third
        assert_eq!(vote(&sets, 3), r(&[(50, 60), (80, 90)])); // N = M: the intersection
        assert_eq!(vote(&sets, 4), r(&[]));
        assert_eq!(vote(&[], 1), r(&[]));
    }

    #[test]
    fn combine_parse_and_votes() {
        assert_eq!(Combine::parse("union"), Ok(Combine::Union));
        assert_eq!(Combine::parse("all"), Ok(Combine::All));
        assert_eq!(Combine::parse("min:2"), Ok(Combine::Min(2)));
        for bad in ["min:0", "min:", "min:-1", "min:x", "2", "intersection", ""] {
            assert!(Combine::parse(bad).is_err(), "{bad}");
        }
        assert_eq!(Combine::Union.min_votes(3), Ok(1));
        assert_eq!(Combine::All.min_votes(3), Ok(3));
        assert_eq!(Combine::All.min_votes(0), Ok(1));
        assert_eq!(Combine::Min(1).min_votes(1), Ok(1));
        assert_eq!(Combine::Min(3).min_votes(3), Ok(3));
        assert!(Combine::Min(4).min_votes(3).is_err()); // N > M
    }

    #[test]
    fn final_masks_vote_then_lower_case() {
        // vote of sdust and longdust, then lower case unioned on top
        let mut seq = b"ACGTTGCAAGCTTGCATGCCTGCAGGTCGACTCTAGAGGATCCCCGGGTACCGAGCTCGAATTC".to_vec();
        seq.extend(std::iter::repeat(b"CA").take(200).flatten());
        seq.extend_from_slice(b"GATTACAGGCATGAGCCACCGCGCCCGGCCTAAGCTTGGCACTGGCCGTCGTTTTACAACGTCG");
        let len = seq.len();
        let mut c = MaskConfig { algos: vec![Algo::Sdust, Algo::Longdust], ..Default::default() };
        (c.longdust.kmer, c.longdust.window, c.longdust.threshold) = (4, 200, 0.6);
        let s = vec![c.sdust.mask(&seq), longdust::mask(&c.longdust, &seq)];
        let union = c.final_masks(&seq, 0..len, false, None).unwrap();
        assert_eq!(union, merge_abutting(s.concat()));
        c.min_votes = 2;
        let both = c.final_masks(&seq, 0..len, false, None).unwrap();
        assert_eq!(both, vote(&s, 2));
        assert!(!both.is_empty());
        let lc = c.final_masks(&seq, 0..len, false, Some(&[(0, 3)])).unwrap();
        assert_eq!(lc, merge_abutting([both, vec![0..4]].concat()));
    }
}
