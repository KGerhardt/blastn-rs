//! Query (and later database) maskers. Each masker yields sorted, disjoint,
//! half-open ranges per sequence; [`MaskConfig::query_masks`] combines the
//! selected ones (`-mask-algo`, docs/decisions.md "Query masking modes"):
//! their union by default, or the bases at least N of them mask
//! (`-mask-combine`, [`vote`]), and the query layer adds the lower-case
//! masks.
//!
//! - [`dust`]: BLAST's DUST (`CSymDustMasker`) as an SDUST-derived core plus
//!   the NCBI compatibility layer (`dust`, the default), and the SDUST mode
//!   on the same core (`sdust`) (docs/history/dust_compat_plan.md).
//! - [`longdust`]: lh3's longdust, FFI (MIT), always built.
//! - [`tantan`]: Frith's tantan, FFI (GPL-3), `--features tantan`.
//! - [`ultra`]: ULTRA, FFI (BSD-3, C++), `--features ultra`.
//! - [`winmask`]: BLAST's WindowMasker, ported (`-window_masker_db/_taxid`).

pub mod dust;
pub mod longdust;
pub mod tantan;
pub mod ultra;
pub mod winmask;

use std::ops::Range;

/// Merge sorted-by-start half-open ranges that overlap or abut
/// (`fMerge_All`, the rule BLAST uses to combine mask lists).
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

/// One `-mask-algo` entry.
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

/// `-mask-algo LIST`: comma-separated names, duplicates ignored, order
/// irrelevant (the result is a union or a vote, both symmetric). `none` (alone) selects nothing.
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

/// `-mask-combine RULE`: how the listed maskers' intervals become one mask.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Combine {
    /// every base any masker masks (the default)
    Union,
    /// every base all listed maskers mask (`min:M`)
    All,
    /// every base at least N of the listed maskers mask (`min:1` = union)
    Min(u32),
}

impl Combine {
    /// `union`, `all` or `min:N` (N >= 1).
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

    /// The minimum number of votes a base needs among `m` maskers (1 =
    /// union). `min:N` with N > M is an error; `all` of no maskers is 1
    /// (nothing is masked either way).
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

/// The bases at least `n` (>= 1) of the interval `sets` cover, as sorted,
/// merged (overlapping and abutting) half-open ranges. Each set is merged
/// first, so a masker votes at most once per base however its own ranges
/// overlap; ranges of different sets that only touch share no base. `n` = 1
/// is the union, `n` = `sets.len()` the intersection.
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

/// The query maskers of one search and their parameters.
#[derive(Clone, Debug)]
pub struct MaskConfig {
    pub algos: Vec<Algo>,
    /// `-mask-combine`: the votes (of `algos`) a base needs to be masked;
    /// 1 (the default) is the union
    pub min_votes: usize,
    /// `dust`: BLAST's `-dust` level, window, linker
    pub dust: dust::NcbiDust,
    /// `sdust`: level and window (from `-dust` when it gives numbers)
    pub sdust: dust::SDust,
    pub longdust: longdust::LongdustParams,
    pub tantan: tantan::TantanParams,
    pub ultra: ultra::UltraParams,
    /// the counts of `-window_masker_db` / `-window_masker_taxid`
    pub winmask: Option<std::sync::Arc<winmask::WindowMasker>>,
    /// `-warts-and-all`: BLAST's WindowMasker defects (replacement of every
    /// other mask, mirrored minus-strand masks; docs/decisions.md)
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
    /// The union of every selected masker over `seq[loc]` (upper-case
    /// IUPAC), or with `min_votes` > 1 their [`vote`], full-query
    /// coordinates, sorted, merged (overlapping and abutting). `minus`: the query is searched on the minus strand only,
    /// so BLAST's DUST runs on the reverse complement (dust_compat_plan.md
    /// §4.3); the other maskers are strand-symmetric or (longdust) union
    /// both strands, and run on the plus strand.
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

    /// A query's final masks: [`query_masks`](Self::query_masks) plus, when
    /// `lcase` is given (`-lcase_masking`), the lower-case runs (inclusive
    /// pairs) within `loc`, unioned after any vote (lower case is the
    /// user's own mask, not a voter). Under `-warts-and-all` with WindowMasker on,
    /// BLAST's replacement: WindowMasker's masks alone, even when empty
    /// (`SetMaskedRegions`, mask_ultra_windowmasker.md §2.1).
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
        // sdust and longdust on a sequence with one tandem repeat region:
        // the vote of both, then lower case as its own union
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
