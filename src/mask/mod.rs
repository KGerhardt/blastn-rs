//! Query (and later database) maskers. Each masker yields sorted, disjoint,
//! half-open ranges per sequence; [`MaskConfig::query_masks`] unions the
//! selected ones (`-mask-algo`, docs/decisions.md "Query masking modes") and
//! the query layer adds the lower-case masks.
//!
//! - [`dust`]: BLAST's DUST (`CSymDustMasker`) as an SDUST-derived core plus
//!   the NCBI compatibility layer (`dust`, the default), and the SDUST mode
//!   on the same core (`sdust`) (docs/dust_compat_plan.md).
//! - [`longdust`]: lh3's longdust, FFI (MIT), always built.
//! - [`tantan`]: Frith's tantan, FFI (GPL-3), `--features tantan`.
//! - [`ultra`]: ULTRA, FFI (BSD-3, C++), `--features ultra`.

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
}

impl Algo {
    pub const NAMES: &'static [&'static str] = &["dust", "sdust", "longdust", "tantan", "ultra"];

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
            _ => return None,
        })
    }
}

/// `-mask-algo LIST`: comma-separated names, duplicates ignored, order
/// irrelevant (the result is a union). `none` (alone) selects nothing.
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

/// The query maskers of one search and their parameters.
#[derive(Clone, Debug)]
pub struct MaskConfig {
    pub algos: Vec<Algo>,
    /// `dust`: BLAST's `-dust` level, window, linker
    pub dust: dust::NcbiDust,
    /// `sdust`: level and window (from `-dust` when it gives numbers)
    pub sdust: dust::SDust,
    pub longdust: longdust::LongdustParams,
    pub tantan: tantan::TantanParams,
    pub ultra: ultra::UltraParams,
}

impl Default for MaskConfig {
    fn default() -> Self {
        MaskConfig {
            algos: vec![Algo::Dust],
            dust: dust::NcbiDust::new(20, 64, 1, dust::DustMerge::Union),
            sdust: dust::SDust::new(20, 64),
            longdust: Default::default(),
            tantan: Default::default(),
            ultra: Default::default(),
        }
    }
}

impl MaskConfig {
    /// The union of every selected masker over `seq[loc]` (upper-case
    /// IUPAC), full-query coordinates, sorted, merged (overlapping and
    /// abutting). `minus`: the query is searched on the minus strand only,
    /// so BLAST's DUST runs on the reverse complement (dust_compat_plan.md
    /// §4.3); the other maskers are strand-symmetric or (longdust) union
    /// both strands, and run on the plus strand.
    pub fn query_masks(&self, seq: &[u8], loc: Range<usize>, minus: bool) -> Result<Vec<Range<u32>>, String> {
        let mut all = Vec::new();
        let sub = &seq[loc.clone()];
        let off = loc.start as u32;
        let shift = |v: Vec<Range<u32>>| v.into_iter().map(move |r| r.start + off..r.end + off);
        for &a in &self.algos {
            match a {
                Algo::Dust => all.extend(dust::dust_query(&self.dust, seq, loc.clone(), minus)),
                Algo::Sdust => all.extend(shift(self.sdust.mask(sub))),
                Algo::Longdust => all.extend(shift(longdust::mask(&self.longdust, sub))),
                Algo::Tantan => all.extend(shift(tantan::mask(&self.tantan, sub)?)),
                Algo::Ultra => all.extend(shift(ultra::mask(&self.ultra, sub)?)),
            }
        }
        Ok(merge_abutting(all))
    }
}
