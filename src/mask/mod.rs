//! Query (and later database) maskers. Each masker yields sorted, disjoint,
//! half-open ranges per sequence; the query layer unions them with the
//! lower-case masks (docs/decisions.md, "Query masking modes").
//!
//! - [`dust`]: BLAST's DUST (`CSymDustMasker`) as an SDUST-derived core plus
//!   the NCBI compatibility layer, and the SDUST mode on the same core
//!   (docs/dust_compat_plan.md).

pub mod dust;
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
