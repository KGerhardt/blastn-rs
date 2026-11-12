//! Merging HSP lists: their orderings and the common-endpoint purge, a
//! subject's chunks (`Blast_HSPListsMerge`), and a split query's chunks
//! mapped onto the full query (`BlastHSPStreamMerge`).

#![allow(unused_imports)]
use super::*;
use std::cmp::Ordering;
use crate::extend::gapped::{self as gapped, Hsp};
use crate::traceback::TbHsp;
use crate::blastn::options::CoreOptions;

/// `BlastHSPStreamMerge`: one chunk's finished writer output (per chunk
/// query, its hit lists) into the full batch's results (`global`, per batch
/// query; empty = no hit list). Each HSP is mapped to its absolute context
/// and full-query coordinates (`ctx`: per chunk context, from
/// [`query_layer::chunk_contexts`]); then `Blast_HitListMerge`: a query
/// without results takes the chunk's lists as they are, otherwise both are
/// ordered by OID and walked into a fresh hit-list heap of the chunk's size
/// (`prelim_hitlist_size`), lists of one subject merged
/// (`Blast_HSPListsMerge`, when the query is split: a split point > 0) or
/// appended. Last, every list of every query is sorted by score when
/// unsorted.
pub(crate) fn stream_merge(global: &mut [Vec<List<PHsp>>], chunk: Vec<Vec<List<PHsp>>>, parts: &[crate::query::layer::ChunkPart],
                ctx: &[Option<(i32, i32)>], overlap: i32, phl: usize) {
    for (i, mut lists) in chunk.into_iter().enumerate() {
        if lists.is_empty() {
            continue;
        }
        let mut sp = [-1i32; 2];
        for j in 0..2 {
            if let Some((abs, off)) = ctx[2 * i + j] {
                sp[(abs % 2) as usize] = off;
            }
        }
        for l in lists.iter_mut() {
            for p in l.hsps.iter_mut() {
                let (abs, off) = ctx[p.h.context as usize].expect("an HSP on a strand not searched");
                p.h.context = abs;
                p.h.q_off += off;
                p.h.q_end += off;
                p.h.q_gapped_start += off;
            }
        }
        let gq = parts[i].query;
        if global[gq].is_empty() {
            global[gq] = lists;
            continue;
        }
        let split = sp.iter().any(|&x| x > 0);
        let mut old = std::mem::take(&mut global[gq]);
        // qsort by OID (one list per OID in each)
        lists.sort_by_key(|l| l.oid);
        old.sort_by_key(|l| l.oid);
        let mut heap: HitHeap<PHsp> = HitHeap::new(phl);
        let (mut a, mut b) = (lists.into_iter().peekable(), old.into_iter().peekable());
        loop {
            let take_new = match (a.peek(), b.peek()) {
                (None, None) => break,
                (Some(_), None) => Some(true),
                (None, Some(_)) => Some(false),
                (Some(x), Some(y)) => match x.oid.cmp(&y.oid) {
                    Ordering::Less => Some(true),
                    Ordering::Greater => Some(false),
                    Ordering::Equal => None,
                },
            };
            match take_new {
                Some(true) => {
                    let l = a.next().unwrap();
                    heap.update(l.oid, l.hsps);
                }
                Some(false) => {
                    let l = b.next().unwrap();
                    heap.update(l.oid, l.hsps);
                }
                None => {
                    let (n, o) = (a.next().unwrap(), b.next().unwrap());
                    let mut comb = Some(o.hsps);
                    if split {
                        gapped::merge_hsp_lists(&mut comb, n.hsps, gapped::Split::Query { sp, overlap }, true);
                    } else if !n.hsps.is_empty() {
                        gapped::append_hsp_lists(comb.as_mut().unwrap(), n.hsps);
                    }
                    heap.update(o.oid, comb.unwrap());
                }
            }
        }
        global[gq] = heap.lists;
    }
    for lists in global.iter_mut() {
        for l in lists.iter_mut() {
            if l.hsps.windows(2).any(|w| gapped::cmp_score(&w[0].h, &w[1].h) == Ordering::Greater) {
                l.hsps.sort_by(|x, y| gapped::cmp_score(&x.h, &y.h));
            }
        }
    }
}

/// `GetPrelimHitlistSize` (no composition-based statistics).
pub(crate) fn prelim_hitlist_size(h: i32, gapped: bool) -> usize {
    let h = h.max(1);
    (if gapped { (2 * h).max(10).min(h + 50) } else { h }) as usize
}

// ---- HSP orderings, the purge, and the subject-chunk merge (from extend::gapped)

// ---- after the gapped stage (blast_engine.c, blast_hits.c) ----

/// `s_QueryOffsetCompareHSPs`: context, query start, subject start, then
/// score descending, query end descending, subject end descending.
pub(crate) fn cmp_start(a: &Hsp, b: &Hsp) -> Ordering {
    a.context.cmp(&b.context)
        .then(a.q_off.cmp(&b.q_off))
        .then(a.s_off.cmp(&b.s_off))
        .then(b.score.cmp(&a.score))
        .then(b.q_end.cmp(&a.q_end))
        .then(b.s_end.cmp(&a.s_end))
}

/// `s_QueryEndCompareHSPs`: context, query end, subject end, then score
/// descending, query start descending, subject start descending.
pub(crate) fn cmp_end(a: &Hsp, b: &Hsp) -> Ordering {
    a.context.cmp(&b.context)
        .then(a.q_end.cmp(&b.q_end))
        .then(a.s_end.cmp(&b.s_end))
        .then(b.score.cmp(&a.score))
        .then(b.q_off.cmp(&a.q_off))
        .then(b.s_off.cmp(&a.s_off))
}

/// `ScoreCompareHSPs`: score descending, subject start, subject end
/// descending, query start, query end descending.
pub fn cmp_score(a: &Hsp, b: &Hsp) -> Ordering {
    b.score.cmp(&a.score)
        .then(a.s_off.cmp(&b.s_off))
        .then(b.s_end.cmp(&a.s_end))
        .then(a.q_off.cmp(&b.q_off))
        .then(b.q_end.cmp(&a.q_end))
}

/// `Blast_HSPListPurgeHSPsWithCommonEndpoints` with `purge` set (as the
/// preliminary stage calls it for blastn): of HSPs sharing a start
/// (context, query and subject offsets), keep the first in `cmp_start`
/// order; then likewise for ends. BLAST sorts with glibc's `qsort`, a
/// stable merge sort (glibc 2.35), so ties keep list order; `sort_by` is
/// stable too.
pub fn purge_common_endpoints(hsps: &mut Vec<Hsp>) {
    hsps.sort_by(cmp_start);
    hsps.dedup_by(|b, a| a.context == b.context && a.q_off == b.q_off && a.s_off == b.s_off);
    hsps.sort_by(cmp_end);
    hsps.dedup_by(|b, a| a.context == b.context && a.q_end == b.q_end && a.s_end == b.s_end);
}

/// What a subject's gapped HSP list goes through before the HSP stream
/// (`s_BlastSearchEngineOneContext`, `s_BlastSearchEngineCore`): the
/// common-endpoint purge, the score sort, and (rmblastn's
/// `matrix_only_scoring`) `Blast_HSPListReapByRawScore` at the hit-saving
/// cutoff, `min_raw_gapped_score`.
pub fn finish_prelim(hsps: &mut Vec<Hsp>, cutoff: i32) {
    purge_common_endpoints(hsps);
    hsps.sort_by(cmp_score);
    hsps.retain(|h| h.score >= cutoff);
}

// ---- subject chunks: Blast_HSPListsMerge (subject split) ----

/// `s_BlastMergeTwoHSPs` (no traceback yet): fold `b` into `a` when an end
/// of `b` lies in `a`'s box (subject frames are always equal here).
pub(crate) fn merge_two(a: &mut Hsp, b: &Hsp, allow_gap: bool) -> bool {
    if !allow_gap && (a.s_off - b.s_off - a.q_off + b.q_off) != 0 {
        return false;
    }
    let inside = |q: i32, s: i32| a.q_off <= q && a.q_end >= q && a.s_off <= s && a.s_end >= s;
    if !(inside(b.q_off, b.s_off) || inside(b.q_end, b.s_end)) {
        return false;
    }
    let density = (a.score + b.score) as f64 * 1.0 / ((a.q_end - a.q_off) + (b.q_end - b.q_off)) as f64;
    a.q_off = a.q_off.min(b.q_off);
    a.s_off = a.s_off.min(b.s_off);
    a.q_end = a.q_end.max(b.q_end);
    a.s_end = a.s_end.max(b.s_end);
    if b.score > a.score {
        a.q_gapped_start = b.q_gapped_start;
        a.s_gapped_start = b.s_gapped_start;
        a.score = b.score;
    }
    a.score = ((density * (a.q_end - a.q_off) as f64) as i32).max(a.score);
    true
}

/// What carries an [`Hsp`] through the list merges: the bare HSP, or the
/// engine's HSP with its preliminary e-value (which a merge leaves as is).
pub trait HspCarrier {
    fn hsp(&self) -> &Hsp;
    fn hsp_mut(&mut self) -> &mut Hsp;
}

impl HspCarrier for Hsp {
    fn hsp(&self) -> &Hsp {
        self
    }
    fn hsp_mut(&mut self) -> &mut Hsp {
        self
    }
}

/// Which sequence was split (`Blast_HSPListsMerge`'s `contexts_per_query`).
#[derive(Clone, Copy, Debug)]
pub enum Split {
    /// a subject chunk starting at `split`; `overlap` 0 for the first chunk,
    /// else 100
    Subject { split: i32, overlap: i32 },
    /// a query chunk: per strand (`context % 2`) the split point, −1 when
    /// that strand has none; the chunk overlap
    Query { sp: [i32; 2], overlap: i32 },
}

/// `Blast_HSPListsMerge` with `hsp_num_max` unlimited: HSPs in the overlap
/// strip are moved to the front of both lists (swap partition, not
/// stable), pairs of one context whose end and start diagonals are within
/// 10 are merged into the old HSP (`s_BlastMergeTwoHSPs`), the surviving
/// new HSPs appended, and the list re-sorted by score when unsorted.
///
/// A split query's strip depends on the strand: old plus HSPs ending past
/// the split point, old minus ones starting before split + overlap, and the
/// reverse for the new list; on the minus strand the new HSP's end diagonal
/// meets the old one's start diagonal.
pub fn merge_hsp_lists<T: HspCarrier>(combined: &mut Option<Vec<T>>, mut new: Vec<T>, split: Split,
                                      allow_gap: bool) {
    if new.is_empty() {
        return;
    }
    let Some(comb) = combined.as_mut() else {
        *combined = Some(new);
        return;
    };
    let (old_in, new_in): (Box<dyn Fn(&Hsp) -> bool>, Box<dyn Fn(&Hsp) -> bool>) = match split {
        Split::Subject { split, overlap } => {
            (Box::new(move |h| h.s_end > split), Box::new(move |h| h.s_off < split + overlap))
        }
        Split::Query { sp, overlap } => (
            Box::new(move |h| {
                let p = sp[(h.context % 2) as usize];
                p >= 0 && if h.context % 2 == 0 { h.q_end > p } else { h.q_off < p + overlap }
            }),
            Box::new(move |h| {
                let p = sp[(h.context % 2) as usize];
                p >= 0 && if h.context % 2 == 1 { h.q_end > p } else { h.q_off < p + overlap }
            }),
        ),
    };
    let mut n1 = 0;
    for i in 0..comb.len() {
        if old_in(comb[i].hsp()) {
            comb.swap(n1, i);
            n1 += 1;
        }
    }
    let mut n2 = 0;
    for i in 0..new.len() {
        if new_in(new[i].hsp()) {
            new.swap(n2, i);
            n2 += 1;
        }
    }
    if n1 > 0 && n2 > 0 {
        let minus_swaps = matches!(split, Split::Query { .. });
        let mut alive = vec![true; new.len()];
        for i in 0..n1 {
            for j in 0..n2 {
                let (a, b) = (*comb[i].hsp(), *new[j].hsp());
                if !alive[j] || a.context != b.context {
                    continue;
                }
                let (end_diag, start_diag) = if minus_swaps && a.context % 2 == 1 {
                    (b.q_end - b.s_end, a.q_off - a.s_off)
                } else {
                    (a.q_end - a.s_end, b.q_off - b.s_off)
                };
                if (end_diag - start_diag).abs() < 10 && merge_two(comb[i].hsp_mut(), &b, allow_gap) {
                    alive[j] = false;
                }
            }
        }
        let mut k = alive.iter();
        new.retain(|_| *k.next().unwrap());
    }
    append_hsp_lists(comb, new);
}

/// `s_BlastHSPListsCombineByScore` with everything kept (as
/// `Blast_HSPListAppend` and the merge end): append, then a stable score
/// sort when unsorted.
pub fn append_hsp_lists<T: HspCarrier>(comb: &mut Vec<T>, new: Vec<T>) {
    comb.extend(new);
    if comb.windows(2).any(|w| cmp_score(w[0].hsp(), w[1].hsp()) == Ordering::Greater) {
        comb.sort_by(|a, b| cmp_score(a.hsp(), b.hsp()));
    }
}

/// A subject chunk's HSP list (already purged, sorted, and shifted to
/// subject coordinates) merged into the running list: [`merge_hsp_lists`]
/// for a split subject.
pub fn merge_subject_chunk(combined: &mut Option<Vec<Hsp>>, new: Vec<Hsp>, split: i32, overlap: i32,
                           allow_gap: bool) {
    merge_hsp_lists(combined, new, Split::Subject { split, overlap }, allow_gap);
}
