//! Split queries: each chunk's lists mapped onto the full query and merged
//! (`BlastHSPStreamMerge`).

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

