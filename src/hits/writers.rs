//! The preliminary HSP writers (`CSetupFactory::CreateHspWriter`) and the
//! traceback pipes.

#![allow(unused_imports)]
use super::*;
use std::cmp::Ordering;
use crate::extend::gapped::{self as gapped, Hsp};
use crate::traceback::TbHsp;
use crate::cli::options::CoreOptions;

/// The preliminary stage's HSP writer (`CSetupFactory::CreateHspWriter`).
pub(crate) enum Writer {
    Collector(Vec<HitHeap<PHsp>>),
    Culling(hspfilter::Culling<PHsp>),
    BestHit(hspfilter::BestHit<PHsp>),
}

impl Writer {
    pub(crate) fn new(o: &CoreOptions, num_queries: usize, warts: bool) -> Self {
        let phl = prelim_hitlist_size(o.hitlist_size, o.gapped_calculation);
        match (o.best_hit, o.culling) {
            // best-hit with score_edge 0 drops the whole filter here
            (Some(b), _) if b.score_edge != 0.0 => {
                // overhang disabled in the preliminary stage
                Writer::BestHit(hspfilter::BestHit::new(num_queries, 0.0, b.score_edge, phl, warts))
            }
            (Some(_), _) => Writer::collector(num_queries, phl),
            (None, Some(m)) => Writer::Culling(hspfilter::Culling::new(2 * num_queries, if m > 1 { m + 3 } else { m }, warts || o.culling_blast)),
            (None, None) => Writer::collector(num_queries, phl),
        }
    }

    pub(crate) fn collector(num_queries: usize, phl: usize) -> Self {
        Writer::Collector((0..num_queries).map(|_| HitHeap::new(phl)).collect())
    }

    /// `BlastHSPStreamWrite` with one subject's list (all queries).
    pub(crate) fn write(&mut self, oid: u32, list: Vec<PHsp>, qlen: &dyn Fn(i32) -> i32) {
        match self {
            Writer::Collector(heaps) => {
                // s_BlastHSPCollectorRun: each query's part into its hit
                // list, queries ascending, each part in list order (a
                // stable sort by query: the cost follows the list, not the
                // number of queries)
                let mut list = list;
                list.sort_by_key(|p| p.h.context / 2);
                let mut it = list.into_iter().peekable();
                while let Some(p) = it.next() {
                    let qi = p.h.context as usize / 2;
                    let mut part = vec![p];
                    while let Some(n) = it.next_if(|n| n.h.context as usize / 2 == qi) {
                        part.push(n);
                    }
                    heaps[qi].update(oid, part);
                }
            }
            Writer::Culling(c) => c.run(oid, list, qlen),
            Writer::BestHit(b) => b.run(oid, list, qlen),
        }
    }

    /// `s_FinalizeWriter`: per query, its hit lists.
    pub(crate) fn finish(self, num_queries: usize) -> Vec<Vec<List<PHsp>>> {
        match self {
            Writer::Collector(heaps) => heaps.into_iter().map(|h| h.lists).collect(),
            Writer::Culling(c) => c.finish(num_queries),
            Writer::BestHit(b) => b.finish(),
        }
    }
}

/// The traceback pipes (`CSetupFactory::CreateHspPipe`) on the traced hit
/// lists, per query.
pub(crate) fn tback_pipe(o: &CoreOptions, warts: bool, lists: Vec<Vec<List<TbHsp>>>,
              qlen: &dyn Fn(i32) -> i32) -> Vec<Vec<List<TbHsp>>> {
    let nq = lists.len();
    if let Some(b) = o.best_hit {
        let phl = prelim_hitlist_size(o.hitlist_size, o.gapped_calculation);
        hspfilter::BestHit::new(nq, b.overhang, b.score_edge, phl, warts).pipe(lists, qlen)
    } else if let Some(m) = o.culling {
        hspfilter::Culling::new(2 * nq, m, warts || o.culling_blast).pipe(lists, qlen)
    } else {
        lists
    }
}

