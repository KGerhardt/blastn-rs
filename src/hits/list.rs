//! Hit lists (blast_hits.c): HSP and list types, the e-value orderings,
//! and the hit-list heap (`Blast_HitListUpdate`).

#![allow(unused_imports)]
use super::*;
use std::cmp::Ordering;
use crate::extend::gapped::{self as gapped, Hsp};
use crate::traceback::TbHsp;
use crate::blastn::options::CoreOptions;

/// One (query, subject) list after traceback.
pub struct HitList {
    pub oid: u32,
    pub hsps: Vec<TbHsp>,
}

/// One query's results in output order, and its record.
pub struct QueryHits {
    pub record: usize,
    pub lists: Vec<HitList>,
}

/// `s_EvalueComp`
pub(crate) fn evalue_cmp(a: f64, b: f64) -> Ordering {
    const EPS: f64 = 1.0e-180;
    if a < EPS && b < EPS {
        return Ordering::Equal;
    }
    a.partial_cmp(&b).unwrap_or(Ordering::Equal)
}

/// An HSP in a hit list: what the comparators read.
pub(crate) trait ListHsp {
    fn score(&self) -> i32;
    fn evalue(&self) -> f64;
    fn coords(&self) -> Hsp;
}

#[derive(Clone, Debug)]
pub(crate) struct PHsp {
    pub(crate) h: Hsp,
    pub(crate) evalue: f64,
    /// ungapped searches: identities from the re-evaluation (gapped: 0)
    pub(crate) num_ident: i32,
}

impl gapped::HspCarrier for PHsp {
    fn hsp(&self) -> &Hsp {
        &self.h
    }
    fn hsp_mut(&mut self) -> &mut Hsp {
        &mut self.h
    }
}

impl ListHsp for PHsp {
    fn score(&self) -> i32 {
        self.h.score
    }
    fn evalue(&self) -> f64 {
        self.evalue
    }
    fn coords(&self) -> Hsp {
        self.h
    }
}

impl ListHsp for TbHsp {
    fn score(&self) -> i32 {
        self.score
    }
    fn evalue(&self) -> f64 {
        self.evalue
    }
    fn coords(&self) -> Hsp {
        Hsp { context: self.context, score: self.score, q_off: self.q_off, q_end: self.q_end, s_off: self.s_off,
              s_end: self.s_end, q_gapped_start: self.q_gs, s_gapped_start: self.s_gs }
    }
}

/// `s_EvalueCompareHSPs`: e-value, then `ScoreCompareHSPs`.
pub(crate) fn cmp_hsp_evalue<H: ListHsp>(a: &H, b: &H) -> Ordering {
    evalue_cmp(a.evalue(), b.evalue()).then_with(|| gapped::cmp_score(&a.coords(), &b.coords()))
}

/// `Blast_HSPListSortByEvalue`: only if not already sorted; glibc's qsort
/// is a stable merge sort here.
pub(crate) fn sort_by_evalue<H: ListHsp>(v: &mut [H]) {
    if v.windows(2).any(|w| cmp_hsp_evalue(&w[0], &w[1]) == Ordering::Greater) {
        v.sort_by(cmp_hsp_evalue);
    }
}

pub(crate) struct List<H> {
    pub(crate) oid: u32,
    pub(crate) hsps: Vec<H>,
    pub(crate) best_evalue: f64,
}

/// `Blast_HSPListSortByScore` (glibc's qsort is a stable merge sort here).
pub(crate) fn sort_by_score<H: ListHsp>(v: &mut [H]) {
    v.sort_by(|a, b| gapped::cmp_score(&a.coords(), &b.coords()));
}

/// `s_BlastGetBestEvalue` (also as `Blast_HitListUpdate` and the culling
/// final compute it)
pub(crate) fn best_evalue<H: ListHsp>(v: &[H]) -> f64 {
    v.iter().map(|h| h.evalue()).fold(i32::MAX as f64, f64::min)
}

/// `s_EvalueCompareHSPLists`: < 0 when `a` is better.
pub(crate) fn cmp_lists<H: ListHsp>(a: &List<H>, b: &List<H>) -> Ordering {
    match (a.hsps.is_empty(), b.hsps.is_empty()) {
        (true, true) => return Ordering::Equal,
        (true, false) => return Ordering::Greater,
        (false, true) => return Ordering::Less,
        _ => {}
    }
    evalue_cmp(a.best_evalue, b.best_evalue)
        .then(b.hsps[0].score().cmp(&a.hsps[0].score()))
        .then(b.oid.cmp(&a.oid))
}

/// BLAST's `BlastHitList` with `Blast_HitListUpdate`: append until full,
/// then a heap (root = worst) where a new list replaces the root unless
/// the root is better.
pub(crate) struct HitHeap<H> {
    pub(crate) max: usize,
    pub(crate) lists: Vec<List<H>>,
    pub(crate) heapified: bool,
}

impl<H: ListHsp> HitHeap<H> {
    pub(crate) fn new(max: usize) -> Self {
        HitHeap { max, lists: Vec::new(), heapified: false }
    }

    /// `s_Heapify` (ncbimisc.c) on indices: sift `base` down; `lim` is the
    /// last index with a child, `last` the last element.
    pub(crate) fn heapify(v: &mut [List<H>], mut base: usize, lim: usize, last: usize) {
        let mut left = 2 * base + 1;
        while base <= lim {
            let large = if left == last {
                left
            } else if cmp_lists(&v[left], &v[left + 1]) != Ordering::Less {
                // compar(left, right) >= 0 (the larger, i.e. worse, son)
                left
            } else {
                left + 1
            };
            if cmp_lists(&v[base], &v[large]) == Ordering::Less {
                v.swap(base, large);
                base = large;
                left = 2 * base + 1;
            } else {
                break;
            }
        }
    }

    /// `s_CreateHeap`
    pub(crate) fn create_heap(v: &mut [List<H>]) {
        let n = v.len();
        if n < 2 {
            return;
        }
        let (lim, last) = ((n - 2) / 2, n - 1);
        let mut i = n / 2;
        while i > 0 {
            Self::heapify(v, i - 1, lim, last);
            i -= 1;
        }
    }

    pub(crate) fn update(&mut self, oid: u32, mut hsps: Vec<H>) {
        let be = best_evalue(&hsps);
        if self.lists.len() < self.max {
            self.lists.push(List { oid, hsps, best_evalue: be });
            return;
        }
        if !self.heapified {
            for l in self.lists.iter_mut() {
                sort_by_evalue(&mut l.hsps);
                l.best_evalue = best_evalue(&l.hsps);
            }
            Self::create_heap(&mut self.lists);
            self.heapified = true;
        }
        sort_by_evalue(&mut hsps);
        let new = List { oid, best_evalue: best_evalue(&hsps), hsps };
        if self.lists.is_empty() {
            return;
        }
        if cmp_lists(&self.lists[0], &new) == Ordering::Less {
            return; // the root is better: discard
        }
        self.lists[0] = new;
        let n = self.lists.len();
        if n >= 2 {
            Self::heapify(&mut self.lists, 0, n / 2 - 1, n - 1);
        }
    }
}

