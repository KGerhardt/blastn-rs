//! The HSP writers and pipes other than the collector: culling
//! (`hspfilter_culling.c`) and best-hit (`hspfilter_besthit.c`), as BLAST
//! 2.17 runs them for blastn (docs/traceback_output.md §2.2, §2.6).
//!
//! A writer takes each subject's preliminary HSP list (all queries of the
//! batch) and, at stream close, hands back per-query hit lists. A pipe runs
//! the same algorithm over the traced results. Queries are blastn's: two
//! contexts each, odd = minus strand. HSP query offsets are context-relative.

use std::collections::HashMap;

use super::{cmp_lists, sort_by_evalue, HitHeap, List, ListHsp};
use crate::gapped;

/// `Blast_HSPListSortByScore` (glibc's qsort is a stable merge sort here).
fn sort_by_score<H: ListHsp>(v: &mut [H]) {
    v.sort_by(|a, b| gapped::cmp_score(&a.coords(), &b.coords()));
}

/// `s_BlastGetBestEvalue`, as `Blast_HitListUpdate` and the culling final
/// compute it.
fn min_evalue<H: ListHsp>(v: &[H]) -> f64 {
    v.iter().map(|h| h.evalue()).fold(i32::MAX as f64, f64::min)
}

/// `Blast_HitListSortByEvalue` / the per-query part of
/// `Blast_HSPResultsSortByEvalue`: sort when more than one list, then drop
/// empty lists from the end (`s_BlastHitListPurge`).
fn sort_lists<H: ListHsp>(lists: &mut Vec<List<H>>) {
    if lists.len() > 1 {
        lists.sort_by(cmp_lists);
    }
    let keep = lists.iter().position(|l| l.hsps.is_empty()).unwrap_or(lists.len());
    lists.truncate(keep);
}

/// Groups HSPs into lists by OID, lists in first-seen order and HSPs in
/// sequence order (`s_ExportToHitlist`, the culling final's insertion).
fn group_by_oid<H: ListHsp>(items: impl Iterator<Item = (u32, H)>) -> Vec<List<H>> {
    let mut at: HashMap<u32, usize> = HashMap::new();
    let mut lists: Vec<List<H>> = Vec::new();
    for (oid, h) in items {
        let i = *at.entry(oid).or_insert_with(|| {
            lists.push(List { oid, hsps: Vec::new(), best_evalue: 0.0 });
            lists.len() - 1
        });
        lists[i].hsps.push(h);
    }
    for l in lists.iter_mut() {
        l.best_evalue = min_evalue(&l.hsps);
    }
    lists
}

// ---------------------------------------------------------------------------
// culling

/// `LinkedHSP`; the HSP itself is in `Culling::store`.
struct Linked {
    sid: u32,
    begin: i32,
    end: i32,
    merit: i32,
    score: i64,
    s_off: i32,
}

/// `CTreeNode`. `list` holds the node's linked list with its head at the
/// END (adding to the front is a push).
struct Node {
    begin: i32,
    end: i32,
    left: Option<usize>,
    right: Option<usize>,
    list: Vec<usize>,
}

const NUM_HSP_TO_FORK: usize = 20;

/// The culling forest (one interval tree per query).
pub(super) struct Culling<H> {
    max: i32,
    store: Vec<Option<H>>,
    links: Vec<Linked>,
    nodes: Vec<Node>,
    trees: Vec<Option<usize>>,
}

impl<H: ListHsp> Culling<H> {
    /// `num_contexts` = `last_context + 1`; `max` = the culling limit (the
    /// prelim writer's is already raised by 3 when over 1).
    pub(super) fn new(num_contexts: usize, max: i32) -> Self {
        Culling { max, store: Vec::new(), links: Vec::new(), nodes: Vec::new(), trees: (0..num_contexts).map(|_| None).collect() }
    }

    /// `s_DominateTest`: does `p` dominate `y`?
    fn dominates(&self, p: usize, y: usize) -> bool {
        let (p, y) = (&self.links[p], &self.links[y]);
        let (b1, b2, e1, e2) = (p.begin as i64, y.begin as i64, p.end as i64, y.end as i64);
        let (s1, s2) = (p.score, y.score);
        let (l1, l2) = (e1 - b1, e2 - b2);
        let overlap = e1.min(e2) - b1.max(b2);
        if 2 * overlap < l2 {
            return false;
        }
        let d = 4 * s1 * l1 + 2 * s1 * l2 - 2 * s2 * l1 - 4 * s2 * l2;
        if (s1 == s2 && b1 == b2 && l1 == l2) || d == 0 {
            if s1 != s2 {
                return s1 > s2;
            }
            if p.sid != y.sid {
                return p.sid < y.sid;
            }
            return p.s_off <= y.s_off;
        }
        d >= 0
    }

    fn free(&mut self, r: usize) {
        self.store[r] = None;
    }

    /// `s_FullPass`
    fn full_pass(&mut self, node: usize, y: usize) -> bool {
        for k in (0..self.nodes[node].list.len()).rev() {
            let p = self.nodes[node].list[k];
            if self.dominates(p, y) {
                self.links[y].merit -= 1;
                if self.links[y].merit <= 0 {
                    return false;
                }
            }
        }
        true
    }

    /// `s_ProcessHSPList`: returns the list's remaining length.
    fn process_list(&mut self, node: usize, y: usize) -> usize {
        let list = std::mem::take(&mut self.nodes[node].list);
        let mut kept = Vec::with_capacity(list.len());
        for r in list {
            if r != y && self.dominates(y, r) {
                self.links[r].merit -= 1;
                if self.links[r].merit <= 0 {
                    self.free(r);
                    continue;
                }
            }
            kept.push(r);
        }
        self.nodes[node].list = kept;
        self.nodes[node].list.len()
    }

    /// `s_MarkDownHSPList`
    fn mark_down_list(&mut self, node: usize) -> usize {
        let list = std::mem::take(&mut self.nodes[node].list);
        let mut kept = Vec::with_capacity(list.len());
        for r in list {
            self.links[r].merit -= 1;
            if self.links[r].merit <= 0 {
                self.free(r);
            } else {
                kept.push(r);
            }
        }
        self.nodes[node].list = kept;
        self.nodes[node].list.len()
    }

    fn is_leaf(&self, n: usize) -> bool {
        self.nodes[n].left.is_none() && self.nodes[n].right.is_none()
    }

    /// `s_MarkDownCTree`: false when the node is freed.
    fn mark_down_tree(&mut self, n: usize) -> bool {
        if let Some(l) = self.nodes[n].left {
            if !self.mark_down_tree(l) {
                self.nodes[n].left = None;
            }
        }
        if let Some(r) = self.nodes[n].right {
            if !self.mark_down_tree(r) {
                self.nodes[n].right = None;
            }
        }
        !(self.mark_down_list(n) == 0 && self.is_leaf(n))
    }

    /// `s_ProcessCTree`: false when the node is freed.
    fn process_tree(&mut self, n: usize, x: usize) -> bool {
        let (xb, xe) = (self.links[x].begin, self.links[x].end);
        if xb <= self.nodes[n].begin && xe >= self.nodes[n].end {
            return self.mark_down_tree(n);
        }
        if self.is_leaf(n) {
            return self.process_list(n, x) > 0;
        }
        let mid = (self.nodes[n].begin + self.nodes[n].end) / 2;
        if xe < mid {
            self.process_child(n, true, x);
        } else if xb > mid {
            self.process_child(n, false, x);
        } else {
            self.process_child(n, true, x);
            self.process_child(n, false, x);
            if self.process_list(n, x) == 0 && self.is_leaf(n) {
                return false;
            }
        }
        true
    }

    /// `s_ProcessCTree(&node->left|right, x)`
    fn process_child(&mut self, n: usize, left: bool, x: usize) {
        let c = if left { self.nodes[n].left } else { self.nodes[n].right };
        if let Some(c) = c {
            if !self.process_tree(c, x) {
                if left {
                    self.nodes[n].left = None;
                } else {
                    self.nodes[n].right = None;
                }
            }
        }
    }

    fn new_node(&mut self, begin: i32, end: i32) -> usize {
        self.nodes.push(Node { begin, end, left: None, right: None, list: Vec::new() });
        self.nodes.len() - 1
    }

    /// `s_ForkChildren`
    fn fork(&mut self, n: usize) {
        let list = std::mem::take(&mut self.nodes[n].list);
        let (b, e) = (self.nodes[n].begin, self.nodes[n].end);
        let mid = (b + e) / 2;
        let mut stay = Vec::new();
        for &r in list.iter().rev() {
            let child = if self.links[r].end < mid {
                Some(match self.nodes[n].left {
                    Some(c) => c,
                    None => {
                        let c = self.new_node(b, mid);
                        self.nodes[n].left = Some(c);
                        c
                    }
                })
            } else if self.links[r].begin > mid {
                Some(match self.nodes[n].right {
                    Some(c) => c,
                    None => {
                        let c = self.new_node(mid, e);
                        self.nodes[n].right = Some(c);
                        c
                    }
                })
            } else {
                None
            };
            match child {
                Some(c) => self.nodes[c].list.push(r),
                None => stay.push(r),
            }
        }
        stay.reverse();
        self.nodes[n].list = stay;
    }

    /// `s_SaveHSP`
    fn save(&mut self, root: usize, a: usize) -> bool {
        let mut node = root;
        let mut t = Some(root);
        while let Some(n) = t {
            if !self.full_pass(n, a) {
                return false;
            }
            let mid = (self.nodes[n].begin + self.nodes[n].end) / 2;
            node = n;
            if self.links[a].end < mid {
                t = self.nodes[n].left;
            } else if self.links[a].begin > mid {
                t = self.nodes[n].right;
            } else {
                break;
            }
        }
        self.nodes[node].list.push(a);
        if self.is_leaf(node) {
            if self.process_list(node, a) >= NUM_HSP_TO_FORK {
                self.fork(node);
            }
            return true;
        }
        self.process_list(node, a);
        self.process_child(node, true, a);
        self.process_child(node, false, a);
        true
    }

    /// `s_BlastHSPCullingRun` on one subject's list.
    pub(super) fn run(&mut self, oid: u32, hsps: Vec<H>, qlen: &dyn Fn(i32) -> i32) {
        for h in hsps {
            let c = h.coords();
            let cid = (c.context - c.context % 2) as usize;
            let ql = qlen(c.context);
            let (begin, end) = if c.context % 2 == 1 { (ql - c.q_end, ql - c.q_off) } else { (c.q_off, c.q_end) };
            let a = self.links.len();
            self.links.push(Linked { sid: oid, begin, end, merit: self.max, score: c.score as i64, s_off: c.s_off });
            self.store.push(Some(h));
            let root = match self.trees[cid] {
                Some(r) => r,
                None => {
                    let r = self.new_node(0, ql);
                    self.trees[cid] = Some(r);
                    r
                }
            };
            if !self.save(root, a) {
                self.free(a);
            }
        }
    }

    /// `s_RipHSPOffCTree`
    fn rip(&self, n: usize, out: &mut Vec<usize>) {
        out.extend(self.nodes[n].list.iter().rev());
        if let Some(l) = self.nodes[n].left {
            self.rip(l, out);
        }
        if let Some(r) = self.nodes[n].right {
            self.rip(r, out);
        }
    }

    /// `s_BlastHSPCullingFinal`: per query, the surviving HSPs as lists by
    /// OID (rip order), each sorted by score, without a capacity limit.
    pub(super) fn finish(mut self, num_queries: usize) -> Vec<Vec<List<H>>> {
        let mut out: Vec<Vec<List<H>>> = (0..num_queries).map(|_| Vec::new()).collect();
        for cid in 0..self.trees.len() {
            let Some(root) = self.trees[cid] else { continue };
            let mut order = Vec::new();
            self.rip(root, &mut order);
            let items: Vec<(u32, H)> =
                order.into_iter().map(|r| (self.links[r].sid, self.store[r].take().expect("culled HSP"))).collect();
            let mut lists = group_by_oid(items.into_iter());
            for l in lists.iter_mut() {
                sort_by_score(&mut l.hsps);
            }
            out[cid / 2].extend(lists);
        }
        out
    }

    /// `s_BlastHSPCullingPipeRun` over traced hit lists.
    pub(super) fn pipe(mut self, mut results: Vec<Vec<List<H>>>, qlen: &dyn Fn(i32) -> i32) -> Vec<Vec<List<H>>> {
        let nq = results.len();
        for lists in results.iter_mut() {
            for l in lists.iter_mut() {
                sort_by_evalue(&mut l.hsps);
                l.best_evalue = l.hsps[0].evalue();
            }
            sort_lists(lists);
        }
        for lists in results {
            for l in lists {
                self.run(l.oid, l.hsps, qlen);
            }
        }
        self.finish(nq)
    }
}

// ---------------------------------------------------------------------------
// best-hit

/// `LinkedHSP_BH`
struct BhEntry<H> {
    h: H,
    sid: u32,
    begin: i32,
    end: i32,
    len: i32,
}

/// The best-hit lists (one per query, sorted by `begin`).
pub(super) struct BestHit<H> {
    overhang: f64,
    score_edge: f64,
    prelim_hitlist_size: usize,
    lists: Vec<Vec<BhEntry<H>>>,
    max: Vec<usize>,
}

/// `BlastQueryInfoGetQueryLength` (blastn): the plus context's length, else
/// the minus context's.
fn query_length(qid: usize, qlen: &dyn Fn(i32) -> i32) -> i32 {
    let l = qlen(2 * qid as i32);
    if l <= 0 { qlen(2 * qid as i32 + 1) } else { l }
}

impl<H: ListHsp> BestHit<H> {
    /// `s_BlastHSPBestHitInit`
    pub(super) fn new(num_queries: usize, overhang: f64, score_edge: f64, prelim_hitlist_size: usize) -> Self {
        BestHit {
            overhang,
            score_edge,
            prelim_hitlist_size,
            lists: (0..num_queries).map(|_| Vec::new()).collect(),
            max: vec![prelim_hitlist_size * 2; num_queries],
        }
    }

    /// `s_ExportToHitlist` (into a hit list large enough never to prune)
    fn export(&mut self, qid: usize) -> Vec<List<H>> {
        let list = std::mem::take(&mut self.lists[qid]);
        group_by_oid(list.into_iter().map(|e| (e.sid, e.h)))
    }

    /// `s_ImportFromHitlist`
    fn import(&mut self, qid: usize, lists: Vec<List<H>>, qlen: &dyn Fn(i32) -> i32) {
        let ql = query_length(qid, qlen);
        for l in lists {
            for h in l.hsps {
                let c = h.coords();
                let begin = if c.context % 2 == 1 { ql - c.q_end } else { c.q_off };
                let len = c.q_end - c.q_off;
                let best = &mut self.lists[qid];
                let pos = best.partition_point(|p| p.begin < begin);
                best.insert(pos, BhEntry { h, sid: l.oid, begin, end: begin + len, len });
            }
        }
        self.max[qid] = self.lists[qid].len() * 2;
    }

    /// `s_BlastHSPBestHitRun` on one subject's list.
    pub(super) fn run(&mut self, oid: u32, hsps: Vec<H>, qlen: &dyn Fn(i32) -> i32) {
        let po = self.overhang;
        let param_s = 1.0 - self.score_edge;
        for h in hsps {
            let c = h.coords();
            let qid = (c.context / 2) as usize;
            let ql = query_length(qid, qlen);
            let mut begin = if c.context % 2 == 1 { ql - c.q_end } else { c.q_off };
            let len_a = c.q_end - c.q_off;
            let mut end = begin + len_a;
            let score_a = h.score();
            let evalue_a = h.evalue();
            let den_a = 1.0 * score_a as f64 / len_a as f64 / param_s;

            // is the new hit bad?
            let best = &self.lists[qid];
            let mut i = 0;
            while i < best.len() && best[i].end < end {
                i += 1;
            }
            let mut bad = false;
            while i < best.len() && best[i].begin <= begin {
                let p = &best[i];
                if p.end >= end && p.h.evalue() <= evalue_a && 1.0 * p.h.score() as f64 / p.len as f64 > den_a {
                    bad = true;
                    break;
                }
                i += 1;
            }
            if bad {
                continue;
            }

            // does it make old hits bad?
            let ov = (2.0 * len_a as f64 * po / (1.0 - 2.0 * po)) as i32;
            let allowed_begin = begin - ov;
            let allowed_end = end + ov;
            let ov = (len_a as f64 * po) as i32;
            begin -= ov;
            end += ov;
            let den_a = 1.0 * score_a as f64 / len_a as f64 * param_s;
            let best = &mut self.lists[qid];
            let mut i = 0;
            while i < best.len() && best[i].begin < allowed_begin {
                i += 1;
            }
            while i < best.len() && best[i].begin < allowed_end {
                let p = &best[i];
                let pov = (p.end - p.begin - p.len) / 2;
                if p.begin + pov >= begin
                    && p.end - pov <= end
                    && p.h.evalue() >= evalue_a
                    && (1.0 * p.h.score() as f64 / p.len as f64) < den_a
                {
                    best.remove(i);
                } else {
                    i += 1;
                }
            }

            // insert it
            let pos = best.partition_point(|p| p.begin < begin);
            best.insert(pos, BhEntry { h, sid: oid, begin, end, len: len_a });
            if best.len() > self.max[qid] {
                let lists = self.export(qid);
                self.import(qid, lists, qlen);
            }
        }
    }

    /// `s_BlastHSPBestHitFinal`: per query, lists by OID (each sorted by
    /// score), sorted by e-value, into a hit list of `prelim_hitlist_size`.
    pub(super) fn finish(mut self) -> Vec<Vec<List<H>>> {
        let mut out: Vec<Vec<List<H>>> = Vec::new();
        for qid in 0..self.lists.len() {
            if self.lists[qid].is_empty() {
                out.push(Vec::new());
                continue;
            }
            let mut lists = self.export(qid);
            for l in lists.iter_mut() {
                sort_by_score(&mut l.hsps);
            }
            sort_lists(&mut lists);
            let mut heap = HitHeap::new(self.prelim_hitlist_size);
            for l in lists {
                heap.update(l.oid, l.hsps);
            }
            out.push(heap.lists);
        }
        out
    }

    /// `s_BlastHSPBestHitPipeRun` over traced hit lists.
    pub(super) fn pipe(mut self, mut results: Vec<Vec<List<H>>>, qlen: &dyn Fn(i32) -> i32) -> Vec<Vec<List<H>>> {
        for lists in results.iter_mut() {
            sort_lists(lists);
        }
        for lists in results {
            for l in lists {
                self.run(l.oid, l.hsps, qlen);
            }
        }
        self.finish()
    }
}
