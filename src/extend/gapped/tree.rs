//! BLAST's interval tree (`blast_itree.c`), node for node: containment and
//! common-endpoint tests over a subject's gapped HSPs.

#![allow(unused_imports)]
use super::*;
use crate::query::Query;
use std::cmp::Ordering;

// ---- the interval tree (blast_itree.c), node for node ----

#[derive(Clone, Copy)]
pub(crate) struct Node {
    leftend: i32,
    rightend: i32,
    /// for leaves: the query strand offset of the HSP
    leftptr: i32,
    midptr: i32,
    rightptr: i32,
    /// index into the HSP list, for leaves
    hsp: Option<u32>,
}

pub(crate) struct Tree {
    nodes: Vec<Node>,
    s_min: i32,
    s_max: i32,
}

pub(crate) const EMPTY: Node = Node { leftend: 0, rightend: 0, leftptr: 0, midptr: 0, rightptr: 0, hsp: None };

#[derive(Clone, Copy, PartialEq, Eq)]
pub(crate) enum Dir { Left, Right }

pub(crate) fn mid(n: &Node) -> i64 {
    (n.leftend as i64 + n.rightend as i64) / 2
}

/// `CONTAINED_IN_HSP`
#[inline]
pub(crate) fn contained(a: i32, b: i32, c: i32, d: i32, e: i32, f: i32) -> bool {
    a <= c && b >= c && d <= f && e >= f
}

/// `MB_HSP_CLOSE`
#[inline]
pub(crate) fn close(q1: i32, s1: i32, q2: i32, s2: i32, c: i32) -> bool {
    ((q1 - s1) - (q2 - s2)).abs() < c
}

/// `s_HSPIsContained`
pub(crate) fn is_contained(inh: &Hsp, in_q: i32, t: &Hsp, t_q: i32, sep: i32) -> bool {
    if in_q != t_q {
        return false;
    }
    if inh.score <= t.score
        && contained(t.q_off, t.q_end, inh.q_off, t.s_off, t.s_end, inh.s_off)
        && contained(t.q_off, t.q_end, inh.q_end, t.s_off, t.s_end, inh.s_end)
    {
        if sep == 0 {
            return true;
        }
        if close(t.q_off, t.s_off, inh.q_off, inh.s_off, sep) || close(t.q_end, t.s_end, inh.q_end, inh.s_end, sep) {
            return true;
        }
    }
    false
}

/// What `s_HSPsHaveCommonEndpoint` keeps.
#[derive(PartialEq, Eq)]
pub(crate) enum Keep { None, In, Tree }

pub(crate) fn common_endpoint(inh: &Hsp, in_q: i32, t: &Hsp, t_q: i32, which: Dir) -> Keep {
    if in_q != t_q {
        return Keep::None;
    }
    let matched = match which {
        Dir::Left => inh.q_off == t.q_off && inh.s_off == t.s_off,
        Dir::Right => inh.q_end == t.q_end && inh.s_end == t.s_end,
    };
    if !matched {
        return Keep::None;
    }
    if inh.score > t.score {
        return Keep::In;
    }
    if inh.score < t.score {
        return Keep::Tree;
    }
    let (iq, tq) = (inh.q_end - inh.q_off, t.q_end - t.q_off);
    if iq > tq {
        return Keep::Tree;
    }
    if iq < tq {
        return Keep::In;
    }
    let (is, ts) = (inh.s_end - inh.s_off, t.s_end - t.s_off);
    if is > ts {
        return Keep::Tree;
    }
    if is < ts {
        return Keep::In;
    }
    Keep::Tree
}

impl Tree {
    pub(crate) fn new(q_end: i32, s_end: i32) -> Self {
        Tree { nodes: vec![Node { leftend: 0, rightend: q_end, ..EMPTY }], s_min: 0, s_max: s_end }
    }

    /// `s_IntervalNodeInit` with a parent
    fn child(&mut self, parent: usize, dir: Dir) -> usize {
        let p = self.nodes[parent];
        let midpt = mid(&p) as i32;
        let n = match dir {
            Dir::Left => Node { leftend: p.leftend, rightend: midpt, ..EMPTY },
            Dir::Right => Node { leftend: midpt + 1, rightend: p.rightend, ..EMPTY },
        };
        self.nodes.push(n);
        self.nodes.len() - 1
    }

    fn root(&mut self, start: i32, end: i32) -> usize {
        self.nodes.push(Node { leftend: start, rightend: end, ..EMPTY });
        self.nodes.len() - 1
    }

    /// `BlastIntervalTreeContainsHSP`
    pub(crate) fn contains(&self, hsps: &[Hsp], h: &Hsp, q_start: i32, sep: i32) -> bool {
        use crate::kstats::{bump, C};
        let r = crate::kstats::timed(C::TreeContainsNs, || self.contains_in(hsps, h, q_start, sep));
        bump(C::TreeContains, 1);
        bump(C::TreeContainsTrue, r as u64);
        r
    }

    fn contains_in(&self, hsps: &[Hsp], h: &Hsp, q_start: i32, sep: i32) -> bool {
        let (rs, re) = (q_start + h.q_off, q_start + h.q_end);
        let mut node = 0usize;
        while self.nodes[node].hsp.is_none() {
            let n = &self.nodes[node];
            if n.midptr > 0 && self.midpoint_contains(hsps, n.midptr as usize, h, q_start, sep) {
                return true;
            }
            let m = mid(n);
            let next = if (re as i64) < m { n.leftptr } else if (rs as i64) > m { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            node = next as usize;
        }
        let n = &self.nodes[node];
        is_contained(h, q_start, &hsps[n.hsp.unwrap() as usize], n.leftptr, sep)
    }

    /// `s_MidpointTreeContainsHSP`
    fn midpoint_contains(&self, hsps: &[Hsp], root: usize, h: &Hsp, q_start: i32, sep: i32) -> bool {
        let (rs, re) = (h.s_off, h.s_end);
        let mut node = root;
        while self.nodes[node].hsp.is_none() {
            let n = &self.nodes[node];
            let mut t = n.midptr;
            while t != 0 {
                crate::kstats::bump(crate::kstats::C::TreeMidpointWalk, 1);
                let tn = &self.nodes[t as usize];
                if is_contained(h, q_start, &hsps[tn.hsp.unwrap() as usize], tn.leftptr, sep) {
                    return true;
                }
                t = tn.midptr;
            }
            let m = mid(n);
            let next = if (re as i64) < m { n.leftptr } else if (rs as i64) > m { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            node = next as usize;
        }
        let n = &self.nodes[node];
        is_contained(h, q_start, &hsps[n.hsp.unwrap() as usize], n.leftptr, sep)
    }

    /// `s_MidpointTreeHasHSPEndpoint`. Its list walk keeps `list_node` on a
    /// node it just unlinked, so of two consecutive worse HSPs in a
    /// midpoint list only the first is unlinked; kept as is.
    fn midpoint_has_endpoint(&mut self, hsps: &[Hsp], root: usize, h: &Hsp, q_start: i32, which: Dir) -> bool {
        let target = match which { Dir::Left => h.s_off, Dir::Right => h.s_end } as i64;
        let mut root_node = root;
        loop {
            let mut t = self.nodes[root_node].midptr;
            let mut list_node = root_node;
            let mut next_node = t as usize;
            while t != 0 {
                let nn = self.nodes[next_node];
                let keep = common_endpoint(h, q_start, &hsps[nn.hsp.unwrap() as usize], nn.leftptr, which);
                t = nn.midptr;
                if keep == Keep::Tree {
                    return true;
                } else if keep == Keep::In {
                    self.nodes[list_node].midptr = t;
                }
                list_node = next_node;
                next_node = t as usize;
            }
            let n = self.nodes[root_node];
            let midpt = mid(&n);
            let next = if target < midpt { n.leftptr } else if target > midpt { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            let nn = self.nodes[next as usize];
            if let Some(hi) = nn.hsp {
                match common_endpoint(h, q_start, &hsps[hi as usize], nn.leftptr, which) {
                    Keep::Tree => return true,
                    Keep::In => {
                        if target < midpt {
                            self.nodes[root_node].leftptr = 0;
                        } else if target > midpt {
                            self.nodes[root_node].rightptr = 0;
                        }
                        return false;
                    }
                    Keep::None => return false,
                }
            }
            root_node = next as usize;
        }
    }

    /// `s_IntervalTreeHasHSPEndpoint`
    fn has_endpoint(&mut self, hsps: &[Hsp], h: &Hsp, q_start: i32, which: Dir) -> bool {
        let target = (q_start + match which { Dir::Left => h.q_off, Dir::Right => h.q_end }) as i64;
        let mut root_node = 0usize;
        loop {
            let mp = self.nodes[root_node].midptr;
            if mp != 0 && self.midpoint_has_endpoint(hsps, mp as usize, h, q_start, which) {
                return true;
            }
            let n = self.nodes[root_node];
            let midpt = mid(&n);
            let next = if target < midpt { n.leftptr } else if target > midpt { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            let nn = self.nodes[next as usize];
            if let Some(hi) = nn.hsp {
                match common_endpoint(h, q_start, &hsps[hi as usize], nn.leftptr, which) {
                    Keep::Tree => return true,
                    Keep::In => {
                        if target < midpt {
                            self.nodes[root_node].leftptr = 0;
                        } else if target > midpt {
                            self.nodes[root_node].rightptr = 0;
                        }
                        return false;
                    }
                    Keep::None => return false,
                }
            }
            root_node = next as usize;
        }
    }

    /// `BlastIntervalTreeAddHSP` with `eQueryAndSubject`; `hi` indexes `hsps`.
    pub(crate) fn add(&mut self, hsps: &[Hsp], hi: usize, q_start: i32) {
        crate::kstats::bump(crate::kstats::C::TreeAdd, 1);
        let h = &hsps[hi];
        if self.has_endpoint(hsps, h, q_start, Dir::Left) || self.has_endpoint(hsps, h, q_start, Dir::Right) {
            return;
        }
        let (mut rs, mut re) = (q_start + h.q_off, q_start + h.q_end);
        let mut subject_range = false;
        self.nodes.push(Node { leftptr: q_start, midptr: 0, hsp: Some(hi as u32), ..EMPTY });
        let new = self.nodes.len() - 1;
        let mut root = 0usize;
        loop {
            let middle = mid(&self.nodes[root]);
            let (which, old);
            if (re as i64) < middle {
                if self.nodes[root].leftptr == 0 {
                    self.nodes[root].leftptr = new as i32;
                    return;
                }
                old = self.nodes[root].leftptr as usize;
                if self.nodes[old].hsp.is_none() {
                    root = old;
                    continue;
                }
                which = Dir::Left;
            } else if (rs as i64) > middle {
                if self.nodes[root].rightptr == 0 {
                    self.nodes[root].rightptr = new as i32;
                    return;
                }
                old = self.nodes[root].rightptr as usize;
                if self.nodes[old].hsp.is_none() {
                    root = old;
                    continue;
                }
                which = Dir::Right;
            } else {
                if subject_range {
                    self.nodes[new].midptr = self.nodes[root].midptr;
                    self.nodes[root].midptr = new as i32;
                    return;
                }
                subject_range = true;
                if self.nodes[root].midptr == 0 {
                    let r = self.root(self.s_min, self.s_max);
                    self.nodes[root].midptr = r as i32;
                }
                root = self.nodes[root].midptr as usize;
                (rs, re) = (h.s_off, h.s_end);
                continue;
            }
            // two leaves in one subtree: split
            let m = self.child(root, which);
            match which {
                Dir::Left => self.nodes[root].leftptr = m as i32,
                Dir::Right => self.nodes[root].rightptr = m as i32,
            }
            let on = self.nodes[old];
            let oh = &hsps[on.hsp.unwrap() as usize];
            let (ors, ore) = if subject_range { (oh.s_off, oh.s_end) } else { (on.leftptr + oh.q_off, on.leftptr + oh.q_end) };
            root = m;
            let middle = mid(&self.nodes[root]);
            if (ore as i64) < middle {
                self.nodes[m].leftptr = old as i32;
            } else if (ors as i64) > middle {
                self.nodes[m].rightptr = old as i32;
            } else if subject_range {
                self.nodes[m].midptr = old as i32;
            } else {
                let m2 = self.root(self.s_min, self.s_max);
                self.nodes[m].midptr = m2 as i32;
                let middle2 = mid(&self.nodes[m2]);
                if (oh.s_end as i64) < middle2 {
                    self.nodes[m2].leftptr = old as i32;
                } else if (oh.s_off as i64) > middle2 {
                    self.nodes[m2].rightptr = old as i32;
                } else {
                    self.nodes[m2].midptr = old as i32;
                }
            }
        }
    }
}
