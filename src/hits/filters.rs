//! Result filters: `-subject_besthit`, `-qcov_hsp_perc`, `-max_hsps`
//! (`s_FilterBlastResults`).

#![allow(unused_imports)]
use super::*;
use std::cmp::Ordering;
use crate::extend::gapped::{self as gapped, Hsp};
use crate::traceback::TbHsp;
use crate::cli::options::CoreOptions;

/// `Blast_HSPListSubjectBestHit` (blastn): within a context, a later
/// (lower-scoring) HSP whose query range lies inside an earlier one's
/// widened by `rd` is dropped; then the same against the other strand,
/// with the earlier HSP's window flipped onto it.
pub(crate) fn subject_besthit<H>(v: &mut Vec<H>, rd: i32, key: impl Fn(&H) -> (i32, i32, i32), qlen: impl Fn(i32) -> i32) {
    fn pass<H>(v: &mut Vec<H>, key: &impl Fn(&H) -> (i32, i32, i32), window: impl Fn(i32, i32, i32) -> (i32, i32, i32)) {
        let mut dead = vec![false; v.len()];
        for i in 0..v.len().saturating_sub(1) {
            if dead[i] {
                continue;
            }
            let (ctx, off, end) = key(&v[i]);
            let (target, o, e) = window(ctx, off, end);
            for j in i + 1..v.len() {
                let (c, jo, je) = key(&v[j]);
                if !dead[j] && c == target && jo >= o && je <= e {
                    dead[j] = true;
                }
            }
        }
        let mut k = 0;
        v.retain(|_| {
            k += 1;
            !dead[k - 1]
        });
    }
    if v.is_empty() {
        return;
    }
    pass(v, &key, |c, off, end| (c, (off - rd).max(0), end + rd));
    // query.frame > 0 (even context) → context + 1, else context - 1
    pass(v, &key, |c, off, end| {
        let ql = qlen(c);
        (c ^ 1, ql - (end + rd), ql - (off - rd))
    });
}

/// `Blast_HSPGetQueryCoverage`
pub(crate) fn query_coverage(off: i32, end: i32, qlen: i32) -> f64 {
    if qlen <= 0 {
        return 0.0;
    }
    let pct = 100.0 * (end - off) as f64 / qlen as f64;
    if pct < 99.0 { pct + 0.5 } else { pct }
}

/// Drops, as soon as a list is traced, the HSPs that [`filter_list`]'s
/// `-max_hsps` truncation can never keep (memory: long queries on a
/// repetitive genome trace thousands of HSPs per list, each with its edit
/// script, and the batch holds its lists until its end). The truncation
/// keeps the first `m` of the list in its stored order: the traced order,
/// or, once the query's hit-list heap fills ([`HitHeap::update`]), its
/// stable e-value sort. Both first-`m` sets are kept, in traced order, so
/// either order's first `m` is the same, as are the list's best e-value
/// and first HSP (the heap's keys). Not with culling or the best-hit
/// pipe, which read whole lists before the truncation.
pub(crate) fn trim_for_max_hsps<H: ListHsp>(v: &mut Vec<H>, o: &CoreOptions) {
    let m = o.max_hsps_per_subject;
    if m <= 0 || o.culling.is_some() || o.best_hit.is_some() || v.len() <= m as usize {
        return;
    }
    let m = m as usize;
    // the stable sort `sort_by_evalue` gives (sorted input: unchanged)
    let mut idx: Vec<usize> = (0..v.len()).collect();
    idx.sort_by(|&a, &b| cmp_hsp_evalue(&v[a], &v[b]));
    let mut keep = vec![false; v.len()];
    keep[..m].fill(true);
    for &i in &idx[..m] {
        keep[i] = true;
    }
    let mut k = 0;
    v.retain(|_| {
        k += 1;
        keep[k - 1]
    });
}

/// `s_FilterBlastResults` on one hit list: `Blast_TrimHSPListByMaxHsps`,
/// `Blast_HSPListReapByQueryCoverage` (the only step that refreshes the
/// list's best e-value), `Blast_HSPListSubjectBestHit`. An emptied list is
/// dropped by the caller (`Blast_HitListPurgeNullHSPLists`).
pub(crate) fn filter_list<H: ListHsp>(l: &mut List<H>, o: &CoreOptions, qlen: impl Fn(i32) -> i32) {
    if o.max_hsps_per_subject > 0 {
        l.hsps.truncate(o.max_hsps_per_subject as usize);
    }
    if o.query_cov_hsp_perc > 0.0 {
        let n = l.hsps.len();
        l.hsps.retain(|h| {
            let c = h.coords();
            !(query_coverage(c.q_off, c.q_end, qlen(c.context)) < o.query_cov_hsp_perc)
        });
        if l.hsps.len() != n {
            l.best_evalue = best_evalue(&l.hsps);
        }
    }
    if let Some(rd) = o.subject_besthit {
        subject_besthit(&mut l.hsps, rd as i32, |h| {
            let c = h.coords();
            (c.context, c.q_off, c.q_end)
        }, qlen);
    }
}


#[cfg(test)]
mod tests {
    use super::*;
    use crate::cli::frontend::{task_defaults, Task};

    #[test]
    fn max_hsps_trim_keeps_what_the_truncation_keeps() {
        // lists into a query's hit-list heap with and without the trim,
        // then the end of the traceback (filter, sort, per-list sort): the
        // same lists, HSPs and order; ties in e-value and score, traced
        // orders that are not e-value orders, heaps that fill and that never do
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n.max(1)
        };
        for it in 0..3000 {
            let mut o = task_defaults(Task::Megablast);
            o.max_hsps_per_subject = 1 + rnd(4) as i32;
            if it % 7 == 0 {
                o.query_cov_hsp_perc = 30.0;
            }
            let max = 1 + rnd(4) as usize;
            let (mut a, mut b) = (HitHeap::<TbHsp>::new(max), HitHeap::<TbHsp>::new(max));
            for oid in 0..1 + rnd(9) as u32 {
                let hsps: Vec<TbHsp> = (0..1 + rnd(12))
                    .map(|k| {
                        let score = 20 + rnd(6) as i32;
                        let mut h = TbHsp::from_prelim(&Hsp { context: rnd(2) as i32, score, q_off: rnd(50) as i32,
                                                              q_end: 60 + rnd(40) as i32, s_off: k as i32, s_end: 90,
                                                              q_gapped_start: 0, s_gapped_start: 0 });
                        h.evalue = if rnd(4) == 0 { 1e-200 } else { (40 - score) as f64 * 1e-5 * (1 + rnd(2)) as f64 };
                        h
                    })
                    .collect();
                let mut t = hsps.clone();
                trim_for_max_hsps(&mut t, &o);
                assert!(t.len() <= 2 * o.max_hsps_per_subject as usize);
                a.update(oid, hsps);
                b.update(oid, t);
            }
            let fin = |h: HitHeap<TbHsp>| {
                let mut lists = h.lists;
                for l in lists.iter_mut() {
                    filter_list(l, &o, |_| 100);
                }
                lists.retain(|l| !l.hsps.is_empty());
                lists.sort_by(cmp_lists);
                lists
                    .into_iter()
                    .map(|mut l| {
                        sort_by_evalue(&mut l.hsps);
                        (l.oid, l.hsps)
                    })
                    .collect::<Vec<_>>()
            };
            assert_eq!(fin(a), fin(b), "iteration {it}");
        }
    }
}
