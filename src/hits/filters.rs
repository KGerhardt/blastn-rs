//! Result filters: `-subject_besthit`, `-qcov_hsp_perc`, `-max_hsps`
//! (`s_FilterBlastResults`).

#![allow(unused_imports)]
use super::*;
use std::cmp::Ordering;
use crate::extend::gapped::{self as gapped, Hsp};
use crate::traceback::TbHsp;
use crate::blastn::options::CoreOptions;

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

