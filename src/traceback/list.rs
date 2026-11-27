//! Traceback of one (query, subject) HSP list, following
//! `Blast_TracebackFromHSPList` and `s_HSPListPostTracebackUpdate`. Lists can
//! run one at a time or many together in SIMD waves.

#![allow(unused_imports)]
use super::*;

use crate::seq::cmath::c_int;
use crate::seq::packed::Subj;

/// RMBlast's complexity-adjusted score from blast_traceback.c. Adds the
/// log-probability of the aligned query composition under the matrix
/// frequencies, over substitution columns, divided by the matrix lambda.
pub(crate) fn complexity_adjust(score: i32, a: &Aligned, q: &impl Fn(i32) -> u8, lambda: f64, freqs: &[f64; 16]) -> i32 {
    let mut counts = [0i32; 32];
    let mut qi = 0;
    for &(op, num) in &a.edit {
        if op == OP_SUB {
            for _ in 0..num {
                counts[q(a.q_start + qi) as usize] += 1;
                qi += 1;
            }
        } else if op == OP_INS {
            qi += num;
        }
    }
    let (mut t_factor, mut t_sum, mut t_counts) = (0.0f64, 0.0f64, 0i32);
    for r in 0..16 {
        if counts[r] != 0 && freqs[r] > 0.0 && freqs[r].ln() != 0.0 {
            let c = counts[r] as f64;
            t_factor += c * c.ln();
            t_sum += c * freqs[r].ln();
            t_counts += counts[r];
        }
    }
    t_factor -= t_counts as f64 * (t_counts as f64).ln();
    t_sum -= t_factor;
    let mut adj = score as f64 + t_sum / lambda + 0.999;
    if adj < 0.0 {
        adj = 0.0;
    }
    c_int(adj)
}

/// `Blast_HSPGetNumIdentities`. Returns identities and the alignment length
/// including gap columns.
pub(crate) fn identities_len(h: &TbHsp, q: &impl Fn(i32) -> u8, s: &impl Fn(i32) -> u8) -> (i32, i32) {
    let len: i32 = h.edit.as_deref().unwrap_or(&[]).iter().map(|e| e.1).sum();
    (identities_raw(h, q, s), len)
}

pub(crate) fn identities_raw(h: &TbHsp, q: &impl Fn(i32) -> u8, s: &impl Fn(i32) -> u8) -> i32 {
    let (mut qi, mut si, mut n) = (h.q_off, h.s_off, 0);
    for &(op, num) in h.edit.as_deref().unwrap_or(&[]) {
        match op {
            OP_SUB => {
                for _ in 0..num {
                    n += (q(qi) == s(si)) as i32;
                    qi += 1;
                    si += 1;
                }
            }
            OP_DEL => si += num,
            OP_INS => qi += num,
            _ => {
                si += num;
                qi += num;
            }
        }
    }
    n
}

/// `s_CutOffGapEditScript`. Cuts the alignment where it first reaches
/// (q_cut, s_cut) and keeps the part after it if `cut_begin`, else the part
/// before. Does nothing if that point is never reached.
pub(crate) fn cut_edit_script(h: &mut TbHsp, q_cut: i32, s_cut: i32, cut_begin: bool) {
    let esp = h.edit.as_mut().expect("traced HSP has an edit script");
    let (q_cut, s_cut) = (q_cut - h.q_off, s_cut - h.s_off);
    let (mut qid, mut sid, mut opid) = (0, 0, 0);
    let mut found = false;
    let mut index = 0;
    while index < esp.len() {
        opid = 0;
        while opid < esp[index].1 {
            match esp[index].0 {
                OP_SUB => {
                    qid += 1;
                    sid += 1;
                    opid += 1;
                }
                OP_DEL => {
                    sid += esp[index].1;
                    opid += esp[index].1;
                }
                OP_INS => {
                    qid += esp[index].1;
                    opid += esp[index].1;
                }
                _ => {}
            }
            if qid >= q_cut && sid >= s_cut {
                found = true;
            }
            if found {
                break;
            }
        }
        if found {
            break;
        }
        index += 1;
    }
    if !found {
        return;
    }
    if cut_begin {
        let mut out: EditScript = Vec::new();
        if opid < esp[index].1 {
            out.push((esp[index].0, esp[index].1 - opid));
        }
        out.extend_from_slice(&esp[index + 1..]);
        *esp = out;
        h.q_off += qid;
        h.s_off += sid;
    } else {
        if opid < esp[index].1 {
            esp[index].1 = opid;
        }
        esp.truncate(index + 1);
        h.q_end = h.q_off + qid;
        h.s_end = h.s_off + sid;
    }
}

/// `Blast_HSPListPurgeHSPsWithCommonEndpoints` on a list with empty slots.
/// HSPs sharing a start, then an end, with an earlier one in sort order are
/// moved past the active part of the list. Without `purge` they are trimmed
/// to the part beyond the kept HSP, otherwise emptied. Returns the size of
/// the active part. With `purge` the empty slots are dropped.
pub(crate) fn purge_endpoints(list: &mut Vec<Option<TbHsp>>, purge: bool) -> usize {
    fn by<F: Fn(&TbHsp, &TbHsp) -> std::cmp::Ordering>(f: F) -> impl Fn(&Option<TbHsp>, &Option<TbHsp>) -> std::cmp::Ordering {
        move |a, b| match (a, b) {
            (Some(a), Some(b)) => f(a, b),
            (None, None) => std::cmp::Ordering::Equal,
            (None, _) => std::cmp::Ordering::Greater,
            (_, None) => std::cmp::Ordering::Less,
        }
    }
    let start_cmp = |a: &TbHsp, b: &TbHsp| {
        a.context.cmp(&b.context).then(a.q_off.cmp(&b.q_off)).then(a.s_off.cmp(&b.s_off))
            .then(b.score.cmp(&a.score)).then(b.q_end.cmp(&a.q_end)).then(b.s_end.cmp(&a.s_end))
    };
    let end_cmp = |a: &TbHsp, b: &TbHsp| {
        a.context.cmp(&b.context).then(a.q_end.cmp(&b.q_end)).then(a.s_end.cmp(&b.s_end))
            .then(b.score.cmp(&a.score)).then(b.q_off.cmp(&a.q_off)).then(b.s_off.cmp(&a.s_off))
    };
    let mut count = list.len();
    let mut moved: Vec<Option<TbHsp>> = Vec::new();
    for pass in 0..2 {
        if pass == 0 {
            list[..count].sort_by(by(start_cmp));
        } else {
            list[..count].sort_by(by(end_cmp));
        }
        // BLAST's loop (see purge_endpoints_ref) shifts the list once per
        // removal and puts each removed HSP at the new end of the active
        // part. Removed HSPs therefore end up after the kept ones in reverse
        // order of removal, ahead of those from an earlier pass. We do one
        // linear pass and place them the same way.
        moved.clear();
        let mut w = 0usize;
        for r in 0..count {
            let h = list[r].take();
            let same = match (w.checked_sub(1).and_then(|k| list[k].as_ref()), &h) {
                (Some(a), Some(b)) => a.context == b.context && if pass == 0 {
                    a.q_off == b.q_off && a.s_off == b.s_off
                } else {
                    a.q_end == b.q_end && a.s_end == b.s_end
                },
                _ => false,
            };
            if !same {
                list[w] = h;
                w += 1;
                continue;
            }
            let mut h = h.unwrap();
            let keep = list[w - 1].as_ref().unwrap();
            moved.push(if pass == 0 && !purge && h.q_end > keep.q_end {
                let (qc, sc) = (keep.q_end, keep.s_end);
                cut_edit_script(&mut h, qc, sc, true);
                Some(h)
            } else if pass == 1 && !purge && h.q_off < keep.q_off {
                let (qc, sc) = (keep.q_off, keep.s_off);
                cut_edit_script(&mut h, qc, sc, false);
                Some(h)
            } else {
                None
            });
        }
        for (k, m) in moved.drain(..).rev().enumerate() {
            list[w + k] = m;
        }
        count = w;
    }
    if purge {
        list.retain(|h| h.is_some());
    }
    count
}

/// BLAST's O(n^2) `Blast_HSPListPurgeHSPsWithCommonEndpoints` loop, as a
/// test reference for [`purge_endpoints`].
#[cfg(test)]
fn purge_endpoints_ref(list: &mut Vec<Option<TbHsp>>, purge: bool) -> usize {
    fn by<F: Fn(&TbHsp, &TbHsp) -> std::cmp::Ordering>(f: F) -> impl Fn(&Option<TbHsp>, &Option<TbHsp>) -> std::cmp::Ordering {
        move |a, b| match (a, b) {
            (Some(a), Some(b)) => f(a, b),
            (None, None) => std::cmp::Ordering::Equal,
            (None, _) => std::cmp::Ordering::Greater,
            (_, None) => std::cmp::Ordering::Less,
        }
    }
    let start_cmp = |a: &TbHsp, b: &TbHsp| {
        a.context.cmp(&b.context).then(a.q_off.cmp(&b.q_off)).then(a.s_off.cmp(&b.s_off))
            .then(b.score.cmp(&a.score)).then(b.q_end.cmp(&a.q_end)).then(b.s_end.cmp(&a.s_end))
    };
    let end_cmp = |a: &TbHsp, b: &TbHsp| {
        a.context.cmp(&b.context).then(a.q_end.cmp(&b.q_end)).then(a.s_end.cmp(&b.s_end))
            .then(b.score.cmp(&a.score)).then(b.q_off.cmp(&a.q_off)).then(b.s_off.cmp(&a.s_off))
    };
    let mut count = list.len();
    for pass in 0..2 {
        if pass == 0 {
            list[..count].sort_by(by(start_cmp));
        } else {
            list[..count].sort_by(by(end_cmp));
        }
        let mut i = 0;
        while i < count {
            while i + 1 < count {
                let same = match (&list[i], &list[i + 1]) {
                    (Some(a), Some(b)) => a.context == b.context && if pass == 0 {
                        a.q_off == b.q_off && a.s_off == b.s_off
                    } else {
                        a.q_end == b.q_end && a.s_end == b.s_end
                    },
                    _ => false,
                };
                if !same {
                    break;
                }
                count -= 1;
                let mut h = list[i + 1].take().unwrap();
                let keep = list[i].as_ref().unwrap();
                let moved = if pass == 0 && !purge && h.q_end > keep.q_end {
                    let (qc, sc) = (keep.q_end, keep.s_end);
                    cut_edit_script(&mut h, qc, sc, true);
                    Some(h)
                } else if pass == 1 && !purge && h.q_off < keep.q_off {
                    let (qc, sc) = (keep.q_off, keep.s_off);
                    cut_edit_script(&mut h, qc, sc, false);
                    Some(h)
                } else {
                    None
                };
                for k in i + 1..count {
                    list[k] = list[k + 1].take();
                }
                list[count] = moved;
            }
            i += 1;
        }
    }
    if purge {
        list.retain(|h| h.is_some());
    }
    count
}

/// `Blast_HSPReevaluateWithAmbiguitiesGapped`. Rescores the alignment with
/// the real ambiguity codes and keeps its best-scoring part, restarting where
/// the running sum drops below 0 unless the cutoff was already reached. That
/// part is then extended over exact A/C/G/T matches at both ends. Returns
/// true if the HSP falls below the cutoff and should be deleted.
pub(crate) fn reevaluate_with_ambiguities(h: &mut TbHsp, q: &impl Fn(i32) -> u8, q_len: i32, s: &impl Fn(i32) -> u8, s_len: i32,
                               p: &TbParams) -> bool {
    let cutoff = p.cutoff[h.context as usize];
    let Some(esp) = h.edit.as_mut() else { return true };
    // Greedy 0/0 gaps are non-affine. Use the real gap extension cost and
    // double all scores when it is not an integer.
    let (go, ge, factor) = if p.gap_open == 0 && p.gap_extend == 0 {
        let factor = if p.reward % 2 == 1 { 2 } else { 1 };
        let penalty = p.greedy.map_or(0, |g| g.penalty);
        (0, (p.reward - 2 * penalty) * factor / 2, factor)
    } else {
        (p.gap_open, p.gap_extend, 1)
    };
    let (mut sum, mut score) = (0i32, 0i32);
    let (mut qi, mut si) = (h.q_off, h.s_off);
    let (mut best_qs, mut best_ss, mut best_qe, mut best_se) = (qi, si, qi, si);
    let (mut cur_qs, mut cur_ss) = (qi, si);
    let (mut best_start, mut best_end, mut cur_start) = (0usize, 0usize, 0usize);
    let mut best_end_num: i32 = -1;
    let mut index = 0;
    while index < esp.len() {
        let mut op_index = 0;
        while op_index < esp[index].1 {
            match esp[index].0 {
                OP_SUB => {
                    sum += factor * p.m[(q(qi) & 0x0F) as usize][s(si) as usize];
                    qi += 1;
                    si += 1;
                    op_index += 1;
                }
                OP_DEL => {
                    sum -= go + ge * esp[index].1;
                    si += esp[index].1;
                    op_index += esp[index].1;
                }
                OP_INS => {
                    sum -= go + ge * esp[index].1;
                    qi += esp[index].1;
                    op_index += esp[index].1;
                }
                _ => {}
            }
            if sum < 0 {
                if op_index < esp[index].1 {
                    esp[index].1 -= op_index;
                    cur_start = index;
                    op_index = 0;
                } else {
                    cur_start = index + 1;
                }
                sum = 0;
                cur_qs = qi;
                cur_ss = si;
                if score < cutoff {
                    best_qs = qi;
                    best_ss = si;
                    score = 0;
                    best_start = cur_start;
                    best_end = cur_start;
                }
            } else if sum > score {
                score = sum;
                best_qs = cur_qs;
                best_ss = cur_ss;
                best_qe = qi;
                best_se = si;
                best_start = cur_start;
                best_end = index;
                best_end_num = op_index;
            }
        }
        index += 1;
    }
    score /= factor;
    if best_start < esp.len() && best_end < esp.len() {
        let (mut qp, mut sp, mut ext) = (best_qs, best_ss, 0);
        while qp > 0 && sp > 0 && {
            qp -= 1;
            sp -= 1;
            q(qp) == s(sp)
        } && q(qp) < 4
        {
            ext += 1;
        }
        best_qs -= ext;
        best_ss -= ext;
        esp[best_start].1 += ext;
        if best_end == best_start {
            best_end_num += ext;
        }
        score += ext * p.reward;
        let (mut qp, mut sp, mut ext) = (best_qe, best_se, 0);
        while qp < q_len && sp < s_len && q(qp) < 4 && {
            let eq = q(qp) == s(sp);
            qp += 1;
            sp += 1;
            eq
        } {
            ext += 1;
        }
        best_qe += ext;
        best_se += ext;
        esp[best_end].1 += ext;
        best_end_num += ext;
        score += ext * p.reward;
    }
    // s_UpdateReevaluatedHSP
    h.score = score;
    if score < cutoff {
        return true;
    }
    h.q_off = best_qs;
    h.q_end = best_qe;
    h.s_off = best_ss;
    h.s_end = best_se;
    if best_end != esp.len() - 1 || best_start > 0 {
        *esp = esp[best_start..=best_end].to_vec();
    }
    let last = esp.len() - 1;
    esp[last].1 = best_end_num;
    false
}

/// An HSP ready for its traceback DP, with its adjusted gapped start and the
/// subject range the DP sees.
#[derive(Clone, Debug)]
pub(crate) struct Planned {
    h: TbHsp,
    q_start: i32,
    s_start: i32,
    /// The DP sees `s_len` subject letters starting at `shift`.
    s_len: i32,
    shift: i32,
    /// Subject window containing the HSP's reads ([`Subj::win`]).
    win: usize,
}

/// Finds each HSP's start for `traceback_list`, or `None` if it has none and
/// is dropped. The start depends only on the HSP, so all DPs can run before
/// the list is replayed in order.
pub(crate) fn plan(q: &Query, sbj: Subj, list: &[Hsp], m: &[[i32; 16]; 16]) -> Vec<Option<Planned>> {
    let s_len = sbj.s_len;
    list.iter()
        .map(|hp| {
            let win = sbj.win_at(hp.s_off + 1);
            let v = sbj.win(win);
            let sub = |k: i32| v.sb(k + 1);
            let mut h = TbHsp::from_prelim(hp);
            let (cs, clen) = (q.contexts[h.context as usize].start as i32, q.contexts[h.context as usize].len as i32);
            let coder = q.coder((cs + 1 + h.q_off) as usize);
            let qc = |k: i32| coder.get((cs + 1 + k) as usize);
            if h.q_gs == 0 && h.s_gs == 0 {
                // No start from the preliminary stage, so use BLAST's generic
                // ungapped start finder. HSPs without one are dropped.
                (h.q_gs, h.s_gs) = offsets_for_gapped(m, &qc, &sub, &h)?;
            } else {
                (h.q_gs, h.s_gs) = start_for_gapped(&qc, &sub, h.q_off, h.q_end, h.s_off, h.s_end, h.q_gs, h.s_gs);
            }
            let q_start = h.q_gs;
            let (s_start, s_len_adj, shift) = adjust_subject_range(h.s_gs, s_len, q_start, clen);
            h.s_gs = s_start;
            Some(Planned { h, q_start, s_start, s_len: s_len_adj, shift, win })
        })
        .collect()
}

/// `Blast_TracebackFromHSPList` and `s_HSPListPostTracebackUpdate` for one
/// score-sorted HSP list, one scalar alignment at a time. This is the
/// reference for [`traceback_waves`]. `sb` is the blastna subject with
/// sentinels. `nomask` is the unmasked query used for identities under hard
/// masking. Returns the final list and every attempt in order.
pub fn traceback_list(p: &TbParams, q: &Query, nomask: Option<&[u8]>, sb: &[u8], list: &[Hsp])
                      -> (Vec<TbHsp>, Vec<TbTry>) {
    let sb = Subj::whole(sb);
    let mut r = TbReplay::new(p, q, sb.s_len, list, plan(q, sb, list, &p.m));
    while let Some((index, pl)) = r.next(p, q) {
        let a = align_scalar(p, q, sb, &pl);
        r.record(p, q, nomask, sb, index, pl, a);
    }
    r.finish(p, q, nomask, sb)
}

/// Scalar traceback alignment of one planned HSP, using `ALIGN_EX` or the
/// greedy aligner.
pub(crate) fn align_scalar(p: &TbParams, q: &Query, sbj: Subj, pl: &Planned) -> Aligned {
    crate::kstats::timed(crate::kstats::C::TbAlignNs, || align_scalar_in(p, q, sbj, pl))
}

fn align_scalar_in(p: &TbParams, q: &Query, sbj: Subj, pl: &Planned) -> Aligned {
    let (cs, clen) = (q.contexts[pl.h.context as usize].start as i32, q.contexts[pl.h.context as usize].len as i32);
    let v = sbj.win(pl.win);
    // sb index shift + k + 1 is v.buf[k + off].
    let off = pl.shift + 1 - v.lo;
    if let Some(g) = &p.greedy {
        let ctx = &q.buf[(cs + 1) as usize..(cs + 1 + clen) as usize];
        let win = &v.buf[off as usize..(off + pl.s_len) as usize];
        let a = crate::extend::gapped::greedy::greedy_traceback(ctx, win, g, p.x_dropoff, pl.q_start, pl.s_start);
        if crate::kstats::ON {
            use crate::kstats::{bump, timed, C};
            let s = timed(C::TbScoreOnlyNs, || {
                crate::extend::gapped::greedy::greedy_traceback_score(ctx, win, g, p.x_dropoff, pl.q_start, pl.s_start)
            });
            bump(C::TbScoreOnlyDiffers, u64::from(s != (a.score, a.q_start, a.q_stop, a.s_start, a.s_stop)));
        }
        return a;
    }
    let coder = q.coder((cs + 1 + pl.h.q_off) as usize);
    let qc = |k: i32| coder.get((cs + 1 + k) as usize);
    let sadj = |k: i32| v.buf[(k + off) as usize];
    gapped_alignment(&p.m, &qc, clen, &sadj, pl.s_len, pl.q_start, pl.s_start, p.gap_open, p.gap_extend,
                     p.x_dropoff)
}

/// Counters: rounds, rounds on lanes, alignments on lanes, scalar alignments.
pub static TB_WAVE_COUNTS: [std::sync::atomic::AtomicU64; 4] = [const { std::sync::atomic::AtomicU64::new(0) }; 4];

/// [`traceback_list`] for many (subject, list) jobs at once, in waves. Each
/// round takes the next HSP to align from every list, skipping contained ones
/// first so no DP runs that BLAST would skip, then runs those DPs together.
/// A round that fills at least one SIMD register runs in lanes, otherwise
/// (and for greedy traceback) on the scalar code. Both give the same result.
///
/// Each list is finished, and `done` applied to it, as soon as its last
/// alignment is recorded, so its memory is freed while other lists are still
/// running.
pub fn traceback_waves(eng: &mut Engine, p: &TbParams, q: &Query, nomask: Option<&[u8]>, jobs: &[(Subj, &[Hsp])],
                       done: &dyn Fn(&mut Vec<TbHsp>)) -> Vec<(Vec<TbHsp>, Vec<TbTry>)> {
    use std::sync::atomic::Ordering::Relaxed;
    let gp = GappedParams::new(&p.m, p.gap_open, p.gap_extend, p.x_dropoff, 0, 0);
    let lanes = if p.greedy.is_some() { 1 } else { crate::extend::gapped::lanes::lane_count(&gp) };
    let mut reps: Vec<Option<TbReplay>> =
        jobs.iter().map(|(sb, list)| Some(TbReplay::new(p, q, sb.s_len, list, plan(q, *sb, list, &p.m)))).collect();
    let mut out: Vec<Option<(Vec<TbHsp>, Vec<TbTry>)>> = (0..jobs.len()).map(|_| None).collect();
    // Finish a list with nothing left to align and free its state.
    let finish = |k: usize, reps: &mut [Option<TbReplay>], out: &mut [Option<(Vec<TbHsp>, Vec<TbTry>)>]| {
        let r = reps[k].take().expect("a list finished once");
        let (mut hsps, tries) = r.finish(p, q, nomask, jobs[k].0);
        done(&mut hsps);
        out[k] = Some((hsps, tries));
    };
    // (job, HSP index, plan), at most one entry per list.
    let mut pending: Vec<(usize, usize, Planned)> = Vec::with_capacity(jobs.len());
    for k in 0..reps.len() {
        match reps[k].as_mut().unwrap().next(p, q) {
            Some((i, pl)) => pending.push((k, i, pl)),
            None => finish(k, &mut reps, &mut out),
        }
    }
    let mut tasks: Vec<DpTask> = Vec::new();
    let mut at: Vec<(usize, bool)> = Vec::new();
    let mut aligned: Vec<Aligned> = Vec::with_capacity(jobs.len());
    let mut c = [0u64; 4];
    let mut next = Vec::with_capacity(jobs.len());
    // Reuse the engine's buffers for results and edit scripts.
    let (mut wout, mut wedits) = (std::mem::take(&mut eng.tb_out), std::mem::take(&mut eng.tb_edits));
    let mut most = 0usize;
    while !pending.is_empty() {
        c[0] += 1;
        aligned.clear();
        tasks.clear();
        at.clear();
        if lanes > 1 {
            for (k, _, pl) in &pending {
                let cx = &q.contexts[pl.h.context as usize];
                // The DP reads sb indices shift ..= shift + s_len + 1 through a
                // raw pointer, so they must lie in the HSP's window.
                let v = jobs[*k].0.win(pl.win);
                assert!(v.covers(pl.shift, pl.shift + pl.s_len + 2), "traceback DP range outside its subject window");
                let (l, r) = tb_tasks(q, cx.start, cx.len as i32, v.buf, pl.shift - v.lo, pl.s_len, pl.q_start,
                                      pl.s_start, p.x_dropoff);
                at.push((tasks.len(), r.is_some()));
                tasks.push(l);
                tasks.extend(r);
            }
        }
        if lanes > 1 && tasks.len() >= lanes {
            c[1] += 1;
            c[2] += pending.len() as u64;
            most = most.max(tasks.len());
            wout.clear();
            wout.resize(tasks.len(), (0, 0, 0));
            wedits.clear();
            wedits.resize(tasks.len(), Prelim::default());
            let (out, edits) = (&mut wout, &mut wedits);
            // SAFETY: the tasks read the query and the jobs' subjects, which outlive this call.
            crate::extend::gapped::lanes::run_tb(eng, &gp, &tasks, out, edits,
                                       &mut |tk, ed| unsafe { align_ex_task(p, tk, ed.expect("traceback edit")) });
            let res = |k: usize| (out[k].0, out[k].2, out[k].1);
            for ((_, _, pl), &(k, right)) in pending.iter().zip(&at) {
                let rev = std::mem::take(&mut edits[k]);
                let r = right.then(|| (res(k + 1), std::mem::take(&mut edits[k + 1])));
                aligned.push(join(res(k), rev, r, pl.q_start, pl.s_start, p.gap_open, p.gap_extend));
            }
        } else {
            c[3] += pending.len() as u64;
            for (k, _, pl) in &pending {
                aligned.push(align_scalar(p, q, jobs[*k].0, pl));
            }
        }
        for ((k, i, pl), a) in pending.drain(..).zip(aligned.drain(..)) {
            let r = reps[k].as_mut().unwrap();
            r.record(p, q, nomask, jobs[k].0, i, pl, a);
            match r.next(p, q) {
                Some((i2, pl2)) => next.push((k, i2, pl2)),
                None => finish(k, &mut reps, &mut out),
            }
        }
        std::mem::swap(&mut pending, &mut next);
    }
    // Keep the buffers for the next call unless they grew far too large.
    if wout.capacity() <= 4 * most + (1 << 16) {
        wedits.clear();
        (eng.tb_out, eng.tb_edits) = (wout, wedits);
    }
    for (x, v) in TB_WAVE_COUNTS.iter().zip(c) {
        x.fetch_add(v, Relaxed);
    }
    out.into_iter().map(|x| x.expect("every list finished")).collect()
}

/// The loop of `Blast_TracebackFromHSPList` over one list, made resumable.
/// `next` skips HSPs contained in one already traced, or without a start,
/// and returns the next to align. `record` takes its alignment. Lists are
/// independent, so callers can interleave them.
pub(crate) struct TbReplay {
    tree: Tree,
    /// First q_off of the tree's frame.
    base: i32,
    hsps: Vec<Option<TbHsp>>,
    mirror: Vec<Hsp>,
    tries: Vec<TbTry>,
    plans: Vec<Option<Planned>>,
    at: usize,
    /// List address, used as a key for kstats list statistics.
    key: usize,
}

impl TbReplay {
    fn new(p: &TbParams, q: &Query, s_len: i32, list: &[Hsp], plans: Vec<Option<Planned>>) -> Self {
        let (base, qlen) = tree_frame(p, q, list.first().map_or(0, |h| h.context as usize));
        if crate::kstats::ON {
            use crate::kstats::{bump, hist, C, H};
            bump(C::TbLists, 1);
            bump(C::TbHspsIn, list.len() as u64);
            hist(H::TbListLen, list.len() as u64);
            let mut seen = std::collections::HashSet::new();
            let dups = plans.iter().flatten()
                .filter(|pl| !seen.insert((pl.h.context, pl.q_start, pl.s_start, pl.shift, pl.s_len, pl.win)))
                .count();
            bump(C::TbDupStarts, dups as u64);
        }
        TbReplay {
            tree: Tree::new(qlen + 1, s_len + 1),
            base,
            hsps: list.iter().map(|h| Some(TbHsp::from_prelim(h))).collect(),
            mirror: list.to_vec(),
            tries: Vec::new(),
            plans,
            at: 0,
            key: list.as_ptr() as usize,
        }
    }

    fn next(&mut self, p: &TbParams, q: &Query) -> Option<(usize, Planned)> {
        while self.at < self.hsps.len() {
            let index = self.at;
            self.at += 1;
            let h0 = self.hsps[index].take().unwrap();
            let cs = q.contexts[h0.context as usize].start as i32;
            if self.tree.contains(&self.mirror, &h0.coords(), cs - self.base, p.min_diag_separation) {
                crate::kstats::bump(crate::kstats::C::TbContainedSkip, 1);
                if p.tries {
                    self.tries.push(TbTry { index: index as i32, done: None });
                }
                continue;
            }
            if let Some(pl) = self.plans[index].take() {
                return Some((index, pl));
            }
        }
        None
    }

    #[allow(clippy::too_many_arguments)]
    fn record(&mut self, p: &TbParams, q: &Query, nomask: Option<&[u8]>, sbj: Subj, index: usize, pl: Planned,
              a: Aligned) {
        // s_HSPTest. min_hit_length is always 0 for blastn.
        crate::kstats::bump(crate::kstats::C::TbTraced, 1);
        let fails = |n: i32, len: i32| (n as f64) * 100.0 < (len as f64) * p.percent_identity;
        let Planned { mut h, q_start, s_start, shift, win, .. } = pl;
        let cs = q.contexts[h.context as usize].start as i32;
        let coder = q.coder((cs + 1 + h.q_off) as usize);
        let qc = |k: i32| coder.get((cs + 1 + k) as usize);
        let v = sbj.win(win);
        let off = shift + 1 - v.lo;
        let sadj = |k: i32| v.buf[(k + off) as usize];
        let raw = a.score;
        let mut score = raw;
        let mut kept = true;
        if let Some((lambda, freqs)) = &p.complexity {
            score = complexity_adjust(raw, &a, &qc, *lambda, freqs);
            kept = score >= p.cutoff[h.context as usize];
        }
        if p.tries {
            self.tries.push(TbTry { index: index as i32, done: Some(TbTryDone { kept, q_start, s_start, shift, raw,
                                                                                score, a: a.clone() }) });
        }
        if !kept {
            return;
        }
        h.score = score;
        (h.q_off, h.s_off, h.q_end, h.s_end) = (a.q_start, a.s_start, a.q_stop, a.s_stop);
        // The script stays with the HSP until the final prune, so drop any
        // spare capacity left by the DP and s_ReduceGaps.
        let mut edit = a.edit;
        if edit.capacity() > edit.len() {
            edit.shrink_to_fit();
        }
        h.edit = Some(edit);
        // Blast_HSPTest runs here only for DP traceback, not greedy.
        // Identities count against the unmasked query.
        if p.greedy.is_none() {
            let (n, len) = match nomask {
                Some(b) => identities_len(&h, &|k: i32| b[(cs + 1 + k) as usize], &sadj),
                None => identities_len(&h, &qc, &sadj),
            };
            h.num_ident = n;
            if fails(n, len) {
                return;
            }
        }
        // Blast_HSPAdjustSubjectOffset
        h.s_off += shift;
        h.s_end += shift;
        h.s_gs += shift;
        self.mirror[index] = h.coords();
        crate::kstats::bump(crate::kstats::C::TbKept, 1);
        self.tree.add(&self.mirror, index, cs - self.base);
        self.hsps[index] = Some(h);
    }

    /// `s_HSPListPostTracebackUpdate` and the rest of the list's traceback.
    fn finish(self, p: &TbParams, q: &Query, nomask: Option<&[u8]>, sbj: Subj) -> (Vec<TbHsp>, Vec<TbTry>) {
        crate::kstats::timed(crate::kstats::C::TbFinishNs, || self.finish_in(p, q, nomask, sbj))
    }

    fn finish_in(self, p: &TbParams, q: &Query, nomask: Option<&[u8]>, sbj: Subj) -> (Vec<TbHsp>, Vec<TbTry>) {
        use crate::kstats::{timed, C};
        let fails = |n: i32, len: i32| (n as f64) * 100.0 < (len as f64) * p.percent_identity;
        let s_len = sbj.s_len;
        let ctx = |h: &TbHsp| (q.contexts[h.context as usize].start as i32, q.contexts[h.context as usize].len as i32);
        let TbReplay { mut hsps, tries, key, .. } = self;
        let raws: Vec<i32> = if crate::kstats::ON { hsps.iter().flatten().map(|h| h.score).collect() } else { Vec::new() };
        let (base, qlen_all) = tree_frame(p, q, hsps.iter().flatten().next().map_or(0, |h| h.context as usize));
        hsps.retain(|h| h.is_some());
        // HSPs sharing an endpoint with a better one are trimmed to the part
        // beyond it, then rescored with the real letters.
        let mut extra_start = timed(C::TbPurgeNs, || purge_endpoints(&mut hsps, false));
        // Greedy alignment ignores ambiguities, so re-evaluate all HSPs.
        if p.greedy.is_some() {
            extra_start = 0;
        }
        for slot in hsps[extra_start..].iter_mut() {
            let Some(h) = slot.as_mut() else { continue };
            let (cs, clen) = ctx(h);
            let coder = q.coder((cs + 1 + h.q_off) as usize);
            let qc = |k: i32| coder.get((cs + 1 + k) as usize);
            let v = sbj.view(h.s_off + 1);
            let sub = |k: i32| v.sb(k + 1);
            let mut delete = timed(C::TbReevalNs, || reevaluate_with_ambiguities(h, &qc, clen, &sub, s_len, p));
            if !delete {
                // Blast_HSPTestIdentityAndLength on the unmasked query.
                let (n, len) = timed(C::TbIdentNs, || match nomask {
                    Some(b) => identities_len(h, &|k: i32| b[(cs + 1 + k) as usize], &sub),
                    None => identities_len(h, &qc, &sub),
                });
                h.num_ident = n;
                delete = fails(n, len);
            }
            if delete {
                *slot = None;
            }
        }
        hsps.retain(|h| h.is_some());
        timed(C::TbPurgeNs, || purge_endpoints(&mut hsps, true));
        let mut out: Vec<TbHsp> = hsps.into_iter().flatten().collect();
        out.sort_by(|a, b| crate::extend::gapped::cmp_score(&a.coords(), &b.coords()));
        // Drop HSPs contained in a better one.
        let mut tree = Tree::new(qlen_all + 1, s_len + 1);
        let mirror: Vec<Hsp> = out.iter().map(|h| h.coords()).collect();
        let mut keep = vec![true; out.len()];
        for i in 0..out.len() {
            let cs = ctx(&out[i]).0 - base;
            if tree.contains(&mirror, &mirror[i], cs, p.min_diag_separation) {
                keep[i] = false;
            } else {
                tree.add(&mirror, i, cs);
            }
        }
        let mut k = keep.iter();
        out.retain(|_| *k.next().unwrap());
        for h in out.iter_mut() {
            let c = h.context as usize;
            h.evalue = crate::scoring::params::evalue(p.karlin[c].as_ref(), h.score, p.eff_searchsp[c], p.round_down);
        }
        out.retain(|h| !(h.evalue > p.expect));
        if crate::kstats::ON {
            // Count traced HSPs whose raw score reaches the list's m-th best
            // final score (m = BLAST_RS_KS_M, default 5).
            let m: usize = std::env::var("BLAST_RS_KS_M").ok().and_then(|v| v.parse().ok()).unwrap_or(5);
            let t = if out.len() >= m { out[m - 1].score } else { i32::MIN };
            let needed = raws.iter().filter(|&&r| r >= t).count() as u64;
            crate::kstats::bump(C::TbNeeded, needed);
            crate::kstats::list_note(key, raws.len() as u64, needed);
        }
        for h in out.iter_mut() {
            h.bit_score = crate::scoring::params::bit_score(p.karlin[h.context as usize].as_ref(), h.score);
        }
        (out, tries)
    }
}


/// Frame for a list's containment trees. The query's own with `per_query`,
/// otherwise the whole setup's.
fn tree_frame(p: &TbParams, q: &Query, ctx: usize) -> (i32, i32) {
    if p.per_query && !q.contexts.is_empty() { q.query_frame(ctx) } else { (0, q.blast_len() as i32) }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The one-pass purge must match BLAST's loop exactly, including slots
    /// past the active part, on random lists with many shared endpoints.
    #[test]
    fn purge_endpoints_matches_literal() {
        let mut x: u64 = 0x9E37_79B9_7F4A_7C15;
        let mut next = move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n
        };
        for t in 0..20000 {
            let n = next(40) as usize;
            let span = 1 + next(12) as i32;
            let list: Vec<Option<TbHsp>> = (0..n)
                .map(|_| {
                    let q_off = next(span as u64) as i32;
                    let s_off = next(span as u64) as i32;
                    let len = 1 + next(30) as i32;
                    // All substitutions, sometimes with a gap.
                    let mut edit = vec![(OP_SUB, len)];
                    let (mut ql, mut sl) = (len, len);
                    if next(3) == 0 {
                        let g = 1 + next(3) as i32;
                        if next(2) == 0 {
                            edit.push((OP_INS, g));
                            ql += g;
                        } else {
                            edit.push((OP_DEL, g));
                            sl += g;
                        }
                        edit.push((OP_SUB, 2));
                        ql += 2;
                        sl += 2;
                    }
                    // Snap some ends to one value to create shared ends.
                    let (q_end, s_end) = if next(2) == 0 { (span + 30, span + 30) } else { (q_off + ql, s_off + sl) };
                    let edit = if q_end - q_off == ql && s_end - s_off == sl { edit } else {
                        vec![(OP_SUB, (q_end - q_off).min(s_end - s_off)),
                             if q_end - q_off > s_end - s_off { (OP_INS, q_end - q_off - (s_end - s_off)) }
                             else { (OP_DEL, s_end - s_off - (q_end - q_off)) }]
                    };
                    Some(TbHsp { context: next(2) as i32, score: next(20) as i32, q_off, q_end, s_off, s_end, q_gs: q_off,
                                 s_gs: s_off, num_ident: 0, edit: Some(edit), evalue: 0.0, bit_score: 0.0 })
                })
                .collect();
            for purge in [false, true] {
                let (mut a, mut b) = (list.clone(), list.clone());
                let (ca, cb) = (purge_endpoints(&mut a, purge), purge_endpoints_ref(&mut b, purge));
                assert_eq!(ca, cb, "count t {t} purge {purge}");
                assert_eq!(a, b, "list t {t} purge {purge}");
            }
        }
    }
}
