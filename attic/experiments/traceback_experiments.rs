// Moved out of the build (not compiled); see attic/README.md.

/// `traceback_list` for many lists at once: every planned DP (contained
/// HSPs' too, about 8% of them, which the replay then skips) runs in the
/// lane engine, then each list is replayed in order on the results.
pub fn traceback_lists(eng: &mut Engine, p: &TbParams, q: &Query, jobs: &[(&[u8], &[Hsp])])
                       -> Vec<(Vec<TbHsp>, Vec<TbTry>)> {
    let plans: Vec<Vec<Option<Planned>>> = jobs.iter().map(|(sb, list)| plan(q, sb, list, &p.m)).collect();
    let mut tasks = Vec::new();
    // per planned HSP: its left task and whether a right one follows
    let mut at: Vec<Vec<(usize, bool)>> = Vec::with_capacity(jobs.len());
    for ((sb, _), pls) in jobs.iter().zip(&plans) {
        at.push(pls.iter().map(|pl| {
            let Some(pl) = pl else { return (usize::MAX, false) };
            let c = &q.contexts[pl.h.context as usize];
            let (l, r) = tb_tasks(q, c.start, c.len as i32, sb, pl.shift, pl.s_len, pl.q_start, pl.s_start,
                                  p.x_dropoff);
            let k = tasks.len();
            tasks.push(l);
            tasks.extend(r);
            (k, r.is_some())
        }).collect());
    }
    let gp = GappedParams::new(&p.m, p.gap_open, p.gap_extend, p.x_dropoff, 0, 0);
    let mut out = vec![(0, 0, 0); tasks.len()];
    let mut edits = vec![Prelim::default(); tasks.len()];
    // SAFETY: the tasks read the query and the jobs' subjects, alive here
    crate::gapped_simd::run_tb(eng, &gp, &tasks, &mut out, &mut edits,
                               &mut |tk, ed| unsafe { align_ex_task(p, tk, ed.expect("traceback edit")) });
    let res = |k: usize| (out[k].0, out[k].2, out[k].1);
    jobs.iter().zip(plans).zip(&at).map(|(((sb, list), pls), ks)| {
        let mut ks = ks.iter();
        let mut edits_of = |k: usize| std::mem::take(&mut edits[k]);
        let mut done: Vec<Option<Aligned>> = Vec::with_capacity(list.len());
        for pl in &pls {
            let &(k, right) = ks.next().unwrap();
            done.push(pl.as_ref().map(|pl| {
                let rev = edits_of(k);
                let r = right.then(|| (res(k + 1), edits_of(k + 1)));
                join(res(k), rev, r, pl.q_start, pl.s_start, p.gap_open, p.gap_extend)
            }));
        }
        traceback_list_with(p, q, sb, list, pls, |i, _| done[i].take().unwrap())
    }).collect()
}

/// Experiment: `traceback_list` with the list split into groups whose
/// possible extents (`gapped::reach` with traceback's X-drop around each
/// preliminary HSP) don't overlap on the query, each traced on its own,
/// then merged into BLAST's final order (score order; HSPs of different
/// groups can only tie across strands, broken here by context). Should
/// equal `traceback_list`'s final list.
pub fn traceback_list_grouped(p: &TbParams, q: &Query, sb: &[u8], list: &[Hsp]) -> Vec<TbHsp> {
    let gp = crate::gapped::GappedParams::new(&p.m, p.gap_open, p.gap_extend, p.x_dropoff, 0, 0);
    let r = crate::gapped::reach(&gp, sb.len() - 2);
    let at = |h: &Hsp| q.contexts[h.context as usize].start as i64;
    let mut order: Vec<usize> = (0..list.len()).collect();
    order.sort_by_key(|&i| at(&list[i]) + list[i].q_off as i64);
    let mut group = vec![0usize; list.len()];
    let (mut g, mut hi) = (0usize, i64::MIN);
    for (k, &i) in order.iter().enumerate() {
        let (lo, top) = (at(&list[i]) + list[i].q_off as i64 - r, at(&list[i]) + list[i].q_end as i64 + r);
        if k > 0 && lo > hi {
            g += 1;
        }
        hi = if k == 0 || lo > hi { top } else { hi.max(top) };
        group[i] = g;
    }
    TB_GROUPS.fetch_add(g as u64 + 1, std::sync::atomic::Ordering::Relaxed);
    TB_SPLIT_LISTS.fetch_add((g > 0) as u64, std::sync::atomic::Ordering::Relaxed);
    let mut out = Vec::new();
    for gi in 0..=g {
        let sub: Vec<Hsp> = (0..list.len()).filter(|&i| group[i] == gi).map(|i| list[i]).collect();
        if !sub.is_empty() {
            out.extend(traceback_list(p, q, sb, &sub).0);
        }
    }
    out.sort_by(cmp_final);
    let ties = out.windows(2).filter(|w| crate::gapped::cmp_score(&w[0].coords(), &w[1].coords()).is_eq()).count();
    TB_TIES.fetch_add(ties as u64, std::sync::atomic::Ordering::Relaxed);
    out
}

/// The final score order of a (query, subject) list, for merging lists
/// traced in independent groups (HSPs of different groups can only tie
/// across strands; broken by context here).
pub fn cmp_final(a: &TbHsp, b: &TbHsp) -> std::cmp::Ordering {
    crate::gapped::cmp_score(&a.coords(), &b.coords()).then(a.context.cmp(&b.context))
}

/// `traceback_list`'s replay, the alignment of planned HSP `i` from
/// `align(i, plan)` (asked at most once per HSP).
fn traceback_list_with(p: &TbParams, q: &Query, sb: &[u8], list: &[Hsp], plans: Vec<Option<Planned>>,
                       align: impl FnMut(usize, &Planned) -> Aligned) -> (Vec<TbHsp>, Vec<TbTry>) {
    traceback_list_with_nomask(p, q, None, sb, list, plans, align)
}

/// Experiment counters: groups, lists split into more than one group, and
/// equal-comparing neighbours after the merge.
pub static TB_GROUPS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static TB_SPLIT_LISTS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static TB_TIES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

