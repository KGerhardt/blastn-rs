// Moved out of the build (not compiled); see attic/README.md.

/// The gapped stage for many subjects at once, with every initial HSP's DPs
/// run up front in SIMD lanes (`gapped_simd`); the tree logic then replays
/// per subject. About 1% of initial HSPs end up skipped by the tree, so
/// that much DP work is wasted. `subjects` pairs each subject's bases with
/// its initial HSPs (sorted here); results are in the same order.
pub fn run_subjects_simd(eng: &mut crate::gapped_simd::Engine, ws: &mut Workspace, gp: &GappedParams, q: &Query,
                         subjects: &mut [(&[u8], Vec<InitHsp>)]) -> Vec<(Vec<Try>, Vec<Hsp>)> {
    // every DP: (left task index, right task index or usize::MAX, ql, sl)
    let mut tasks = Vec::new();
    let mut slots = Vec::new();
    for (sb, inits) in subjects.iter_mut() {
        inits.sort_by(compare_init);
        for ih in inits.iter() {
            let st = start_of(q, ih, false);
            let (l, r, ql, sl) = DpTask::pair(gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score);
            let li = tasks.len();
            tasks.push(l);
            let ri = r.map_or(usize::MAX, |r| {
                tasks.push(r);
                tasks.len() - 1
            });
            slots.push((li, ri, ql, sl));
        }
    }
    let mut res = vec![(0, 0, 0); tasks.len()];
    crate::gapped_simd::run(eng, ws, gp, &tasks, &mut res);
    let mut out = Vec::with_capacity(subjects.len());
    let mut at = 0;
    for (sb, inits) in subjects.iter() {
        let slots = &slots[at..at + inits.len()];
        at += inits.len();
        out.push(replay(gp, q, sb.len(), inits, |index, st| {
            let (li, ri, ql, sl) = slots[index];
            let (left, qb, sbl) = res[li];
            let (right, q_stop, s_stop) = if ri == usize::MAX {
                (0, ql, sl)
            } else {
                let (r, qf, sf) = res[ri];
                (r, ql + qf, sl + sf)
            };
            ((left + right, ql - qb, q_stop, sl - sbl, s_stop), (st.q_off, st.s_off))
        }));
    }
    out
}

/// `run_subject` on the reference DP (`dyn_prog_ref`), for measurements.
pub fn run_subject_ref<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, sb: &[u8],
                                          inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    inits.sort_by(compare_init);
    replay(gp, q, sb.len(), inits, |_, st| {
        (dyn_prog_ref::<STATS>(ws, gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score),
         (st.q_off, st.s_off))
    })
}

/// Experiment: `run_subject` with the initial HSPs split into groups that
/// can't interact (their possible extents, `reach` around each ungapped
/// alignment, don't overlap on the query), each group replayed on its own
/// tree over the whole query range, and the results merged back into
/// BLAST's order. Should equal `run_subject` exactly.
pub fn run_subject_grouped(ws: &mut Workspace, gp: &GappedParams, q: &Query, sb: &[u8],
                           inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    inits.sort_by(compare_init);
    let members = groups(gp, sb.len(), inits);
    GROUPS.fetch_add(members.len() as u64, std::sync::atomic::Ordering::Relaxed);
    // (global init index, try, hsp)
    let mut tries: Vec<Try> = Vec::new();
    let mut kept: Vec<(i32, Hsp)> = Vec::new();
    for m in &members {
        let sub: Vec<InitHsp> = m.iter().map(|&i| inits[i]).collect();
        let (t, h) = replay(gp, q, sb.len(), &sub, |_, st| {
            (dyn_prog::<false>(ws, gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score),
             (st.q_off, st.s_off))
        });
        let mut hi = 0;
        for mut x in t {
            x.index = m[x.index as usize] as i32;
            if x.saved {
                kept.push((x.index, h[hi]));
                hi += 1;
            }
            tries.push(x);
        }
    }
    tries.sort_by_key(|t| t.index);
    kept.sort_by_key(|k| k.0);
    (tries, kept.into_iter().map(|k| k.1).collect())
}

/// Initial HSPs (sorted) split into groups whose possible extents don't
/// overlap on the query; each group's members in sorted order.
pub fn groups(gp: &GappedParams, s_len: usize, inits: &[InitHsp]) -> Vec<Vec<usize>> {
    let r = reach(gp, s_len);
    // components over query intervals (concatenated coordinates)
    let mut order: Vec<usize> = (0..inits.len()).collect();
    order.sort_by_key(|&i| inits[i].q_start);
    let mut group = vec![0usize; inits.len()];
    let (mut g, mut hi) = (0usize, i64::MIN);
    for (k, &i) in order.iter().enumerate() {
        let (lo, top) = (inits[i].q_start as i64 - r, (inits[i].q_start + inits[i].length) as i64 + r);
        if k > 0 && lo > hi {
            g += 1;
        }
        hi = if k == 0 || lo > hi { top } else { hi.max(top) };
        group[i] = g;
    }
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); if inits.is_empty() { 0 } else { g + 1 }];
    for i in 0..inits.len() {
        members[group[i]].push(i); // keeps sorted (BLAST) order within a group
    }
    members
}

/// Experiment counter: groups formed by `run_subject_grouped`.
pub static GROUPS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// How far (query positions) a gapped extension from a seed on a subject of
/// `s_len` bases can reach on either side: the subject's length, plus the
/// most query bases gaps can add, since a cell is only explored while its
/// score is within the X-drop of the best (each subject base can earn at
/// most the largest match score; each inserted query base costs at least
/// gap_extend).
pub fn reach(gp: &GappedParams, s_len: usize) -> i64 {
    let maxpos = gp.dp[..4].iter().flat_map(|r| r[..4].iter()).copied().max().unwrap_or(0).max(1) as i64;
    let ge = gp.gap_extend.max(1) as i64;
    let s = s_len as i64 + 1;
    s + (s * maxpos + gp.x_dropoff.max(gp.gap_open + gp.gap_extend) as i64) / ge + 8
}
