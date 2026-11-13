//! One batch's traceback: the (subject, query) lists in BLAST's order (OID
//! ascending, queries descending), aligned in SIMD waves over groups of
//! lists, the second hit-list heap, the traceback pipes and filters, then
//! each query's final sort and prune.

#![allow(unused_imports)]
use super::*;

/// The traceback of one batch's preliminary lists (`global`, per query of
/// the batch; `idx`: those queries' record numbers).
#[allow(clippy::too_many_arguments)]
pub(crate) fn traceback_batch(r: &Resolved, run: &Run, tgt: &Target, setup: &QueryBatch, bp: &BatchParams,
                              global: Vec<Vec<List<PHsp>>>, idx: &[usize], obs: &mut impl Observer)
                              -> Result<Vec<QueryHits>, String> {
    let o = &r.core;
    let (matrix, user_matrix) = (run.matrix, &run.user_matrix);
    let mut results: Vec<QueryHits> = Vec::new();
    let nq = global.len();
    let q = &setup.query;
    // traceback in BLAST's order: OID ascending, then query descending
    let mut jobs: Vec<(u32, usize, Vec<PHsp>)> = Vec::new();
    for (qi, h) in global.into_iter().enumerate() {
        for l in h {
            jobs.push((l.oid, qi, l.hsps));
        }
    }
    jobs.sort_by(|a, b| a.0.cmp(&b.0).then(b.1.cmp(&a.1)));
    let tp = TbParams {
        m: matrix,
        gap_open: o.gap_open,
        gap_extend: o.gap_extend,
        x_dropoff: bp.gap_x_dropoff_final,
        cutoff: bp.hit_cutoff.clone(),
        min_diag_separation: o.min_diag_separation,
        // -complexity_adjust (task rmblastn): the matrix's lambda and
        // base frequencies
        complexity: if o.complexity_adjusted_scoring {
            user_matrix.as_ref().map(|(_, m)| (traceback::complexity_lambda(&m.m, &m.freqs), m.freqs))
        } else {
            None
        },
        reward: if user_matrix.is_some() { 0 } else { o.reward },
        expect: o.expect_value,
        karlin: bp.stats.karlin.clone(),
        eff_searchsp: bp.stats.eff_searchsp.clone(),
        round_down: bp.round_down,
        greedy: (o.tback_ext == GREEDY).then_some(GreedyScoring {
            reward: o.reward,
            penalty: o.penalty,
            gap_open: o.gap_open,
            gap_extend: o.gap_extend,
        }),
        percent_identity: o.percent_identity,
    };
    let mut fin: Vec<HitHeap<TbHsp>> = (0..nq).map(|_| HitHeap::new(o.hitlist_size.max(1) as usize)).collect();
    if !o.gapped_calculation {
        for (oid, qi, list) in jobs {
            // BLAST_ComputeTraceback without traceback: bit scores only
            let hsps: Vec<TbHsp> = list
                .into_iter()
                .map(|p| {
                    let mut t = TbHsp::from_prelim(&p.h);
                    t.num_ident = p.num_ident;
                    t.edit = Some(vec![(traceback::OP_SUB, p.h.q_end - p.h.q_off)]);
                    t.evalue = p.evalue;
                    t.bit_score = params::bit_score(bp.stats.karlin[p.h.context as usize].as_ref(), p.h.score);
                    t
                })
                .collect();
            fin[qi].update(oid, hsps);
        }
    } else {
        // the lists in groups (in BLAST's order), each group's
        // alignments in waves (traceback::traceback_waves), then each
        // list's result taken in order
        // groups are smaller with threads (about sixteen per thread), so the
        // pool has work to spread; their results are applied in order
        const TB_GROUP_BYTES: usize = 64 << 20;
        const TB_GROUP_LISTS: usize = 4096;
        let t = run.threads;
        let (max_bytes, max_lists) = if run.th.pool().is_some() {
            let n = jobs.len();
            ((TB_GROUP_BYTES / (4 * t)).max(1 << 20), (n / (16 * t)).clamp(4, TB_GROUP_LISTS))
        } else {
            (TB_GROUP_BYTES, TB_GROUP_LISTS)
        };
        // a group: its subjects (decoded by the worker that traces it, so
        // only the groups in flight hold subjects) and its lists
        struct Group {
            oids: Vec<u32>,
            lists: Vec<(usize, u32, usize, Vec<Hsp>)>,
        }
        // the subjects decoded only where the traceback can read
        // (decode_ranges.md §2.2: every read of an HSP's traceback lies in
        // [s_off - P, s_end + P), P = 2 * context length + MAX_TOTAL_GAPS + 2,
        // for subjects of at least MAX_SUBJECT_OFFSET; shorter ones whole)
        let check = std::env::var_os("BLAST_RS_WINDOW_CHECK").is_some();
        let decode = |g: &Group, si: usize, poison: bool| -> Vec<u8> {
            let oid = g.oids[si] as usize;
            let n = tgt.len(oid);
            if n < 90_000 {
                return tgt.blastna_search(oid);
            }
            let mut w: Vec<(usize, usize)> = Vec::new();
            for (k, _, _, l) in &g.lists {
                if *k != si {
                    continue;
                }
                for h in l {
                    let p = 2 * q.contexts[h.context as usize].len as i64 + 3000 + 2;
                    w.push(((h.s_off as i64 - p).max(0) as usize, (h.s_end as i64 + p).min(n as i64) as usize));
                }
            }
            w.sort_unstable();
            let mut merged: Vec<(usize, usize)> = Vec::new();
            for (a, b) in w {
                match merged.last_mut() {
                    Some(m) if a <= m.1 + 1024 => m.1 = m.1.max(b),
                    _ => merged.push((a, b)),
                }
            }
            tgt.blastna_search_windows(oid, &merged, poison)
        };
        let trace = |g: &Group, eng: &mut crate::extend::gapped::lanes::Engine| {
            let sbs: Vec<Vec<u8>> = (0..g.oids.len()).map(|si| decode(g, si, check)).collect();
            let refs: Vec<(&[u8], &[Hsp])> = g.lists.iter().map(|(si, _, _, l)| (&sbs[*si][..], &l[..])).collect();
            let r = traceback::traceback_waves(eng, &tp, q, setup.nomask.as_deref(), &refs);
            if check {
                // the same group traced on whole subjects must agree
                let whole: Vec<Vec<u8>> = g.oids.iter().map(|&oid| tgt.blastna_search(oid as usize)).collect();
                let wrefs: Vec<(&[u8], &[Hsp])> = g.lists.iter().map(|(si, _, _, l)| (&whole[*si][..], &l[..])).collect();
                let r2 = traceback::traceback_waves(eng, &tp, q, setup.nomask.as_deref(), &wrefs);
                assert!(r.iter().zip(&r2).all(|(a, b)| a.0 == b.0), "BLAST_RS_WINDOW_CHECK: windowed traceback differs");
            }
            r
        };
        // the groups, in BLAST's order
        let mut groups: Vec<Group> = Vec::new();
        let mut jobs = jobs.into_iter().peekable();
        while jobs.peek().is_some() {
            let mut g = Group { oids: Vec::new(), lists: Vec::new() };
            let mut bytes = 0usize;
            while bytes < max_bytes && g.lists.len() < max_lists {
                let Some((oid, qi, list)) = jobs.next() else { break };
                if g.oids.last() != Some(&oid) {
                    bytes += tgt.len(oid as usize) + 2;
                    g.oids.push(oid);
                }
                g.lists.push((g.oids.len() - 1, oid, qi, list.into_iter().map(|p| p.h).collect()));
            }
            groups.push(g);
        }
        let mut apply = |g: &Group, traced: Vec<(Vec<TbHsp>, Vec<TbTry>)>| {
            for ((_, oid, qi, _), (hsps, tries)) in g.lists.iter().zip(traced) {
                obs.traced(*oid, *qi as u32, &tries, &hsps);
                if !hsps.is_empty() {
                    fin[*qi].update(*oid, hsps);
                }
            }
        };
        // caller-first (no validation: a group's traceback is a pure
        // function of the group); applied in BLAST's order
        let mut sc = run.scratch();
        let st = crate::seq::sched::caller_first(run.th.pool(), run.th.helpers(), groups.len(), 4 * t, crate::seq::sched::Claim::Far,
                                     |k| trace(&groups[k], &mut run.scratch().lanes), |ks, traced| {
            match traced {
                Some(t) => apply(&groups[ks.start], t),
                None if ks.len() == 1 => {
                    let t = trace(&groups[ks.start], &mut sc.lanes);
                    apply(&groups[ks.start], t);
                }
                None => {
                    // a merged run: one group (full SIMD waves, as at one
                    // thread), results applied per group in order
                    let mut m = Group { oids: Vec::new(), lists: Vec::new() };
                    for g in &groups[ks.clone()] {
                        let base = m.oids.len();
                        m.oids.extend(&g.oids);
                        m.lists.extend(g.lists.iter().map(|(si, oid, qi, l)| (si + base, *oid, *qi, l.clone())));
                    }
                    let mut t = trace(&m, &mut sc.lanes).into_iter();
                    for g in &groups[ks] {
                        apply(g, t.by_ref().take(g.lists.len()).collect());
                    }
                }
            }
            Ok(())
        })?;
        crate::seq::sched::record(&st);
    }
    // the traceback pipes, s_FilterBlastResults, then the final sort,
    // prune, and each list by e-value
    let qlen = |c: i32| q.contexts[c as usize].len as i32;
    let traced = tback_pipe(o, r.warts_and_all, fin.into_iter().map(|h| h.lists).collect(), &qlen);
    for (qi, mut lists) in traced.into_iter().enumerate() {
        for l in lists.iter_mut() {
            filter_list(l, o, qlen);
        }
        lists.retain(|l| !l.hsps.is_empty());
        lists.sort_by(cmp_lists);
        lists.truncate(o.hitlist_size.max(1) as usize);
        let out: Vec<HitList> = lists
            .into_iter()
            .map(|mut l| {
                sort_by_evalue(&mut l.hsps);
                HitList { oid: l.oid, hsps: l.hsps }
            })
            .collect();
        if !out.is_empty() {
            results.push(QueryHits { record: idx[qi], lists: out });
        }
    }
    Ok(results)
}
