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
        const TB_GROUP_BYTES: usize = 64 << 20;
        const TB_GROUP_LISTS: usize = 4096;
        let mut tb_engine = crate::extend::gapped::lanes::Engine::default();
        let mut jobs = jobs.into_iter().peekable();
        while jobs.peek().is_some() {
            let mut sbs: Vec<(u32, Vec<u8>)> = Vec::new();
            let mut group: Vec<(usize, u32, usize, Vec<Hsp>)> = Vec::new();
            let mut bytes = 0usize;
            while bytes < TB_GROUP_BYTES && group.len() < TB_GROUP_LISTS {
                let Some((oid, qi, list)) = jobs.next() else { break };
                if sbs.last().is_none_or(|x| x.0 != oid) {
                    let b = tgt.blastna_search(oid as usize);
                    bytes += b.len();
                    sbs.push((oid, b));
                }
                group.push((sbs.len() - 1, oid, qi, list.into_iter().map(|p| p.h).collect()));
            }
            let refs: Vec<(&[u8], &[Hsp])> = group.iter().map(|(si, _, _, l)| (&sbs[*si].1[..], &l[..])).collect();
            let traced = traceback::traceback_waves(&mut tb_engine, &tp, q, setup.nomask.as_deref(), &refs);
            for ((_, oid, qi, _), (hsps, tries)) in group.iter().zip(traced) {
                obs.traced(*oid, *qi as u32, &tries, &hsps);
                if !hsps.is_empty() {
                    fin[*qi].update(*oid, hsps);
                }
            }
        }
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
