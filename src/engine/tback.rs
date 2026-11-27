//! Traceback for one batch. Lists are processed in BLAST's order (OID
//! ascending, then query descending) and aligned in SIMD waves over groups
//! of lists. The results go through the second hit-list heap, the
//! traceback filters, and each query's final sort and prune.

#![allow(unused_imports)]
use super::*;

/// Runs the traceback on a batch's prelim lists. `global` holds one entry
/// per query and `idx` their record numbers.
#[allow(clippy::too_many_arguments)]
pub(crate) fn traceback_batch(r: &Resolved, run: &Run, tgt: &Target, setup: &QueryBatch, bp: &BatchParams,
                              global: Vec<Vec<List<PHsp>>>, idx: &[usize], obs: &mut impl Observer)
                              -> Result<Vec<QueryHits>, String> {
    let o = &r.core;
    let (matrix, user_matrix) = (run.matrix, &run.user_matrix);
    let mut results: Vec<QueryHits> = Vec::new();
    let nq = global.len();
    let q = &setup.query;
    // BLAST's order: OID ascending, then query descending.
    let mut jobs: Vec<(u32, usize, Vec<PHsp>)> = Vec::with_capacity(global.iter().map(|h| h.len()).sum());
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
        // rmblastn -complexity_adjust uses the matrix's lambda and base
        // frequencies.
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
        tries: digests(obs),
        per_query: per_query(r),
    };
    let mut fin: Vec<HitHeap<TbHsp>> = (0..nq).map(|_| HitHeap::new(o.hitlist_size.max(1) as usize)).collect();
    if !o.gapped_calculation {
        for (oid, qi, list) in jobs {
            // Ungapped search: as in BLAST_ComputeTraceback, only bit scores
            // are computed.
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
            let mut hsps = hsps;
            trim_for_max_hsps(&mut hsps, o);
            fin[qi].update(oid, hsps);
        }
    } else {
        // Lists are cut into groups in BLAST's order and each group is
        // aligned in waves. With threads, groups are smaller (about sixteen
        // per thread) so the pool has work to spread. Results are always
        // applied in order.
        const TB_GROUP_BYTES: usize = 64 << 20;
        const TB_GROUP_LISTS: usize = 4096;
        let t = run.threads;
        let (max_bytes, max_lists) = if run.th.pool().is_some() {
            let n = jobs.len();
            ((TB_GROUP_BYTES / (4 * t)).max(1 << 20), (n / (16 * t)).clamp(4, TB_GROUP_LISTS))
        } else {
            (TB_GROUP_BYTES, TB_GROUP_LISTS)
        };
        // Subjects are decoded by the worker that traces the group, so only
        // groups in flight hold decoded subjects.
        struct Group {
            oids: Vec<u32>,
            /// How each subject is read.
            shared: Vec<Kind>,
            lists: Vec<(usize, u32, usize, Vec<Hsp>)>,
        }
        let ctx_len = |h: &Hsp| q.contexts[h.context as usize].len;
        // Subjects are decoded only where the traceback can read
        // ([`tb_ranges`]), into compact windows in the worker's arena.
        // BLAST_RS_WINDOW_CHECK verifies windows against whole subjects.
        let check = std::env::var_os("BLAST_RS_WINDOW_CHECK").is_some();
        let windows = |oid: u32, hsps: &[&[Hsp]], r: &mut Vec<(usize, usize)>, w: &mut Vec<(usize, usize)>| {
            tb_ranges(tgt.len(oid as usize), hsps.iter().flat_map(|l| l.iter()).map(|h| (h.s_off, h.s_end, ctx_len(h))), r, w);
        };
        // A group's decoded bytes when traced alone, plus one merge gap per
        // window. A piece of several groups decodes at most the sum, since
        // each merge bridges less than a gap.
        let group_bytes = |g: &Group| {
            let mut per: Vec<Vec<&[Hsp]>> = vec![Vec::new(); g.oids.len()];
            for (si, _, _, l) in &g.lists {
                per[*si].push(&l[..]);
            }
            let (mut r, mut w) = (Vec::new(), Vec::new());
            g.oids.iter().zip(&per).zip(&g.shared).filter(|(_, s)| **s == Kind::Win).map(|((&oid, l), _)| {
                windows(oid, l, &mut r, &mut w);
                w.iter().map(|&(a, b)| b - a + WINDOW_GAP).sum::<usize>()
            }).sum::<usize>()
        };
        // Cut each list to -max_hsps as soon as it is traced, so dropped
        // edit scripts are freed early. `apply` makes the same cut, which
        // depends only on the list. Observers that want every traced HSP
        // get the whole lists.
        let keep_all = tp.tries;
        let done = |h: &mut Vec<TbHsp>| {
            if !keep_all {
                trim_for_max_hsps(h, o);
            }
        };
        // Traces consecutive groups `gs` as one piece. A subject spanning
        // two groups is decoded once. Results come back in list order.
        let trace = |gs: &[Group], sc: &mut crate::engine::prelim::Scratch| {
            let (ar, eng) = (&mut sc.wins, &mut sc.lanes);
            ar.clear();
            // Number the piece's subjects, then collect each one's lists.
            let mut oids: Vec<u32> = Vec::new();
            let mut sh: Vec<Kind> = Vec::new();
            let map: Vec<Vec<usize>> = gs.iter().map(|g| {
                g.oids.iter().zip(&g.shared).map(|(&oid, s)| {
                    if oids.last() != Some(&oid) {
                        oids.push(oid);
                        sh.push(*s);
                    }
                    oids.len() - 1
                }).collect()
            }).collect();
            // Shared subjects are read whole, decoded by the first group
            // that needs them and held until this piece is done. Others,
            // and shared ones that do not fit the budget now, are read in
            // windows in this worker's arena.
            let held: Vec<Option<std::sync::Arc<Entry>>> = oids.iter().zip(&sh).map(|(&oid, &k)| run.subjects.get(tgt, oid, k)).collect();
            let whole_of: Vec<Option<&[u8]>> = oids.iter().zip(&sh).zip(&held)
                .map(|((&oid, &k), e)| e.as_ref().map(|e| match k {
                    Kind::Part(p, off) => {
                        let b = e.bytes(|| run.once.timed(|| crate::kstats::timed(crate::kstats::C::TbDecodeNs, || run.subjects.decode_part(tgt, p))));
                        &b[off..off + tgt.len(oid as usize) + 2]
                    }
                    _ => e.bytes(|| run.once.timed(|| crate::kstats::timed(crate::kstats::C::TbDecodeNs, || tgt.blastna_search(oid as usize)))),
                }))
                .collect();
            if check {
                for (&oid, w) in oids.iter().zip(&whole_of) {
                    if let Some(w) = w {
                        assert!(*w == &tgt.blastna_search(oid as usize)[..], "BLAST_RS_WINDOW_CHECK: shared subject differs");
                    }
                }
            }
            let mut aidx: Vec<usize> = Vec::with_capacity(oids.len());
            let mut na = 0;
            for w in &whole_of {
                aidx.push(na);
                na += usize::from(w.is_none());
            }
            let mut per: Vec<Vec<&[Hsp]>> = vec![Vec::new(); oids.len()];
            for (g, m) in gs.iter().zip(&map) {
                for (si, _, _, l) in &g.lists {
                    per[m[*si]].push(&l[..]);
                }
            }
            // Compute all windows first so the arena is sized once.
            let mut r = Vec::new();
            let wins: Vec<(u32, Vec<(usize, usize)>)> = oids.iter().zip(&per).zip(&whole_of).filter(|(_, w)| w.is_none())
                .map(|((&oid, l), _)| {
                    let mut w = Vec::new();
                    windows(oid, l, &mut r, &mut w);
                    (oid, w)
                }).collect();
            let need: usize = wins.iter().flat_map(|(_, w)| w).map(|&(a, b)| b - a).sum();
            if ar.buf.capacity() < need {
                // The arena is empty here, so allocate exactly instead of
                // growing.
                ar.buf = Vec::with_capacity(need);
            }
            for (oid, w) in wins {
                let keep = std::mem::replace(&mut ar.ranges, w);
                crate::kstats::timed(crate::kstats::C::TbDecodeNs, || tgt.decode_windows(oid as usize, ar));
                ar.ranges = keep;
            }
            let ar = &*ar;
            let refs: Vec<(crate::seq::packed::Subj, &[Hsp])> = gs.iter().zip(&map)
                .flat_map(|(g, m)| g.lists.iter().map(move |(si, _, _, l)| (m[*si], &l[..])))
                .map(|(k, l)| (whole_of[k].map_or_else(|| ar.subj(aidx[k]), crate::seq::packed::Subj::whole), l))
                .collect();
            let r = traceback::traceback_waves(eng, &tp, q, setup.nomask.as_deref(), &refs, &done);
            if check {
                // Tracing on whole subjects must give the same result.
                let whole: Vec<Vec<u8>> = oids.iter().map(|&oid| tgt.blastna_search(oid as usize)).collect();
                let wrefs: Vec<(crate::seq::packed::Subj, &[Hsp])> = gs.iter().zip(&map)
                    .flat_map(|(g, m)| g.lists.iter().map(move |(si, _, _, l)| (m[*si], &l[..])))
                    .map(|(k, l)| (crate::seq::packed::Subj::whole(&whole[k]), l))
                    .collect();
                let r2 = traceback::traceback_waves(eng, &tp, q, setup.nomask.as_deref(), &wrefs, &done);
                assert!(r.iter().zip(&r2).all(|(a, b)| a.0 == b.0), "BLAST_RS_WINDOW_CHECK: windowed traceback differs");
                // Every window byte must match the whole subject, and the
                // total must stay within the group bound.
                let mut bytes = 0usize;
                for (si, w) in whole.iter().enumerate().filter(|(si, _)| whole_of[*si].is_none()) {
                    let s = ar.subj(aidx[si]);
                    for k in 0..s.n_wins() {
                        let v = s.win(k);
                        // Shared subjects that did not fit are not counted
                        // in the group sizes.
                        if sh[si] == Kind::Win {
                            bytes += v.buf.len();
                        }
                        assert!(v.buf == &w[v.lo as usize..v.lo as usize + v.buf.len()],
                                "BLAST_RS_WINDOW_CHECK: decoded window differs");
                    }
                }
                assert!(bytes <= gs.iter().map(group_bytes).sum::<usize>(), "BLAST_RS_WINDOW_CHECK: piece bytes exceed its groups'");
            }
            // A piece's windows can be large, e.g. a long subject that did
            // not fit the budget, so do not keep more than ARENA_KEEP.
            if sc.wins.buf.capacity() > ARENA_KEEP {
                sc.wins = Default::default();
            }
            run.subjects.release(oids.iter().zip(&sh).zip(held).filter_map(|((&oid, &k), e)| e.map(|e| (SubjCache::key(oid, k), e))));
            r
        };
        let mut groups: Vec<Group> = Vec::new();
        let mut jobs = jobs.into_iter().peekable();
        while jobs.peek().is_some() {
            let mut g = Group { oids: Vec::new(), shared: Vec::new(), lists: Vec::new() };
            let mut bytes = 0usize;
            while bytes < max_bytes && g.lists.len() < max_lists {
                let Some((oid, qi, list)) = jobs.next() else { break };
                if g.oids.last() != Some(&oid) {
                    // Shared subjects cost the group no decode bytes. Under
                    // BLAST_RS_WINDOW_CHECK long subjects use windows so
                    // that the windows get checked.
                    let mut s = run.subjects.kind(tgt, oid);
                    if check && s == Kind::Whole {
                        s = Kind::Win;
                    }
                    if s == Kind::Win {
                        bytes += tgt.len(oid as usize) + 2;
                    }
                    g.oids.push(oid);
                    g.shared.push(s);
                }
                g.lists.push((g.oids.len() - 1, oid, qi, list.into_iter().map(|p| p.h).collect()));
            }
            groups.push(g);
        }
        let mut apply = |g: &Group, traced: Vec<(Vec<TbHsp>, Vec<TbTry>)>| {
            for ((_, oid, qi, l), (hsps, tries)) in g.lists.iter().zip(traced) {
                crate::kstats::list_id(*oid, *qi as u32, l.as_ptr() as usize);
                obs.traced(*oid, *qi as u32, &tries, &hsps);
                if !hsps.is_empty() {
                    let mut hsps = hsps;
                    trim_for_max_hsps(&mut hsps, o);
                    fin[*qi].update(*oid, hsps);
                }
            }
        };
        // Caller-first scheduling. A group's traceback depends only on the
        // group, so no validation is needed. Results are applied in order.
        let mut sc = run.scratch();
        let st = crate::seq::sched::caller_first(run.th.pool(), run.th.helpers(), groups.len(), 4 * t,
                                     |k| trace(&groups[k..k + 1], &mut run.scratch()), |ks, traced| {
            match traced {
                Some(t) => apply(&groups[ks.start], t),
                None => {
                    // A merged run of groups is traced together, for full
                    // SIMD waves, in pieces of whole groups whose decoded
                    // windows fit a thread's share of the remaining memory.
                    // A piece holds at least one group.
                    let gs = &groups[ks];
                    let b: Vec<usize> = if gs.len() > 1 { gs.iter().map(group_bytes).collect() } else { vec![0] };
                    let mut k = 0;
                    while k < gs.len() {
                        let end = if gs.len() > 1 { piece_end(&b, k, tb_piece_bytes(t, sc.wins.buf.capacity())) } else { 1 };
                        let mut tr = trace(&gs[k..end], &mut sc).into_iter();
                        for g in &gs[k..end] {
                            apply(g, tr.by_ref().take(g.lists.len()).collect());
                        }
                        k = end;
                    }
                }
            }
            Ok(())
        })?;
        crate::seq::sched::record(&st);
    }
    // Traceback pipes, s_FilterBlastResults, then the final sort, prune
    // and per-list e-value sort.
    let qlen = |c: i32| q.contexts[c as usize].len as i32;
    let traced = tback_pipe(o, r.warts_and_all, fin.into_iter().map(|h| h.lists).collect(), &qlen);
    for (qi, mut lists) in traced.into_iter().enumerate() {
        for l in lists.iter_mut() {
            filter_list(l, o, qlen);
        }
        lists.retain(|l| !l.hsps.is_empty());
        lists.sort_by(cmp_lists);
        lists.truncate(o.hitlist_size.max(1) as usize);
        if crate::kstats::ON {
            for l in &lists {
                crate::kstats::list_out(l.oid, qi as u32);
            }
        }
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

use super::subjcache::{Entry, Kind, SubjCache};

/// Subjects shorter than this are decoded whole. Matches BLAST's
/// MAX_SUBJECT_OFFSET, below which the traceback may read the whole subject.
pub(crate) const WHOLE_BELOW: usize = 90_000;
/// MAX_TOTAL_GAPS from blast_gapalign.c, part of the read margin.
const MAX_TOTAL_GAPS: usize = 3000;
/// Window arena bytes a worker keeps between traced pieces.
const ARENA_KEEP: usize = 64 << 20;
/// Windows closer than this are merged.
const WINDOW_GAP: usize = 1024;

/// Read margin of an HSP's traceback. Every subject read lies within
/// `[s_off - P, s_end + P)` with `P = 2 * ctx_len + MAX_TOTAL_GAPS + 2`.
fn margin(ctx_len: usize) -> usize {
    2 * ctx_len + MAX_TOTAL_GAPS + 2
}

/// Windows the traceback of `hsps` reads on a subject of length `n`, given
/// as `(s_off, s_end, context length)`. Subjects below [`WHOLE_BELOW`] are
/// read whole; otherwise the HSP ranges are widened by [`margin`] and
/// merged. `r` is scratch.
pub(crate) fn tb_ranges(n: usize, hsps: impl Iterator<Item = (i32, i32, usize)>, r: &mut Vec<(usize, usize)>,
                        out: &mut Vec<(usize, usize)>) {
    out.clear();
    if n < WHOLE_BELOW {
        out.push((0, n + 2));
        return;
    }
    r.clear();
    for (a, b, c) in hsps {
        let p = margin(c) as i64;
        r.push(((a as i64 - p).max(0) as usize, (b as i64 + p).min(n as i64) as usize));
    }
    crate::seq::packed::sb_windows(r, n, WINDOW_GAP, out);
}

/// Decoded-window bytes the next piece may use: a thread's share of the
/// budget left above the current RSS. The caller's arena (`reused` bytes)
/// is overwritten by the piece, so it does not count as used.
/// BLAST_RS_TB_BYTES overrides this; 1 traces every group alone.
fn tb_piece_bytes(threads: usize, reused: usize) -> usize {
    let env = |k: &str| std::env::var(k).ok().and_then(|v| v.parse::<usize>().ok());
    static B: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    if let Some(b) = *B.get_or_init(|| env("BLAST_RS_TB_BYTES")) {
        return b;
    }
    let t = threads.max(1);
    let rss = (crate::engine::timing::rss_kb().1 as usize * 1024).saturating_sub(reused);
    (super::bigdb::budget(t) as usize).saturating_sub(rss) / t
}

/// End of the piece starting at `start`: as many items as fit in `cap`,
/// and at least one.
pub(crate) fn piece_end(b: &[usize], start: usize, cap: usize) -> usize {
    let mut sum = b[start];
    let mut k = start + 1;
    while k < b.len() && sum.saturating_add(b[k]) <= cap {
        sum += b[k];
        k += 1;
    }
    k
}

#[cfg(test)]
mod tests {
    use super::*;

    fn rng(seed: u64) -> impl FnMut(u64) -> u64 {
        let mut x = seed;
        move |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n.max(1)
        }
    }

    #[test]
    fn windows_cover_every_read_and_merge_per_subject() {
        // A subject's merged windows cover every HSP read and take no more
        // bytes than its lists' separate windows plus one gap per window.
        let mut rnd = rng(0x9e37_79b9_7f4a_7c15);
        let (mut r, mut w, mut wl) = (Vec::new(), Vec::new(), Vec::new());
        let mut bridged = 0;
        for it in 0..4000 {
            // half wide (long contexts, megabase subjects), half dense
            // (short contexts just above WHOLE_BELOW)
            let dense = it % 2 == 1;
            let n = if dense { WHOLE_BELOW - 10 + rnd(40_000) as usize } else { rnd(3_000_000) as usize };
            let (span, ctx) = if dense { (300, 50) } else { (30_000, 30_000) };
            let lists: Vec<Vec<(i32, i32, usize)>> = (0..1 + rnd(4)).map(|_| {
                (0..rnd(30)).map(|_| {
                    let a = rnd(n as u64 + 1) as i32;
                    let b = (a + rnd(span) as i32).min(n as i32);
                    (a, b, 1 + rnd(ctx) as usize)
                }).collect()
            }).collect();
            tb_ranges(n, lists.iter().flatten().copied(), &mut r, &mut w);
            let merged: usize = w.iter().map(|&(a, b)| b - a).sum();
            let (mut sep, mut plain) = (0, 0);
            for l in &lists {
                tb_ranges(n, l.iter().copied(), &mut r, &mut wl);
                sep += wl.iter().map(|&(a, b)| b - a + WINDOW_GAP).sum::<usize>();
                plain += wl.iter().map(|&(a, b)| b - a).sum::<usize>();
            }
            bridged += (merged > plain && lists.iter().all(|l| !l.is_empty())) as usize;
            assert!(merged <= sep || lists.iter().all(|l| l.is_empty()), "n {n} merged {merged} separate {sep}");
            // sorted, disjoint, within the sb range
            assert!(w.windows(2).all(|p| p[0].1 < p[1].0) && w.iter().all(|&(a, b)| a <= b && b <= n + 2));
            // every read [s_off - P, s_end + P + 2), clamped
            for &(a, b, c) in lists.iter().flatten() {
                let (lo, hi) = if n < WHOLE_BELOW {
                    (0, n + 2)
                } else {
                    let p = margin(c) as i64;
                    ((a as i64 - p).max(0) as usize, ((b as i64 + p).min(n as i64) as usize + 2).min(n + 2))
                };
                assert!(lo >= hi || w.iter().any(|&(x, y)| x <= lo && hi <= y), "n {n} read {lo}..{hi} not in {w:?}");
            }
        }
        // the gap term is needed: close windows of two lists merge and
        // bridge bytes neither list decodes
        assert!(bridged > 0);
    }

    #[test]
    fn pieces_cut_in_order_within_the_cap() {
        let mut rnd = rng(12345);
        for _ in 0..2000 {
            let b: Vec<usize> = (0..rnd(40)).map(|_| rnd(200) as usize).collect();
            // a cap per piece, as each piece measures its own
            let mut p: Vec<(std::ops::Range<usize>, usize)> = Vec::new();
            let mut k = 0;
            while k < b.len() {
                let cap = rnd(400) as usize;
                let e = piece_end(&b, k, cap);
                p.push((k..e, cap));
                k = e;
            }
            // every item once, in order
            let flat: Vec<usize> = p.iter().flat_map(|(r, _)| r.clone()).collect();
            assert_eq!(flat, (0..b.len()).collect::<Vec<_>>());
            for (i, (r, cap)) in p.iter().enumerate() {
                let s: usize = b[r.clone()].iter().sum();
                assert!(!r.is_empty() && (r.len() == 1 || s <= *cap));
                // greedy: the next item would not have fit
                if let Some((nx, _)) = p.get(i + 1) {
                    assert!(s + b[nx.start] > *cap);
                }
            }
        }
    }
}
