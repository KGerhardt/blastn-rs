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
        tries: digests(obs),
        per_query: per_query(r),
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
            let mut hsps = hsps;
            trim_for_max_hsps(&mut hsps, o);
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
            /// per subject: how it is read (`Run::subjects`: shared whole or
            /// in a partition, if it fits when the group runs; else windows
            /// decoded by the group's worker)
            shared: Vec<Kind>,
            lists: Vec<(usize, u32, usize, Vec<Hsp>)>,
        }
        let ctx_len = |h: &Hsp| q.contexts[h.context as usize].len;
        // the subjects decoded only where the traceback can read
        // ([`tb_ranges`]), into compact windows in the worker's arena
        // (packed bytes unpacked, the override runs laid over them)
        let check = std::env::var_os("BLAST_RS_WINDOW_CHECK").is_some();
        // subjects' windows (sb ranges) from their lists
        let windows = |oid: u32, hsps: &[&[Hsp]], r: &mut Vec<(usize, usize)>, w: &mut Vec<(usize, usize)>| {
            tb_ranges(tgt.len(oid as usize), hsps.iter().flat_map(|l| l.iter()).map(|h| (h.s_off, h.s_end, ctx_len(h))), r, w);
        };
        // a group's decoded bytes when traced alone, plus one merge gap per
        // window: a piece of several groups decodes at most their sum (a
        // shared subject once, its groups' windows merged, each merge
        // bridging less than a gap)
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
        // each list cut to -max_hsps as soon as it is traced (what `apply`
        // does before the hit-list heap; the cut depends on the list
        // alone), so the dropped HSPs' edit scripts are freed while the
        // rest of the piece is still traced. The digest observers see
        // every traced HSP: then the lists stay whole until `apply`.
        let keep_all = tp.tries;
        let done = |h: &mut Vec<TbHsp>| {
            if !keep_all {
                trim_for_max_hsps(h, o);
            }
        };
        // groups `gs` (consecutive) traced as one: a subject that ends one
        // group and starts the next is decoded once (the union of its
        // lists' windows); the results in list order
        let trace = |gs: &[Group], sc: &mut crate::engine::prelim::Scratch| {
            let (ar, eng) = (&mut sc.wins, &mut sc.lanes);
            ar.clear();
            // each group's subjects' arena numbers, then each arena
            // subject's lists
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
            // shared subjects read whole (decoded by the first group to
            // need them), held by this piece until it is traced; the others,
            // and those that do not fit in the budget now, in windows in
            // this worker's arena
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
                // a shared subject is the whole subject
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
            // every subject's windows first, the arena sized once to
            // their bytes (no growth copies), then the decode
            let mut r = Vec::new();
            let wins: Vec<(u32, Vec<(usize, usize)>)> = oids.iter().zip(&per).zip(&whole_of).filter(|(_, w)| w.is_none())
                .map(|((&oid, l), _)| {
                    let mut w = Vec::new();
                    windows(oid, l, &mut r, &mut w);
                    (oid, w)
                }).collect();
            let need: usize = wins.iter().flat_map(|(_, w)| w).map(|&(a, b)| b - a).sum();
            if ar.buf.capacity() < need {
                // a fresh exact allocation: no copy of the old one, no
                // doubling (the arena is empty here)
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
                // the same groups traced on whole subjects must agree
                let whole: Vec<Vec<u8>> = oids.iter().map(|&oid| tgt.blastna_search(oid as usize)).collect();
                let wrefs: Vec<(crate::seq::packed::Subj, &[Hsp])> = gs.iter().zip(&map)
                    .flat_map(|(g, m)| g.lists.iter().map(move |(si, _, _, l)| (m[*si], &l[..])))
                    .map(|(k, l)| (crate::seq::packed::Subj::whole(&whole[k]), l))
                    .collect();
                let r2 = traceback::traceback_waves(eng, &tp, q, setup.nomask.as_deref(), &wrefs, &done);
                assert!(r.iter().zip(&r2).all(|(a, b)| a.0 == b.0), "BLAST_RS_WINDOW_CHECK: windowed traceback differs");
                // and every window byte equals the whole subject's, within
                // the bound
                let mut bytes = 0usize;
                for (si, w) in whole.iter().enumerate().filter(|(si, _)| whole_of[*si].is_none()) {
                    let s = ar.subj(aidx[si]);
                    for k in 0..s.n_wins() {
                        let v = s.win(k);
                        // (a shared subject that did not fit: windows the
                        // group sizes did not count)
                        if sh[si] == Kind::Win {
                            bytes += v.buf.len();
                        }
                        assert!(v.buf == &w[v.lo as usize..v.lo as usize + v.buf.len()],
                                "BLAST_RS_WINDOW_CHECK: decoded window differs");
                    }
                }
                assert!(bytes <= gs.iter().map(group_bytes).sum::<usize>(), "BLAST_RS_WINDOW_CHECK: piece bytes exceed its groups'");
            }
            // a piece's windows can be large (a long subject's lists in
            // windows, e.g. when it did not fit in the budget): the arena
            // keeps at most ARENA_KEEP between pieces
            if sc.wins.buf.capacity() > ARENA_KEEP {
                sc.wins = Default::default();
            }
            run.subjects.release(oids.iter().zip(&sh).zip(held).filter_map(|((&oid, &k), e)| e.map(|e| (SubjCache::key(oid, k), e))));
            r
        };
        // the groups, in BLAST's order
        let mut groups: Vec<Group> = Vec::new();
        let mut jobs = jobs.into_iter().peekable();
        while jobs.peek().is_some() {
            let mut g = Group { oids: Vec::new(), shared: Vec::new(), lists: Vec::new() };
            let mut bytes = 0usize;
            while bytes < max_bytes && g.lists.len() < max_lists {
                let Some((oid, qi, list)) = jobs.next() else { break };
                if g.oids.last() != Some(&oid) {
                    // a shared subject costs the group no decode: its
                    // lists group by count alone. BLAST_RS_WINDOW_CHECK:
                    // long subjects in windows, so the windows are checked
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
        // caller-first (no validation: a group's traceback is a pure
        // function of the group); applied in BLAST's order
        let mut sc = run.scratch();
        let st = crate::seq::sched::caller_first(run.th.pool(), run.th.helpers(), groups.len(), 4 * t,
                                     |k| trace(&groups[k..k + 1], &mut run.scratch()), |ks, traced| {
            match traced {
                Some(t) => apply(&groups[ks.start], t),
                None => {
                    // one group, or a merged run: its groups traced
                    // together (full SIMD waves, as at one thread) in
                    // pieces whose decoded windows stay within the cap,
                    // the results applied per group in order
                    // each piece: whole groups, its decoded windows within
                    // a thread's share of the memory left, measured before
                    // the piece (a piece holds at least one group)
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

/// Subjects shorter than this are decoded whole (BLAST's
/// MAX_SUBJECT_OFFSET; decode_ranges.md §2.2).
pub(crate) const WHOLE_BELOW: usize = 90_000;
/// MAX_TOTAL_GAPS (blast_gapalign.c), part of the read margin.
const MAX_TOTAL_GAPS: usize = 3000;
/// The window arena bytes a worker keeps between traced pieces.
const ARENA_KEEP: usize = 64 << 20;
/// Window merge gap ([`crate::seq::packed::sb_windows`]).
const WINDOW_GAP: usize = 1024;

/// The read margin of an HSP's traceback on a context of `ctx_len`
/// (decode_ranges.md §2.2: every read lies in `[s_off - P, s_end + P)`,
/// `P = 2 * context length + MAX_TOTAL_GAPS + 2`).
fn margin(ctx_len: usize) -> usize {
    2 * ctx_len + MAX_TOTAL_GAPS + 2
}

/// The sb windows the traceback of `hsps` (`(s_off, s_end, context
/// length)`) reads on a subject of length `n`, into `out` (`r`: scratch):
/// subjects below [`WHOLE_BELOW`] whole, others the HSPs' ranges widened
/// by [`margin`], merged.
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

/// The memory rule: bytes of resident memory per working thread.
/// `BLAST_RS_MEM_PER_THREAD` overrides it.
const MEM_PER_THREAD: usize = 2 << 30;

/// The decoded-window bytes the next traced piece may take with `threads`
/// working threads: a thread's share of what the memory rule
/// ([`MEM_PER_THREAD`] per thread) leaves above the resident set now
/// (VmRSS, read per piece; where it is unreadable, the whole rule), the
/// caller's arena (`reused` bytes, which the piece overwrites) not counted
/// as used. `BLAST_RS_TB_BYTES` overrides it (tests: 1 = every group
/// alone).
fn tb_piece_bytes(threads: usize, reused: usize) -> usize {
    let env = |k: &str| std::env::var(k).ok().and_then(|v| v.parse::<usize>().ok());
    static B: std::sync::OnceLock<(Option<usize>, Option<usize>)> = std::sync::OnceLock::new();
    let (fixed, per) = *B.get_or_init(|| (env("BLAST_RS_TB_BYTES"), env("BLAST_RS_MEM_PER_THREAD")));
    if let Some(b) = fixed {
        return b;
    }
    let t = threads.max(1);
    let rss = (crate::engine::timing::rss_kb().1 as usize * 1024).saturating_sub(reused);
    (per.unwrap_or(MEM_PER_THREAD).saturating_mul(t)).saturating_sub(rss) / t
}

/// The end of the piece that starts at item `start` of items with bounds
/// `b`: the most items whose bounds sum to at most `cap` (at least one).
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
        // the windows of a piece's subject (all its lists together) cover
        // each HSP's reads, and take no more bytes than its lists' windows
        // decoded separately (the old per-group decode) plus one merge gap
        // per window (the piece cap's bound)
        let mut rnd = rng(0x9e37_79b9_7f4a_7c15);
        let (mut r, mut w, mut wl) = (Vec::new(), Vec::new(), Vec::new());
        let mut bridged = 0;
        for it in 0..4000 {
            // half wide (long contexts, megabase subjects), half dense
            // (short contexts just above WHOLE_BELOW: windows a gap apart)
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
            // every read: sb [s_off - P, s_end + P + 2) clamped (whole below
            // WHOLE_BELOW)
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
        // the gap term is needed: windows of two lists less than a gap
        // apart merge, bridging bytes neither list decodes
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
