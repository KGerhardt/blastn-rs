//! The preliminary gapped stage per subject (`BLAST_GetGappedScore`'s loop):
//! the resumable tree replay, one subject at a time (`run_subject`) or many
//! in SIMD waves (`run_subjects_waves`).

#![allow(unused_imports)]
use super::*;
use crate::query::Query;
use std::cmp::Ordering;

/// Where an initial HSP's gapped extension starts: its context, the
/// context's start and length, its ungapped alignment as a context HSP (for
/// the tree), and the start point (q_off moved into the context, both moved
/// 3 bases right when the ungapped alignment reaches 8 past s_off).
pub(crate) struct Start {
    context: usize,
    cs: i32,
    clen: i32,
    tmp: Hsp,
    q_off: i32,
    s_off: i32,
}

pub(crate) fn start_of(q: &Query, ih: &InitHsp, greedy: bool) -> Start {
    let context = q.context_at(ih.q_off as usize);
    let cs = q.contexts[context].start as i32;
    let clen = q.contexts[context].len as i32;
    let (mut q_off, mut s_off) = (ih.q_off - cs, ih.s_off);
    let q_start = ih.q_start - cs;
    let tmp = Hsp { context: context as i32, score: ih.score, q_off: q_start, q_end: q_start + ih.length,
                    s_off: ih.s_start, s_end: ih.s_start + ih.length, q_gapped_start: 0, s_gapped_start: 0 };
    if greedy {
        // greedy starts at the middle of the ungapped alignment
        q_off = q_start + ih.length / 2;
        s_off = ih.s_start + ih.length / 2;
    } else if tmp.s_end >= s_off + 8 {
        s_off += 3;
        q_off += 3;
    }
    Start { context, cs, clen, tmp, q_off, s_off }
}

/// `BLAST_GetUngappedHSPList`: each initial HSP (sorted by
/// `compare_init`) as an HSP in its context (`BSearchContextInfo` on the
/// seed offset), the seed as its gapped start; stably sorted by score.
pub fn ungapped_hsps(q: &Query, inits: &[InitHsp]) -> Vec<Hsp> {
    let mut out: Vec<Hsp> = inits
        .iter()
        .map(|ih| {
            let context = q.context_at(ih.q_off as usize);
            let cs = q.contexts[context].start as i32;
            let q_start = ih.q_start - cs;
            Hsp { context: context as i32, score: ih.score, q_off: q_start, q_end: q_start + ih.length,
                  s_off: ih.s_start, s_end: ih.s_start + ih.length, q_gapped_start: ih.q_off - cs,
                  s_gapped_start: ih.s_off }
        })
        .collect();
    out.sort_by(cmp_score);
    out
}

/// The tree logic of `BLAST_GetGappedScore` over one subject's sorted
/// initial HSPs, resumable: `next` skips the initial HSPs an earlier HSP
/// contains and returns the next one to extend; `record` takes that
/// extension's result. Drivers may interleave many subjects' replays (the
/// wave scheduler), since each depends only on its own subject's HSPs.
pub(crate) struct Replay {
    tree: Tree,
    /// the first q_off of the tree's frame (0: the whole setup)
    base: i32,
    /// the initial HSPs this replay walks, as indexes in sorted order
    /// (`None`: all of them)
    order: Option<Vec<u32>>,
    hsps: Vec<Hsp>,
    tries: Vec<Try>,
    at: usize,
    greedy: bool,
    /// the last call was `record` (`kstats`, M6)
    after_ext: bool,
}

impl Replay {
    /// A replay over the initial HSPs `order` (all: `None`) with its tree in
    /// the frame `(base, qlen)` ([`Query::query_frame`]).
    fn with(gp: &GappedParams, (base, qlen): (i32, i32), s_len: usize, order: Option<Vec<u32>>) -> Self {
        Replay { tree: Tree::new(qlen + 1, s_len as i32 + 1), base, order, hsps: Vec::new(), tries: Vec::new(),
                 at: 0, greedy: gp.greedy.is_some(), after_ext: false }
    }

    /// One subject's replays over its sorted initial HSPs: one over the
    /// setup (BLAST's), or with `per_query` one per query in the query's
    /// own frame (as the query searched alone), in order of first use.
    fn all(gp: &GappedParams, q: &Query, s_len: usize, inits: &[InitHsp]) -> Vec<Replay> {
        if !gp.per_query || q.contexts.len() <= 2 {
            let frame = if gp.per_query { q.query_frame(0) } else { (0, q.blast_len() as i32) };
            return vec![Replay::with(gp, frame, s_len, None)];
        }
        let mut groups: Vec<(u32, Vec<u32>)> = Vec::new();
        let mut slot: std::collections::HashMap<u32, usize> = std::collections::HashMap::new();
        for (i, ih) in inits.iter().enumerate() {
            let k = (q.context_at(ih.q_off as usize) / 2) as u32;
            let g = *slot.entry(k).or_insert_with(|| {
                groups.push((k, Vec::new()));
                groups.len() - 1
            });
            groups[g].1.push(i as u32);
        }
        if groups.len() == 1 {
            return vec![Replay::with(gp, q.query_frame(2 * groups[0].0 as usize), s_len, None)];
        }
        groups.into_iter()
              .map(|(k, v)| Replay::with(gp, q.query_frame(2 * k as usize), s_len, Some(v)))
              .collect()
    }

    /// The next initial HSP to extend (index, start), or None when done.
    fn next(&mut self, gp: &GappedParams, q: &Query, inits: &[InitHsp]) -> Option<(usize, Start)> {
        let n = self.order.as_ref().map_or(inits.len(), |o| o.len());
        while self.at < n {
            let index = self.order.as_ref().map_or(self.at, |o| o[self.at] as usize);
            self.at += 1;
            let st = start_of(q, &inits[index], self.greedy);
            let contained = self.tree.contains(&self.hsps, &st.tmp, st.cs - self.base, gp.min_diag_separation);
            if crate::kstats::ON && std::mem::take(&mut self.after_ext) {
                crate::kstats::bump(crate::kstats::C::AfterExtCandidates, 1);
                crate::kstats::bump(crate::kstats::C::AfterExtContained, contained as u64);
            }
            if !contained {
                return Some((index, st));
            }
        }
        None
    }

    /// The extension of `next`'s initial HSP: (score, q_start, q_stop,
    /// s_start, s_stop) and the start the try records and the HSP keeps as
    /// `gapped_start` (DP: the start; greedy: the aligner's seed estimate).
    fn record(&mut self, gp: &GappedParams, index: usize, st: &Start, ext: (i32, i32, i32, i32, i32),
              start: (i32, i32)) {
        self.after_ext = true;
        let ((score, qs, qe, ss, se), (q_off, s_off)) = (ext, start);
        let context = st.context;
        let saved = score >= gp.cutoff[context];
        if gp.tries {
            self.tries.push(Try { index: index as i32, context: context as i32, q_off, s_off, score,
                                  q_start: qs, q_stop: qe, s_start: ss, s_stop: se, saved });
        }
        if saved {
            self.hsps.push(Hsp { context: context as i32, score, q_off: qs, q_end: qe, s_off: ss, s_end: se,
                                 q_gapped_start: q_off, s_gapped_start: s_off });
            self.tree.add(&self.hsps, self.hsps.len() - 1, st.cs - self.base);
        }
    }

    fn finish(self) -> (Vec<Try>, Vec<Hsp>) {
        (self.tries, self.hsps)
    }

    /// A subject's replays' results, concatenated.
    fn finish_all(reps: impl IntoIterator<Item = Replay>) -> (Vec<Try>, Vec<Hsp>) {
        let mut out: Option<(Vec<Try>, Vec<Hsp>)> = None;
        for r in reps {
            let (t, h) = r.finish();
            match &mut out {
                None => out = Some((t, h)),
                Some((ts, hs)) => {
                    ts.extend(t);
                    hs.extend(h);
                }
            }
        }
        out.unwrap_or_default()
    }
}

/// The tree logic over sorted initial HSPs in one go, each gapped
/// extension's result from `dp(index, start)` (see `Replay::record`).
pub(crate) fn replay(gp: &GappedParams, q: &Query, s_len: usize, inits: &[InitHsp],
          mut dp: impl FnMut(usize, &Start) -> ((i32, i32, i32, i32, i32), (i32, i32))) -> (Vec<Try>, Vec<Hsp>) {
    let mut reps = Replay::all(gp, q, s_len, inits);
    for r in reps.iter_mut() {
        while let Some((index, st)) = r.next(gp, q, inits) {
            let (ext, start) = dp(index, &st);
            r.record(gp, index, &st, ext, start);
        }
    }
    Replay::finish_all(reps)
}

/// The gapped stage for one subject: `inits` are its saved ungapped
/// extensions in save order (sorted here). Returns the extensions performed
/// and the HSP list.
pub fn run_subject<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, sb: &[u8],
                                      inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    run_subject_s::<STATS>(ws, gp, q, Sb::Bytes(sb), inits)
}

/// [`run_subject`] on either subject form.
pub fn run_subject_s<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, sbs: Sb,
                                        inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    inits.sort_by(compare_init);
    if let Some(sc) = gp.greedy {
        // greedy reads the packed bases until their extra cost reaches the
        // cost of decoding the chunk, then decodes it once and reads bytes
        // (ski rental, with the next extension's cost predicted). Measured
        // in the run: each diagonal cell an extension visits reads at most
        // one 8-base word, which packed costs two byte-table lookups more
        // than as bytes, i.e. the decode of 8 bases. So the chunk is
        // decoded before an extension once 8 x (cells spent on it + the
        // mean cells per extension so far) >= its bases: dense hits on
        // short subjects (16S) decode before their first extension, sparse
        // genome chunks stay packed. Either form gives the same alignment.
        let n = sbs.len();
        let (mut cells, mut dec) = (0u64, false);
        let (spent, exts) = &mut ws.greedy_cells;
        let buf = &mut ws.greedy_dec;
        return replay(gp, q, n, inits, |_, st| {
            if !dec {
                if let Sb::Packed(p, _) = sbs {
                    let mean = if *exts > 0 { *spent / *exts } else { 0 };
                    if 8 * (cells + mean) >= n as u64 {
                        buf.clear();
                        crate::seq::packed::unpack_into(p, 0, n, buf);
                        dec = true;
                        crate::kstats::bump(crate::kstats::C::GreedyPrelimDecode, 1);
                    }
                }
            }
            let ctx = &q.buf[st.cs as usize + 1..(st.cs + st.clen) as usize + 1];
            let sb = if dec { Sb::Bytes(&buf[..]) } else { sbs };
            let h = crate::extend::gapped::greedy::greedy_gapped_alignment(ctx, sb, &sc, gp.x_dropoff, st.q_off, st.s_off);
            cells += h.cells;
            *spent += h.cells;
            *exts += 1;
            ((h.score, h.q_start, h.q_stop, h.s_start, h.s_stop), (h.q_seed, h.s_seed))
        });
    }
    replay(gp, q, sbs.len(), inits, |_, st| {
        (dyn_prog_s::<STATS>(ws, gp, q, st.cs as usize, st.clen, sbs, st.q_off, st.s_off, st.tmp.score),
         (st.q_off, st.s_off))
    })
}

/// Wave scheduler counters: (rounds, rounds on lanes, extensions on
/// lanes, extensions on the scalar DP, initial HSPs skipped by the tree).
pub static WAVE_COUNTS: [std::sync::atomic::AtomicU64; 5] = [const { std::sync::atomic::AtomicU64::new(0) }; 5];

/// With `BLAST_RS_COUNTS` set, the wave scheduler's counters on stderr
/// (the path each round took).
pub fn report_wave_counts() {
    crate::engine::timing::report();
    if std::env::var_os("BLAST_RS_COUNTS").is_none() {
        return;
    }
    let c: Vec<u64> = WAVE_COUNTS.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
    eprintln!("waves: {} rounds ({} on lanes), extensions {} on lanes + {} scalar, {} initial HSPs skipped",
              c[0], c[1], c[2], c[3], c[4]);
    let t: Vec<u64> = crate::traceback::TB_WAVE_COUNTS.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
    eprintln!("traceback waves: {} rounds ({} on lanes), alignments {} on lanes + {} scalar", t[0], t[1], t[2], t[3]);
}

/// The gapped stage for many subjects at once (DP tasks only), in waves:
/// each round takes every subject's next initial HSP not contained in an
/// HSP it already has (`Replay::next`), runs those extensions together,
/// and records them. No DP is run that BLAST would skip. A round whose
/// tasks fill at least one SIMD register runs in lanes (`gapped_simd`),
/// a smaller one on the scalar DP; both are identical, so the choice (by
/// the CPU's lane count only) never changes the output. `subjects` pairs
/// each subject's bases with its initial HSPs (sorted here); results are
/// in the same order.
pub fn run_subjects_waves(eng: &mut crate::extend::gapped::lanes::Engine, ws: &mut Workspace, gp: &GappedParams, q: &Query,
                          subjects: &mut [(Sb, Vec<InitHsp>)]) -> Vec<(Vec<Try>, Vec<Hsp>)> {
    use std::sync::atomic::Ordering::Relaxed;
    debug_assert!(gp.greedy.is_none());
    let lanes = crate::extend::gapped::lanes::lane_count(gp);
    // every subject's replays (one per query with `per_query`), each with
    // its subject
    let mut reps: Vec<(usize, Replay)> = Vec::new();
    let mut per: Vec<usize> = Vec::with_capacity(subjects.len());
    for (k, (sb, inits)) in subjects.iter_mut().enumerate() {
        inits.sort_by(compare_init);
        let rs = Replay::all(gp, q, sb.len(), inits);
        per.push(rs.len());
        reps.extend(rs.into_iter().map(|r| (k, r)));
    }
    // (replay, initial HSP index, start)
    let mut pending: Vec<(usize, usize, Start)> = Vec::new();
    for (ri, (k, r)) in reps.iter_mut().enumerate() {
        if let Some((i, st)) = r.next(gp, q, &subjects[*k].1) {
            pending.push((ri, i, st));
        }
    }
    let mut tasks: Vec<DpTask<PackedSrc>> = Vec::new();
    let mut slots: Vec<(usize, usize, i32, i32)> = Vec::new();
    let mut res: Vec<(i32, i32, i32)> = Vec::new();
    let mut exts: Vec<(i32, i32, i32, i32, i32)> = Vec::new();
    let (mut rounds, mut lane_rounds, mut lane_exts, mut scalar_exts) = (0u64, 0u64, 0u64, 0u64);
    while !pending.is_empty() {
        rounds += 1;
        tasks.clear();
        slots.clear();
        exts.clear();
        for (ri, _, st) in &pending {
            // the lanes read the packed subject (the only form the waves get)
            let Sb::Packed(p, n) = subjects[reps[*ri].0].0 else { panic!("the wave scheduler takes packed subjects") };
            let (l, r, ql, sl) = DpTask::pair_packed(gp, q, st.cs as usize, st.clen, p, n, st.q_off, st.s_off,
                                                     st.tmp.score);
            let li = tasks.len();
            tasks.push(l);
            let ri = r.map_or(usize::MAX, |r| {
                tasks.push(r);
                tasks.len() - 1
            });
            slots.push((li, ri, ql, sl));
        }
        if tasks.len() >= lanes && lanes > 1 {
            lane_rounds += 1;
            lane_exts += pending.len() as u64;
            res.clear();
            res.resize(tasks.len(), (0, 0, 0));
            crate::extend::gapped::lanes::run(eng, ws, gp, &tasks, &mut res);
            for &(li, ri, ql, sl) in &slots {
                let (left, qb, sbl) = res[li];
                let (right, q_stop, s_stop) = if ri == usize::MAX {
                    (0, ql, sl)
                } else {
                    let (r, qf, sf) = res[ri];
                    (r, ql + qf, sl + sf)
                };
                exts.push((left + right, ql - qb, q_stop, sl - sbl, s_stop));
            }
        } else {
            scalar_exts += pending.len() as u64;
            for (ri, _, st) in &pending {
                exts.push(dyn_prog_s::<false>(ws, gp, q, st.cs as usize, st.clen, subjects[reps[*ri].0].0, st.q_off,
                                              st.s_off, st.tmp.score));
            }
        }
        let mut next = Vec::with_capacity(pending.len());
        for ((ri, i, st), ext) in pending.drain(..).zip(exts.iter()) {
            let (k, r) = &mut reps[ri];
            r.record(gp, i, &st, *ext, (st.q_off, st.s_off));
            if let Some((i2, st2)) = r.next(gp, q, &subjects[*k].1) {
                next.push((ri, i2, st2));
            }
        }
        pending = next;
    }
    let total: u64 = subjects.iter().map(|s| s.1.len() as u64).sum();
    WAVE_COUNTS[0].fetch_add(rounds, Relaxed);
    WAVE_COUNTS[1].fetch_add(lane_rounds, Relaxed);
    WAVE_COUNTS[2].fetch_add(lane_exts, Relaxed);
    WAVE_COUNTS[3].fetch_add(scalar_exts, Relaxed);
    WAVE_COUNTS[4].fetch_add(total - lane_exts - scalar_exts, Relaxed);
    let mut it = reps.into_iter().map(|(_, r)| r);
    per.into_iter().map(|n| Replay::finish_all(it.by_ref().take(n))).collect()
}
