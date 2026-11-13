//! The preliminary stage's per-chunk work: one subject chunk's seeds,
//! initial HSPs and unpacked bases, between the scan and the gapped waves.

#![allow(unused_imports)]
use super::*;

/// One subject chunk between the two phases of a unit (`run_unit`).
pub(crate) struct ChunkWork {
    pub(crate) offset: i32,
    pub(crate) overlap: i32,
    pub(crate) clen: usize,
    pub(crate) unpacked: Option<Vec<u8>>,
    pub(crate) inits: Vec<InitHsp>,
    pub(crate) had_inits: bool,
    /// the gapped DPs ran in the group's lanes
    pub(crate) in_lanes: bool,
}

/// Readable padding around an unpacked subject chunk (the SIMD ungapped
/// kernel reads fixed-width blocks past both ends).
pub(crate) const PAD: usize = crate::seq::packed::PAD;

/// A subject chunk's 2-bit bases unpacked to one byte each, with `PAD`
/// zero bytes before and after.
pub(crate) fn unpack_padded(packed: &[u8], len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 2 * PAD);
    v.resize(PAD, 0);
    v.extend((0..len).map(|i| crate::seq::packed::base_at(packed, i)));
    v.resize(len + 2 * PAD, 0);
    v
}

/// What every unit of one setup shares.
pub(crate) struct Ctx<'a> {
    pub(crate) r: &'a Resolved,
    pub(crate) tgt: &'a Target,
    pub(crate) setup: &'a QueryBatch,
    pub(crate) bp: &'a BatchParams,
    pub(crate) lookup: &'a Lookup,
    pub(crate) cq: &'a CompressedQuery<'a>,
    pub(crate) wp: NaWordParams,
    pub(crate) gs: &'a GapSetup,
    pub(crate) matrix: [[i32; 16]; 16],
    pub(crate) opts: RunOptions,
    /// the observer reads digests and stage events (they are recorded)
    pub(crate) events: bool,
    /// the gapped DPs run in SIMD waves
    pub(crate) lanes: bool,
}

/// Per-thread buffers for the gapped stage.
#[derive(Default)]
pub(crate) struct Scratch {
    pub(crate) ws: gapped::Workspace,
    pub(crate) lanes: crate::extend::gapped::lanes::Engine,
}

/// One subject chunk's results: the word finder's counts and digests
/// (recorded always: the digest batch numbering and the saved total count
/// every chunk), and the gapped stage's event when the observer wants it.
#[derive(Debug)]
pub(crate) struct ChunkOut {
    pub(crate) nseeds: u64,
    pub(crate) seed_hash: u64,
    pub(crate) exts: u64,
    pub(crate) ext_hash: u64,
    pub(crate) saved: u64,
    pub(crate) gapped: Option<(Vec<InitHsp>, Vec<gapped::Try>, Vec<Hsp>)>,
}

/// One subject's results, in the order the commit applies them.
#[derive(Debug)]
pub(crate) struct SubjOut {
    pub(crate) oid: usize,
    pub(crate) chunks: Vec<ChunkOut>,
    /// the prelim event (observer)
    pub(crate) prelim: Option<Vec<Hsp>>,
    /// the list for the HSP writer
    pub(crate) list: Option<Vec<PHsp>>,
}

/// Units: consecutive subjects, up to this many bases or subjects each.
/// Boundaries depend on the target only (never on scheduling); the gapped
/// stage's SIMD waves run over one unit.
const UNIT_BASES: usize = 64 << 20;
const UNIT_SUBJECTS: usize = 4096;
/// the smallest unit when units are cut for threads (keeps SIMD waves full)
const MIN_UNIT_BASES: usize = 256 << 10;

/// The setup's subjects cut into units (ranges of `oids`).
/// `BLAST_RS_UNIT_BASES` overrides the unit size (tests: many small units;
/// output never depends on it).
/// With `threads` > 1 units are smaller (about four per thread over the
/// target, at least `MIN_UNIT_BASES`), so the pool has work to spread.
pub(crate) fn units(tgt: &Target, oids: &[usize], threads: usize) -> Vec<std::ops::Range<usize>> {
    let total: usize = oids.iter().map(|&o| tgt.len(o)).sum();
    let auto = if threads > 1 { (total / (4 * threads)).clamp(MIN_UNIT_BASES, UNIT_BASES) } else { UNIT_BASES };
    let unit_bases = std::env::var("BLAST_RS_UNIT_BASES").ok().and_then(|v| v.parse().ok()).unwrap_or(auto);
    let mut out = Vec::new();
    let mut start = 0;
    let mut bases = 0usize;
    for (i, &oid) in oids.iter().enumerate() {
        if i > start && (bases >= unit_bases || i - start >= UNIT_SUBJECTS) {
            out.push(start..i);
            start = i;
            bases = 0;
        }
        bases += tgt.len(oid);
    }
    if start < oids.len() {
        out.push(start..oids.len());
    }
    out
}

/// One unit: the scan and the ungapped stage per subject chunk (diagonal
/// state in `wf`, carried in order), the unit's gapped DPs in SIMD waves,
/// then per subject the chunk merge, prelim e-values and reap. Pure: every
/// order-dependent effect (observer, digest numbering, the writer) is
/// returned as data for [`commit`].
pub(crate) fn run_unit<'w>(ctx: &Ctx, wf: &mut WordFinder<'w>, hs: &mut Option<hashstat::Stat<'w>>,
                           scratch: &mut Scratch, oids: &[usize]) -> Result<Vec<SubjOut>, String> {
    let (r, tgt, setup, bp) = (ctx.r, ctx.tgt, ctx.setup, ctx.bp);
    let o = &r.core;
    let q = &setup.query;
    let (lookup, cq, wp, gs, opts, matrix) = (ctx.lookup, ctx.cq, ctx.wp, ctx.gs, ctx.opts, ctx.matrix);
    let want = ctx.events;
    // phase A: scan and ungapped, subject chunk after subject chunk
    let mut group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)> = Vec::with_capacity(oids.len());
    for &oid in oids {
        let packed = tgt.packed(oid);
        let (cks, masked) = tgt.subject_chunks(oid);
        let mut works = Vec::with_capacity(cks.len());
        for (c, overlap) in cks {
            if let Some(h) = hs.as_mut() {
                h.chunk_start(wf, c.length.max(0) as u64);
            }
            let s = &packed[c.offset as usize / 4..];
            let ranges = masked.then_some(&c.ranges[..]);
            // a hard-masked stretch can be empty (or, with overlapping
            // masks, of negative length)
            let clen = c.length.max(0) as usize;
            let (mut nseeds, mut sh, mut ne, mut eh, mut saved) = (0u64, 0u64, 0u64, 0u64, 0u64);
            let mut inits: Vec<InitHsp> = Vec::new();
            // the chunk unpacked and padded (PAD readable bytes each side),
            // made on its first seed when the word finder extends exactly
            // (the SIMD kernel reads it), and reused by the gapped stage
            let mut unpacked: Option<Vec<u8>> = None;
            if clen > 0 {
                lookup.scan(q, cq, s, clen, ranges, |qo, so, range| {
                    if want {
                        nseeds += 1;
                        sh = mix(mix(mix(sh, oid as u32), qo), so);
                    }
                    let view = if wp.exact_extension {
                        let b = unpacked.get_or_insert_with(|| unpack_padded(s, clen));
                        SubjectView { packed: s, len: clen, bases: Some(&b[PAD..PAD + clen]), padded: Some((&b[..], PAD)) }
                    } else {
                        SubjectView::packed(s, clen)
                    };
                    let real = wf.hit(&view, qo, so, range);
                    if let Some(h) = hs.as_mut() {
                        h.seed(&view, qo, so, range, real);
                    }
                    if let Some(e) = real {
                        if want {
                            let mut x = eh;
                            for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length] {
                                x = mix(x, v as u32);
                            }
                            eh = mix(x, e.score as u32);
                            ne += 1;
                        }
                        saved += e.saved as u64;
                        if e.saved {
                            inits.push(InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start, s_start: e.s_start,
                                                 length: e.length, score: e.score });
                        }
                    }
                });
            }
            wf.subject_done_len(c.length);
            if let Some(h) = hs.as_mut() {
                h.chunk_end(wf, c.length);
            }
            if o.gapped_calculation && !inits.is_empty() && unpacked.is_none() {
                unpacked = Some(unpack_padded(s, clen));
            }
            let had_inits = !inits.is_empty();
            works.push((ChunkWork { offset: c.offset, overlap, clen, unpacked, inits, had_inits,
                                    in_lanes: false },
                        ChunkOut { nseeds, seed_hash: sh, exts: ne, ext_hash: eh, saved, gapped: None }));
        }
        group.push((oid, works));
    }
    // phase B: the unit's DPs in waves, in subject/chunk order
    let mut lane_results = if ctx.lanes {
        let mut subjects: Vec<(&[u8], Vec<InitHsp>)> = Vec::new();
        for (_, works) in group.iter_mut() {
            for (w, _) in works.iter_mut().filter(|(w, _)| w.had_inits) {
                let b = w.unpacked.as_ref().unwrap();
                subjects.push((&b[PAD..PAD + w.clen], std::mem::take(&mut w.inits)));
            }
        }
        let res = gapped::run_subjects_waves(&mut scratch.lanes, &mut scratch.ws, &gs.gp, q, &mut subjects);
        // the sorted initial HSPs go back to their chunks
        let back: Vec<Vec<InitHsp>> = subjects.into_iter().map(|(_, v)| v).collect();
        let mut back = back.into_iter();
        for (_, works) in group.iter_mut() {
            for (w, _) in works.iter_mut().filter(|(w, _)| w.had_inits && w.inits.is_empty()) {
                w.inits = back.next().unwrap();
                w.in_lanes = true;
            }
        }
        res.into_iter()
    } else {
        Vec::new().into_iter()
    };
    let mut out = Vec::with_capacity(group.len());
    for (oid, works) in group {
        // the merged prelim list over the subject's chunks
        let mut combined: Option<Vec<Hsp>> = None;
        let mut chunks = Vec::with_capacity(works.len());
        for (mut w, mut co) in works {
            // s_BlastSearchEngineOneContext, per chunk: the chunk's HSP list
            // (gapped: purged and sorted; ungapped: BLAST_GetUngappedHSPList),
            // shifted to subject coordinates and merged
            let mut chunk_hsps: Vec<Hsp> = Vec::new();
            if o.gapped_calculation && !w.inits.is_empty() {
                let (tries, mut hsps) = if w.in_lanes {
                    lane_results.next().unwrap()
                } else {
                    let b = w.unpacked.as_ref().unwrap();
                    w.inits.sort_by(gapped::compare_init);
                    gapped::run_subject::<false>(&mut scratch.ws, &gs.gp, q, &b[PAD..PAD + w.clen], &mut w.inits)
                };
                if want {
                    co.gapped = Some((w.inits.clone(), tries, hsps.clone()));
                }
                if !opts.prelim_only && !hsps.is_empty() {
                    gapped::purge_common_endpoints(&mut hsps);
                    hsps.sort_by(gapped::cmp_score);
                    chunk_hsps = hsps;
                }
            } else if !o.gapped_calculation && !w.inits.is_empty() && !opts.prelim_only {
                w.inits.sort_by(gapped::compare_init);
                chunk_hsps = gapped::ungapped_hsps(q, &w.inits);
            }
            chunks.push(co);
            if !chunk_hsps.is_empty() {
                for h in chunk_hsps.iter_mut() {
                    h.s_off += w.offset;
                    h.s_end += w.offset;
                    h.s_gapped_start += w.offset;
                }
                gapped::merge_subject_chunk(&mut combined, chunk_hsps, w.offset, w.overlap, o.gapped_calculation);
                // per-chunk Blast_HSPListSubjectBestHit on preliminary scores
                // and extents: BLAST's, only under -warts-and-all
                // (decisions.md); by default best-hit runs once, on final
                // scores (s_FilterBlastResults)
                let early = o.subject_besthit.filter(|_| r.warts_and_all);
                if let (Some(rd), Some(v)) = (early, combined.as_mut()) {
                    subject_besthit(v, rd as i32, |h| (h.context, h.q_off, h.q_end), |c| q.contexts[c as usize].len as i32);
                }
            }
        }
        let mut so = SubjOut { oid, chunks, prelim: None, list: None };
        if let Some(subject_hsps) = combined.filter(|v| !opts.prelim_only && !v.is_empty()) {
            // s_BlastSearchEngineCore: prelim e-values (round-down only when
            // gapped) and the e-value reap, on the preliminary scores,
            // ungapped searches included
            let prelim_e = |h: &Hsp| {
                let c = h.context as usize;
                params::evalue(bp.stats.karlin[c].as_ref(), h.score, bp.stats.eff_searchsp[c],
                               o.gapped_calculation && bp.round_down)
            };
            let mut list: Vec<PHsp> = subject_hsps
                .into_iter()
                .map(|h| PHsp { evalue: prelim_e(&h), h, num_ident: 0 })
                .filter(|p| !(p.evalue > o.expect_value))
                .collect();
            if !o.gapped_calculation && !list.is_empty() {
                // s_BlastSearchEngine, ungapped: re-evaluation with
                // ambiguities on the whole subject, e-values again
                let hsps: Vec<Hsp> = list.iter().map(|p| p.h).collect();
                // decoded only over the HSPs' extents (all the re-evaluation
                // reads: decode_ranges.md §2.1)
                let check = std::env::var_os("BLAST_RS_WINDOW_CHECK").is_some();
                let windows: Vec<(usize, usize)> =
                    hsps.iter().map(|h| (h.s_off.max(0) as usize, h.s_end.max(0) as usize)).collect();
                let sb = tgt.blastna_search_windows(oid, &windows, check);
                let reeval = |sb: &[u8]| {
                    traceback::reevaluate_ungapped_list(&matrix, &bp.context.cutoff, o.percent_identity, q,
                                                        setup.nomask.as_deref(), sb, &hsps)
                };
                let r = reeval(&sb);
                if check {
                    assert!(r == reeval(&tgt.blastna_search(oid)), "BLAST_RS_WINDOW_CHECK: windowed re-evaluation differs");
                }
                list = r
                    .into_iter()
                    .map(|t| {
                        let h = t.coords();
                        PHsp { evalue: prelim_e(&h), h, num_ident: t.num_ident }
                    })
                    .collect();
            }
            list.retain(|p| !(p.evalue > o.expect_value));
            if !o.gapped_calculation && o.query_cov_hsp_perc > 0.0 {
                // Blast_HSPListReapByQueryCoverage (ungapped: here too)
                list.retain(|p| {
                    let ql = q.contexts[p.h.context as usize].len as i32;
                    !(query_coverage(p.h.q_off, p.h.q_end, ql) < o.query_cov_hsp_perc)
                });
            }
            if !list.is_empty() {
                if want {
                    so.prelim = Some(list.iter().map(|p| p.h).collect());
                }
                so.list = Some(list);
            }
        }
        out.push(so);
    }
    Ok(out)
}

/// A unit's results applied in BLAST's order: per chunk the digest batch
/// numbering, the saved total, the chunk and gapped events; per subject the
/// prelim event and the HSP writer.
pub(crate) fn commit(ctx: &Ctx, obs: &mut impl Observer, writer: &mut Writer, dg: &mut (i64, i64),
                     saved_total: &mut i64, outs: Vec<SubjOut>) {
    let q = &ctx.setup.query;
    for so in outs {
        for co in &so.chunks {
            let (digest_batch, last_oid) = dg;
            if so.oid as i64 <= *last_oid || *digest_batch < 0 {
                *digest_batch += 1;
            }
            *last_oid = so.oid as i64;
            *saved_total += co.saved as i64;
            if co.nseeds > 0 {
                obs.chunk(&ChunkDigest { batch: *digest_batch, qlen: q.blast_len(), oid: so.oid, seeds: co.nseeds,
                                         seed_hash: co.seed_hash, exts: co.exts, ext_hash: co.ext_hash,
                                         saved: co.saved });
            }
            if let Some((inits, tries, hsps)) = &co.gapped {
                obs.gapped(so.oid, inits, tries, hsps, &ctx.gs.gp, ctx.gs.cut);
            }
        }
        if let Some(h) = &so.prelim {
            obs.prelim(so.oid as u32, h);
        }
        if let Some(list) = so.list {
            writer.write(so.oid as u32, list, &|c| q.contexts[c as usize].len as i32);
        }
    }
}

/// Speculative hash units: (run, recomputed after a failed replay).
pub static SPEC_COUNTS: [std::sync::atomic::AtomicU64; 2] = [const { std::sync::atomic::AtomicU64::new(0) }; 2];

/// The schedule (`BLAST_RS_SCHED`): `chaos` (optionally `chaos:<seed>`)
/// runs a pseudo-random subset of a setup's units speculatively, in a
/// pseudo-random order, before the caller walks them in order validating
/// (hash) or taking them, running the rest for real: a one-core check of
/// every path of [`crate::seq::sched::caller_first`], hash validation failures
/// included.
fn chaos_seed() -> Option<u64> {
    let v = std::env::var("BLAST_RS_SCHED").ok()?;
    let rest = v.strip_prefix("chaos")?;
    Some(rest.strip_prefix(':').and_then(|x| x.parse().ok()).unwrap_or(0x5eed))
}

/// Items through [`crate::seq::sched::caller_first`], or with a chaos seed
/// through [`crate::seq::sched::chaos`] (one core, speculative results in a
/// shuffled order, real runs merged at random).
#[allow(clippy::too_many_arguments)]
fn drive_items<X: Send>(chaos: Option<u64>, pool: Option<&rayon::ThreadPool>, helpers: usize, n: usize, window: usize,
                        claim: crate::seq::sched::Claim, spec: impl Fn(usize) -> X + Sync,
                        step: impl FnMut(std::ops::Range<usize>, Option<X>) -> Result<(), String>)
                        -> Result<crate::seq::sched::CfStats, String> {
    match chaos {
        Some(seed) => crate::seq::sched::chaos(seed, n, spec, step),
        None => crate::seq::sched::caller_first(pool, helpers, n, window, claim, spec, step),
    }
}

/// One setup's preliminary search over every subject, unit by unit: each
/// unit run ([`run_unit`]), then committed in order ([`commit`]). `dg`:
/// the digest gates' (batch, last oid) count; `saved_total`: saved ungapped
/// extensions (the batch-size chain). `None` under `prelim_only`.
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_setup(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], setup: &QueryBatch, bp: &BatchParams,
                        opts: RunOptions, obs: &mut impl Observer, dg: &mut (i64, i64), saved_total: &mut i64)
                        -> Result<Option<Vec<Vec<List<PHsp>>>>, String> {
    let o = &r.core;
    let q = &setup.query;
    let (matrix, user_matrix) = (run.matrix, &run.user_matrix);
    let nq = setup.records.len();
    let mut writer = Writer::new(o, nq, r.warts_and_all);
    let t = std::time::Instant::now();
    // inside the run's pool the table is built in parallel (identical)
    let lookup = match run.th.pool() {
        Some(p) => p.install(|| build_lookup(q, o, &setup.segments))?,
        None => build_lookup(q, o, &setup.segments)?,
    };
    timing::add(3, t);
    obs.lookup(&lookup.plan);
    let (lut_wl, wl) = lookup.word_lengths();
    let wp = NaWordParams {
        word_length: wl as i32,
        lut_word_length: lut_wl as i32,
        window: o.window_size,
        scan_range: o.scan_range,
        masked_locations: wl > lut_wl && (lookup.plan.table == LutType::SmallNa || o.mask_at_hash),
        check_masks: true,
        exact_extension: user_matrix.is_some() || wl < 11,
    };
    let cut = NaCutoffs {
        x_dropoff: bp.context.x_dropoff.clone(),
        cutoff: bp.context.cutoff.clone(),
        reduced: bp.context.reduced_cutoff.clone(),
    };
    let kern = QueryKernels::new(q, &matrix, &cut.x_dropoff);
    let new_wf = || {
        let mut w = WordFinder::new(q, &lookup, &kern, wp, matrix, o.reward, o.penalty, cut.clone());
        if r.perf_mode {
            w.exact_diagonals();
        }
        w
    };
    let mut wf = new_wf();
    let first_ctx = usize::from(r.strand == Strand::Minus);
    let cuts = &bp.hit_cutoff[first_ctx..];
    let gs = GapSetup {
        gp: GappedParams {
            dp: matrix,
            gap_open: o.gap_open,
            gap_extend: o.gap_extend,
            x_dropoff: bp.gap_x_dropoff,
            cutoff: bp.hit_cutoff.clone(),
            min_diag_separation: o.min_diag_separation,
            greedy: (o.prelim_gap_ext == GREEDY).then_some(GreedyScoring {
                reward: o.reward,
                penalty: o.penalty,
                gap_open: o.gap_open,
                gap_extend: o.gap_extend,
            }),
        },
        cut: (*cuts.iter().min().unwrap(), *cuts.iter().max().unwrap(), cuts.iter().fold(0u64, |h, &c| mix(h, c as u32))),
    };
    let cq = CompressedQuery::new(q);
    let ctx = Ctx {
        r, tgt, setup, bp, lookup: &lookup, cq: &cq, wp, gs: &gs, matrix, opts, events: digests(obs),
        // the gapped DPs in SIMD waves (one pending extension per chunk per
        // round, so no DP runs that BLAST's containment test would skip)
        lanes: o.gapped_calculation && gs.gp.greedy.is_none() && !opts.prelim_only,
    };
    let mut scratch = run.scratch();
    let t_units = std::time::Instant::now();
    let units = units(tgt, oids, run.threads);
    let chaos = chaos_seed();
    let hash = wf.hash_mode();
    // a setup of one unit runs on the calling thread (nothing to split)
    let pool = run.th.pool().filter(|_| units.len() > 1);
    // offsets each unit starts at (hash units run away from their
    // predecessors, at their true offsets)
    let unit_offsets_wraps = || {
        let mut offs = Vec::with_capacity(units.len());
        let mut wraps = Vec::with_capacity(units.len());
        let mut off = wf.offset();
        for u in &units {
            offs.push(off);
            let mut wrapped = false;
            for &oid in &oids[u.clone()] {
                for (c, _) in tgt.subject_chunks(oid).0 {
                    // Blast_ExtendWordExit clears the table when it resets
                    wrapped |= off >= i32::MAX / 4;
                    off = WordFinder::next_offset(off, c.length, wp.window);
                }
            }
            wraps.push(wrapped);
        }
        (offs, wraps)
    };
    let unit_offsets = || unit_offsets_wraps().0;
    let helpers = run.th.helpers();
    let window = 4 * run.threads;
    let check = std::env::var_os("BLAST_RS_HASHCHECK").is_some();
    // worker state (a word finder and the DP buffers) for speculative
    // runs, reused: a run takes one from the stack (or builds one)
    let states: std::sync::Mutex<Vec<(WordFinder, ScratchGuard)>> = std::sync::Mutex::new(Vec::new());
    let take_state = || states.lock().unwrap().pop().unwrap_or_else(|| (new_wf(), run.scratch()));
    let give_state = |st| states.lock().unwrap().push(st);
    let stats = if chaos.is_none() && pool.is_none() {
        // one thread: the serial loop; with BLAST_RS_HASHSTAT a shadow word
        // finder runs each unit speculatively (measurement, M9 design)
        let mut hs = hashstat::Stat::new(&mut wf, new_wf);
        for u in &units {
            let outs = run_unit(&ctx, &mut wf, &mut hs, &mut scratch, &oids[u.clone()])?;
            commit(&ctx, obs, &mut writer, dg, saved_total, outs);
        }
        crate::seq::sched::CfStats { real: units.len() as u64, ..Default::default() }
    } else if wf.one_hit_hash() {
        // one-hit diagonal hash (docs/parallel_proposals/replay_cost.md
        // Theorem C): a unit run against the real per-bucket cell counts is
        // exact; helpers assume the last committed counts (a lower bound);
        // in order, a unit is valid if every bucket it pushed into had its
        // assumed count right, else it reruns with the real counts. The
        // caller keeps 512 counts, no table, no log.
        let (offs, wraps) = unit_offsets_wraps();
        // the first unit whose counts can't be assumed from before it: after
        // a unit whose offset wrapped (Blast_ExtendWordExit clears the table)
        let mut min_head = vec![0usize; units.len()];
        for k in 1..units.len() {
            min_head[k] = if wraps[k - 1] { k } else { min_head[k - 1] };
        }
        let committed: std::sync::Arc<Vec<std::sync::atomic::AtomicU32>> =
            std::sync::Arc::new((0..512).map(|_| std::sync::atomic::AtomicU32::new(0)).collect());
        let head = std::sync::Arc::new(std::sync::atomic::AtomicUsize::new(0));
        let mut l = vec![0u32; 512];
        // the caller's real runs: on the real table (`wf`, BLAST's serial
        // path, with l read off its chains) while every unit so far ran for
        // real; after it takes a helper's unit the table is no longer the
        // serial one, and its real runs are counted runs on `cwf`
        let mut table_real = true;
        let mut cwf: Option<WordFinder> = None;
        let mut chk = check.then(&new_wf);
        drive_items(chaos, pool, helpers, units.len(), window, crate::seq::sched::Claim::Near, |k| {
            let cm = crate::extend::ungapped::Committed { counts: committed.clone(), head: head.clone(),
                                                          min_head: min_head[k] };
            let assumed: Vec<u32> = (0..512).map(|b| cm.bound(b)).collect();
            let (mut w, mut sc) = take_state();
            w.begin_counted_unit(offs[k], &assumed, Some(cm));
            let r = run_unit(&ctx, &mut w, &mut None, &mut sc, &oids[units[k].clone()]);
            let co = w.take_counted();
            give_state((w, sc));
            (r, co)
        }, |ks, x| {
            let k = ks.start;
            // the oids of units ks (one unit, or a merged run of them)
            let span = &oids[units[k].start..units[ks.end - 1].end];
            let valid = match x {
                Some((r, co)) => {
                    let outs = r?;
                    SPEC_COUNTS[0].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                    match co.validate(&l) {
                        Some(p) => {
                            for b in 0..512 {
                                l[b] += p[b];
                            }
                            Some(outs)
                        }
                        None => {
                            SPEC_COUNTS[1].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            None
                        }
                    }
                }
                None => None,
            };
            let outs = match valid {
                Some(outs) => {
                    table_real = false;
                    outs
                }
                None if table_real => {
                    debug_assert_eq!(wf.offset(), offs[k]);
                    let outs = run_unit(&ctx, &mut wf, &mut None, &mut scratch, span)?;
                    l = wf.chain_lengths();
                    outs
                }
                None => {
                    let w = cwf.get_or_insert_with(&new_wf);
                    w.begin_counted_unit(offs[k], &l, None);
                    let outs = run_unit(&ctx, w, &mut None, &mut scratch, span)?;
                    l = w.take_counted().exact_counts(&l);
                    outs
                }
            };
            for b in 0..512 {
                committed[b].store(l[b], std::sync::atomic::Ordering::Release);
            }
            head.store(ks.end, std::sync::atomic::Ordering::Release);
            if let Some(c) = chk.as_mut() {
                // BLAST_RS_HASHCHECK: the unit on a real table, in order
                c.set_offset(offs[k]);
                let mut sc = Scratch::default();
                let want = run_unit(&ctx, c, &mut None, &mut sc, span)?;
                assert_eq!(format!("{want:?}"), format!("{outs:?}"), "BLAST_RS_HASHCHECK: unit {k} output");
                assert_eq!(c.chain_lengths(), l, "BLAST_RS_HASHCHECK: unit {k} bucket counts");
            }
            commit(&ctx, obs, &mut writer, dg, saved_total, outs);
            Ok(())
        })?
    } else if hash {
        // the two-hit diagonal hash (docs/plan.md M9 T3): helpers run units
        // speculatively (stale old cells assumed, every hash operation
        // logged) at their true starting offsets; in order, the caller
        // replays each log against the real table and takes the unit if
        // every decision matches, else runs it for real. The caller's own
        // units (unit 0 always) run on the real table: no log, no replay.
        let offs = unit_offsets();
        drive_items(chaos, pool, helpers, units.len(), window, crate::seq::sched::Claim::Near, |k| {
            let (mut w, mut sc) = take_state();
            w.begin_spec_unit(offs[k]);
            let r = run_unit(&ctx, &mut w, &mut None, &mut sc, &oids[units[k].clone()]);
            let log = w.take_oplog();
            give_state((w, sc));
            (r, log)
        }, |ks, x| {
            let k = ks.start;
            let span = &oids[units[k].start..units[ks.end - 1].end];
            let mut valid = None;
            if let Some((r, log)) = x {
                let outs = r?;
                SPEC_COUNTS[0].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                wf.set_offset(offs[k]);
                if wf.replay(&log) {
                    valid = Some(outs);
                } else {
                    SPEC_COUNTS[1].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                }
            }
            let outs = match valid {
                Some(outs) => outs,
                None => {
                    wf.set_offset(offs[k]);
                    run_unit(&ctx, &mut wf, &mut None, &mut scratch, span)?
                }
            };
            commit(&ctx, obs, &mut writer, dg, saved_total, outs);
            Ok(())
        })?
    } else {
        // array/exact (no state crosses a unit, docs/plan.md M9 T0): every
        // unit from a reset word finder, the caller's included
        drive_items(chaos, pool, helpers, units.len(), window, crate::seq::sched::Claim::Far, |k| {
            let (mut w, mut sc) = take_state();
            w.reset_unit();
            let r = run_unit(&ctx, &mut w, &mut None, &mut sc, &oids[units[k].clone()]);
            give_state((w, sc));
            r
        }, |ks, x| {
            let outs = match x {
                Some(r) => r?,
                None => {
                    wf.reset_unit();
                    run_unit(&ctx, &mut wf, &mut None, &mut scratch, &oids[units[ks.start].start..units[ks.end - 1].end])?
                }
            };
            commit(&ctx, obs, &mut writer, dg, saved_total, outs);
            Ok(())
        })?
    };
    crate::seq::sched::record(&stats);
    timing::add(4, t_units);
    if opts.prelim_only {
        return Ok(None);
    }
    Ok(Some(writer.finish(nq)))
}
