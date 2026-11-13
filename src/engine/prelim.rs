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
    /// the chunk's gapped DP results (tries, HSPs), once its DPs ran (the
    /// unpacked bases are dropped then)
    pub(crate) dp: Option<(Vec<gapped::Try>, Vec<Hsp>)>,
}

/// Readable padding around an unpacked subject chunk (the SIMD ungapped
/// kernel reads fixed-width blocks past both ends).
pub(crate) const PAD: usize = crate::seq::packed::PAD;

/// A subject chunk's 2-bit bases unpacked to one byte each, with `PAD`
/// zero bytes before and after.
pub(crate) fn unpack_padded(packed: &[u8], len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 2 * PAD);
    v.resize(PAD, 0);
    // a byte holds 4 bases, first in the high bits: one table lookup per
    // byte instead of a shift and mask per base (same bytes)
    static T: std::sync::OnceLock<[[u8; 4]; 256]> = std::sync::OnceLock::new();
    let t = T.get_or_init(|| std::array::from_fn(|b| [(b >> 6) as u8 & 3, (b >> 4) as u8 & 3, (b >> 2) as u8 & 3, b as u8 & 3]));
    for &b in &packed[..len / 4] {
        v.extend_from_slice(&t[b as usize]);
    }
    v.extend((len / 4 * 4..len).map(|i| crate::seq::packed::base_at(packed, i)));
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
    /// the traceback's decoded subject windows, reused across groups
    pub(crate) wins: crate::seq::packed::SubjArena,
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

/// The bytes a unit holds (unpacked subject chunks and initial HSPs) before
/// it runs the gapped DPs of the chunks scanned so far and finishes the
/// subjects scanned to their end: a memory bound per thread, never an
/// output change. 4 MB measured as fast as 16 and 64 MB on zf (5 Mb chunks) and
/// 16S (small subjects), and zf at 8 threads holds 0.66 GB instead of 1.3
/// (2026-11-13). `BLAST_RS_WAVE_BYTES` overrides it (tests: 1 = every chunk).
fn wave_bytes() -> usize {
    static B: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *B.get_or_init(|| std::env::var("BLAST_RS_WAVE_BYTES").ok().and_then(|v| v.parse().ok()).unwrap_or(4 << 20))
}

/// One unit: the scan and the ungapped stage per subject chunk (diagonal
/// state in `wf`, carried in order), the gapped DPs in SIMD waves over the
/// chunks scanned (every `wave_bytes` of unpacked bases, and at the end),
/// then per subject the chunk merge, prelim e-values and reap. Pure: every
/// order-dependent effect (observer, digest numbering, the writer) is
/// returned as data for [`commit`].
pub(crate) fn run_unit(ctx: &Ctx, wf: &mut WordFinder, scratch: &mut Scratch, oids: &[usize])
                       -> Result<Vec<SubjOut>, String> {
    let (r, tgt, setup) = (ctx.r, ctx.tgt, ctx.setup);
    let o = &r.core;
    let q = &setup.query;
    let (lookup, cq) = (ctx.lookup, ctx.cq);
    let want = ctx.events;
    // phase A: scan and ungapped, subject chunk after subject chunk; the
    // gapped DPs of the chunks scanned so far (run_dps) whenever their
    // unpacked bases pass the budget, and at the end
    let budget = wave_bytes();
    let mut held = 0usize;
    let mut out: Vec<SubjOut> = Vec::with_capacity(oids.len());
    let mut group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)> = Vec::new();
    for &oid in oids {
        let packed = tgt.packed(oid);
        let (cks, masked) = tgt.subject_chunks(oid);
        group.push((oid, Vec::with_capacity(cks.len())));
        for (c, overlap) in cks {
            if held >= budget {
                // the DPs so far, then every subject scanned to its end
                // (all but the current one) finished and released
                run_dps(ctx, scratch, &mut group);
                let done: Vec<_> = group.drain(..group.len() - 1).collect();
                out.extend(finish_group(ctx, done));
                held = 0;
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
            // exact extensions read the packed bases (the SIMD kernel) until
            // they have walked as many bases as the chunk holds, measured
            // as the kernel's minimum walk per extension (a 16-base block
            // each way); then the chunk is decoded once and read as bytes.
            // Long, sparsely hit chunks (genomes) stay packed; short, densely
            // hit ones (repeat libraries) are decoded. Without a SIMD
            // kernel the chunk is decoded on its first seed.
            let bytes = wf.needs_bytes();
            let (c0, walk) = (wf.exact_calls(), (clen as u64).div_ceil(32));
            if clen > 0 {
                lookup.scan(q, cq, s, clen, ranges, |qo, so, range| {
                    if want {
                        nseeds += 1;
                        sh = mix(mix(mix(sh, oid as u32), qo), so);
                    }
                    if bytes && unpacked.is_none() {
                        unpacked = Some(unpack_padded(s, clen));
                    }
                    let hit = {
                        let view = match &unpacked {
                            Some(b) => SubjectView { packed: s, len: clen, bases: Some(&b[PAD..PAD + clen]),
                                                     padded: Some((&b[..], PAD)) },
                            None => SubjectView::packed(s, clen),
                        };
                        wf.hit(&view, qo, so, range)
                    };
                    if unpacked.is_none() && wf.exact_calls() - c0 >= walk {
                        unpacked = Some(unpack_padded(s, clen));
                    }
                    if let Some(e) = hit {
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
            // the gapped DPs read the packed bases; only greedy extension
            // (megablast) still reads decoded ones
            if !o.gapped_calculation || inits.is_empty() || ctx.gs.gp.greedy.is_none() {
                unpacked = None;
            } else if unpacked.is_none() {
                unpacked = Some(unpack_padded(s, clen));
            }
            held += unpacked.as_ref().map_or(0, Vec::len) + inits.len() * std::mem::size_of::<InitHsp>();
            group.last_mut().unwrap().1.push((ChunkWork { offset: c.offset, overlap, clen, unpacked, inits, dp: None },
                                              ChunkOut { nseeds, seed_hash: sh, exts: ne, ext_hash: eh, saved,
                                                         gapped: None }));
        }
    }
    run_dps(ctx, scratch, &mut group);
    out.extend(finish_group(ctx, group));
    Ok(out)
}

/// The gapped DPs of every chunk in `group` that holds unpacked bases and
/// initial HSPs and has not run them: in SIMD waves over those chunks in
/// subject/chunk order (or per chunk without lanes). Their bases are
/// dropped. Which chunks share a wave changes only the kernel path and
/// lane fill, never a result (docs/parallel_proposals/unit_sizing.md §1.2),
/// so a unit may run them at any chunk boundary.
fn run_dps(ctx: &Ctx, scratch: &mut Scratch, group: &mut [(usize, Vec<(ChunkWork, ChunkOut)>)]) {
    let (q, gs) = (&ctx.setup.query, ctx.gs);
    if !ctx.r.core.gapped_calculation {
        return;
    }
    let ready = |w: &ChunkWork| w.dp.is_none() && !w.inits.is_empty();
    let tgt = ctx.tgt;
    let subject = chunk_bases;
    if ctx.lanes {
        let mut subjects: Vec<(gapped::Sb, Vec<InitHsp>)> = Vec::new();
        let mut taken: Vec<(usize, usize)> = Vec::new();
        for (gi, (oid, works)) in group.iter_mut().enumerate() {
            for (wi, (w, _)) in works.iter_mut().enumerate().filter(|(_, (w, _))| ready(w)) {
                let inits = std::mem::take(&mut w.inits);
                subjects.push((subject(tgt, *oid, w), inits));
                taken.push((gi, wi));
            }
        }
        if subjects.is_empty() {
            return;
        }
        let res = gapped::run_subjects_waves(&mut scratch.lanes, &mut scratch.ws, &gs.gp, q, &mut subjects);
        // the sorted initial HSPs and the results go back to their chunks
        let inits: Vec<Vec<InitHsp>> = subjects.into_iter().map(|(_, v)| v).collect();
        for (((gi, wi), inits), r) in taken.into_iter().zip(inits).zip(res) {
            let w = &mut group[gi].1[wi].0;
            w.inits = inits;
            w.dp = Some(r);
            w.unpacked = None;
        }
    } else {
        for (oid, works) in group.iter_mut() {
            for (w, _) in works.iter_mut().filter(|(w, _)| ready(w)) {
                let mut inits = std::mem::take(&mut w.inits);
                inits.sort_by(gapped::compare_init);
                w.dp = Some(gapped::run_subject_s::<false>(&mut scratch.ws, &gs.gp, q, subject(tgt, *oid, w), &mut inits));
                w.inits = inits;
                w.unpacked = None;
            }
        }
    }
}

/// A chunk's bases for the gapped DPs: decoded (greedy extension) or the
/// database's packed bytes (chunks start on a 4-base boundary).
fn chunk_bases<'a>(tgt: &'a Target, oid: usize, w: &'a ChunkWork) -> gapped::Sb<'a> {
    match &w.unpacked {
        Some(b) => gapped::Sb::Bytes(&b[PAD..PAD + w.clen]),
        None => gapped::Sb::Packed(&tgt.packed(oid)[w.offset as usize / 4..], w.clen),
    }
}

/// Per subject of a unit (every chunk's DPs done): the chunk merge, prelim
/// e-values and reap.
fn finish_group(ctx: &Ctx, group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)>) -> Vec<SubjOut> {
    let (r, tgt, setup, bp) = (ctx.r, ctx.tgt, ctx.setup, ctx.bp);
    let o = &r.core;
    let q = &setup.query;
    let (opts, matrix) = (ctx.opts, ctx.matrix);
    let want = ctx.events;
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
                let (tries, mut hsps) = w.dp.take().expect("run_dps ran every chunk's DPs");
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
                // reads: decode_ranges.md §2.1), into compact windows
                let check = std::env::var_os("BLAST_RS_WINDOW_CHECK").is_some();
                thread_local! {
                    static AR: std::cell::RefCell<crate::seq::packed::SubjArena> = Default::default();
                }
                let r = AR.with_borrow_mut(|ar| {
                    let n = tgt.len(oid);
                    let mut ext: Vec<(usize, usize)> =
                        hsps.iter().map(|h| (h.s_off.max(0) as usize, h.s_end.max(0) as usize)).collect();
                    let mut w = std::mem::take(&mut ar.ranges);
                    crate::seq::packed::sb_windows(&mut ext, n, 0, &mut w);
                    ar.ranges = w;
                    ar.clear();
                    tgt.decode_windows(oid, ar);
                    let reeval = |sb: crate::seq::packed::Subj| {
                        traceback::reevaluate_ungapped_list(&matrix, &bp.context.cutoff, o.percent_identity, q,
                                                            setup.nomask.as_deref(), sb, &hsps)
                    };
                    let r = reeval(ar.subj(0));
                    if check {
                        let whole = tgt.blastna_search(oid);
                        assert!(r == reeval(crate::seq::packed::Subj::whole(&whole)),
                                "BLAST_RS_WINDOW_CHECK: windowed re-evaluation differs");
                    }
                    r
                });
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
    out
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

/// The schedule (`BLAST_RS_SCHED`): `chaos` (optionally `chaos:<seed>`)
/// runs a pseudo-random subset of an array/exact setup's units as helpers
/// would, in a pseudo-random order, before the caller walks them in order
/// taking them and running the rest (merged at random): a one-core check of
/// every path of `seq::sched::caller_first`.
fn chaos_seed() -> Option<u64> {
    let v = std::env::var("BLAST_RS_SCHED").ok()?;
    let rest = v.strip_prefix("chaos")?;
    Some(rest.strip_prefix(':').and_then(|x| x.parse().ok()).unwrap_or(0x5eed))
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
            tries: digests(obs),
        },
        cut: (*cuts.iter().min().unwrap(), *cuts.iter().max().unwrap(), cuts.iter().fold(0u64, |h, &c| mix(h, c as u32))),
    };
    let cq = CompressedQuery::new(q);
    let ctx = Ctx {
        r, tgt, setup, bp, lookup: &lookup, cq: &cq, gs: &gs, matrix, opts, events: digests(obs),
        // the gapped DPs in SIMD waves (one pending extension per chunk per
        // round, so no DP runs that BLAST's containment test would skip)
        lanes: o.gapped_calculation && gs.gp.greedy.is_none() && !opts.prelim_only,
    };
    let mut scratch = run.scratch();
    let t_units = std::time::Instant::now();
    // the diagonal hash carries state from subject to subject, so a hash
    // setup's units run in order on this thread (no speculation: real
    // workloads are parallel across queries and calls); array and exact
    // tables carry nothing across units (docs/plan.md M9 T0)
    let hash = wf.hash_mode();
    let units = units(tgt, oids, if hash { 1 } else { run.threads });
    let chaos = chaos_seed().filter(|_| !hash);
    // a setup of one unit runs on the calling thread (nothing to split)
    let pool = run.th.pool().filter(|_| units.len() > 1 && !hash);
    let stats = if chaos.is_none() && pool.is_none() {
        for u in &units {
            let outs = run_unit(&ctx, &mut wf, &mut scratch, &oids[u.clone()])?;
            commit(&ctx, obs, &mut writer, dg, saved_total, outs);
        }
        crate::seq::sched::CfStats { real: units.len() as u64, ..Default::default() }
    } else {
        // units from a reset word finder, the caller's included; helper
        // state (a word finder and the DP buffers) reused from a stack
        let states: std::sync::Mutex<Vec<(WordFinder, ScratchGuard)>> = std::sync::Mutex::new(Vec::new());
        let spec = |k: usize| {
            let (mut w, mut sc) = states.lock().unwrap().pop().unwrap_or_else(|| (new_wf(), run.scratch()));
            w.reset_unit();
            let r = run_unit(&ctx, &mut w, &mut sc, &oids[units[k].clone()]);
            states.lock().unwrap().push((w, sc));
            r
        };
        let step = |ks: std::ops::Range<usize>, x: Option<Result<Vec<SubjOut>, String>>| {
            let outs = match x {
                Some(r) => r?,
                None => {
                    wf.reset_unit();
                    run_unit(&ctx, &mut wf, &mut scratch, &oids[units[ks.start].start..units[ks.end - 1].end])?
                }
            };
            commit(&ctx, obs, &mut writer, dg, saved_total, outs);
            Ok(())
        };
        match chaos {
            Some(seed) => crate::seq::sched::chaos(seed, units.len(), spec, step)?,
            None => crate::seq::sched::caller_first(pool, run.th.helpers(), units.len(), 4 * run.threads, spec, step)?,
        }
    };
    crate::seq::sched::record(&stats);
    timing::add(4, t_units);
    if opts.prelim_only {
        return Ok(None);
    }
    Ok(Some(writer.finish(nq)))
}
