//! Preliminary search: seeding, ungapped and gapped extension per subject
//! chunk, grouped into units that threads can run independently and that
//! are committed in BLAST's order.

#![allow(unused_imports)]
use super::*;

/// One subject chunk between the scan and the gapped phase of a unit.
pub(crate) struct ChunkWork {
    pub(crate) offset: i32,
    pub(crate) overlap: i32,
    pub(crate) clen: usize,
    pub(crate) inits: Vec<InitHsp>,
    /// Gapped DP results (tries, HSPs), once they have run.
    pub(crate) dp: Option<(Vec<gapped::Try>, Vec<Hsp>)>,
}

/// Readable padding around an unpacked subject chunk. The SIMD ungapped
/// kernel reads fixed-width blocks past both ends.
pub(crate) const PAD: usize = crate::seq::packed::PAD;

/// Unpacks a chunk's 2-bit bases to one byte each, with `PAD` zero bytes
/// on both sides.
pub(crate) fn unpack_padded(packed: &[u8], len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 2 * PAD);
    v.resize(PAD, 0);
    crate::seq::packed::unpack_into(packed, 0, len, &mut v);
    v.resize(len + 2 * PAD, 0);
    v
}

/// State shared by every unit of one setup.
pub(crate) struct Ctx<'a> {
    pub(crate) r: &'a Resolved,
    pub(crate) tgt: &'a Target,
    pub(crate) setup: &'a QueryBatch,
    pub(crate) bp: &'a BatchParams,
    /// One lookup table per seed class.
    pub(crate) lookups: &'a [Lookup],
    pub(crate) cq: &'a CompressedQuery<'a>,
    pub(crate) gs: &'a GapSetup,
    pub(crate) matrix: [[i32; 16]; 16],
    pub(crate) opts: RunOptions,
    /// Record digests and stage events for the observer.
    pub(crate) events: bool,
    /// Run the gapped DPs in SIMD waves.
    pub(crate) lanes: bool,
}

/// Per-thread buffers for the gapped stage.
#[derive(Default)]
pub(crate) struct Scratch {
    pub(crate) ws: gapped::Workspace,
    pub(crate) lanes: crate::extend::gapped::lanes::Engine,
    /// The traceback's decoded subject windows, reused across groups.
    pub(crate) wins: crate::seq::packed::SubjArena,
}

/// One subject chunk's results. Counts are always recorded because the
/// digest batch numbering and the saved total need every chunk.
#[derive(Debug)]
pub(crate) struct ChunkOut {
    pub(crate) nseeds: u64,
    pub(crate) seed_hash: u64,
    pub(crate) exts: u64,
    pub(crate) ext_hash: u64,
    pub(crate) saved: u64,
    pub(crate) gapped: Option<(Vec<InitHsp>, Vec<gapped::Try>, Vec<Hsp>)>,
}

/// One subject's results.
#[derive(Debug)]
pub(crate) struct SubjOut {
    pub(crate) oid: usize,
    pub(crate) chunks: Vec<ChunkOut>,
    /// Prelim HSPs for the observer.
    pub(crate) prelim: Option<Vec<Hsp>>,
    /// The list for the HSP writer.
    pub(crate) list: Option<Vec<PHsp>>,
}

/// A unit is a run of consecutive subjects, up to this many bases or
/// subjects. Unit boundaries never depend on scheduling.
const UNIT_BASES: usize = 64 << 20;
const UNIT_SUBJECTS: usize = 4096;
/// Smallest unit when cutting for threads, to keep SIMD waves full.
pub(crate) const MIN_UNIT_BASES: usize = 256 << 10;

/// Cuts the setup's subjects into units of [`Piece`]s.
///
/// With more than one thread, units are smaller (about four per thread)
/// and a subject longer than a unit is split at BLAST's subject chunk
/// boundaries. That is safe because a chunk's search carries no state from
/// the previous chunk: `subject_done_len` clears the exact diagonals, array
/// offsets only grow, and hash setups are never split. A split subject is
/// finished in [`commit`] once all its chunks are in.
/// BLAST_RS_UNIT_BASES overrides the unit size; output does not depend on it.
pub(crate) fn units(tgt: &Target, oids: &[usize], threads: usize) -> Vec<Vec<Piece>> {
    let total: usize = oids.iter().map(|&o| tgt.plan_len(o)).sum();
    let auto = if threads > 1 { (total / (4 * threads)).clamp(MIN_UNIT_BASES, UNIT_BASES) } else { UNIT_BASES };
    let unit_bases = std::env::var("BLAST_RS_UNIT_BASES").ok().and_then(|v| v.parse().ok()).unwrap_or(auto);
    let mut out: Vec<Vec<Piece>> = Vec::new();
    let mut cur: Vec<Piece> = Vec::new();
    let mut bases = 0usize;
    for &oid in oids {
        let n = tgt.plan_len(oid);
        if threads > 1 && n > unit_bases {
            let (cks, _) = tgt.subject_chunks(oid);
            if cks.len() > 1 {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                    bases = 0;
                }
                let nck = cks.len();
                let (mut a, mut b) = (0usize, 0usize);
                for (k, (c, _)) in cks.iter().enumerate() {
                    b += c.length.max(0) as usize;
                    if b >= unit_bases || k + 1 == nck {
                        out.push(vec![Piece { oid, ck: a..k + 1, nck }]);
                        (a, b) = (k + 1, 0);
                    }
                }
                continue;
            }
        }
        if !cur.is_empty() && (bases >= unit_bases || cur.len() >= UNIT_SUBJECTS) {
            out.push(std::mem::take(&mut cur));
            bases = 0;
        }
        cur.push(Piece { oid, ck: 0..usize::MAX, nck: usize::MAX });
        bases += n;
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    out
}

/// A unit's share of one subject: chunks `ck` out of `nck`. `nck ==
/// usize::MAX` means the whole subject.
#[derive(Clone, Debug)]
pub(crate) struct Piece {
    pub(crate) oid: usize,
    pub(crate) ck: std::ops::Range<usize>,
    pub(crate) nck: usize,
}

impl Piece {
    fn whole(&self) -> bool {
        self.nck == usize::MAX || (self.ck.start == 0 && self.ck.end >= self.nck)
    }
}

/// A unit's result per piece: a finished subject, or the chunks of a split
/// subject, finished at commit.
pub(crate) enum UOut {
    Done(SubjOut),
    Part { oid: usize, first: usize, nck: usize, works: Vec<(ChunkWork, ChunkOut)> },
}

/// Pieces of split subjects waiting for the rest of their chunks.
pub(crate) type Pending = std::collections::HashMap<usize, Vec<(usize, Vec<(ChunkWork, ChunkOut)>)>>;

/// Finishes the whole subjects of `group` and passes on the chunks of split
/// subjects, in order.
fn finalize(ctx: &Ctx, group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)>, pieces: Vec<Piece>) -> Vec<UOut> {
    let t = timing::on().then(std::time::Instant::now);
    let r = finalize_in(ctx, group, pieces);
    if let Some(t) = t {
        timing::stage(3, t);
    }
    r
}

fn finalize_in(ctx: &Ctx, group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)>, pieces: Vec<Piece>) -> Vec<UOut> {
    let mut out = Vec::with_capacity(group.len());
    let mut run: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)> = Vec::new();
    for (g, m) in group.into_iter().zip(pieces) {
        if m.whole() {
            run.push(g);
        } else {
            out.extend(finish_group(ctx, std::mem::take(&mut run)).into_iter().map(UOut::Done));
            out.push(UOut::Part { oid: g.0, first: m.ck.start, nck: m.nck, works: g.1 });
        }
    }
    out.extend(finish_group(ctx, run).into_iter().map(UOut::Done));
    out
}

/// Initial-HSP bytes a unit may hold before running the pending gapped DPs.
/// Bounds memory per thread without affecting output.
/// BLAST_RS_WAVE_BYTES overrides it; 1 runs the DPs after every chunk.
fn wave_bytes() -> usize {
    static B: std::sync::OnceLock<usize> = std::sync::OnceLock::new();
    *B.get_or_init(|| std::env::var("BLAST_RS_WAVE_BYTES").ok().and_then(|v| v.parse().ok()).unwrap_or(4 << 20))
}

/// `unpack_padded`, kept out of line from the per-hit path.
#[cold]
#[inline(never)]
fn unpack_padded_cold(s: &[u8], clen: usize) -> Vec<u8> {
    unpack_padded(s, clen)
}

/// Runs one unit: scan and ungapped extension per chunk, gapped DPs in SIMD
/// waves, then per subject the chunk merge, prelim e-values and reap.
/// Order-dependent effects (observer, digest numbering, the writer) are
/// returned as data for [`commit`], so units can run in any order.
pub(crate) fn run_unit(ctx: &Ctx, wfs: &mut [WordFinder], scratch: &mut Scratch, pieces: &[Piece])
                       -> Result<Vec<UOut>, String> {
    let (tgt, setup) = (ctx.tgt, ctx.setup);
    let q = &setup.query;
    let cq = ctx.cq;
    let want = ctx.events;
    // Scan chunk by chunk. Whenever the held initial HSPs pass the budget,
    // run the pending gapped DPs.
    let budget = wave_bytes();
    let tm = timing::on();
    let scan_only = scan_only();
    let mut held = 0usize;
    let mut out: Vec<UOut> = Vec::with_capacity(pieces.len());
    let mut group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)> = Vec::new();
    let mut metas: Vec<Piece> = Vec::new();
    for pc in pieces {
        let oid = pc.oid;
        let packed = tgt.packed(oid);
        let (cks, masked) = tgt.subject_chunks(oid);
        let (skip, take) = if pc.nck == usize::MAX { (0, cks.len()) } else { (pc.ck.start, pc.ck.len()) };
        group.push((oid, Vec::with_capacity(take)));
        metas.push(pc.clone());
        for (c, overlap) in cks.into_iter().skip(skip).take(take) {
            if held >= budget {
                // Run the DPs so far and finish every subject except the
                // current one.
                run_dps(ctx, scratch, &mut group);
                let done: Vec<_> = group.drain(..group.len() - 1).collect();
                let dm: Vec<_> = metas.drain(..metas.len() - 1).collect();
                out.extend(finalize(ctx, done, dm));
                held = 0;
            }
            let t_chunk = tm.then(std::time::Instant::now);
            let mut nhit = 0u64;
            let s = &packed[c.offset as usize / 4..];
            let ranges = masked.then_some(&c.ranges[..]);
            // A hard-masked chunk can be empty, or of negative length with
            // overlapping masks.
            let clen = c.length.max(0) as usize;
            let (mut nseeds, mut sh, mut ne, mut eh, mut saved) = (0u64, 0u64, 0u64, 0u64, 0u64);
            let mut inits: Vec<InitHsp> = Vec::new();
            // Unpacked, padded copy of the chunk for exact extensions,
            // dropped at the end of the chunk.
            let mut unpacked: Option<Vec<u8>> = None;
            // Exact extensions read packed bases with the SIMD kernel until
            // they have walked as many bases as the chunk holds, counting
            // 32 bases per extension. After that the chunk is decoded once.
            // Long, sparsely hit chunks stay packed and short, densely hit
            // ones get decoded. Without a SIMD kernel the chunk is decoded
            // on its first seed. The walk is counted over all seed classes.
            let bytes = wfs[0].needs_bytes();
            let walk = (clen as u64).div_ceil(32);
            let c0: u64 = wfs.iter().map(|w| w.exact_calls()).sum();
            for k in 0..wfs.len() {
                if clen == 0 {
                    break;
                }
                let lookup = &ctx.lookups[k];
                let others: u64 = wfs.iter().enumerate().filter(|&(j, _)| j != k).map(|(_, w)| w.exact_calls()).sum();
                let wf = &mut wfs[k];
                if wf.rule_mode() && !scan_only && ranges.is_none() {
                    // Run rule: each seed decided in scan order.
                    if unpacked.is_none() {
                        unpacked = Some(unpack_padded_cold(s, clen));
                    }
                    let b = unpacked.as_deref().unwrap();
                    let view = SubjectView { packed: s, len: clen, decoded: Some((b, PAD)) };
                    wf.rule_reset();
                    // Run starts only, straight from the scan when the
                    // lookup allows.
                    let st = wf.start_table();
                    let known = st.is_some();
                    // Seeds the fast pre-check settles below the cutoff add
                    // no output; the scan drops them. Not when counting
                    // seeds for digests.
                    let pf = wf.prefilter().filter(|_| !want);
                    let mut each = |qo: u32, so: u32, _range: u32| {
                        if want {
                            nseeds += 1;
                            sh = mix(mix(mix(sh, oid as u32), qo), so);
                        }
                        nhit += 1;
                        if let Some(e) = wf.rule_hit(&view, qo, so, known) {
                            if e.saved {
                                saved += 1;
                                inits.push(InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start,
                                                     s_start: e.s_start, length: e.length, score: e.score });
                            }
                            if want {
                                let mut x = eh;
                                for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length] {
                                    x = mix(x, v as u32);
                                }
                                eh = mix(x, e.score as u32);
                                ne += 1;
                            }
                        }
                    };
                    match st {
                        Some(t) => match &pf {
                            Some(p) => lookup.scan_starts(t, s, clen, |qo, so| p.drops(b, PAD, clen, qo, so), &mut each),
                            None => lookup.scan_starts(t, s, clen, |_, _| false, &mut each),
                        },
                        None => lookup.scan(q, cq, s, clen, ranges, &mut each),
                    }
                    continue;
                }
                if wf.sweep_mode() && !scan_only {
                    // Sort-and-sweep: seeds are buffered in blocks, and saved
                    // extensions put back in scan order.
                    let mut blk: Vec<(u32, InitHsp)> = Vec::new();
                    let mut all: Vec<(u32, NaExtension)> = Vec::new();
                    let mut flush = |wf: &mut WordFinder| {
                        if unpacked.is_none() && (bytes || others + wf.exact_calls() - c0 >= walk) {
                            unpacked = Some(unpack_padded_cold(s, clen));
                        }
                        let view = match &unpacked {
                            None => SubjectView::packed(s, clen),
                            Some(b) => SubjectView { packed: s, len: clen, decoded: Some((&b[..], PAD)) },
                        };
                        wf.sweep_flush(&view, |idx, e| {
                            if e.saved {
                                blk.push((idx, InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start,
                                                         s_start: e.s_start, length: e.length, score: e.score }));
                            }
                            if want {
                                all.push((idx, *e));
                            }
                        });
                        blk.sort_unstable_by_key(|x| x.0);
                        saved += blk.len() as u64;
                        inits.extend(blk.drain(..).map(|x| x.1));
                        if want {
                            all.sort_unstable_by_key(|x| x.0);
                            for (_, e) in all.drain(..) {
                                let mut x = eh;
                                for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length] {
                                    x = mix(x, v as u32);
                                }
                                eh = mix(x, e.score as u32);
                                ne += 1;
                            }
                        }
                    };
                    lookup.scan(q, cq, s, clen, ranges, |qo, so, range| {
                        if want {
                            nseeds += 1;
                            sh = mix(mix(mix(sh, oid as u32), qo), so);
                        }
                        nhit += 1;
                        if !wf.sweep_push(qo, so, range) {
                            flush(wf);
                            wf.sweep_push(qo, so, range);
                        }
                    });
                    flush(wf);
                    continue;
                }
                lookup.scan(q, cq, s, clen, ranges, |qo, so, range| {
                    if scan_only {
                        nhit += 1;
                        crate::kstats::bump(crate::kstats::C::ScanOnlyHits, 1);
                        return;
                    }
                    if want {
                        nseeds += 1;
                        sh = mix(mix(mix(sh, oid as u32), qo), so);
                    }
                    // Decide before each seed; same result as deciding
                    // after each hit.
                    if unpacked.is_none() && (bytes || others + wf.exact_calls() - c0 >= walk) {
                        unpacked = Some(unpack_padded_cold(s, clen));
                    }
                    nhit += 1;
                    let hit = match &unpacked {
                        None => wf.hit(&SubjectView::packed(s, clen), qo, so, range),
                        Some(b) => wf.hit(&SubjectView { packed: s, len: clen, decoded: Some((&b[..], PAD)) }, qo, so, range),
                    };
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
            for wf in wfs.iter_mut() {
                wf.subject_done_len(c.length);
            }
            // The gapped stage reads the packed bases.
            drop(unpacked);
            if let Some(t) = t_chunk {
                timing::stage(0, t);
                timing::stage_counts(nhit, inits.len() as u64);
            }
            held += inits.len() * std::mem::size_of::<InitHsp>();
            group.last_mut().unwrap().1.push((ChunkWork { offset: c.offset, overlap, clen, inits, dp: None },
                                              ChunkOut { nseeds, seed_hash: sh, exts: ne, ext_hash: eh, saved,
                                                         gapped: None }));
        }
    }
    run_dps(ctx, scratch, &mut group);
    out.extend(finalize(ctx, group, metas));
    Ok(out)
}

/// BLAST_RS_DIAG_SWEEP=hash keeps the per-seed diagonal table for one-hit
/// exact extension; `sweep` (the default) sorts and sweeps seed blocks
/// where that is exact. For A/B tests; output is the same.
fn diag_sweep() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| match std::env::var("BLAST_RS_DIAG_SWEEP").as_deref() {
        Ok("hash") => false,
        Ok("sweep") | Err(_) => true,
        Ok(v) => panic!("BLAST_RS_DIAG_SWEEP must be hash or sweep, not {v}"),
    })
}

/// BLAST_RS_SCAN_ONLY drops every seed hit so the scan can be timed alone.
/// Diagnostic only; the output is wrong.
fn scan_only() -> bool {
    static S: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *S.get_or_init(|| std::env::var_os("BLAST_RS_SCAN_ONLY").is_some())
}

/// Runs the gapped DPs of every chunk in `group` that has initial HSPs and
/// has not run yet, in SIMD waves when lanes are on. Which chunks share a
/// wave never changes a result, so a unit may run them at any chunk
/// boundary.
fn run_dps(ctx: &Ctx, scratch: &mut Scratch, group: &mut [(usize, Vec<(ChunkWork, ChunkOut)>)]) {
    let t = timing::on().then(std::time::Instant::now);
    run_dps_in(ctx, scratch, group);
    if let Some(t) = t {
        timing::stage(2, t);
    }
}

fn run_dps_in(ctx: &Ctx, scratch: &mut Scratch, group: &mut [(usize, Vec<(ChunkWork, ChunkOut)>)]) {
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
        // Return the sorted initial HSPs and the results to their chunks.
        let inits: Vec<Vec<InitHsp>> = subjects.into_iter().map(|(_, v)| v).collect();
        for (((gi, wi), inits), r) in taken.into_iter().zip(inits).zip(res) {
            let w = &mut group[gi].1[wi].0;
            w.inits = inits;
            w.dp = Some(r);
        }
    } else {
        for (oid, works) in group.iter_mut() {
            for (w, _) in works.iter_mut().filter(|(w, _)| ready(w)) {
                let mut inits = std::mem::take(&mut w.inits);
                inits.sort_by(gapped::compare_init);
                w.dp = Some(gapped::run_subject_s::<false>(&mut scratch.ws, &gs.gp, q, subject(tgt, *oid, w), &mut inits));
                w.inits = inits;
                }
        }
    }
}

/// A chunk's packed bases for the gapped stage. Chunks start on a 4-base
/// boundary.
fn chunk_bases<'a>(tgt: &'a Target, oid: usize, w: &'a ChunkWork) -> gapped::Sb<'a> {
    gapped::Sb::Packed(&tgt.packed(oid)[w.offset as usize / 4..], w.clen)
}

/// Per subject, after all chunk DPs have run: merges chunks, computes
/// prelim e-values and reaps.
fn finish_group(ctx: &Ctx, group: Vec<(usize, Vec<(ChunkWork, ChunkOut)>)>) -> Vec<SubjOut> {
    let (r, tgt, setup, bp) = (ctx.r, ctx.tgt, ctx.setup, ctx.bp);
    let o = &r.core;
    let q = &setup.query;
    let (opts, matrix) = (ctx.opts, ctx.matrix);
    let want = ctx.events;
    let mut out = Vec::with_capacity(group.len());
    for (oid, works) in group {
        let mut combined: Option<Vec<Hsp>> = None;
        let mut chunks = Vec::with_capacity(works.len());
        for (mut w, mut co) in works {
            // As in s_BlastSearchEngineOneContext: each chunk's HSP list is
            // purged and sorted (or built by BLAST_GetUngappedHSPList when
            // ungapped), shifted to subject coordinates and merged.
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
                // BLAST runs Blast_HSPListSubjectBestHit per chunk on prelim
                // scores. We do that only under -warts-and-all; by default
                // best-hit runs once on final scores in s_FilterBlastResults.
                let early = o.subject_besthit.filter(|_| r.warts_and_all);
                if let (Some(rd), Some(v)) = (early, combined.as_mut()) {
                    subject_besthit(v, rd as i32, |h| (h.context, h.q_off, h.q_end), |c| q.contexts[c as usize].len as i32);
                }
            }
        }
        let mut so = SubjOut { oid, chunks, prelim: None, list: None };
        if let Some(subject_hsps) = combined.filter(|v| !opts.prelim_only && !v.is_empty()) {
            // As in s_BlastSearchEngineCore: prelim e-values and the e-value
            // reap on prelim scores. Round-down applies only when gapped.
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
                // Ungapped, as in s_BlastSearchEngine: re-evaluate with
                // ambiguities on the subject and recompute e-values.
                let hsps: Vec<Hsp> = list.iter().map(|p| p.h).collect();
                // The re-evaluation reads only within the HSPs' extents, so
                // decode just those windows.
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
                // Blast_HSPListReapByQueryCoverage, also for ungapped.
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

/// Applies a unit's results in BLAST's order: digest numbering, saved
/// totals, observer events and the HSP writer.
pub(crate) fn commit(ctx: &Ctx, obs: &mut impl Observer, writer: &mut Writer, dg: &mut (i64, i64),
                     saved_total: &mut i64, outs: Vec<UOut>, pend: &mut Pending) {
    let q = &ctx.setup.query;
    for uo in outs {
        let so = match uo {
            UOut::Done(so) => so,
            UOut::Part { oid, first, nck, works } => {
                // A split subject is finished as one subject when its last
                // piece commits.
                let v = pend.entry(oid).or_default();
                v.push((first, works));
                if v.iter().map(|x| x.1.len()).sum::<usize>() < nck {
                    continue;
                }
                let mut v = pend.remove(&oid).unwrap();
                v.sort_by_key(|x| x.0);
                let works: Vec<_> = v.into_iter().flat_map(|x| x.1).collect();
                finish_group(ctx, vec![(oid, works)]).pop().unwrap()
            }
        };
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

/// `BLAST_RS_SCHED=chaos[:seed]` runs a random subset of units as helpers
/// would, in random order, before the caller runs the rest. This exercises
/// every path of `seq::sched::caller_first` on one core.
pub(crate) fn chaos_seed() -> Option<u64> {
    let v = std::env::var("BLAST_RS_SCHED").ok()?;
    let rest = v.strip_prefix("chaos")?;
    Some(rest.strip_prefix(':').and_then(|x| x.parse().ok()).unwrap_or(0x5eed))
}

/// The setup's seed classes, as (forced table choice, lookup segments) per
/// table to build.
///
/// Normally there is one table, using either the run-wide choice `seed` or
/// the setup's own.
///
/// With BLAST_RS_SEED_RULE=query, each query gets the table BLAST would
/// give it searched alone, and queries with the same choice share a table.
/// Each query still finds what its own table would. This is not the default
/// because short megablast queries on a genome land in a small lut-8 table
/// whose probes hit nearly every subject word, which is much slower.
fn seed_classes(r: &Resolved, q: &crate::query::Query, segs: &[(i64, i64)], seed: Option<(LutType, usize)>)
                -> Vec<(Option<(LutType, usize)>, Vec<(i64, i64)>)> {
    let run_rule = !std::env::var("BLAST_RS_SEED_RULE").is_ok_and(|v| v == "query");
    if !per_query(r) || r.core.mb_template_length > 0 || run_rule || segs.is_empty() {
        return vec![(seed, segs.to_vec())];
    }
    let ws = r.core.word_size as usize;
    let mut classes: Vec<(Option<(LutType, usize)>, Vec<(i64, i64)>)> = Vec::new();
    let mut at = 0;
    while at < segs.len() {
        // the query's segments, contexts 2k and 2k + 1
        let k = q.context_at(segs[at].0.max(0) as usize) / 2;
        let mut end = at + 1;
        while end < segs.len() && q.context_at(segs[end].0.max(0) as usize) / 2 == k {
            end += 1;
        }
        let (base, _) = q.query_frame(2 * k);
        let choice = crate::seed::scan::seed_choice(q, ws, &segs[at..end], base as i64);
        match classes.iter_mut().find(|c| c.0 == Some(choice)) {
            Some(c) => c.1.extend_from_slice(&segs[at..end]),
            None => classes.push((Some(choice), segs[at..end].to_vec())),
        }
        at = end;
    }
    classes
}

/// One setup's preliminary search over every subject. `dg` is the digest
/// (batch, last oid) counter and `saved_total` counts saved ungapped
/// extensions. Returns None under `prelim_only`.
///
/// A stretch-major pass instead calls [`scan`] once per stretch on the
/// same [`State`].
#[allow(clippy::too_many_arguments)]
pub(crate) fn run_setup(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], setup: &QueryBatch, bp: &BatchParams,
                        seed: Option<(LutType, usize)>, opts: RunOptions, obs: &mut impl Observer,
                        dg: &mut (i64, i64), saved_total: &mut i64)
                        -> Result<Option<Vec<Vec<List<PHsp>>>>, String> {
    let t = tables(r, run, setup, bp, seed, obs)?;
    let mut st = State::new(r, run, &t, setup);
    scan(r, run, tgt, oids, setup, bp, &t, &mut st, opts, obs, dg, saved_total)?;
    let lists = st.finish(setup.records.len(), opts);
    t.recycle(run);
    Ok(lists)
}

/// A setup's tables and query kernels, built once and borrowed by every
/// unit's word finders.
pub(crate) struct Tables<'q> {
    lookups: Vec<Lookup>,
    wps: Vec<NaWordParams>,
    cut: NaCutoffs,
    kern: QueryKernels,
    gs: GapSetup,
    cq: CompressedQuery<'q>,
    /// Per seed class: run-rule data shared by all word finders, built on
    /// first use.
    rule: Vec<std::sync::OnceLock<crate::extend::ungapped::RuleShared>>,
}

/// Builds a setup's tables, word parameters, cutoffs, kernels and gapped
/// parameters.
pub(crate) fn tables<'q>(r: &Resolved, run: &Run, setup: &'q QueryBatch, bp: &BatchParams,
                         seed: Option<(LutType, usize)>, obs: &mut impl Observer) -> Result<Tables<'q>, String> {
    let o = &r.core;
    let q = &setup.query;
    let (matrix, user_matrix) = (run.matrix, &run.user_matrix);
    let t = std::time::Instant::now();
    // One table per seed class, built in parallel inside the run's pool.
    // Not inside a scheduled item: there the build is serial anyway, and
    // `install` from outside the pool would block until a busy worker
    // picked the job up.
    let classes = seed_classes(r, q, &setup.segments, seed);
    let mut lookups = Vec::with_capacity(classes.len());
    for (forced, segs) in &classes {
        lookups.push(match run.th.pool() {
            Some(p) if !crate::seq::sched::in_item() => p.install(|| build_lookup(q, o, segs, *forced, &mut run.keep.get()))?,
            _ => build_lookup(q, o, segs, *forced, &mut run.keep.get())?,
        });
    }
    timing::add(3, t);
    for l in &lookups {
        obs.lookup(&l.plan);
    }
    let wps: Vec<NaWordParams> = lookups
        .iter()
        .map(|l| {
            let (lut_wl, wl) = l.word_lengths();
            NaWordParams {
                word_length: wl as i32,
                lut_word_length: lut_wl as i32,
                window: o.window_size,
                scan_range: o.scan_range,
                masked_locations: wl > lut_wl && (l.plan.table == LutType::SmallNa || o.mask_at_hash),
                check_masks: true,
                exact_extension: user_matrix.is_some() || wl < 11,
            }
        })
        .collect();
    let cut = NaCutoffs {
        x_dropoff: bp.context.x_dropoff.clone(),
        cutoff: bp.context.cutoff.clone(),
        reduced: bp.context.reduced_cutoff.clone(),
    };
    let kern = QueryKernels::new_in(q, &matrix, &cut.x_dropoff, &mut run.keep.get());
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
            per_query: per_query(r),
        },
        cut: (*cuts.iter().min().unwrap(), *cuts.iter().max().unwrap(), cuts.iter().fold(0u64, |h, &c| mix(h, c as u32))),
    };
    // In the default mode the small-table extenders read each query alone.
    let cq = if per_query(r) { CompressedQuery::per_query(q) } else { CompressedQuery::new(q) };
    let rule = lookups.iter().map(|_| std::sync::OnceLock::new()).collect();
    Ok(Tables { lookups, wps, cut, kern, gs, cq, rule })
}

impl Tables<'_> {
    /// One word finder per seed class.
    fn word_finders<'t>(&'t self, r: &Resolved, run: &Run, q: &'t crate::query::Query, segments: &[(i64, i64)])
                        -> Vec<WordFinder<'t>> {
        let o = &r.core;
        self.lookups
            .iter()
            .zip(&self.wps)
            .zip(&self.rule)
            .map(|((l, &wp), shared)| {
                let mut w = WordFinder::new(q, l, &self.kern, wp, run.matrix, o.reward, o.penalty, self.cut.clone());
                // Default mode keeps exact per-query diagonal state, as if
                // each query were searched alone. -warts-and-all uses
                // BLAST's array or hash.
                if per_query(r) {
                    w.exact_diagonals();
                    // One-hit exact extension sweeps sorted seed blocks
                    // instead of probing the table per seed. Same output.
                    if diag_sweep() && w.enable_sweep() {
                        w.enable_rule(segments, l, shared);
                    }
                }
                w
            })
            .collect()
    }
}

/// A setup's search state across subjects.
pub(crate) struct State<'t> {
    wf: Vec<WordFinder<'t>>,
    writer: Writer,
    pend: Pending,
}

impl<'t> State<'t> {
    pub(crate) fn new(r: &Resolved, run: &Run, t: &'t Tables, setup: &'t QueryBatch) -> Self {
        State { wf: t.word_finders(r, run, &setup.query, &setup.segments),
                writer: Writer::new(&r.core, setup.records.len(), r.warts_and_all),
                pend: Pending::new() }
    }
}

/// Searches subjects `oids` from state `st`, cutting them into units,
/// running them and committing in order.
#[allow(clippy::too_many_arguments)]
pub(crate) fn scan(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], setup: &QueryBatch, bp: &BatchParams,
                   t: &Tables, st: &mut State, opts: RunOptions, obs: &mut impl Observer, dg: &mut (i64, i64),
                   saved_total: &mut i64) -> Result<(), String> {
    let o = &r.core;
    let ctx = Ctx {
        r, tgt, setup, bp, lookups: &t.lookups, cq: &t.cq, gs: &t.gs, matrix: run.matrix, opts, events: digests(obs),
        // SIMD waves take one pending extension per chunk per round, so no
        // DP runs that BLAST's containment test would skip.
        lanes: o.gapped_calculation && t.gs.gp.greedy.is_none() && !opts.prelim_only,
    };
    let q = &setup.query;
    let State { wf, writer, pend } = st;
    let mut scratch = run.scratch();
    let t_units = std::time::Instant::now();
    // The diagonal hash carries state from subject to subject, so a hash
    // setup's units run in order on this thread. Array and exact tables
    // carry nothing across units and can run in parallel.
    let hash = wf.iter().any(|w| w.hash_mode());
    let units = units(tgt, oids, if hash { 1 } else { run.threads });
    let chaos = chaos_seed().filter(|_| !hash);
    let unordered = matches!(writer, Writer::Collector(_)) && !digests(obs);
    // A single unit runs on the calling thread.
    let pool = run.th.pool().filter(|_| units.len() > 1 && !hash);
    let stats = if chaos.is_none() && pool.is_none() {
        for u in &units {
            let outs = run_unit(&ctx, wf, &mut scratch, u)?;
            commit(&ctx, obs, writer, dg, saved_total, outs, pend);
        }
        crate::seq::sched::CfStats { real: units.len() as u64, ..Default::default() }
    } else {
        // Every unit starts from a reset word finder. Helper state is
        // reused from a stack.
        let states: std::sync::Mutex<Vec<(Vec<WordFinder>, ScratchGuard)>> = std::sync::Mutex::new(Vec::new());
        let spec = |k: usize| {
            let (mut w, mut sc) = states.lock().unwrap().pop().unwrap_or_else(|| (t.word_finders(r, run, q, &setup.segments), run.scratch()));
            w.iter_mut().for_each(|x| x.reset_unit());
            let r = run_unit(&ctx, &mut w, &mut sc, &units[k]);
            states.lock().unwrap().push((w, sc));
            r
        };
        let step = |ks: std::ops::Range<usize>, x: Option<Result<Vec<UOut>, String>>| {
            let outs = match x {
                Some(r) => r?,
                None => {
                    wf.iter_mut().for_each(|x| x.reset_unit());
                    run_unit(&ctx, wf, &mut scratch, &units[ks].concat())?
                }
            };
            commit(&ctx, obs, writer, dg, saved_total, outs, pend);
            Ok(())
        };
        match chaos {
            Some(seed) => crate::seq::sched::chaos(seed, units.len(), spec, step)?,
            // A collector's heaps order lists totally by e-value, score and
            // OID, so their contents do not depend on commit order. Units
            // can then commit as they finish, instead of holding unculled
            // lists behind a slow unit.
            None if unordered => crate::seq::sched::caller_first_unordered(pool, run.th.helpers(), units.len(), spec, step)?,
            None => crate::seq::sched::caller_first(pool, run.th.helpers(), units.len(), 4 * run.threads, spec, step)?,
        }
    };
    crate::seq::sched::record(&stats);
    debug_assert!(pend.is_empty(), "a cut subject missing chunks");
    timing::add(4, t_units);
    Ok(())
}

/// A setup's commit state in a stretch-major pass, including unit results
/// that finished ahead of their turn.
struct PassCommit {
    writer: Writer,
    pend: Pending,
    saved: i64,
    dg: (i64, i64),
    /// Next (stretch, unit) to commit.
    next: (usize, usize),
    held: std::collections::BTreeMap<(usize, usize), Vec<UOut>>,
}

/// A hash setup's stretches must run in order on one word finder, since the
/// diagonal hash carries state across subjects. Tracks the current stretch,
/// whether a worker is on it, and stretches claimed meanwhile.
struct PassChain {
    busy: bool,
    next_k: usize,
    deferred: std::collections::BTreeSet<usize>,
}

/// An open stretch's units: `fine` for array and exact setups, `one` for
/// hash setups.
struct PassStretch {
    fine: Vec<Vec<Piece>>,
    one: Vec<Vec<Piece>>,
}

/// Claim cursor (stretch `k`, setup `i`, unit `u`), the lowest unfinished
/// stretch, finished stretches, and the first error.
struct PassSched {
    k: usize,
    i: usize,
    u: usize,
    low: usize,
    done: Vec<bool>,
    err: Option<String>,
}

/// Stretch-major pass over many setups with no barrier between stretches.
///
/// Threads claim (stretch, setup, unit) items in that order and run
/// [`run_unit`]. Each setup's results are committed in (stretch, unit)
/// order, the same order [`scan`] would use, so the hit lists match.
/// Array and exact setups split each stretch into units for
/// `ceil(threads / setups)` threads; hash setups run each stretch whole and
/// in order ([`PassChain`]). At most `resident` stretches are claimed past
/// the lowest unfinished one. `open(k)` is called when stretch k's first
/// item is claimed and `close(k)` when its last item is committed.
///
/// Besides the setups' states, memory holds up to
/// `ceil(threads / setups) + 1` word finders per setup, the units of
/// `resident` stretches, and unit results waiting for their turn (about one
/// per thread).
#[allow(clippy::too_many_arguments)]
pub(crate) fn scan_stretched<'t>(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize],
                                 cuts: &[std::ops::Range<usize>], setups: &[(&'t QueryBatch, &'t BatchParams)],
                                 tables: &'t [Tables<'t>], states: Vec<State<'t>>, opts: RunOptions,
                                 resident: usize, open: &(dyn Fn(usize) + Sync), close: &(dyn Fn(usize) + Sync))
                                 -> Result<Vec<(State<'t>, i64)>, String> {
    use std::sync::atomic::{AtomicUsize, Ordering};
    use std::sync::{Arc, Condvar, Mutex};
    let o = &r.core;
    let ns = setups.len();
    fn lock<T>(m: &Mutex<T>) -> std::sync::MutexGuard<'_, T> {
        m.lock().unwrap_or_else(|e| e.into_inner())
    }
    if ns == 0 || cuts.is_empty() {
        return Ok(states.into_iter().map(|st| (st, 0)).collect());
    }
    let threads = run.th.count().max(1);
    let split = threads.div_ceil(ns).max(1);
    let keep = split + 1;
    let ctxs: Vec<Ctx> = setups
        .iter()
        .zip(tables)
        .map(|(&(setup, bp), t)| Ctx {
            r, tgt, setup, bp, lookups: &t.lookups, cq: &t.cq, gs: &t.gs, matrix: run.matrix, opts, events: false,
            lanes: o.gapped_calculation && t.gs.gp.greedy.is_none() && !opts.prelim_only,
        })
        .collect();
    let hash: Vec<bool> = states.iter().map(|st| st.wf.iter().any(|w| w.hash_mode())).collect();
    let any_hash = hash.iter().any(|&h| h);
    if super::timing::on() {
        eprintln!("timing stretch setups {} hash {} split {} in_flight {}", ns, hash.iter().filter(|&&h| h).count(), split,
                  resident.max(1));
    }
    let mut wfs = Vec::with_capacity(ns);
    let mut commits = Vec::with_capacity(ns);
    for st in states {
        let State { wf, writer, pend } = st;
        wfs.push(Mutex::new(vec![wf]));
        commits.push(Mutex::new(PassCommit { writer, pend, saved: 0, dg: (-1, -1), next: (0, 0),
                                             held: Default::default() }));
    }
    let chains: Vec<Mutex<PassChain>> =
        (0..ns).map(|_| Mutex::new(PassChain { busy: false, next_k: 0, deferred: Default::default() })).collect();
    let opened: Vec<Mutex<Option<Arc<PassStretch>>>> = (0..cuts.len()).map(|_| Mutex::new(None)).collect();
    // Per stretch: unit count for array/exact setups, and items left.
    let nfine: Vec<AtomicUsize> = (0..cuts.len()).map(|_| AtomicUsize::new(0)).collect();
    let left: Vec<AtomicUsize> = (0..cuts.len()).map(|_| AtomicUsize::new(0)).collect();
    let sched = Mutex::new(PassSched { k: 0, i: 0, u: 0, low: 0, done: vec![false; cuts.len()], err: None });
    let cv = Condvar::new();
    // BLAST_RS_TIMING counters.
    let tm = super::timing::on();
    let ns_wait = AtomicUsize::new(0);
    let ns_open = AtomicUsize::new(0);
    let ns_close = AtomicUsize::new(0);
    let n_items = AtomicUsize::new(0);
    let n_deferred = AtomicUsize::new(0);
    let since = |t: Option<std::time::Instant>, c: &AtomicUsize| {
        if let Some(t) = t {
            c.fetch_add(t.elapsed().as_nanos() as usize, Ordering::Relaxed);
        }
    };
    let stretch = |k: usize| lock(&opened[k]).clone().expect("an open stretch");
    let fail = |e: String| {
        let mut s = lock(&sched);
        s.err.get_or_insert(e);
        cv.notify_all();
    };
    // Claims the next item as (stretch, setup, unit, opened here).
    let claim = || -> Option<(usize, usize, usize, bool)> {
        let mut s = lock(&sched);
        loop {
            if s.err.is_some() || s.k >= cuts.len() {
                return None;
            }
            if s.k >= s.low + resident.max(1) {
                let t = tm.then(std::time::Instant::now);
                s = cv.wait(s).unwrap_or_else(|e| e.into_inner());
                since(t, &ns_wait);
                continue;
            }
            let k = s.k;
            let mut first = false;
            let n_fine = {
                let mut g = lock(&opened[k]);
                if g.is_none() {
                    let sub = &oids[cuts[k].clone()];
                    let fine = units(tgt, sub, split);
                    let one = if any_hash { units(tgt, sub, 1) } else { Vec::new() };
                    let items: usize = hash.iter().map(|&h| if h { 1 } else { fine.len() }).sum();
                    nfine[k].store(fine.len(), Ordering::Release);
                    left[k].store(items, Ordering::Release);
                    *g = Some(Arc::new(PassStretch { fine, one }));
                    first = true;
                }
                nfine[k].load(Ordering::Acquire)
            };
            let (i, u) = (s.i, s.u);
            let n_i = if hash[i] { 1 } else { n_fine };
            if u + 1 < n_i {
                s.u += 1;
            } else {
                s.u = 0;
                if i + 1 < ns {
                    s.i += 1;
                } else {
                    s.i = 0;
                    s.k += 1;
                }
            }
            if n_i == 0 {
                continue;
            }
            return Some((k, i, u, first));
        }
    };
    // Called when stretch k's last item is committed.
    let finished = |k: usize| {
        let t = tm.then(std::time::Instant::now);
        close(k);
        since(t, &ns_close);
        lock(&opened[k]).take();
        let mut s = lock(&sched);
        s.done[k] = true;
        while s.low < cuts.len() && s.done[s.low] {
            s.low += 1;
        }
        cv.notify_all();
    };
    // Stores a unit's results and commits everything that is now in turn.
    let deliver = |i: usize, key: (usize, usize), outs: Vec<UOut>| {
        let mut ended = Vec::new();
        {
            let mut c = lock(&commits[i]);
            c.held.insert(key, outs);
            loop {
                let nk = c.next;
                let Some(outs) = c.held.remove(&nk) else { break };
                let PassCommit { writer, pend, saved, dg, .. } = &mut *c;
                commit(&ctxs[i], &mut (), writer, dg, saved, outs, pend);
                let n = if hash[i] { 1 } else { nfine[nk.0].load(Ordering::Acquire) };
                c.next = if nk.1 + 1 < n { (nk.0, nk.1 + 1) } else { (nk.0 + 1, 0) };
                if left[nk.0].fetch_sub(1, Ordering::AcqRel) == 1 {
                    ended.push(nk.0);
                }
            }
        }
        for k in ended {
            finished(k);
        }
    };
    let run_item = |k: usize, i: usize, u: usize, sc: &mut Scratch| -> Result<(), String> {
        if !hash[i] {
            let st = stretch(k);
            let mut wf = lock(&wfs[i]).pop().unwrap_or_else(|| tables[i].word_finders(r, run, &setups[i].0.query, &setups[i].0.segments));
            wf.iter_mut().for_each(|x| x.reset_unit());
            let outs = run_unit(&ctxs[i], &mut wf, sc, &st.fine[u]);
            {
                let mut v = lock(&wfs[i]);
                if v.len() < keep {
                    v.push(wf);
                }
            }
            deliver(i, (k, u), outs?);
            return Ok(());
        }
        {
            let mut c = lock(&chains[i]);
            if c.busy || c.next_k != k {
                c.deferred.insert(k);
                n_deferred.fetch_add(1, Ordering::Relaxed);
                return Ok(());
            }
            c.busy = true;
        }
        let mut k = k;
        loop {
            let st = stretch(k);
            let mut wf = lock(&wfs[i]).pop().expect("a hash setup's word finder");
            let mut outs = Vec::new();
            let mut res = Ok(());
            for un in &st.one {
                match run_unit(&ctxs[i], &mut wf, sc, un) {
                    Ok(x) => outs.extend(x),
                    Err(e) => {
                        res = Err(e);
                        break;
                    }
                }
            }
            lock(&wfs[i]).push(wf);
            res?;
            deliver(i, (k, 0), outs);
            let mut c = lock(&chains[i]);
            c.next_k = k + 1;
            if c.deferred.remove(&(k + 1)) {
                k += 1;
            } else {
                c.busy = false;
                return Ok(());
            }
        }
    };
    let worker = || {
        let mut sc = run.scratch();
        while let Some((k, i, u, first)) = claim() {
            if first {
                let t = tm.then(std::time::Instant::now);
                open(k);
                since(t, &ns_open);
            }
            n_items.fetch_add(1, Ordering::Relaxed);
            let _g = crate::seq::sched::ItemGuard::enter();
            if let Err(e) = run_item(k, i, u, &mut sc) {
                fail(e);
                return;
            }
        }
    };
    let helpers = run.th.helpers();
    match run.th.pool().filter(|p| helpers > 0 && (p.current_thread_index().is_some() || !crate::seq::sched::in_item())) {
        Some(pool) => pool.in_place_scope(|s| {
            for _ in 0..helpers {
                s.spawn(|_| worker());
            }
            worker();
        }),
        None => worker(),
    }
    if let Some(e) = lock(&sched).err.take() {
        return Err(e);
    }
    if tm {
        let secs = |c: &AtomicUsize| c.load(Ordering::Relaxed) as f64 * 1e-9;
        eprintln!("timing stretch waits window {:.3} thread-s open {:.3} s close {:.3} s items {} deferred {}",
                  secs(&ns_wait), secs(&ns_open), secs(&ns_close), n_items.load(Ordering::Relaxed),
                  n_deferred.load(Ordering::Relaxed));
    }
    Ok(commits
        .into_iter()
        .zip(wfs)
        .map(|(c, w)| {
            let c = c.into_inner().unwrap_or_else(|e| e.into_inner());
            debug_assert!(c.held.is_empty() && c.pend.is_empty(), "a stretch-major setup with results left over");
            let wf = w.into_inner().unwrap_or_else(|e| e.into_inner()).pop().unwrap_or_default();
            (State { wf, writer: c.writer, pend: c.pend }, c.saved)
        })
        .collect())
}

impl State<'_> {
    /// The setup's hit lists, or None under `prelim_only`.
    pub(crate) fn finish(self, nq: usize, opts: RunOptions) -> Option<Vec<Vec<List<PHsp>>>> {
        let State { wf, writer, .. } = self;
        drop(wf);
        (!opts.prelim_only).then(|| writer.finish(nq))
    }
}

impl Tables<'_> {
    /// Hands the large buffers to this thread's next setup.
    pub(crate) fn recycle(self, run: &Run) {
        let mut keep = run.keep.get();
        for l in self.lookups {
            l.recycle(&mut keep);
        }
        self.kern.recycle(&mut keep);
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::query::Query;

    fn rng(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x
    }

    /// Ungapped extensions and gapped HSPs per query, in query-local
    /// coordinates, for `seqs` searched together as one setup.
    #[allow(clippy::type_complexity)]
    fn search(seqs: &[Vec<u8>], plus_only: bool, subj: &[u8], ws: usize, lut: usize, window: i32, lanes: bool,
              reuse: bool)
              -> Vec<(Vec<(i32, i32, bool, i32, i32, i32, i32)>, Vec<(i32, i32, i32, i32, i32, i32)>)> {
        let q = Query::from_seqs_strands(seqs, true, !plus_only);
        let nq = seqs.len();
        let segs = query_layer::lookup_segments(&q, &vec![Vec::new(); nq]);
        let table = if lut <= 8 { LutType::SmallNa } else { LutType::Mb };
        let lookup = Lookup::contiguous_with(&q, ws, &segs, Some((table, lut)));
        let matrix = crate::scoring::ka::RpMatrix::new(1, -2).m;
        let nctx = q.contexts.len();
        let (lut_wl, wl) = lookup.word_lengths();
        let wp = NaWordParams {
            word_length: wl as i32,
            lut_word_length: lut_wl as i32,
            window,
            scan_range: 0,
            masked_locations: wl > lut_wl && table == LutType::SmallNa,
            check_masks: true,
            exact_extension: false,
        };
        let cut = NaCutoffs { x_dropoff: vec![16; nctx], cutoff: vec![18; nctx], reduced: vec![18; nctx] };
        let kern = QueryKernels::new(&q, &matrix, &cut.x_dropoff);
        let mut wf = WordFinder::new(&q, &lookup, &kern, wp, matrix, 1, -2, cut);
        if reuse {
            wf.exact_diagonals();
        } else {
            wf.exact_no_reuse();
        }
        let packed: Vec<u8> = subj.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
        let cq = CompressedQuery::per_query(&q);
        let mut exts = Vec::new();
        lookup.scan(&q, &cq, &packed, subj.len(), None, |qo, so, range| {
            if let Some(e) = wf.hit(&SubjectView::packed(&packed, subj.len()), qo, so, range) {
                exts.push(e);
            }
        });
        let mut out: Vec<(Vec<_>, Vec<_>)> = (0..nq).map(|_| (Vec::new(), Vec::new())).collect();
        let base = |k: usize| q.contexts[2 * k].start as i32;
        let inits: Vec<InitHsp> = exts
            .iter()
            .filter(|e| e.saved)
            .map(|e| InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start, s_start: e.s_start, length: e.length,
                               score: e.score })
            .collect();
        for e in exts {
            let k = q.context_at(e.q_off as usize) / 2;
            out[k].0.push((e.q_off - base(k), e.s_off, e.saved, e.q_start - base(k), e.s_start, e.length, e.score));
        }
        let mut gp = GappedParams::new(&matrix, 2, 1, 30, 25, nctx);
        gp.per_query = true;
        gp.tries = false;
        let mut sc = Scratch::default();
        let hsps = if lanes {
            let mut subjects = vec![(gapped::Sb::Packed(&packed, subj.len()), inits)];
            gapped::run_subjects_waves(&mut sc.lanes, &mut sc.ws, &gp, &q, &mut subjects).remove(0).1
        } else {
            let mut inits = inits;
            gapped::run_subject::<false>(&mut sc.ws, &gp, &q, subj, &mut inits).1
        };
        for h in hsps {
            let k = h.context as usize / 2;
            out[k].1.push((h.context % 2, h.score, h.q_off, h.q_end, h.s_off, h.s_end));
        }
        out
    }

    /// Sort-and-sweep gives exactly the extensions of the per-seed table
    /// in one-hit exact mode, in scan order once put back: tiny blocks so
    /// registers carry across many block edges, tandem repeats so one
    /// diagonal gets many adjacent seeds, many short queries sharing
    /// diagonals at their boundaries, masked scan ranges, re-checked words
    /// (lut < word size), and two chunks in a row.
    #[test]
    fn sweep_matches_table() {
        let mut x = 0x2545f4914f6cdd1du64;
        let mut total = (0usize, 0usize);
        for round in 0..60 {
            let nq = 1 + (rng(&mut x) % 40) as usize;
            let unit: Vec<u8> = (0..2 + rng(&mut x) % 7).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut seqs: Vec<Vec<u8>> = Vec::new();
            for k in 0..nq {
                let len = 12 + (rng(&mut x) % 150) as usize;
                seqs.push((0..len).map(|i| match (k + round) % 3 {
                    0 => unit[i % unit.len()],
                    1 => if rng(&mut x) % 9 == 0 { (rng(&mut x) % 4) as u8 } else { unit[i % unit.len()] },
                    _ => (rng(&mut x) % 4) as u8,
                }).collect());
            }
            // Fragments of one parent with a one-base gap: the subject holds
            // the parent, so neighbouring queries share diagonals.
            let parent: Vec<u8> = (0..1200).map(|i| if i % 3 == 0 { unit[i % unit.len()] } else { (rng(&mut x) % 4) as u8 }).collect();
            if round % 4 == 3 {
                seqs.clear();
                let mut st = 0;
                while st + 60 < parent.len() && seqs.len() < 15 {
                    let flen = 20 + (rng(&mut x) % 40) as usize;
                    seqs.push(parent[st..st + flen].to_vec());
                    st += flen + 1;
                }
            }
            let nq = seqs.len();
            let mut subj: Vec<u8> = Vec::new();
            if round % 4 == 3 {
                subj.extend_from_slice(&parent);
                subj.extend_from_slice(&parent);
            }
            while subj.len() < 6000 {
                match rng(&mut x) % 4 {
                    0 => subj.extend((0..300).map(|i| unit[i % unit.len()])),
                    1 => {
                        let s = &seqs[(rng(&mut x) % nq as u64) as usize];
                        subj.extend(s.iter().map(|&b| if rng(&mut x) % 12 == 0 { (rng(&mut x) % 4) as u8 } else { b }));
                    }
                    2 => subj.extend(std::iter::repeat_n((rng(&mut x) % 4) as u8, 100)),
                    _ => subj.extend((0..200).map(|_| (rng(&mut x) % 4) as u8)),
                }
            }
            let (ws, lut) = [(7, 7), (7, 6), (8, 7), (9, 8), (10, 8), (10, 7), (4, 4)][round % 7];
            let q = Query::from_seqs_strands(&seqs, true, round % 2 == 0);
            let segs = query_layer::lookup_segments(&q, &vec![Vec::new(); nq]);
            let lookup = Lookup::contiguous_with(&q, ws, &segs, Some((LutType::SmallNa, lut)));
            let matrix = crate::scoring::ka::RpMatrix::new(1, -2).m;
            let nctx = q.contexts.len();
            let (lut_wl, wl) = lookup.word_lengths();
            let wp = NaWordParams { word_length: wl as i32, lut_word_length: lut_wl as i32, window: 0, scan_range: 0,
                                    masked_locations: wl > lut_wl, check_masks: true, exact_extension: true };
            let cut = NaCutoffs { x_dropoff: vec![10 + (round % 4) as i32 * 5; nctx], cutoff: vec![14; nctx],
                                  reduced: vec![14; nctx] };
            let kern = QueryKernels::new(&q, &matrix, &cut.x_dropoff);
            let packed: Vec<u8> =
                subj.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
            let cq = CompressedQuery::per_query(&q);
            let ranges = [(0i32, 1700i32), (1750, 1760), (1800, 3900), (3950, subj.len() as i32)];
            let ranges = (round % 3 == 2).then_some(&ranges[..]);
            let view = SubjectView::packed(&packed, subj.len());
            let mut table = WordFinder::new(&q, &lookup, &kern, wp, matrix, 1, -2, cut.clone());
            table.exact_diagonals();
            let mut sweep = WordFinder::new(&q, &lookup, &kern, wp, matrix, 1, -2, cut);
            sweep.exact_diagonals();
            assert!(sweep.enable_sweep_bits(4 + (round % 5) as u32));
            for _chunk in 0..2 {
                let mut want = Vec::new();
                lookup.scan(&q, &cq, &packed, subj.len(), ranges, |qo, so, range| {
                    want.extend(table.hit(&view, qo, so, range));
                });
                table.subject_done_len(subj.len() as i32);
                let mut got: Vec<(u32, NaExtension)> = Vec::new();
                let mut blk = Vec::new();
                let mut base = 0u32;
                let mut pushed = 0u32;
                lookup.scan(&q, &cq, &packed, subj.len(), ranges, |qo, so, range| {
                    if !sweep.sweep_push(qo, so, range) {
                        sweep.sweep_flush(&view, |i, e| blk.push((base + i, *e)));
                        base = pushed;
                        assert!(sweep.sweep_push(qo, so, range));
                    }
                    pushed += 1;
                });
                sweep.sweep_flush(&view, |i, e| blk.push((base + i, *e)));
                got.append(&mut blk);
                sweep.subject_done_len(subj.len() as i32);
                got.sort_by_key(|g| g.0);
                let got: Vec<NaExtension> = got.into_iter().map(|g| g.1).collect();
                assert_eq!(got, want, "round {round}");
                assert_eq!(sweep.exact_calls(), table.exact_calls(), "round {round}");
                total.0 += want.len();
                total.1 += pushed as usize - want.len();
            }
        }
        // extensions, and seeds skipped or rejected
        assert!(total.0 > 20000 && total.1 > 20000, "too few: {total:?}");
    }

    /// The run rule keeps exactly the extensions the per-seed table keeps,
    /// in the same order, both deciding every seed in scan order and from
    /// the run-start scan with the in-scan pre-check. Unkept extensions may
    /// differ by design (seeds inside a run add no output). Tandem repeats
    /// give kept extensions that span several runs, many short queries put
    /// sentinels near most seeds, masked query ranges break runs and
    /// chains, and two chunks in a row reset the state.
    #[test]
    fn rule_matches_table() {
        let mut x = 0x7f4a7c159e3779b9u64;
        let (mut kept, mut seeds, mut starts) = (0usize, 0usize, 0usize);
        for round in 0..80 {
            let nq = 1 + (rng(&mut x) % 40) as usize;
            let unit: Vec<u8> = (0..2 + rng(&mut x) % 7).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut seqs: Vec<Vec<u8>> = Vec::new();
            for k in 0..nq {
                let len = 12 + (rng(&mut x) % 150) as usize;
                seqs.push((0..len).map(|i| match (k + round) % 3 {
                    0 => unit[i % unit.len()],
                    1 => if rng(&mut x) % 9 == 0 { (rng(&mut x) % 4) as u8 } else { unit[i % unit.len()] },
                    _ => (rng(&mut x) % 4) as u8,
                }).collect());
            }
            let mut subj: Vec<u8> = Vec::new();
            while subj.len() < 6000 {
                match rng(&mut x) % 4 {
                    0 => subj.extend((0..300).map(|i| unit[i % unit.len()])),
                    1 => {
                        let s = &seqs[(rng(&mut x) % nq as u64) as usize];
                        subj.extend(s.iter().map(|&b| if rng(&mut x) % 12 == 0 { (rng(&mut x) % 4) as u8 } else { b }));
                    }
                    2 => subj.extend(std::iter::repeat_n((rng(&mut x) % 4) as u8, 100)),
                    _ => subj.extend((0..200).map(|_| (rng(&mut x) % 4) as u8)),
                }
            }
            // Soft masks (lookup only) on every third round.
            let masks: Vec<Vec<(u32, u32)>> = seqs
                .iter()
                .map(|s| {
                    if round % 3 == 1 && s.len() > 40 {
                        let a = (rng(&mut x) % (s.len() as u64 - 30)) as u32;
                        vec![(a, a + 3 + (rng(&mut x) % 15) as u32)]
                    } else {
                        Vec::new()
                    }
                })
                .collect();
            let ws = [7, 4, 8, 6, 7, 5][round % 6];
            let q = Query::from_seqs_strands(&seqs, true, round % 2 == 0);
            let segs = query_layer::lookup_segments(&q, &masks);
            let lookup = Lookup::contiguous_with(&q, ws, &segs, Some((LutType::SmallNa, ws)));
            let matrix = crate::scoring::ka::RpMatrix::new(1, -2).m;
            let nctx = q.contexts.len();
            let (lut_wl, wl) = lookup.word_lengths();
            let wp = NaWordParams { word_length: wl as i32, lut_word_length: lut_wl as i32, window: 0, scan_range: 0,
                                    masked_locations: wl > lut_wl, check_masks: true, exact_extension: true };
            let cut = NaCutoffs { x_dropoff: vec![10 + (round % 4) as i32 * 5; nctx], cutoff: vec![14; nctx],
                                  reduced: vec![14; nctx] };
            let kern = QueryKernels::new(&q, &matrix, &cut.x_dropoff);
            let packed: Vec<u8> =
                subj.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
            let decoded = unpack_padded(&packed, subj.len());
            let view = SubjectView { packed: &packed, len: subj.len(), decoded: Some((&decoded[..], PAD)) };
            let cq = CompressedQuery::per_query(&q);
            let mut table = WordFinder::new(&q, &lookup, &kern, wp, matrix, 1, -2, cut.clone());
            table.exact_diagonals();
            let shared = std::sync::OnceLock::new();
            let mut rule = WordFinder::new(&q, &lookup, &kern, wp, matrix, 1, -2, cut);
            rule.exact_diagonals();
            assert!(rule.enable_sweep());
            if !rule.enable_rule(&segs, &lookup, &shared) {
                // No SIMD kernel on this machine: nothing to compare.
                return;
            }
            for _chunk in 0..2 {
                let mut want = Vec::new();
                lookup.scan(&q, &cq, &packed, subj.len(), None, |qo, so, range| {
                    want.extend(table.hit(&view, qo, so, range).filter(|e| e.saved));
                });
                table.subject_done_len(subj.len() as i32);
                // Every seed, decided in scan order.
                rule.rule_reset();
                let mut got = Vec::new();
                lookup.scan(&q, &cq, &packed, subj.len(), None, |qo, so, _| {
                    seeds += 1;
                    got.extend(rule.rule_hit(&view, qo, so, false).filter(|e| e.saved));
                });
                assert_eq!(got, want, "round {round}, every seed");
                // Run starts from the scan, with the in-scan pre-check.
                if let Some(st) = rule.start_table() {
                    rule.rule_reset();
                    let pf = rule.prefilter();
                    let mut got = Vec::new();
                    lookup.scan_starts(st, &packed, subj.len(),
                                       |qo, so| pf.as_ref().is_some_and(|p| p.drops(&decoded, PAD, subj.len(), qo, so)),
                                       |qo, so, _| got.extend(rule.rule_hit(&view, qo, so, true).filter(|e| e.saved)));
                    assert_eq!(got, want, "round {round}, run starts");
                    starts += 1;
                }
                kept += want.len();
            }
        }
        assert!(kept > 2000 && seeds > 100_000 && starts > 100, "too few: kept {kept}, seeds {seeds}, starts {starts}");
    }

    /// Queries searched together in one setup find exactly the ungapped
    /// extensions and gapped HSPs they find alone, in the same order. This
    /// needs per-query diagonal keys, so two-hit pairs never cross a context
    /// boundary, and per-query containment trees. Fragments of one parent
    /// with a one-base gap share diagonals across their boundaries, which is
    /// the case BLAST's batch-wide diagonals couple.
    #[test]
    fn setup_queries_as_if_alone() {
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut seen_cross = 0;
        for round in 0..72 {
            let plen = 3000 + (rng(&mut x) % 3000) as usize;
            let parent: Vec<u8> = (0..plen).map(|_| (rng(&mut x) % 4) as u8).collect();
            let flen = [40usize, 100, 250][round % 3];
            let mut seqs: Vec<Vec<u8>> = Vec::new();
            let mut st = 0;
            while st + flen < plen && seqs.len() < 20 {
                seqs.push(parent[st..st + flen].to_vec());
                st += flen + 1;
            }
            // subject: the mutated parent in random flanks, on both strands
            let mut subj: Vec<u8> = (0..2000).map(|_| (rng(&mut x) % 4) as u8).collect();
            for &b in &parent {
                subj.push(if rng(&mut x) % 16 == 0 { (rng(&mut x) % 4) as u8 } else { b });
            }
            subj.extend((0..1500).map(|_| (rng(&mut x) % 4) as u8));
            for &b in parent.iter().rev().take(1500) {
                subj.push(3 - b);
            }
            let (ws, lut, window) = [(11, 11, 40), (11, 8, 40), (16, 12, 0), (12, 8, 40), (11, 8, 0), (12, 8, 0)][round % 6];
            let plus_only = round % 2 == 0;
            let lanes = round % 3 == 0;
            let together = search(&seqs, plus_only, &subj, ws, lut, window, lanes, true);
            assert_eq!(together, search(&seqs, plus_only, &subj, ws, lut, window, lanes, false), "round {round}: reuse");
            for (k, s) in seqs.iter().enumerate() {
                let alone = search(std::slice::from_ref(s), plus_only, &subj, ws, lut, window, lanes, true);
                assert_eq!(together[k], alone[0], "round {round} query {k}");
            }
            seen_cross += together.iter().map(|t| t.0.len()).sum::<usize>();
        }
        assert!(seen_cross > 300, "too few extensions: {seen_cross}");
    }
}
