//! The blastn search engine (M2–M6): one pipeline for every task, from the
//! resolved command line to each query's hit lists in output order.
//!
//! Per query batch (`batch::Batcher`, BLAST's mixer chain):
//! 1. the setup (`query_layer::build`); a batch over the chunk size is
//!    split (`query_layer::plan_chunks`) and each chunk set up and searched
//!    on its own, with its own HSP writer;
//! 2. per subject, per 5 Mb chunk: the scan (`scan::Lookup`) and the
//!    ungapped stage (`ungapped::WordFinder`); then, per group of subjects,
//!    the prelim gapped stage (DP in SIMD waves,
//!    `gapped::run_subjects_waves`; greedy per subject);
//! 3. per subject: common-endpoint purge, score sort, prelim e-values and
//!    the e-value reap (`U`), then each query's part into its hit list
//!    (`HitHeap`, BLAST's `Blast_HitListUpdate`); a split batch's chunk
//!    results are mapped onto the full query and merged
//!    (`BlastHSPStreamMerge`, [`stream_merge`]);
//! 4. traceback on the full query per (subject, query) list in BLAST's
//!    order (OID ascending, queries descending; `T`), in waves over groups
//!    of lists (`traceback::traceback_waves`), the second hit-list heap, the
//!    final sort and prune, each list sorted by e-value.
//!
//! `-perf-mode` searches each query alone and whole, with exact diagonals.
//!
//! An [`Observer`] sees each stage's output for the digest gates.


pub mod hashstat;
pub mod observer;
mod prelim;
mod setup;
mod target;

pub use observer::*;
use prelim::*;
use setup::*;
pub use target::DB_ERROR;

use crate::hits::*;
pub use crate::hits::QueryHits;

use crate::blastn::frontend::{Resolved, Strand, Target as CliTarget, Task};
use crate::blastn::options::GREEDY;
use crate::query::layer::{self as query_layer, LayerOptions, QueryBatch, QueryRecord};
use crate::scoring::ka::RpMatrix;
use crate::batch::{Batcher, take_batch};
use crate::gapped::{self, GappedParams, Hsp, InitHsp};
use crate::greedy::GreedyScoring;
use crate::matrix::NuclMatrix;
use crate::params::{self, BatchParams};
use crate::scan::{Lookup, Template};
use crate::seed::{CompressedQuery, LutType};
use crate::seqdb::SeqDb;
use crate::subjects;
use crate::traceback::{self, TbHsp, TbParams, TbTry};
use crate::ungapped::{NaCutoffs, NaWordParams, SubjectView, WordFinder};

pub use crate::db::target::Target;

/// Engine options outside the command line.
#[derive(Clone, Copy, Debug, Default)]
pub struct RunOptions {
    /// stop after the prelim gapped stage (digest gates; allows the paths
    /// whose later stages aren't ported)
    pub prelim_only: bool,
}

// ---------------------------------------------------------------------------
// the search

/// What [`run_with`] hands each finished query batch to: the target, every
/// query record of the run, the batch's record range, and its records' hit
/// lists (records without hits get none).
pub type BatchSink<'s> = dyn FnMut(&Target, &[QueryRecord], std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 's;

/// Runs the search. Returns the query records and, per kept record, its hit
/// lists in output order (records without hits get none).
pub fn run(r: &Resolved, opts: RunOptions, obs: &mut impl Observer) -> Result<(Vec<QueryRecord>, Vec<QueryHits>), String> {
    let mut all = Vec::new();
    let recs = run_with(r, opts, obs, &mut |_, _, _, h| {
        all.extend(h);
        Ok(())
    })?;
    Ok((recs, all))
}

/// Runs the search, handing each query batch's results to `sink` as soon
/// as the batch is done (streamed output). Returns the query records.
pub fn run_with(r: &Resolved, opts: RunOptions, obs: &mut impl Observer, sink: &mut BatchSink)
                -> Result<Vec<QueryRecord>, String> {
    let recs = crate::blastn::frontend::read_for(r)?;
    let tgt = Target::open(r)?;
    run_on(r, recs, &tgt, opts, obs, sink)
}

/// [`run_with`] on query records already read and a target already opened
/// (the rmblastn library API: the query comes as text, and the opened
/// libraries are kept across calls).
pub fn run_on(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, obs: &mut impl Observer,
              sink: &mut BatchSink) -> Result<Vec<QueryRecord>, String> {
    let o = &r.core;
    if r.parse_deflines {
        // refuse ids -parse_deflines can't read before searching
        crate::output::tabular::QueryIds::all(&recs, true)?;
    }
    let lo = LayerOptions::from_resolved(r);
    let totals = tgt.totals();
    let space = params::SearchSpace {
        avg_subject_len: totals.avg_len as i64,
        dbsize: o.db_length,
        searchsp: o.searchsp_eff,
        warts_and_all: r.warts_and_all,
        ..params::SearchSpace::new(totals.used_total_length, totals.used_num_seqs)
    };
    let user_matrix = match &o.matrix {
        Some(name) if !name.is_empty() => {
            let dir = r.matrix_dir.clone().or_else(|| std::env::var("BLASTMAT").ok()).unwrap_or_else(|| ".".into());
            Some((name.clone(), NuclMatrix::read(std::path::Path::new(&dir).join(name)).map_err(|e| e.to_string())?))
        }
        _ => None,
    };
    let scoring = params::Scoring::from_core(o, user_matrix.as_ref().map(|(n, m)| (n.as_str(), m)));
    let matrix = match &user_matrix {
        Some((_, m)) => m.m,
        None => RpMatrix::new(o.reward, o.penalty).m,
    };
    let mega = matches!(r.task, Task::Megablast | Task::DcMegablast);
    // GetDbTotalLength: the -subject set's is cast to int
    let db_total = match tgt {
        Target::Db(_) => totals.total_length,
        Target::Subjects(_) => totals.total_length as i32 as i64,
    };
    let mut batcher = Batcher::new(mega, db_total)?;
    let chunk = crate::batch::chunk_size(mega)?;
    let overlap = query_layer::overlap_size()?;
    let lens: Vec<usize> = recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect();
    let oids = tgt.oids();
    let mut digest_batch: i64 = -1;
    let mut last_oid: i64 = -1;
    let mut size = batcher.first();
    let mut at = 0usize;
    while at < recs.len() {
        // perf mode: every query is its own batch
        let n = if r.perf_mode { 1 } else { take_batch(&lens[at..], size) };
        if n == 0 {
            return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
        }
        let idx: Vec<usize> = (at..at + n).filter(|&i| recs[i].range.is_some()).collect();
        let first = at;
        at += n;
        let mut results: Vec<QueryHits> = Vec::new();
        if idx.is_empty() {
            size = batcher.next(0);
            sink(tgt, &recs, first..at, results)?;
            continue;
        }
        let kept: Vec<&QueryRecord> = idx.iter().map(|&i| &recs[i]).collect();
        let qlens: Vec<usize> = kept.iter().map(|x| x.len()).collect();
        let plan = if r.perf_mode { None } else { query_layer::plan_chunks(&qlens, chunk, overlap, o.gapped_calculation) };
        let full = query_layer::build(&kept, &lo)?;
        // a split batch: the full setup (traceback, statistics), then each
        // chunk's own (prelim_stage.cpp CBlastPrelimSearch::Run)
        let (setups, chunk_sp, full_setup, ctxs): (Vec<QueryBatch>, Vec<i64>, Option<(BatchParams, QueryBatch)>,
                                                   Vec<Vec<Option<(i32, i32)>>>) = match &plan {
            None => (vec![full], Vec::new(), None, Vec::new()),
            Some(chunks) => {
                let bp = params::derive_batch(&scoring, &params::query_contexts(&full.query), &space)?;
                let sp = if o.searchsp_eff == 0 { bp.stats.eff_searchsp.iter().map(|&x| x as i64).collect() } else { vec![] };
                let stored: Vec<Vec<(u32, u32)>> =
                    kept.iter().map(|x| query_layer::stored_masks(x, &lo)).collect::<Result<_, _>>()?;
                let s = chunks.iter().map(|c| query_layer::build_chunk(&kept, &stored, c, &lo)).collect::<Result<_, _>>()?;
                let ctxs = query_layer::chunk_contexts(chunks, &qlens, r.strand, overlap);
                (s, sp, Some((bp, full)), ctxs)
            }
        };
        let phl = prelim_hitlist_size(o.hitlist_size, o.gapped_calculation);
        let mut saved_total = 0i64;
        let mut global: Vec<Vec<List<PHsp>>> = (0..kept.len()).map(|_| Vec::new()).collect();
        let mut batch_bp: Option<(BatchParams, QueryBatch)> = full_setup;
        for (ci, setup) in setups.into_iter().enumerate() {
            let q = &setup.query;
            let bp = params::derive_batch_searchsp(&scoring, &params::query_contexts(q), &space, &chunk_sp)?;
            if plan.is_some() && !bp.context.valid.iter().any(|&v| v) {
                // "search cannot proceed due to errors in all contexts":
                // BLAST skips the chunk
                continue;
            }
            let nq = setup.records.len();
            let mut writer = Writer::new(o, nq, r.warts_and_all);
            let lookup = build_lookup(q, o, &setup.segments)?;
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
            let mut wf = WordFinder::new(q, &lookup, wp, matrix, o.reward, o.penalty, cut.clone());
            if r.perf_mode {
                wf.exact_diagonals();
            }
            // measurement (M9 design): a shadow word finder running each
            // unit of subject chunks speculatively, compared with the real one
            let mut hs = hashstat::Stat::new(&mut wf, || WordFinder::new(q, &lookup, wp, matrix, o.reward, o.penalty,
                                                                        cut.clone()));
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
                cut: (*cuts.iter().min().unwrap(), *cuts.iter().max().unwrap(),
                      cuts.iter().fold(0u64, |h, &c| mix(h, c as u32))),
            };
            let mut ws = gapped::Workspace::default();
            let cq = CompressedQuery::new(q);
            // Subjects run in groups: phase A scans each subject in order
            // (the word finder's diagonal state carries over), keeping each
            // chunk's seeds digest, initial HSPs and unpacked bases; phase B
            // runs the group's gapped DPs (in SIMD lanes when they are DPs,
            // gapped::run_subjects_waves, identical by construction), then
            // each subject's chunk merge and tail in the same order as one
            // subject at a time (observer events too).
            let lanes = o.gapped_calculation && gs.gp.greedy.is_none() && !opts.prelim_only;
            // Lanes run in waves (gapped::run_subjects_waves): one pending
            // extension per chunk per round, so no DP runs that BLAST's
            // containment test would skip; a round too small to fill a SIMD
            // register runs on the scalar DP.
            let mut lane_engine = crate::gapped_simd::Engine::default();
            const GROUP_BYTES: usize = 64 << 20;
            const GROUP_SUBJECTS: usize = 4096;
            let want_digests = digests(obs);
            let mut next_oid = 0usize;
            loop {
                let mut group: Vec<(usize, Vec<ChunkWork>)> = Vec::new();
                let mut group_bytes = 0usize;
                while next_oid < oids.len() && group_bytes < GROUP_BYTES && group.len() < GROUP_SUBJECTS {
                    let oid = oids[next_oid];
                    next_oid += 1;
                    let packed = tgt.packed(oid);
                    let (cks, masked) = tgt.subject_chunks(oid);
                    let mut works = Vec::with_capacity(cks.len());
                    for (c, overlap) in cks {
                        if let Some(h) = hs.as_mut() {
                            h.chunk_start(&mut wf, c.length.max(0) as u64);
                        }
                        let s = &packed[c.offset as usize / 4..];
                        let ranges = masked.then_some(&c.ranges[..]);
                        // a hard-masked stretch can be empty (or, with
                        // overlapping masks, of negative length)
                        let clen = c.length.max(0) as usize;
                        let (mut nseeds, mut sh, mut ne, mut eh, mut saved) = (0u64, 0u64, 0u64, 0u64, 0u64);
                        let mut inits: Vec<InitHsp> = Vec::new();
                        // the chunk unpacked and padded (PAD readable bytes
                        // each side), made on its first seed when the word
                        // finder extends exactly (the SIMD kernel reads it),
                        // and reused by the gapped stage
                        let mut unpacked: Option<Vec<u8>> = None;
                        if clen > 0 {
                            lookup.scan(q, &cq, s, clen, ranges, |qo, so, range| {
                                if want_digests {
                                    nseeds += 1;
                                    sh = mix(mix(mix(sh, oid as u32), qo), so);
                                }
                                let view = if wp.exact_extension {
                                    let b = unpacked.get_or_insert_with(|| unpack_padded(s, clen));
                                    SubjectView { packed: s, len: clen, bases: Some(&b[PAD..PAD + clen]),
                                                  padded: Some((&b[..], PAD)) }
                                } else {
                                    SubjectView::packed(s, clen)
                                };
                                let real = wf.hit(&view, qo, so, range);
                                if let Some(h) = hs.as_mut() {
                                    h.seed(&view, qo, so, range, real);
                                }
                                if let Some(e) = real {
                                    if want_digests {
                                        let mut x = eh;
                                        for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length] {
                                            x = mix(x, v as u32);
                                        }
                                        eh = mix(x, e.score as u32);
                                        ne += 1;
                                    }
                                    saved += e.saved as u64;
                                    if e.saved {
                                        inits.push(InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start,
                                                             s_start: e.s_start, length: e.length, score: e.score });
                                    }
                                }
                            });
                        }
                        wf.subject_done_len(c.length);
                        if let Some(h) = hs.as_mut() {
                            h.chunk_end(&wf, c.length);
                        }
                        if oid as i64 <= last_oid || digest_batch < 0 {
                            digest_batch += 1;
                        }
                        last_oid = oid as i64;
                        saved_total += saved as i64;
                        let digest = (nseeds > 0).then(|| ChunkDigest { batch: digest_batch, qlen: q.blast_len(), oid,
                                                                        seeds: nseeds, seed_hash: sh, exts: ne,
                                                                        ext_hash: eh, saved });
                        if o.gapped_calculation && !inits.is_empty() && unpacked.is_none() {
                            unpacked = Some(unpack_padded(s, clen));
                        }
                        group_bytes += unpacked.as_ref().map_or(0, |b| b.len());
                        let had_inits = !inits.is_empty();
                        works.push(ChunkWork { offset: c.offset, overlap, clen, unpacked, inits, digest, had_inits, in_lanes: false });
                    }
                    group.push((oid, works));
                }
                if group.is_empty() {
                    break;
                }
                // phase B: the group's DPs in waves, in subject/chunk order
                let mut lane_results = if lanes {
                    let mut subjects: Vec<(&[u8], Vec<InitHsp>)> = Vec::new();
                    for (_, works) in group.iter_mut() {
                        for w in works.iter_mut().filter(|w| w.had_inits) {
                            let b = w.unpacked.as_ref().unwrap();
                            subjects.push((&b[PAD..PAD + w.clen], std::mem::take(&mut w.inits)));
                        }
                    }
                    let res = gapped::run_subjects_waves(&mut lane_engine, &mut ws, &gs.gp, q, &mut subjects);
                    // the sorted initial HSPs go back to their chunks
                    let back: Vec<Vec<InitHsp>> = subjects.into_iter().map(|(_, v)| v).collect();
                    let mut back = back.into_iter();
                    for (_, works) in group.iter_mut() {
                        for w in works.iter_mut().filter(|w| w.had_inits && w.inits.is_empty()) {
                            w.inits = back.next().unwrap();
                            w.in_lanes = true;
                        }
                    }
                    res.into_iter()
                } else {
                    Vec::new().into_iter()
                };
                for (oid, works) in group {
                    // the merged prelim list over the subject's chunks
                    let mut combined: Option<Vec<Hsp>> = None;
                    for mut w in works {
                        if let Some(d) = &w.digest {
                            obs.chunk(d);
                        }
                        // s_BlastSearchEngineOneContext, per chunk: the
                        // chunk's HSP list (gapped: purged and sorted;
                        // ungapped: BLAST_GetUngappedHSPList), shifted to
                        // subject coordinates and merged
                        let mut chunk_hsps: Vec<Hsp> = Vec::new();
                        if o.gapped_calculation && !w.inits.is_empty() {
                            let (tries, mut hsps) = if w.in_lanes {
                                lane_results.next().unwrap()
                            } else {
                                let b = w.unpacked.as_ref().unwrap();
                                w.inits.sort_by(gapped::compare_init);
                                gapped::run_subject::<false>(&mut ws, &gs.gp, q, &b[PAD..PAD + w.clen], &mut w.inits)
                            };
                            obs.gapped(oid, &w.inits, &tries, &hsps, &gs.gp, gs.cut);
                            if !opts.prelim_only && !hsps.is_empty() {
                                gapped::purge_common_endpoints(&mut hsps);
                                hsps.sort_by(gapped::cmp_score);
                                chunk_hsps = hsps;
                            }
                        } else if !o.gapped_calculation && !w.inits.is_empty() && !opts.prelim_only {
                            w.inits.sort_by(gapped::compare_init);
                            chunk_hsps = gapped::ungapped_hsps(q, &w.inits);
                        }
                        if !chunk_hsps.is_empty() {
                            for h in chunk_hsps.iter_mut() {
                                h.s_off += w.offset;
                                h.s_end += w.offset;
                                h.s_gapped_start += w.offset;
                            }
                            gapped::merge_subject_chunk(&mut combined, chunk_hsps, w.offset, w.overlap,
                                                        o.gapped_calculation);
                            // per-chunk Blast_HSPListSubjectBestHit on
                            // preliminary scores and extents: BLAST's, only
                            // under -warts-and-all (decisions.md); by default
                            // best-hit runs once, on final scores
                            // (s_FilterBlastResults)
                            let early = o.subject_besthit.filter(|_| r.warts_and_all);
                            if let (Some(rd), Some(v)) = (early, combined.as_mut()) {
                                subject_besthit(v, rd as i32, |h| (h.context, h.q_off, h.q_end),
                                                |c| q.contexts[c as usize].len as i32);
                            }
                        }
                    }
                    let Some(subject_hsps) = combined else { continue };
                    if opts.prelim_only || subject_hsps.is_empty() {
                        continue;
                    }
                    // s_BlastSearchEngineCore: prelim e-values (round-down only
                    // when gapped) and the e-value reap, on the preliminary
                    // scores, ungapped searches included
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
                        let sb = tgt.blastna_search(oid as usize);
                        let hsps: Vec<Hsp> = list.iter().map(|p| p.h).collect();
                        list = traceback::reevaluate_ungapped_list(&matrix, &bp.context.cutoff, o.percent_identity, q,
                                                                   setup.nomask.as_deref(), &sb, &hsps)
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
                    if list.is_empty() {
                        continue;
                    }
                    obs.prelim(oid as u32, &list.iter().map(|p| p.h).collect::<Vec<_>>());
                    writer.write(oid as u32, list, &|c| q.contexts[c as usize].len as i32);
                }
            }
            // the measurement's last unit closes here (before the setup moves)
            drop(hs);
            if opts.prelim_only {
                continue;
            }
            let lists = writer.finish(nq);
            match &plan {
                None => {
                    global = lists;
                    batch_bp = Some((bp, setup));
                }
                Some(chunks) => stream_merge(&mut global, lists, &chunks[ci].parts, &ctxs[ci], overlap as i32, phl),
            }
        }
        size = if plan.is_some() { batcher.next(0) } else { batcher.next(saved_total as i32) };
        if opts.prelim_only {
            continue;
        }
        let Some((bp, setup)) = batch_bp else {
            sink(tgt, &recs, first..at, results)?;
            continue;
        };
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
        let mut fin: Vec<HitHeap<TbHsp>> = (0..kept.len()).map(|_| HitHeap::new(o.hitlist_size.max(1) as usize)).collect();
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
            let mut tb_engine = crate::gapped_simd::Engine::default();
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
        sink(tgt, &recs, first..at, results)?;
    }
    Ok(recs)
}

