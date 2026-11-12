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


use crate::hits::*;
pub use crate::hits::QueryHits;

use super::frontend::{Resolved, Strand, Target as CliTarget, Task};
use super::options::GREEDY;
use super::query_layer::{self, LayerOptions, QueryBatch, QueryRecord};
use super::stats::RpMatrix;
use crate::batch::{Batcher, take_batch};
use crate::digest::mix;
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

/// The prefix of a database error (BLAST's `BLAST Database error: `, exit
/// status 2).
pub const DB_ERROR: &str = "BLAST Database error: ";

pub use crate::db::target::Target;

impl Target {
    pub fn open(r: &Resolved) -> Result<Self, String> {
        Ok(match &r.target {
            CliTarget::Db(name) => {
                let mut db = SeqDb::open_filtered(name).map_err(|e| format!("{DB_ERROR}{e}"))?;
                // the database filters (crate::dbfilter)
                let ids = match &r.id_list {
                    Some(l) => Some(
                        crate::seqdb::IdFilter::read(&l.path, l.kind, l.negative, r.warts_and_all)
                            .map_err(|e| format!("{DB_ERROR}{e}"))?,
                    ),
                    None => None,
                };
                let tax = match &r.tax {
                    Some(t) => {
                        if db.volumes.iter().any(|v| v.version == 4) {
                            return Err(format!("{DB_ERROR}Taxonomy filtering is not supported in v4 BLAST dbs"));
                        }
                        let list: Vec<String> = match &t.ids {
                            super::frontend::TaxIds::Inline(v) => {
                                v.split(',').filter(|x| !x.is_empty()).map(String::from).collect()
                            }
                            super::frontend::TaxIds::File(p) => crate::dbfilter::TaxFilter::read_list(p)?,
                        };
                        Some(crate::dbfilter::TaxFilter::new(&list, t.negative, t.exact, r.warts_and_all)?)
                    }
                    None => None,
                };
                let mut user: Vec<&dyn crate::seqdb::DeflineFilter> = Vec::new();
                if let Some(f) = &ids {
                    user.push(f);
                }
                if let Some(f) = &tax {
                    user.push(f);
                }
                db.apply_filters(&user, r.warts_and_all).map_err(|e| format!("{DB_ERROR}{e}"))?;
                // TaxIdsToOids: a positive taxonomy list matching no sequence
                // is an error (a negative one only warns)
                if tax.as_ref().is_some_and(|t| !t.taxids.is_empty() && !t.negative) && db.totals().num_seqs == 0 {
                    let base = name.rsplit('/').next().unwrap_or(name);
                    return Err(format!("{DB_ERROR}Taxonomy ID(s) not found in the {base} database."));
                }
                if let Some(m) = &r.db_mask {
                    db.masks = crate::dbmask::DbMasks::open(&db, m)?;
                }
                Target::Db(db)
            }
            CliTarget::Subject { path, range } => {
                let raw = crate::fasta::read_file(std::path::Path::new(path))?;
                if raw.is_empty() {
                    return Err(format!("{path}: the -subject file holds no sequences"));
                }
                let mut rep = subjects::ReadReport::default();
                let recs = subjects::ncbi_nucleotide(&raw, &mut rep)?;
                if r.parse_deflines {
                    for x in &recs {
                        let d = crate::db::seqid::reader_title(&x.defline);
                        let id = d.split(|&c| c <= 0x20).next().unwrap_or(&[]);
                        if !id.is_empty() {
                            crate::defline::parse_fasta_ids(&String::from_utf8_lossy(id))?;
                        }
                    }
                }
                Target::Subjects(subjects::build(&recs, range.map(|x| (x.from, x.to)), r.lcase_masking)?)
            }
        })
    }
}

/// One subject chunk's word-finder digest (the RMB_DIGEST subject line).
#[derive(Clone, Debug)]
pub struct ChunkDigest {
    pub batch: i64,
    pub qlen: usize,
    pub oid: usize,
    pub seeds: u64,
    pub seed_hash: u64,
    pub exts: u64,
    pub ext_hash: u64,
    pub saved: u64,
}

/// Stage outputs for the digest gates.
#[allow(unused_variables)]
pub trait Observer {
    /// whether this observer reads the per-chunk seed/extension digests
    /// (`chunk`); when false the engine doesn't compute them
    const DIGESTS: bool = false;
    /// a setup's lookup table (per batch, or per chunk of a split batch)
    fn lookup(&mut self, plan: &crate::scan::Plan) {}
    fn chunk(&mut self, d: &ChunkDigest) {}
    /// the prelim gapped stage of one subject chunk: inits sorted, tries,
    /// HSPs, and the parameters
    fn gapped(&mut self, oid: usize, inits: &[InitHsp], tries: &[gapped::Try], hsps: &[Hsp], gp: &GappedParams,
              cut: (i32, i32, u64)) {
    }
    /// a subject's prelim list as written to the hit-list stream (`U`)
    fn prelim(&mut self, oid: u32, list: &[Hsp]) {}
    fn traced(&mut self, oid: u32, query: u32, tries: &[TbTry], hsps: &[TbHsp]) {}
}

impl Observer for () {}

/// `O::DIGESTS` for an `impl Observer` argument (constant per instantiation).
fn digests<O: Observer>(_: &O) -> bool {
    O::DIGESTS
}

/// Engine options outside the command line.
#[derive(Clone, Copy, Debug, Default)]
pub struct RunOptions {
    /// stop after the prelim gapped stage (digest gates; allows the paths
    /// whose later stages aren't ported)
    pub prelim_only: bool,
}

// ---------------------------------------------------------------------------
// the search

struct GapSetup {
    gp: GappedParams,
    cut: (i32, i32, u64),
}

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
    let recs = super::frontend::read_for(r)?;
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
        super::tabular::QueryIds::all(&recs, true)?;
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

/// One subject chunk between the two phases of a group (`run_on`).
struct ChunkWork {
    offset: i32,
    overlap: i32,
    clen: usize,
    unpacked: Option<Vec<u8>>,
    inits: Vec<InitHsp>,
    digest: Option<ChunkDigest>,
    had_inits: bool,
    /// the gapped DPs ran in the group's lanes
    in_lanes: bool,
}

/// Readable padding around an unpacked subject chunk (the SIMD ungapped
/// kernel reads fixed-width blocks past both ends).
const PAD: usize = crate::packed::PAD;

/// A subject chunk's 2-bit bases unpacked to one byte each, with `PAD`
/// zero bytes before and after.
fn unpack_padded(packed: &[u8], len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 2 * PAD);
    v.resize(PAD, 0);
    v.extend((0..len).map(|i| crate::packed::base_at(packed, i)));
    v.resize(len + 2 * PAD, 0);
    v
}

fn build_lookup(q: &crate::query::Query, o: &super::options::CoreOptions, segs: &[(i64, i64)]) -> Result<Lookup, String> {
    let ws = o.word_size as usize;
    Ok(if o.mb_template_length > 0 {
        let len = o.mb_template_length as usize;
        let ts = match o.mb_template_type {
            2 => vec![Template::get(ws, len, 0), Template::get(ws, len, 1)],
            t => vec![Template::get(ws, len, t as u8)],
        };
        let ts: Vec<Template> = ts.into_iter().collect::<Option<_>>().ok_or("no such discontiguous template")?;
        Lookup::discontiguous(q, ws, ts, segs)
    } else {
        Lookup::contiguous(q, ws, segs)
    })
}

/// Measurement for the M9 design (docs/parallel_proposals/README.md item
/// 4): with `BLAST_RS_HASHSTAT=<unit bases>` (0: one unit per subject
/// chunk), a shadow word finder runs every unit of consecutive subject
/// chunks speculatively (BLAST's diagonal hash as if earlier units had
/// left unlimited stale cells) next to the real one. Per unit: whether the
/// per-bucket count rule fails (some bucket took more old cells than the
/// real chain had), whether any hash lookup returned something else (what
/// op-log replay validation checks), and whether the unit's ungapped
/// results differ (a recompute is really needed). Output never changes.
pub mod hashstat {
    use crate::ungapped::{NaExtension, SubjectView, WordFinder};
    use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

    /// (units, units starting a setup, count rule fails, reads differ,
    /// results differ; the same four for units after the first of a setup)
    pub static COUNTS: [AtomicU64; 8] = [const { AtomicU64::new(0) }; 8];

    pub struct Stat<'a> {
        spec: WordFinder<'a>,
        unit_bases: u64,
        acc: u64,
        open: bool,
        first: bool,
        started: bool,
        l: Vec<u32>,
        out_real: u64,
        out_spec: u64,
        real_reads: u64,
    }

    fn fold(h: u64, e: Option<NaExtension>) -> u64 {
        let v = e.map_or(0x9E37u64, |e| {
            [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length, e.score]
                .iter()
                .fold(0u64, |x, &y| (x ^ y as u32 as u64).wrapping_mul(0x0000_0100_0000_01B3))
        });
        (h ^ v).wrapping_mul(0x0000_0100_0000_01B3).rotate_left(5)
    }

    impl<'a> Stat<'a> {
        pub fn new(wf: &mut WordFinder<'a>, mk: impl FnOnce() -> WordFinder<'a>) -> Option<Self> {
            let unit_bases: u64 = std::env::var("BLAST_RS_HASHSTAT").ok()?.parse().ok()?;
            if !wf.hash_mode() {
                return None;
            }
            wf.count_reads();
            let mut spec = mk();
            spec.count_reads();
            Some(Stat { spec, unit_bases, acc: 0, open: false, first: true, started: false, l: Vec::new(),
                        out_real: 0, out_spec: 0, real_reads: 0 })
        }

        pub fn chunk_start(&mut self, wf: &mut WordFinder<'a>, len: u64) {
            if !self.open || self.acc >= self.unit_bases {
                self.close();
                self.first = !self.started;
                self.started = true;
                self.l = wf.chain_lengths();
                wf.reset_reads();
                self.spec.spec_unit();
                self.spec.reset_reads();
                (self.out_real, self.out_spec, self.acc, self.real_reads, self.open) = (0, 0, 0, 0, true);
            }
            self.acc += len;
        }

        pub fn seed(&mut self, view: &SubjectView, qo: u32, so: u32, range: u32, real: Option<NaExtension>) {
            let e2 = self.spec.hit(view, qo, so, range);
            self.out_real = fold(self.out_real, real);
            self.out_spec = fold(self.out_spec, e2);
        }

        pub fn chunk_end(&mut self, wf: &WordFinder<'a>, len: i32) {
            self.spec.subject_done_len(len);
            self.real_reads = wf.reads();
        }

        fn close(&mut self) {
            if !self.open {
                return;
            }
            self.open = false;
            let taken = self.spec.spec_taken();
            let count_fail = taken.iter().zip(&self.l).any(|(u, l)| u > l);
            let read_diff = self.real_reads != self.spec.reads();
            let out_diff = self.out_real != self.out_spec;
            let base = if self.first { 0 } else { 4 };
            COUNTS[base].fetch_add(1, Relaxed);
            COUNTS[base + 1].fetch_add(count_fail as u64, Relaxed);
            COUNTS[base + 2].fetch_add(read_diff as u64, Relaxed);
            COUNTS[base + 3].fetch_add(out_diff as u64, Relaxed);
        }
    }

    impl Drop for Stat<'_> {
        fn drop(&mut self) {
            self.close();
        }
    }

    /// The counters on stderr when `BLAST_RS_HASHSTAT` is set.
    pub fn report() {
        if std::env::var_os("BLAST_RS_HASHSTAT").is_none() {
            return;
        }
        let c: Vec<u64> = COUNTS.iter().map(|x| x.load(Relaxed)).collect();
        eprintln!("hashstat first-units {} count-fail {} read-diff {} out-diff {} | later-units {} count-fail {} \
                   read-diff {} out-diff {}", c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]);
    }
}
