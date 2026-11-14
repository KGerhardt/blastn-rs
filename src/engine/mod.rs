//! The blastn search engine (M2–M6): one pipeline for every task, from the
//! resolved command line to each query's hit lists in output order.
//!
//! Two semantics (docs/decisions.md, "Query coupling through whole-file
//! batches"): by default every query is searched as if alone (exact
//! per-query diagonal state and containment trees), so the records are cut
//! into parts by scheduling alone ([`run_parts`]); `-warts-and-all` keeps
//! BLAST's batches, which couple the queries of a batch.
//!
//! Per query batch or part (`-warts-and-all`: `batch::Batcher`, BLAST's
//! mixer chain):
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
//! `-perf-mode` is the default mode without query splitting (each query
//! searched whole), also under `-warts-and-all`.
//!
//! An [`Observer`] sees each stage's output for the digest gates.


pub mod observer;
mod prelim;

pub mod timing;
mod setup;
mod target;
mod tback;

pub use observer::*;
use setup::*;
pub use target::DB_ERROR;

use crate::hits::*;
pub use crate::hits::QueryHits;

use crate::cli::frontend::{Resolved, Strand, Target as CliTarget, Task};
use crate::cli::options::GREEDY;
use crate::query::layer::{self as query_layer, LayerOptions, QueryBatch, QueryRecord};
use crate::scoring::ka::RpMatrix;
use crate::query::batch::{Batcher, take_batch};
use crate::extend::gapped::{self, GappedParams, Hsp, InitHsp};
use crate::extend::gapped::greedy::GreedyScoring;
use crate::scoring::matrix::NuclMatrix;
use crate::scoring::params::{self, BatchParams};
use crate::seed::scan::{Lookup, Template};
use crate::seed::{CompressedQuery, LutType};
use crate::db::seqdb::SeqDb;
use crate::db::subjects;
use crate::traceback::{self, TbHsp, TbParams, TbTry};
use crate::extend::ungapped::{NaCutoffs, NaWordParams, QueryKernels, SubjectView, WordFinder};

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
    let t_all = std::time::Instant::now();
    let recs = crate::cli::frontend::read_for(r)?;
    let t = timing::add(0, t_all);
    let tgt = Target::open(r)?;
    timing::add(1, t);
    let out = run_on(r, recs, &tgt, opts, obs, sink);
    timing::add(7, t_all);
    out
}

/// [`run_with`] on query records already read and a target already opened
/// (the rmblastn library API: the query comes as text, and the opened
/// libraries are kept across calls).
pub fn run_on(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, obs: &mut impl Observer,
              sink: &mut BatchSink) -> Result<Vec<QueryRecord>, String> {
    run_on_in(r, recs, tgt, opts, crate::seq::pool::Threads::process(r.threads)?, obs, sink)
}

/// [`run_on`] with the threads given: helpers from a caller's pool
/// ([`crate::seq::pool::Threads::in_pool`]) or the process's.
pub fn run_on_in(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, th: crate::seq::pool::Threads,
                 obs: &mut impl Observer, sink: &mut BatchSink) -> Result<Vec<QueryRecord>, String> {
    let out = run_on_inner(r, recs, tgt, opts, th, obs, sink);
    // ULTRA's models (large) are kept only for the run
    crate::query::mask::ultra::release();
    out
}

fn run_on_inner(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, th: crate::seq::pool::Threads,
                obs: &mut impl Observer, sink: &mut BatchSink) -> Result<Vec<QueryRecord>, String> {
    let o = &r.core;
    if r.parse_deflines {
        // refuse ids -parse_deflines can't read before searching
        crate::output::tabular::QueryIds::all(&recs, true)?;
    }
    let run = Run::new(r, tgt, th)?;
    let scoring = run.scoring(o);
    let (lo, space) = (&run.lo, &run.space);
    let mut batcher = Batcher::new(run.mega, run.db_total)?;
    let (chunk, overlap) = (run.chunk, run.overlap);
    let lens: Vec<usize> = recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect();
    let oids = tgt.oids();
    if per_query(r) {
        return run_parts(r, &run, tgt, &oids, recs, &scoring, &batcher, opts, obs, sink);
    }
    let b = BatchEnv { r, run: &run, tgt, oids: &oids, recs: &recs, scoring: &scoring, space, lo, chunk, overlap, opts,
                       stored: None, seed: None };
    // the digest gates' (batch, last oid) count across setups
    let mut dg: (i64, i64) = (-1, -1);
    let mut size = batcher.first();
    if batcher.is_fixed() && !digests(obs) {
        // every batch boundary known up front ($BATCH_SIZE): batches run
        // at once, caller first, handed to the sink in order as they commit
        let mut ranges = Vec::new();
        let mut at = 0usize;
        while at < recs.len() {
            let n = take_batch(&lens[at..], size);
            if n == 0 {
                return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
            }
            ranges.push(at..at + n);
            at += n;
            size = batcher.next(0);
        }
        let one = |k: usize| {
            let mut dg = (-1, -1);
            search_batch(&b, ranges[k].clone(), true, &mut (), &mut dg)
        };
        let st = crate::seq::sched::caller_first(run.th.pool(), run.th.helpers(), ranges.len(), 4 * run.threads, one,
                                                 |ks, x| {
            let mut x = x;
            for k in ks {
                let out = match x.take() {
                    Some(o) => o?,
                    None => one(k)?,
                };
                if let Some(hits) = out.hits {
                    let t = std::time::Instant::now();
                    sink(tgt, &recs, ranges[k].clone(), hits)?;
                    timing::add(6, t);
                }
            }
            Ok(())
        })?;
        crate::seq::sched::record(&st);
        return Ok(recs);
    }
    let mut at = 0usize;
    while at < recs.len() {
        let n = take_batch(&lens[at..], size);
        if n == 0 {
            return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
        }
        let out = search_batch(&b, at..at + n, true, obs, &mut dg)?;
        size = batcher.next(out.extensions);
        if let Some(hits) = out.hits {
            let t = std::time::Instant::now();
            sink(tgt, &recs, at..at + n, hits)?;
            timing::add(6, t);
        }
        at += n;
    }
    Ok(recs)
}

/// What every batch of a run shares.
struct BatchEnv<'a> {
    r: &'a Resolved,
    run: &'a Run<'a>,
    tgt: &'a Target,
    oids: &'a [usize],
    recs: &'a [QueryRecord],
    scoring: &'a params::Scoring<'a>,
    space: &'a params::SearchSpace,
    lo: &'a LayerOptions,
    chunk: i64,
    overlap: i64,
    opts: RunOptions,
    /// every record's stored masks, computed up front (default mode);
    /// `None`: per batch
    stored: Option<&'a [Vec<(u32, u32)>]>,
    /// the run's contiguous table choice (default mode); `None`: each
    /// setup's own (BLAST's)
    seed: Option<(LutType, usize)>,
}

/// One batch's results: each kept record's hit lists (None under
/// `prelim_only`), and its saved ungapped extensions for the batch-size
/// chain (0 after a split batch).
struct BatchOut {
    hits: Option<Vec<QueryHits>>,
    extensions: i32,
}

/// One query batch, records `range`: masks and setups, each setup's
/// preliminary search, traceback. `split`: BLAST's query splitting applies
/// (else the batch is searched whole).
fn search_batch(b: &BatchEnv, range: std::ops::Range<usize>, split: bool, obs: &mut impl Observer,
                dg: &mut (i64, i64)) -> Result<BatchOut, String> {
    let BatchEnv { r, run, tgt, oids, recs, scoring, space, lo, chunk, overlap, opts, stored, seed } = *b;
    let o = &r.core;
    let idx: Vec<usize> = range.clone().filter(|&i| recs[i].range.is_some()).collect();
    if idx.is_empty() {
        return Ok(BatchOut { hits: Some(Vec::new()), extensions: 0 });
    }
    let t_setup = std::time::Instant::now();
    let kept: Vec<&QueryRecord> = idx.iter().map(|&i| &recs[i]).collect();
    let qlens: Vec<usize> = kept.iter().map(|x| x.len()).collect();
    let plan = if !split {
        None
    } else {
        query_layer::plan_chunks(&qlens, chunk, overlap, o.gapped_calculation)
    };
    // each record's masks once (DUST etc.), records in parallel; the
    // full setup and every chunk setup share them
    let stored: Vec<Vec<(u32, u32)>> = match stored {
        Some(all) => idx.iter().map(|&i| all[i].clone()).collect(),
        None => run.map(&kept, |x| query_layer::stored_masks(x, lo)).into_iter().collect::<Result<_, _>>()?,
    };
    let full = query_layer::build_masked(&kept, &stored, lo)?;
    // a split batch: the full setup (traceback, statistics), then each
    // chunk's own (prelim_stage.cpp CBlastPrelimSearch::Run)
    let (setups, chunk_sp, full_setup, ctxs): (Vec<QueryBatch>, Vec<i64>, Option<(BatchParams, QueryBatch)>,
                                               Vec<Vec<Option<(i32, i32)>>>) = match &plan {
        None => (vec![full], Vec::new(), None, Vec::new()),
        Some(chunks) => {
            let bp = params::derive_batch(&scoring, &params::query_contexts(&full.query), &space)?;
            let sp = if o.searchsp_eff == 0 { bp.stats.eff_searchsp.iter().map(|&x| x as i64).collect() } else { vec![] };
            let s = run
                .map(chunks, |c| query_layer::build_chunk(&kept, &stored, c, lo))
                .into_iter()
                .collect::<Result<_, _>>()?;
            let ctxs = query_layer::chunk_contexts(chunks, &qlens, r.strand, overlap);
            (s, sp, Some((bp, full)), ctxs)
        }
    };
    timing::add(2, t_setup);
    let phl = prelim_hitlist_size(o.hitlist_size, o.gapped_calculation);
    let mut saved_total = 0i64;
    let mut global: Vec<Vec<List<PHsp>>> = (0..kept.len()).map(|_| Vec::new()).collect();
    let mut batch_bp: Option<(BatchParams, QueryBatch)> = full_setup;
    // a split batch's chunk setups are independent (each its own
    // lookup, diagonal state and lists, merged afterwards in chunk
    // order): run them at once, unless the observer records stage
    // digests, which number setups in order
    let mut setups = setups;
    if let (Some(chunks), false) = (&plan, digests(obs)) {
        let jobs: Vec<(usize, QueryBatch, BatchParams)> = setups
            .drain(..)
            .enumerate()
            .map(|(ci, setup)| {
                let bp = params::derive_batch_searchsp(&scoring, &params::query_contexts(&setup.query), &space, &chunk_sp)?;
                Ok((ci, setup, bp))
            })
            .filter(|j: &Result<(usize, QueryBatch, BatchParams), String>| {
                // "search cannot proceed due to errors in all contexts":
                // BLAST skips the chunk
                j.as_ref().map_or(true, |(_, _, bp)| bp.context.valid.iter().any(|&v| v))
            })
            .collect::<Result<_, String>>()?;
        let lists = run.map(&jobs, |(_, setup, bp)| {
            let (mut dg, mut saved) = ((-1, -1), 0i64);
            prelim::run_setup(r, run, tgt, oids, setup, bp, seed, opts, &mut (), &mut dg, &mut saved)
        });
        for ((ci, _, _), l) in jobs.iter().zip(lists) {
            if let Some(l) = l? {
                stream_merge(&mut global, l, &chunks[*ci].parts, &ctxs[*ci], overlap as i32, phl);
            }
        }
    }
    for (ci, setup) in setups.into_iter().enumerate() {
        let q = &setup.query;
        let bp = params::derive_batch_searchsp(&scoring, &params::query_contexts(q), &space, &chunk_sp)?;
        if plan.is_some() && !bp.context.valid.iter().any(|&v| v) {
            // "search cannot proceed due to errors in all contexts":
            // BLAST skips the chunk
            continue;
        }
        let Some(lists) = prelim::run_setup(r, run, tgt, oids, &setup, &bp, seed, opts, obs, dg, &mut saved_total)? else {
            continue;
        };
        match &plan {
            None => {
                global = lists;
                batch_bp = Some((bp, setup));
            }
            Some(chunks) => stream_merge(&mut global, lists, &chunks[ci].parts, &ctxs[ci], overlap as i32, phl),
        }
    }
    let extensions = if plan.is_some() { 0 } else { saved_total as i32 };
    if opts.prelim_only {
        return Ok(BatchOut { hits: None, extensions });
    }
    let Some((bp, setup)) = batch_bp else {
        return Ok(BatchOut { hits: Some(Vec::new()), extensions });
    };
    let t = std::time::Instant::now();
    let results = tback::traceback_batch(r, run, tgt, &setup, &bp, global, &idx, obs)?;
    timing::add(5, t);
    Ok(BatchOut { hits: Some(results), extensions })
}



// ---------------------------------------------------------------------------
// the default mode: in-memory query parts (docs/plans/parts_parallel.md)

/// The default mode's search: every query as if searched alone (exact
/// per-query diagonal state and containment trees), so the records are
/// cut into parts by scheduling alone: contiguous runs of records searched
/// together (one setup each), run at once, caller first, and handed to
/// the sink in order. Output never depends on the parts or the threads.
///
/// What BLAST decides per batch, decided independently of the parts:
/// - query splitting: each query BLAST would split searched alone is a part
///   of its own, split as stock splits it alone ([`plan_parts`]);
/// - the contiguous table type and `lut`: BLAST's choice for the whole
///   input as one batch ([`run_seed_rule`]; per query, as alone, under
///   `BLAST_RS_SEED_RULE=query`: `prelim::seed_classes`).
#[allow(clippy::too_many_arguments)]
fn run_parts(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], recs: Vec<QueryRecord>, scoring: &params::Scoring,
             batcher: &Batcher, opts: RunOptions, obs: &mut impl Observer, sink: &mut BatchSink)
             -> Result<Vec<QueryRecord>, String> {
    let o = &r.core;
    let lo = &run.lo;
    let t = std::time::Instant::now();
    // every record's masks once, records in parallel
    let stored: Vec<Vec<(u32, u32)>> =
        run.map(&recs, |x| query_layer::stored_masks(x, lo)).into_iter().collect::<Result<_, _>>()?;
    let seed = if o.mb_template_length > 0 { None } else { Some(run_seed_rule(&recs, &stored, lo, o.word_size as usize)?) };
    timing::add(2, t);
    let db_bases: usize = oids.iter().map(|&x| tgt.len(x)).sum();
    // -perf-mode: the default without query splitting
    let parts = plan_parts(&recs, &stored, batcher.max_size(), run.chunk, run.overlap,
                           o.gapped_calculation && !r.perf_mode, part_count(db_bases, run.threads))?;
    let b = BatchEnv { r, run, tgt, oids, recs: &recs, scoring, space: &run.space, lo, chunk: run.chunk,
                       overlap: run.overlap, opts, stored: Some(&stored), seed };
    let mut emit = |k: usize, out: BatchOut| -> Result<(), String> {
        if let Some(hits) = out.hits {
            let t = std::time::Instant::now();
            sink(tgt, &recs, parts[k].0.clone(), hits)?;
            timing::add(6, t);
        }
        Ok(())
    };
    if digests(obs) {
        // the digest gates number setups in order: one part after another
        let mut dg: (i64, i64) = (-1, -1);
        for (k, (range, split)) in parts.iter().enumerate() {
            let out = search_batch(&b, range.clone(), *split, obs, &mut dg)?;
            emit(k, out)?;
        }
        return Ok(recs);
    }
    // BLAST_RS_TIMING: per-part sizes, times, threads, RSS (stderr)
    let diag = timing::on().then(|| timing::PartDiag::new(parts.len()));
    if diag.is_some() {
        eprintln!("timing parts G {} parts {} split {} threads {} window {} db_bases {} min_unit {}",
                  part_count(db_bases, run.threads), parts.len(), parts.iter().filter(|p| p.1).count(), run.threads,
                  4 * run.threads, db_bases, prelim::MIN_UNIT_BASES);
    }
    let one = |k: usize| {
        let go = || search_batch(&b, parts[k].0.clone(), parts[k].1, &mut (), &mut (-1, -1));
        match &diag {
            Some(d) => d.part(k, go),
            None => go(),
        }
    };
    let step = |ks: std::ops::Range<usize>, x: Option<Result<BatchOut, String>>| {
        let mut x = x;
        for k in ks {
            let out = match x.take() {
                Some(o) => o?,
                None => one(k)?,
            };
            emit(k, out)?;
        }
        Ok(())
    };
    let st = match prelim::chaos_seed() {
        Some(seed) => crate::seq::sched::chaos(seed, parts.len(), one, step)?,
        None => crate::seq::sched::caller_first(run.th.pool(), run.th.helpers(), parts.len(), 4 * run.threads, one,
                                                step)?,
    };
    crate::seq::sched::record(&st);
    if let Some(d) = &diag {
        let sizes: Vec<(usize, usize, usize, usize, bool)> = parts
            .iter()
            .map(|(rg, split)| {
                let bases = rg.clone().map(|i| recs[i].len()).sum();
                let um = rg.clone().map(|i| query_layer::unmasked_len(&recs[i], &stored[i])).sum();
                (rg.start, rg.len(), bases, um, *split)
            })
            .collect();
        d.report(&sizes);
    }
    drop(b);
    Ok(recs)
}

/// The axis rule (docs/plans/parts_parallel.md §2): enough parts for the
/// scheduler's look-ahead (4 per thread) beyond what the database's subject
/// units give at their smallest size; 1 when the database alone gives
/// enough (no rescans). `BLAST_RS_PARTS` sets the count (tests; output
/// never depends on it).
fn part_count(db_bases: usize, threads: usize) -> usize {
    if let Some(g) = std::env::var("BLAST_RS_PARTS").ok().and_then(|v| v.parse::<usize>().ok()) {
        return g.max(1);
    }
    let units = db_bases.div_ceil(prelim::MIN_UNIT_BASES).max(1);
    (4 * threads).div_ceil(units).max(1)
}

/// The default mode's parts, `(records, split)`: each query BLAST's
/// splitter would cut searched alone (`plan_chunks` on its own length) is
/// a part of its own, searched split, so its chunks are the ones stock
/// gives it alone; the records between are cut into `g` contiguous parts
/// balanced by unmasked bases, each at most `max` searched bases (or one
/// record).
#[allow(clippy::too_many_arguments)]
fn plan_parts(recs: &[QueryRecord], stored: &[Vec<(u32, u32)>], max: i32, chunk: i64, overlap: i64, gapped: bool,
              g: usize) -> Result<Vec<(std::ops::Range<usize>, bool)>, String> {
    // every query BLAST would split searched alone
    let forced: Vec<std::ops::Range<usize>> = (0..recs.len())
        .filter(|&i| recs[i].range.is_some() && query_layer::plan_chunks(&[recs[i].len()], chunk, overlap, gapped).is_some())
        .map(|i| i..i + 1)
        .collect();
    let unmasked: Vec<usize> = recs.iter().zip(stored).map(|(x, m)| query_layer::unmasked_len(x, m)).collect();
    let mut free_total = unmasked.iter().sum::<usize>();
    for f in &forced {
        free_total -= unmasked[f.clone()].iter().sum::<usize>();
    }
    let target = free_total.div_ceil(g).max(1);
    let cap = if max > 0 { max as usize } else { usize::MAX };
    let mut out = Vec::new();
    let cut_free = |a: usize, b: usize, out: &mut Vec<(std::ops::Range<usize>, bool)>| {
        let (mut start, mut um, mut raw) = (a, 0usize, 0usize);
        for i in a..b {
            let l = recs[i].len();
            if i > start && (um >= target || raw + l > cap) {
                out.push((start..i, false));
                (start, um, raw) = (i, 0, 0);
            }
            um += unmasked[i];
            raw += l;
        }
        if start < b {
            out.push((start..b, false));
        }
    };
    let mut at = 0usize;
    for f in forced {
        cut_free(at, f.start, &mut out);
        at = f.end;
        out.push((f, true));
    }
    cut_free(at, recs.len(), &mut out);
    Ok(out)
}

/// The default mode's contiguous table rule: BLAST's choice for the whole
/// input searched as one batch, so it never depends on the parts. With at
/// least 32767 estimated entries the choice reads the estimate alone
/// (SmallNa is then excluded); a smaller input is laid out whole and its
/// table chosen as BLAST chooses it (with the SmallNa overflow fallback).
fn run_seed_rule(recs: &[QueryRecord], stored: &[Vec<(u32, u32)>], lo: &LayerOptions, ws: usize)
                 -> Result<(LutType, usize), String> {
    let approx: usize = recs
        .iter()
        .zip(stored)
        .filter(|(x, _)| x.range.is_some())
        .map(|(x, m)| query_layer::query_estimate(x, m, lo).0)
        .sum();
    if approx >= 32767 {
        return Ok(crate::seed::choose_lookup(ws, approx, 0));
    }
    let kept: Vec<&QueryRecord> = recs.iter().filter(|x| x.range.is_some()).collect();
    let ks: Vec<Vec<(u32, u32)>> = recs.iter().zip(stored).filter(|(x, _)| x.range.is_some()).map(|(_, m)| m.clone()).collect();
    let whole = query_layer::build_masked(&kept, &ks, lo)?;
    let l = Lookup::contiguous(&whole.query, ws, &whole.segments);
    Ok((l.plan.table, l.plan.lut))
}

/// Whether queries are searched as if alone (exact per-query state, parts):
/// the default and `-perf-mode`; `-warts-and-all` alone keeps BLAST's
/// batches.
pub(crate) fn per_query(r: &Resolved) -> bool {
    !r.warts_and_all || r.perf_mode
}
