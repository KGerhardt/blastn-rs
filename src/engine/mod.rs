//! The blastn search engine (M2–M6): one pipeline for every task, from the
//! resolved command line to each query's hit lists in output order.
//!
//! Two semantics (docs/decisions.md, "Query coupling through whole-file
//! batches"): by default every query is searched as if alone (exact
//! per-query diagonal state and containment trees), so the records are cut
//! into parts by scheduling alone ([`default_plan`]); `-warts-and-all` keeps
//! BLAST's batches, which couple the queries of a batch. Warts mode cuts the
//! query file into `-query-parts` parts (default: the thread count;
//! `query::batch::query_parts`, the benchmark's partition rule) and searches
//! each with BLAST's whole-file semantics ([`warts_plan`], [`warts_chain`]), in parallel: the
//! output of stock on the P partition files, concatenated (decisions.md,
//! "Warts mode in query parts").
//!
//! Both modes run through one parts framework ([`run_plan`]): a plan of
//! contiguous parts, each with a [`Runner`] (one setup batch, or BLAST's
//! batch chain), scheduled caller first and committed in query order.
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
pub mod spill;

pub mod timing;
mod setup;
mod sizing;
mod target;
mod tback;
mod subjcache;

pub use observer::*;
pub(crate) use setup::search_space;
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

/// How finished parts reach the sink ([`run_with_out`]; the default:
/// in query order, held in memory until their commit).
#[derive(Clone, Debug, Default)]
pub struct OutOptions {
    /// commit each finished part as soon as the caller can, in any order
    /// (a consumer that sorts afterwards, e.g. a result database: each
    /// row carries its query index and ranks). The default mode only;
    /// `-warts-and-all`'s parts commit in order regardless
    pub unordered: bool,
    /// spill held parts past a size to files ([`spill::Spill`]); `None`:
    /// held in memory
    pub spill: Option<spill::Spill>,
}

/// What [`run_with`] hands each finished query batch to: the target, every
/// query record of the run, the batch's record range, and its records' hit
/// lists (records without hits get none).
pub type BatchSink<'s> = dyn FnMut(&Target, &[QueryRecord], std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 's;

/// [`run_drained`]'s hook: called with each finished query batch on the
/// thread that ran it, right after it (batches of different parts run
/// concurrently, in any order); what it returns goes to the writer.
pub type EachHook<'e, X> = dyn Fn(&Target, &[QueryRecord], std::ops::Range<usize>, &[QueryHits]) -> Result<X, String>
    + Sync + 'e;

/// [`run_drained`]'s sink: runs on the writer thread, fed what the hook
/// made of every batch once, in completion order.
pub type SendSink<'s, X> = dyn FnMut(&Target, &[QueryRecord], X) -> Result<(), String> + Send + 's;

/// A finished batch on its way to the writer thread (records, hit lists).
type DrainEmit<'e> = dyn Fn(std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + Sync + 'e;

/// How a run hands out its batches.
enum Output<'o, 's, X> {
    /// on the calling thread, in the order and spilling of the options
    Sink(&'o OutOptions, &'o mut BatchSink<'s>),
    /// drained (docs/plans/output_spill.md): `each` on the batch's own
    /// thread, then through a queue of at most `cap` batches to `sink` on
    /// a writer thread of its own; nothing is held for ordering
    Drain(&'o EachHook<'s, X>, &'o mut SendSink<'s, X>, usize),
}

/// Runs the search with drained output (docs/plans/output_spill.md): each
/// finished query batch goes to `each` on the thread that ran it, and what
/// `each` makes of it (rendered text, built rows) to `sink` on a writer
/// thread through a queue of at most `cap` batches (a
/// full queue blocks the search thread that hands over: memory stays
/// bounded by the queue and the parts in flight). Batches arrive in
/// completion order, in both modes (`-warts-and-all` too); the consumer
/// orders them (each covers a contiguous record range, and together they
/// cover every record once). Returns the query records.
pub fn run_drained<X: Send>(r: &Resolved, opts: RunOptions, obs: &mut impl Observer, each: &EachHook<X>,
                            sink: &mut SendSink<X>, cap: usize) -> Result<Vec<QueryRecord>, String> {
    let t_all = std::time::Instant::now();
    let recs = crate::cli::frontend::read_for(r)?;
    let t = timing::add(0, t_all);
    let tgt = Target::open(r)?;
    timing::add(1, t);
    let th = crate::seq::pool::Threads::process(r.threads)?;
    let res = run_on_inner(r, recs, &tgt, opts, Output::Drain(each, sink, cap.max(1)), th, obs);
    crate::query::mask::ultra::release();
    timing::add(7, t_all);
    res
}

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
    run_with_out(r, opts, &OutOptions::default(), obs, sink)
}

/// [`run_with`] with the commit order and spilling of `out`.
pub fn run_with_out(r: &Resolved, opts: RunOptions, out: &OutOptions, obs: &mut impl Observer, sink: &mut BatchSink)
                    -> Result<Vec<QueryRecord>, String> {
    let t_all = std::time::Instant::now();
    let recs = crate::cli::frontend::read_for(r)?;
    let t = timing::add(0, t_all);
    let tgt = Target::open(r)?;
    timing::add(1, t);
    let th = crate::seq::pool::Threads::process(r.threads)?;
    let res = run_on_in_out(r, recs, &tgt, opts, out, th, obs, sink);
    timing::add(7, t_all);
    res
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
    run_on_in_out(r, recs, tgt, opts, &OutOptions::default(), th, obs, sink)
}

/// [`run_on_in`] with the commit order and spilling of `out`.
#[allow(clippy::too_many_arguments)]
pub fn run_on_in_out(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, out: &OutOptions,
                     th: crate::seq::pool::Threads, obs: &mut impl Observer, sink: &mut BatchSink)
                     -> Result<Vec<QueryRecord>, String> {
    let out = run_on_inner::<()>(r, recs, tgt, opts, Output::Sink(out, sink), th, obs);
    // ULTRA's models (large) are kept only for the run
    crate::query::mask::ultra::release();
    out
}

fn run_on_inner<X: Send>(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, output: Output<X>,
                th: crate::seq::pool::Threads, obs: &mut impl Observer) -> Result<Vec<QueryRecord>, String> {
    let o = &r.core;
    if r.parse_deflines {
        // refuse ids -parse_deflines can't read before searching
        crate::output::tabular::QueryIds::all(&recs, true)?;
    }
    let run = Run::new(r, tgt, th)?;
    let scoring = run.scoring(o);
    let oids = tgt.oids();
    // the part plan, and what the runners share
    let (plan, stored, seed) = if per_query(r) {
        default_plan(r, &run, tgt, &oids, &recs)?
    } else {
        (warts_plan(r, &run, &recs)?, None, None)
    };
    let b = BatchEnv { r, run: &run, tgt, oids: &oids, recs: &recs, scoring: &scoring, space: &run.space, lo: &run.lo,
                       chunk: run.chunk, overlap: run.overlap, opts, stored: stored.as_deref(), seed };
    let dispatch = |obs: &mut _, out: &OutOptions, sink: &mut BatchSink, drain: Option<&DrainEmit>| match &plan.rest {
        None => run_plan(&b, &plan, out, obs, sink, drain),
        Some(rest) => run_measured(&b, &plan, rest, out, obs, sink, drain),
    };
    match output {
        Output::Sink(out, sink) => dispatch(obs, out, sink, None)?,
        Output::Drain(each, sink, cap) => {
            let (recs, once) = (&recs, &run.once);
            std::thread::scope(|s| -> Result<(), String> {
                let (tx, rx) = std::sync::mpsc::sync_channel::<X>(cap);
                let writer = s.spawn(move || -> Result<(), String> {
                    for x in rx {
                        let t = std::time::Instant::now();
                        // output work, not the parts': out of the sizing
                        // measure (`sizing::Once`)
                        once.timed(|| sink(tgt, recs, x))?;
                        timing::add(6, t);
                    }
                    Ok(())
                });
                let emit = |range: std::ops::Range<usize>, hits: Vec<QueryHits>| -> Result<(), String> {
                    let x = each(tgt, recs, range, &hits)?;
                    // the hit lists are freed here, before the queue
                    drop(hits);
                    tx.send(x).map_err(|_| "the output writer stopped".to_string())
                };
                let out = OutOptions { unordered: true, spill: None };
                let searched = dispatch(obs, &out, &mut |_, _, _, _| Err("drained output: no caller sink".into()),
                                        Some(&emit));
                drop(tx);
                let written = writer.join().unwrap_or_else(|_| Err("the output writer panicked".into()));
                // the writer's own error explains a search stopped by it
                written.and(searched)
            })?;
        }
    }
    drop(b);
    Ok(recs)
}

/// `-part-rule measure`: parts A (the plan's one part) and B (the next
/// records, the cache size) run alone and measured, then the records after
/// them cut at the size the two give ([`sizing::rest_bases`]), and those
/// parts run. With at most one cache-sized part per thread after A, B is
/// not measured: the rest is cut at the cache size, within A's memory cap.
fn run_measured(b: &BatchEnv, first: &Plan, rest: &Rest, out: &OutOptions, obs: &mut impl Observer,
                sink: &mut BatchSink, drain: Option<&DrainEmit>) -> Result<(), String> {
    // a cold database is read here, not by part A
    sizing::touch(b.run, b.tgt, b.oids);
    let stored = b.stored.expect("the default mode's masks");
    let unmasked = |r: std::ops::Range<usize>| -> usize {
        r.filter(|&i| b.recs[i].range.is_some()).map(|i| query_layer::unmasked_len(&b.recs[i], &stored[i])).sum()
    };
    // one plan run alone: its CPU seconds less the one-time costs, and the
    // bytes of its hit lists
    let mut measure = |plan: &Plan, sink: &mut BatchSink| -> Result<(f64, usize), String> {
        let (cpu0, once0, t0) = (sizing::cpu_secs(), b.run.once.secs(), std::time::Instant::now());
        let bytes = std::sync::atomic::AtomicUsize::new(0);
        let counted = drain.map(|d| {
            let bytes = &bytes;
            move |range: std::ops::Range<usize>, hits: Vec<QueryHits>| {
                bytes.fetch_add(spill::size_of(&hits), std::sync::atomic::Ordering::Relaxed);
                b.run.once.timed(|| d(range, hits))
            }
        });
        run_plan(b, plan, out, obs, &mut |tgt, recs, range, hits| {
            bytes.fetch_add(spill::size_of(&hits), std::sync::atomic::Ordering::Relaxed);
            b.run.once.timed(|| sink(tgt, recs, range, hits))
        }, counted.as_ref().map(|c| c as &DrainEmit))?;
        let bytes = bytes.into_inner();
        let cpu = match (cpu0, sizing::cpu_secs()) {
            (Some(a), Some(c)) => c - a,
            _ => t0.elapsed().as_secs_f64() * b.run.threads as f64,
        };
        Ok(((cpu - (b.run.once.secs() - once0)).max(0.0), bytes))
    };
    let (cpu, bytes) = measure(first, sink)?;
    let sa = sizing::Sample { q: rest.first_q, cpu, bytes };
    let rest_parts = |from: usize, size: usize| -> Result<Plan, String> {
        let parts: Vec<Part> = plan_parts(b.recs, stored, from, rest.max, b.chunk, b.overlap, rest.gapped,
                                          Size::Bases(size))?
            .into_iter()
            .map(|(range, split)| Part { range, runner: Runner::Batch { split } })
            .collect();
        let target = parts.len();
        Ok(Plan { parts, target, warts: false, rest: None })
    };
    // at most one cache-sized part per thread left: they run at once, so
    // their size needs no measuring (and B alone would idle threads)
    let free = unmasked(rest.from..b.recs.len());
    if free <= b.run.threads * sizing::second_bases() {
        let size = sizing::rest_bases_unmeasured(&sa).min(free.div_ceil(rest.axis).max(1));
        if timing::on() {
            eprintln!("timing sizing a_q {} a_cpu {:.3} bytes {} cache {} rest_bases {} (b not measured)", sa.q, sa.cpu,
                      sa.bytes, sizing::cache_bases(), size);
        }
        return run_plan(b, &rest_parts(rest.from, size)?, out, obs, sink, drain);
    }
    let one = |range: std::ops::Range<usize>, split: bool| Plan {
        parts: vec![Part { range, runner: Runner::Batch { split } }], target: 1, warts: false, rest: None };
    // part B
    let mut cut = plan_parts(b.recs, stored, rest.from, rest.max, b.chunk, b.overlap, rest.gapped,
                             Size::Bases(sizing::second_bases()))?;
    if cut.is_empty() {
        return Ok(());
    }
    let (rb, split) = cut.swap_remove(0);
    let (from, qb) = (rb.end, unmasked(rb.clone()));
    let (cpu, bytes) = measure(&one(rb, split), sink)?;
    let sb = sizing::Sample { q: qb, cpu, bytes };
    if from >= b.recs.len() {
        return Ok(());
    }
    // the measured size, and at least the axis rule's count of parts
    let free = unmasked(from..b.recs.len());
    let size = sizing::rest_bases(&sa, &sb).min(free.div_ceil(rest.axis).max(1));
    if timing::on() {
        let (fixed, per) = sizing::fit(&sa, &sb);
        eprintln!("timing sizing a_q {} a_cpu {:.3} b_q {} b_cpu {:.3} once {:.3} fixed {:.3} per_kb {:.4} bytes {}+{} \
                   cache {} rest_bases {}", sa.q, sa.cpu, sb.q, sb.cpu, b.run.once.secs(), fixed, per * 1e3, sa.bytes,
                  sb.bytes, sizing::cache_bases(), size);
    }
    run_plan(b, &rest_parts(from, size)?, out, obs, sink, drain)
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
    let full = query_layer::build_masked_in(&kept, &stored, lo, &mut run.keep.get())?;
    // a split batch: the full setup (traceback, statistics), then each
    // chunk's own (prelim_stage.cpp CBlastPrelimSearch::Run)
    let (setups, chunk_sp, full_setup, ctxs): (Vec<QueryBatch>, Vec<i64>, Option<(BatchParams, QueryBatch)>,
                                               Vec<Vec<Option<(i32, i32)>>>) = match &plan {
        None => (vec![full], Vec::new(), None, Vec::new()),
        Some(chunks) => {
            let bp = run.with_contexts(&full.query, |c| params::derive_batch(&scoring, c, &space))?;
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
                let bp = run.with_contexts(&setup.query, |c| params::derive_batch_searchsp(&scoring, c, &space, &chunk_sp))?;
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
        let bp = run.with_contexts(q, |c| params::derive_batch_searchsp(&scoring, c, &space, &chunk_sp))?;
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
    timing::note_prelim(&global);
    let t = std::time::Instant::now();
    let results = tback::traceback_batch(r, run, tgt, &setup, &bp, global, &idx, obs)?;
    setup.recycle(&mut run.keep.get());
    timing::add(5, t);
    Ok(BatchOut { hits: Some(results), extensions })
}



// ---------------------------------------------------------------------------
// the parts framework (docs/plans/parts_parallel.md, "One parts framework")

/// What runs inside a part: every mode, task and API (blastn, megablast,
/// dc-megablast, blastn-short, rmblastn; `run_on_in` serves the rmblastn
/// library calls) goes through [`run_plan`] with one of these.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Runner {
    /// one setup batch over the part's records ([`search_batch`]);
    /// `split`: BLAST's query splitting applies. The default mode's parts
    /// (per-query semantics), `-perf-mode`'s, and `$BATCH_SIZE`'s fixed
    /// batches under `-warts-and-all`
    Batch { split: bool },
    /// BLAST's whole-file batch chain over the part ([`warts_chain`]): the
    /// part searched as if it were the whole query file (`-warts-and-all`)
    Chain,
}

/// A part: a contiguous run of records and its runner.
#[derive(Clone, Debug)]
struct Part {
    range: std::ops::Range<usize>,
    runner: Runner,
}

/// A plan: the parts in query order, and what to report about the cut
/// (`BLAST_RS_TIMING`).
struct Plan {
    parts: Vec<Part>,
    /// the rule's target count (default: the axis rule's G; warts: P)
    target: usize,
    warts: bool,
    /// `-part-rule measure`: `parts` is the first part alone, and the
    /// records after it are cut once it has run ([`sizing`])
    rest: Option<Rest>,
}

/// What cutting the records after the measured first part needs.
struct Rest {
    from: usize,
    /// the axis rule's part count (a floor on the count)
    axis: usize,
    max: i32,
    gapped: bool,
    /// the first part's unmasked bases
    first_q: usize,
}

/// The default mode's plan (`-perf-mode` too): every record's masks once
/// (records in parallel), the run's table rule, and the parts of the axis
/// rule, each a [`Runner::Batch`] (per-query semantics: the cut never
/// changes output).
///
/// What BLAST decides per batch, decided independently of the parts:
/// - query splitting: each query BLAST would split searched alone is a part
///   of its own, split as stock splits it alone ([`plan_parts`]);
/// - the contiguous table type and `lut`: BLAST's choice for the whole
///   input as one batch ([`run_seed_rule`]; per query, as alone, under
///   `BLAST_RS_SEED_RULE=query`: `prelim::seed_classes`).
#[allow(clippy::type_complexity)]
fn default_plan(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], recs: &[QueryRecord])
                -> Result<(Plan, Option<Vec<Vec<(u32, u32)>>>, Option<(LutType, usize)>), String> {
    let o = &r.core;
    let lo = &run.lo;
    let t = std::time::Instant::now();
    let stored: Vec<Vec<(u32, u32)>> =
        run.map(recs, |x| query_layer::stored_masks(x, lo)).into_iter().collect::<Result<_, _>>()?;
    let seed = if o.mb_template_length > 0 { None } else { Some(run_seed_rule(recs, &stored, lo, o.word_size as usize)?) };
    timing::add(2, t);
    let units = db_units(tgt, oids);
    // -part-rule load: the query load too (unmasked bases)
    let load = (r.part_rule == crate::cli::frontend::PartRule::Load).then(|| {
        recs.iter().zip(&stored).filter(|(x, _)| x.range.is_some()).map(|(x, m)| query_layer::unmasked_len(x, m)).sum()
    });
    let g = part_count(units, run.threads, load);
    let batcher = Batcher::new(run.mega, run.db_total)?;
    // -perf-mode: the default without query splitting
    let gapped = o.gapped_calculation && !r.perf_mode;
    let measure = r.part_rule == crate::cli::frontend::PartRule::Measure && std::env::var_os("BLAST_RS_PARTS").is_none();
    // an input of at most two first parts is one part: measuring would cut
    // a second part off, and a part costs a database scan (blastn-short vs
    // gator: about 145 CPU-s, a quarter of a 20 kb partition's search)
    let small = measure && {
        let free: usize = recs.iter().zip(&stored).filter(|(x, _)| x.range.is_some())
            .map(|(x, m)| query_layer::unmasked_len(x, m)).sum();
        free <= 2 * sizing::first_bases()
    };
    let size = if small {
        Size::Bases(usize::MAX)
    } else if measure {
        Size::Bases(sizing::first_bases())
    } else {
        Size::Count(g)
    };
    let mut cut = plan_parts(recs, &stored, 0, batcher.max_size(), run.chunk, run.overlap, gapped, size)?;
    let rest = if measure && !small && cut.len() > 1 {
        cut.truncate(1);
        let first = cut[0].0.clone();
        let first_q = first.clone().filter(|&i| recs[i].range.is_some()).map(|i| query_layer::unmasked_len(&recs[i], &stored[i])).sum();
        Some(Rest { from: first.end, axis: g, max: batcher.max_size(), gapped, first_q })
    } else {
        None
    };
    let parts = cut.into_iter().map(|(range, split)| Part { range, runner: Runner::Batch { split } }).collect();
    Ok((Plan { parts, target: g, warts: false, rest }, Some(stored), seed))
}

/// `-warts-and-all`'s plan: P = `r.query_parts` contiguous parts balanced
/// by bases ([`crate::query::batch::query_parts`], the benchmark's
/// partition rule), each a [`Runner::Chain`]: stock on P partition files.
/// Under `$BATCH_SIZE` every batch boundary is known up front, so each
/// part's fixed batches become parts of their own ([`Runner::Batch`]).
fn warts_plan(r: &Resolved, run: &Run, recs: &[QueryRecord]) -> Result<Plan, String> {
    let whole: Vec<usize> = recs.iter().map(|x| x.residues.len()).collect();
    let mut parts = Vec::new();
    for range in crate::query::batch::query_parts(&whole, r.query_parts) {
        let mut batcher = Batcher::new(run.mega, run.db_total)?;
        if !batcher.is_fixed() {
            parts.push(Part { range, runner: Runner::Chain });
            continue;
        }
        let lens = batch_lens(recs);
        let mut size = batcher.first();
        let mut at = range.start;
        while at < range.end {
            let n = take_batch(&lens[at..range.end], size);
            if n == 0 {
                return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
            }
            parts.push(Part { range: at..at + n, runner: Runner::Batch { split: true } });
            at += n;
            size = batcher.next(0);
        }
    }
    Ok(Plan { parts, target: r.query_parts, warts: true, rest: None })
}

/// The lengths BLAST's batch reader adds up (0 for a record `-query_loc`
/// drops).
fn batch_lens(recs: &[QueryRecord]) -> Vec<usize> {
    recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect()
}

/// One part through its runner: each finished batch's hit lists to `emit`
/// in order (none under `prelim_only`).
fn run_part(b: &BatchEnv, part: &Part, obs: &mut impl Observer, dg: &mut (i64, i64), emit: &mut Emit)
            -> Result<(), String> {
    match part.runner {
        Runner::Batch { split } => {
            if let Some(hits) = search_batch(b, part.range.clone(), split, obs, dg)?.hits {
                emit(part.range.clone(), hits)?;
            }
            Ok(())
        }
        Runner::Chain => warts_chain(b, part.range.clone(), obs, dg, emit),
    }
}

type Emit<'e> = dyn FnMut(std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 'e;

/// BLAST's whole-file batch chain over records `part`, searched as stock
/// searches a query file holding just those records: the batch-size mixer
/// from its first size, each batch's setups, splitting and containers.
fn warts_chain(b: &BatchEnv, part: std::ops::Range<usize>, obs: &mut impl Observer, dg: &mut (i64, i64), emit: &mut Emit)
               -> Result<(), String> {
    let lens = batch_lens(&b.recs[part.clone()]);
    let mut batcher = Batcher::new(b.run.mega, b.run.db_total)?;
    let mut size = batcher.first();
    let mut at = 0usize;
    while at < lens.len() {
        let n = take_batch(&lens[at..], size);
        if n == 0 {
            return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
        }
        let range = part.start + at..part.start + at + n;
        let out = search_batch(b, range.clone(), true, obs, dg)?;
        size = batcher.next(out.extensions);
        if let Some(hits) = out.hits {
            emit(range, hits)?;
        }
        at += n;
    }
    Ok(())
}

/// Runs a plan: parts at once, caller first (`seq::sched::caller_first`,
/// at most its window of 4T parts in flight; the chaos schedule under
/// `BLAST_RS_SCHED`), committed to the sink in query order. The parts the
/// caller runs stream their batches to the sink; a helper's part keeps its
/// batches' hit lists until its commit, in memory or, past `out.spill`'s
/// size, in a spill file. `out.unordered` (default mode): a helper's part
/// is committed as soon as the caller can take it
/// (`seq::sched::caller_first_unordered`), in any order. Digest observers
/// number setups in order: the parts then run one after another on the
/// caller.
fn run_plan(b: &BatchEnv, plan: &Plan, out: &OutOptions, obs: &mut impl Observer, sink: &mut BatchSink,
            drain: Option<&DrainEmit>) -> Result<(), String> {
    let (tgt, recs, parts) = (b.tgt, b.recs, &plan.parts);
    let mut to_sink = |range: std::ops::Range<usize>, hits: Vec<QueryHits>| -> Result<(), String> {
        if let Some(d) = drain {
            return d(range, hits);
        }
        let t = std::time::Instant::now();
        sink(tgt, recs, range, hits)?;
        timing::add(6, t);
        Ok(())
    };
    if let (Some(d), false) = (drain, digests(obs)) {
        return run_plan_drained(b, plan, d);
    }
    if digests(obs) {
        let mut dg: (i64, i64) = (-1, -1);
        for part in parts {
            run_part(b, part, obs, &mut dg, &mut to_sink)?;
        }
        return Ok(());
    }
    // how far helpers may run ahead of the commit: with a spill directory,
    // every part (finished parts wait in memory up to a budget, then on
    // disk: a slow head part never idles the helpers); without one, 4T
    // parts (their results all held in memory)
    let window = if out.spill.is_some() { parts.len().max(1) } else { 4 * b.run.threads };
    // BLAST_RS_TIMING: per-part sizes, times, threads, RSS (stderr)
    let diag = timing::on().then(|| timing::PartDiag::new(parts.len()));
    if diag.is_some() {
        let db_bases: usize = b.oids.iter().map(|&x| tgt.len(x)).sum();
        eprintln!("timing parts G {} parts {} split {} threads {} window {} db_bases {} min_unit {} warts {}",
                  plan.target, parts.len(), parts.iter().filter(|p| p.runner == Runner::Batch { split: true } && !plan.warts).count(),
                  b.run.threads, window, db_bases, prelim::MIN_UNIT_BASES, u8::from(plan.warts));
    }
    enum Held {
        /// the batches and their estimated bytes
        Mem(spill::Batches, usize),
        Disk(spill::SpillFile),
    }
    let spilled = (std::sync::atomic::AtomicU64::new(0), std::sync::atomic::AtomicU64::new(0));
    // finished parts held in memory: at most what the 4T window held (4T
    // parts below the per-part threshold); past it a part spills
    let held_mem = std::sync::atomic::AtomicUsize::new(0);
    let budget = out.spill.as_ref().map_or(usize::MAX, |sp| 4 * b.run.threads * sp.bytes.max(1));
    let one = |k: usize| -> Result<Held, String> {
        let go = || {
            let (mut held, mut size, mut file): (spill::Batches, usize, Option<spill::SpillFile>) = (Vec::new(), 0, None);
            run_part(b, &parts[k], &mut (), &mut (-1, -1), &mut |rg, h| {
                if let (Some(sp), None) = (&out.spill, &file) {
                    size += spill::size_of(&h);
                    if size >= sp.bytes || held_mem.load(std::sync::atomic::Ordering::Relaxed) + size > budget {
                        let mut f = spill::SpillFile::create(sp)?;
                        for (r0, h0) in held.drain(..) {
                            f.push(r0, &h0)?;
                        }
                        file = Some(f);
                    }
                }
                match file.as_mut() {
                    Some(f) => f.push(rg, &h),
                    None => {
                        held.push((rg, h));
                        Ok(())
                    }
                }
            })?;
            Ok(match file {
                Some(f) => {
                    use std::sync::atomic::Ordering::Relaxed;
                    spilled.0.fetch_add(1, Relaxed);
                    spilled.1.fetch_add(f.bytes, Relaxed);
                    Held::Disk(f)
                }
                None => {
                    held_mem.fetch_add(size, std::sync::atomic::Ordering::Relaxed);
                    Held::Mem(held, size)
                }
            })
        };
        match &diag {
            Some(d) => d.part(k, go),
            None => go(),
        }
    };
    let step = |ks: std::ops::Range<usize>, x: Option<Result<Held, String>>| {
        if let Some(held) = x {
            match held? {
                Held::Mem(v, size) => {
                    held_mem.fetch_sub(size, std::sync::atomic::Ordering::Relaxed);
                    for (rg, h) in v {
                        to_sink(rg, h)?;
                    }
                }
                Held::Disk(f) => f.replay(&mut to_sink)?,
            }
            return Ok(());
        }
        for k in ks {
            let mut go = || run_part(b, &parts[k], &mut (), &mut (-1, -1), &mut to_sink);
            match &diag {
                Some(d) => d.part(k, go)?,
                None => go()?,
            }
        }
        Ok(())
    };
    let st = match prelim::chaos_seed() {
        Some(seed) => crate::seq::sched::chaos(seed, parts.len(), one, step)?,
        None if out.unordered && !plan.warts => {
            crate::seq::sched::caller_first_unordered(b.run.th.pool(), b.run.th.helpers(), parts.len(), one, step)?
        }
        None => crate::seq::sched::caller_first(b.run.th.pool(), b.run.th.helpers(), parts.len(), window, one, step)?,
    };
    crate::seq::sched::record(&st);
    if let Some(d) = &diag {
        use std::sync::atomic::Ordering::Relaxed;
        eprintln!("timing parts spilled {} bytes {} unordered {}", spilled.0.load(Relaxed), spilled.1.load(Relaxed),
                  u8::from(out.unordered && !plan.warts));
        d.report(&part_sizes(b, plan));
    }
    Ok(())
}

/// Each part's (first record, records, bases, unmasked bases, split) for
/// the per-part timing lines.
fn part_sizes(b: &BatchEnv, plan: &Plan) -> Vec<(usize, usize, usize, usize, bool)> {
    let recs = b.recs;
    plan.parts
        .iter()
        .map(|p| {
            let rg = p.range.clone();
            let bases = rg.clone().map(|i| recs[i].len()).sum();
            // unmasked bases where the masks are known up front (default)
            let um = match b.stored {
                Some(st) => rg.clone().map(|i| query_layer::unmasked_len(&recs[i], &st[i])).sum(),
                None => bases,
            };
            (rg.start, rg.len(), bases, um, p.runner == Runner::Batch { split: true } && !plan.warts)
        })
        .collect()
}

/// [`run_plan`] drained: every part, whoever runs it, hands each batch to
/// `emit` from its own thread as soon as it is done (no held parts, no
/// window: helpers claim anywhere ahead of the caller).
fn run_plan_drained(b: &BatchEnv, plan: &Plan, emit: &DrainEmit) -> Result<(), String> {
    let parts = &plan.parts;
    let diag = timing::on().then(|| timing::PartDiag::new(parts.len()));
    if diag.is_some() {
        let db_bases: usize = b.oids.iter().map(|&x| b.tgt.len(x)).sum();
        eprintln!("timing parts G {} parts {} split {} threads {} window {} db_bases {} min_unit {} warts {}",
                  plan.target, parts.len(), parts.iter().filter(|p| p.runner == Runner::Batch { split: true } && !plan.warts).count(),
                  b.run.threads, parts.len(), db_bases, prelim::MIN_UNIT_BASES, u8::from(plan.warts));
    }
    let run = |k: usize| -> Result<(), String> {
        let go = || run_part(b, &parts[k], &mut (), &mut (-1, -1), &mut |rg, h| emit(rg, h));
        match &diag {
            Some(d) => d.part(k, go),
            None => go(),
        }
    };
    let one = |k: usize| run(k);
    let step = |ks: std::ops::Range<usize>, x: Option<Result<(), String>>| match x {
        Some(r) => r,
        None => ks.into_iter().try_for_each(run),
    };
    let st = match prelim::chaos_seed() {
        Some(seed) => crate::seq::sched::chaos(seed, parts.len(), one, step)?,
        None => crate::seq::sched::caller_first_unordered(b.run.th.pool(), b.run.th.helpers(), parts.len(), one, step)?,
    };
    crate::seq::sched::record(&st);
    if let Some(d) = &diag {
        eprintln!("timing parts spilled 0 bytes 0 unordered 1 drained 1");
        d.report(&part_sizes(b, plan));
    }
    Ok(())
}

/// The axis rule (docs/plans/parts_parallel.md §2): enough parts for the
/// scheduler's look-ahead (4 per thread) beyond what the database's subject
/// units give at their smallest size; 1 when the database alone gives
/// enough (no rescans). `BLAST_RS_PARTS` sets the count (tests; output
/// never depends on it).
///
/// `load` (`-part-rule load`, on trial; the run's unmasked query bases):
/// at least as many parts as the query load fills at [`part_min_bases`]
/// each, up to the look-ahead 4T. Each part runs its own setup and scans
/// the database once, and each still splits its subjects into units for
/// the threads; small query parts let a costly stretch of queries (many
/// hits per base) spread over the threads by queries as well as by
/// subjects, and the floor keeps every part's query work large against
/// its setup and scan.
fn part_count(units: usize, threads: usize, load: Option<usize>) -> usize {
    if let Some(g) = std::env::var("BLAST_RS_PARTS").ok().and_then(|v| v.parse::<usize>().ok()) {
        return g.max(1);
    }
    let axis = (4 * threads).div_ceil(units).max(1);
    match load {
        None => axis,
        Some(q) => axis.max(q.div_ceil(part_min_bases()).min(4 * threads)),
    }
}

/// The units the database's subjects can be cut into ([`prelim::units`] at
/// its smallest unit size): a subject longer than the smallest unit by its
/// chunks (`MAX_DBSEQ_LEN` each, less the overlap), the others grouped.
fn db_units(tgt: &Target, oids: &[usize]) -> usize {
    use crate::db::seqdb::{DBSEQ_CHUNK_OVERLAP, MAX_DBSEQ_LEN};
    let step = (MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP) as usize;
    let (mut big, mut small) = (0usize, 0usize);
    for &o in oids {
        let n = tgt.len(o);
        if n > prelim::MIN_UNIT_BASES {
            big += n.saturating_sub(DBSEQ_CHUNK_OVERLAP as usize).div_ceil(step).max(1);
        } else {
            small += n;
        }
    }
    (big + small.div_ceil(prelim::MIN_UNIT_BASES)).max(1)
}

/// `-part-rule load`'s smallest part: 256 kb of unmasked query, or
/// `BLAST_RS_PART_MIN_BASES` (trials).
fn part_min_bases() -> usize {
    std::env::var("BLAST_RS_PART_MIN_BASES").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(256 << 10).max(1)
}

/// The default mode's parts, `(records, split)`: each query BLAST's
/// splitter would cut searched alone (`plan_chunks` on its own length) is
/// a part of its own, searched split, so its chunks are the ones stock
/// gives it alone; the records between are cut into `g` contiguous parts
/// balanced by unmasked bases, each at most `max` searched bases (or one
/// record).
#[allow(clippy::too_many_arguments)]
fn plan_parts(recs: &[QueryRecord], stored: &[Vec<(u32, u32)>], from: usize, max: i32, chunk: i64, overlap: i64,
              gapped: bool, size: Size) -> Result<Vec<(std::ops::Range<usize>, bool)>, String> {
    // every query BLAST would split searched alone
    let forced: Vec<std::ops::Range<usize>> = (from..recs.len())
        .filter(|&i| recs[i].range.is_some() && query_layer::plan_chunks(&[recs[i].len()], chunk, overlap, gapped).is_some())
        .map(|i| i..i + 1)
        .collect();
    let unmasked: Vec<usize> = recs.iter().zip(stored).map(|(x, m)| query_layer::unmasked_len(x, m)).collect();
    let mut free_total = unmasked[from..].iter().sum::<usize>();
    for f in &forced {
        free_total -= unmasked[f.clone()].iter().sum::<usize>();
    }
    let target = match size {
        Size::Count(g) => free_total.div_ceil(g),
        Size::Bases(t) => t,
    }
    .max(1);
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
    let mut at = from;
    for f in forced {
        cut_free(at, f.start, &mut out);
        at = f.end;
        out.push((f, true));
    }
    cut_free(at, recs.len(), &mut out);
    Ok(out)
}

/// How [`plan_parts`] sizes the parts between forced ones: a count over all
/// of them, or unmasked bases each.
#[derive(Clone, Copy, Debug)]
enum Size {
    Count(usize),
    Bases(usize),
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
