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
mod bigdb;
mod prelim;
pub mod procs;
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
use crate::query::window::{Checkpoint, QueryReader, QueryWindow};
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

/// What [`run_with`] hands each finished query batch to: the target, the
/// window of query records the batch is in (indexed by record index), the
/// batch's record range, and its records' hit lists (records without hits
/// get none).
pub type BatchSink<'s> = dyn FnMut(&Target, &QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 's;

/// [`run_drained`]'s hook: called with each finished query batch on the
/// thread that ran it, right after it (batches of different parts run
/// concurrently, in any order); what it returns goes to the writer.
pub type EachHook<'e, X> = dyn Fn(&Target, &QueryWindow, std::ops::Range<usize>, &[QueryHits]) -> Result<X, String>
    + Sync + 'e;

/// [`run_drained`]'s sink: runs on the writer thread, fed what the hook
/// made of every batch once, in completion order.
pub type SendSink<'s, X> = dyn FnMut(&Target, X) -> Result<(), String> + Send + 's;

/// A finished batch on its way to the writer thread (its window, records,
/// hit lists).
type DrainEmit<'e> = dyn Fn(&QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + Sync + 'e;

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
/// cover every record once). The query file is read in windows as the
/// search goes ([`Feed`]). Returns the number of query records.
pub fn run_drained<X: Send>(r: &Resolved, opts: RunOptions, obs: &mut impl Observer, each: &EachHook<X>,
                            sink: &mut SendSink<X>, cap: usize) -> Result<usize, String> {
    let t_all = std::time::Instant::now();
    let feed = Feed::open(r)?;
    let t = timing::add(0, t_all);
    let tgt = Target::open(r)?;
    timing::add(1, t);
    let th = crate::seq::pool::Threads::process(r.threads)?;
    let res = run_on_inner(r, feed, &tgt, opts, Output::Drain(each, sink, cap.max(1)), th, obs);
    crate::query::mask::ultra::release();
    timing::add(7, t_all);
    res
}

/// [`run_drained`] on a target already opened and the threads given (the
/// rmblastn binary: its libraries are opened by the library API): the
/// query file `r.query`, read in windows. Returns the number of records.
pub fn run_file_drained<X: Send>(r: &Resolved, tgt: &Target, th: crate::seq::pool::Threads, opts: RunOptions,
                                 obs: &mut impl Observer, each: &EachHook<X>, sink: &mut SendSink<X>, cap: usize)
                                 -> Result<usize, String> {
    let t = std::time::Instant::now();
    let feed = Feed::open(r)?;
    timing::add(0, t);
    let res = run_on_inner(r, feed, tgt, opts, Output::Drain(each, sink, cap.max(1)), th, obs);
    crate::query::mask::ultra::release();
    res
}

/// [`run_file_drained`] on a library caller's records instead of the query
/// file ([`crate::query::window::QueryRef`], RMBlast's reader rules), read
/// in windows as the search goes; the iterator may block until the caller
/// has the next record. Returns the number of records.
#[allow(clippy::too_many_arguments)]
pub fn run_source_drained<'a, X: Send>(r: &Resolved, tgt: &Target, th: crate::seq::pool::Threads, opts: RunOptions,
                                       src: Box<dyn Iterator<Item = crate::query::window::Query<'a>> + Send + 'a>,
                                       obs: &mut impl Observer, each: &EachHook<X>, sink: &mut SendSink<X>, cap: usize)
                                       -> Result<usize, String> {
    let t = std::time::Instant::now();
    let feed = Feed::source(r, crate::query::window::SourceReader::new(src, r.query_loc))?;
    timing::add(0, t);
    let res = run_on_inner(r, feed, tgt, opts, Output::Drain(each, sink, cap.max(1)), th, obs);
    crate::query::mask::ultra::release();
    res
}

/// [`run_file_drained`] on query text from `src` instead of the query file
/// (a library caller's in-memory FASTA/FASTQ, read with the program's
/// reader as a file would be, in windows as the search goes); `size`: its
/// length in bytes when known (the part count's hint, as a file's size).
/// `r.query` must not name a file. Returns the number of records.
#[allow(clippy::too_many_arguments)]
pub fn run_reader_drained<X: Send>(r: &Resolved, tgt: &Target, th: crate::seq::pool::Threads, opts: RunOptions,
                                   src: Box<dyn std::io::Read + Send>, size: Option<u64>, obs: &mut impl Observer,
                                   each: &EachHook<X>, sink: &mut SendSink<X>, cap: usize) -> Result<usize, String> {
    let t = std::time::Instant::now();
    let feed = Feed::reader(r, src, size)?;
    timing::add(0, t);
    let res = run_on_inner(r, feed, tgt, opts, Output::Drain(each, sink, cap.max(1)), th, obs);
    crate::query::mask::ultra::release();
    res
}

/// [`run_with_out`] on a target already opened and the threads given: the
/// query file `r.query`, read in windows (searched a window at a time,
/// committed in query order). Returns the number of records.
#[allow(clippy::too_many_arguments)]
pub fn run_file_in_out(r: &Resolved, tgt: &Target, opts: RunOptions, out: &OutOptions, th: crate::seq::pool::Threads,
                       obs: &mut impl Observer, sink: &mut BatchSink) -> Result<usize, String> {
    let t = std::time::Instant::now();
    let feed = Feed::open(r)?;
    timing::add(0, t);
    let res = run_on_inner::<()>(r, feed, tgt, opts, Output::Sink(out, sink), th, obs);
    crate::query::mask::ultra::release();
    res
}

/// Runs the search. Returns, per kept record, its hit lists in output
/// order (records without hits get none).
pub fn run(r: &Resolved, opts: RunOptions, obs: &mut impl Observer) -> Result<Vec<QueryHits>, String> {
    let mut all = Vec::new();
    run_with(r, opts, obs, &mut |_, _, _, h| {
        all.extend(h);
        Ok(())
    })?;
    Ok(all)
}

/// Runs the search, handing each query batch's results to `sink` as soon
/// as the batch is done (streamed output). Returns the number of query
/// records.
pub fn run_with(r: &Resolved, opts: RunOptions, obs: &mut impl Observer, sink: &mut BatchSink)
                -> Result<usize, String> {
    run_with_out(r, opts, &OutOptions::default(), obs, sink)
}

/// [`run_with`] with the commit order and spilling of `out`.
pub fn run_with_out(r: &Resolved, opts: RunOptions, out: &OutOptions, obs: &mut impl Observer, sink: &mut BatchSink)
                    -> Result<usize, String> {
    let t_all = std::time::Instant::now();
    let feed = Feed::open(r)?;
    let t = timing::add(0, t_all);
    let tgt = Target::open(r)?;
    timing::add(1, t);
    let th = crate::seq::pool::Threads::process(r.threads)?;
    let res = run_on_inner::<()>(r, feed, &tgt, opts, Output::Sink(out, sink), th, obs);
    crate::query::mask::ultra::release();
    timing::add(7, t_all);
    res
}

/// [`run_with`] on query records already read and a target already opened
/// (the rmblastn library API: the query comes as text, and the opened
/// libraries are kept across calls). The records are one window.
pub fn run_on(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, obs: &mut impl Observer,
              sink: &mut BatchSink) -> Result<usize, String> {
    run_on_in(r, recs, tgt, opts, crate::seq::pool::Threads::process(r.threads)?, obs, sink)
}

/// [`run_on`] with the threads given: helpers from a caller's pool
/// ([`crate::seq::pool::Threads::in_pool`]) or the process's.
pub fn run_on_in(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, th: crate::seq::pool::Threads,
                 obs: &mut impl Observer, sink: &mut BatchSink) -> Result<usize, String> {
    run_on_in_out(r, recs, tgt, opts, &OutOptions::default(), th, obs, sink)
}

/// [`run_on_in`] with the commit order and spilling of `out`.
#[allow(clippy::too_many_arguments)]
pub fn run_on_in_out(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, out: &OutOptions,
                     th: crate::seq::pool::Threads, obs: &mut impl Observer, sink: &mut BatchSink)
                     -> Result<usize, String> {
    let out = run_on_inner::<()>(r, Feed::records(r, recs), tgt, opts, Output::Sink(out, sink), th, obs);
    // ULTRA's models (large) are kept only for the run
    crate::query::mask::ultra::release();
    out
}

// ---------------------------------------------------------------------------
// query windows

/// A window's least weight ([`crate::query::window::weight`]: residue and
/// title bytes): 4 MB, or `BLAST_RS_QUERY_WINDOW` (diagnostics: every
/// window that size).
fn window_floor() -> usize {
    window_fixed().unwrap_or(4 << 20)
}

fn window_fixed() -> Option<usize> {
    std::env::var("BLAST_RS_QUERY_WINDOW").ok().and_then(|v| v.parse::<usize>().ok()).map(|v| v.max(1))
}

/// The first window's weight: two cache-sized parts per thread (the part
/// size before it is measured), at least [`window_floor`].
fn first_window(threads: usize) -> usize {
    window_fixed().unwrap_or_else(|| window_floor().max(2 * threads.max(1) * sizing::cache_bases()))
}

/// The windows after the first: two parts of `part` bases per thread, at
/// least [`window_floor`].
fn window_for(threads: usize, part: usize) -> usize {
    window_fixed().unwrap_or_else(|| window_floor().max(2 * threads.max(1) * part))
}

/// Where a run's query records come from, a window at a time: the query
/// file through [`QueryReader`] (its first window read when opened), or
/// records given (one window). `-parse_deflines` ids are made window by
/// window, in order, before a window is searched.
pub(crate) struct Feed<'f> {
    first: Option<QueryWindow>,
    reader: Option<QueryReader>,
    ids: Option<crate::output::tabular::IdState>,
    /// the query file's size (a regular file): about the weight of all its
    /// windows, a hint of how much is left
    size: Option<u64>,
    /// a worker process's units of the query file, asked of the parent as
    /// the reader runs out ([`procs`]); each unit is read by a reader of
    /// its own, so windows never span units
    units: Option<procs::Units>,
    /// the last window size asked for (a unit's size)
    want: usize,
    /// what the parent process found for the whole input (a worker): the
    /// default mode's contiguous table choice (`Some(None)`: no rule)
    seed: Option<Option<(LutType, usize)>>,
    /// a worker's `-warts-and-all` partitions
    lazy: Option<LazyParts>,
    /// a library caller's records ([`run_source_drained`])
    source: Option<crate::query::window::SourceReader<'f>>,
}

impl<'f> Feed<'f> {
    /// The run's query file, its first window read.
    fn open(r: &Resolved) -> Result<Feed<'static>, String> {
        let reader = QueryReader::open(&r.query, r.program == crate::cli::frontend::Program::Rmblastn, r.query_loc)?;
        let size = (r.query != "-").then(|| std::fs::metadata(&r.query).ok()).flatten().filter(|m| m.is_file())
            .map(|m| m.len());
        let mut f = Feed { reader: Some(reader), ids: r.parse_deflines.then(Default::default), size,
                           ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    /// Query text from `src` (read as the query file would be), its first
    /// window read; `size`: its length when known.
    fn reader(r: &Resolved, src: Box<dyn std::io::Read + Send>, size: Option<u64>) -> Result<Feed<'static>, String> {
        let rmblast = r.program == crate::cli::frontend::Program::Rmblastn;
        let reader = QueryReader::from_reader(src, "the query", rmblast, r.query_loc, 0)?;
        let mut f = Feed { reader: Some(reader), ids: r.parse_deflines.then(Default::default), size, ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    fn empty() -> Feed<'f> {
        Feed { first: None, reader: None, ids: None, size: None, units: None, want: 0, seed: None, lazy: None,
               source: None }
    }

    /// A library caller's records, its first window read.
    fn source(r: &Resolved, src: crate::query::window::SourceReader<'f>) -> Result<Feed<'f>, String> {
        let mut f = Feed { source: Some(src), ids: r.parse_deflines.then(Default::default), ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    /// Records given: one window.
    fn records(r: &Resolved, recs: Vec<QueryRecord>) -> Feed<'f> {
        let w = (!recs.is_empty()).then(|| QueryWindow::new(0, recs));
        Feed { first: w, ids: r.parse_deflines.then(Default::default), ..Feed::empty() }
    }

    /// A worker process's feed ([`procs`]): units of the query file from
    /// the parent (`size`: about this worker's share of the file), its
    /// first window read; or, under `-warts-and-all`, its partitions.
    fn worker(r: &Resolved, units: procs::Units, seed: Option<Option<(LutType, usize)>>, lazy: Option<LazyParts>,
              size: Option<u64>) -> Result<Feed<'f>, String> {
        if lazy.is_some() {
            return Ok(Feed { lazy, ..Feed::empty() });
        }
        let mut f = Feed { units: Some(units), seed, size, ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    /// The next unit from the parent into the reader; false: none left.
    fn next_unit(&mut self) -> Result<bool, String> {
        let Some(u) = self.units.as_mut() else { return Ok(false) };
        match u.next(self.want)? {
            Some((rd, ids)) => {
                self.reader = Some(rd);
                self.ids = ids;
                Ok(true)
            }
            None => {
                self.reader = None;
                self.units = None;
                Ok(false)
            }
        }
    }

    fn read(&mut self, size: usize) -> Result<Option<QueryWindow>, String> {
        self.want = size;
        if let Some(src) = self.source.as_mut() {
            let mut w = src.window(size);
            if let (Some(w), Some(st)) = (w.as_mut(), self.ids.as_mut()) {
                w.set_ids(st.parse(w.records())?);
            }
            return Ok(w);
        }
        loop {
            if let Some(rd) = self.reader.as_mut() {
                if let Some(mut w) = rd.window(size)? {
                    if let Some(st) = self.ids.as_mut() {
                        // refuse ids -parse_deflines can't read before searching
                        w.set_ids(st.parse(w.records())?);
                    }
                    return Ok(Some(w));
                }
            }
            if !self.next_unit()? {
                return Ok(None);
            }
        }
    }

    /// The next window, at least `size` (the first one as read); `None`
    /// at the end.
    fn next(&mut self, size: usize) -> Result<Option<QueryWindow>, String> {
        let mut w = match self.first.take() {
            Some(w) => Some(w),
            None => self.read(size)?,
        };
        if let (Some(w), Some(st), None, None) = (w.as_mut(), self.ids.as_mut(), self.reader.as_ref(), self.source.as_ref()) {
            // records given
            w.set_ids(st.parse(w.records())?);
        }
        Ok(w)
    }

    /// A caller's source whose last window ended on a flush.
    fn flushed(&self) -> bool {
        self.source.as_ref().is_some_and(|s| s.flushed)
    }

    /// Whether every record has been handed out.
    fn at_end(&mut self) -> Result<bool, String> {
        if self.first.is_some() {
            return Ok(false);
        }
        if let Some(src) = self.source.as_mut() {
            return Ok(src.at_end());
        }
        loop {
            if let Some(rd) = self.reader.as_mut() {
                if !rd.at_end()? {
                    return Ok(false);
                }
            }
            if !self.next_unit()? {
                return Ok(true);
            }
        }
    }

    /// Every remaining record in one window after `w`.
    fn rest_into(&mut self, w: &mut QueryWindow) -> Result<(), String> {
        while let Some(more) = self.next(usize::MAX)? {
            w.append(more);
        }
        Ok(())
    }
}

/// A window and its records' stored masks (the default mode's first
/// window; the others' are made by their parts).
struct Win {
    w: QueryWindow,
    stored: Option<Stored>,
}

/// Stored masks of a window's records, indexed by record index.
struct Stored {
    base: usize,
    v: Vec<Vec<(u32, u32)>>,
}

impl std::ops::Index<usize> for Stored {
    type Output = Vec<(u32, u32)>;
    fn index(&self, i: usize) -> &Vec<(u32, u32)> {
        &self.v[i - self.base]
    }
}

/// Reads the windows after the first on a thread of its own, one ahead of
/// the search (handed over when the search takes it): window k + 1 is read
/// while window k is searched. Sizes double from `first` up to `want`
/// (0: not known yet, the first size), so the parts after the measured
/// ones start soon.
fn spawn_reader<'s, 'f: 's>(s: &'s std::thread::Scope<'s, '_>, mut feed: Feed<'f>, first: usize,
                    want: &'s std::sync::atomic::AtomicUsize)
                    -> std::sync::mpsc::Receiver<Result<QueryWindow, String>> {
    let (tx, rx) = std::sync::mpsc::sync_channel::<Result<QueryWindow, String>>(0);
    s.spawn(move || {
        let mut size = first;
        loop {
            let t = std::time::Instant::now();
            let w = feed.next(size);
            timing::add(0, t);
            let stop = !matches!(w, Ok(Some(_)));
            let msg = match w {
                Ok(Some(w)) => Ok(w),
                Ok(None) => break,
                Err(e) => Err(e),
            };
            if tx.send(msg).is_err() || stop {
                break;
            }
            let goal = want.load(std::sync::atomic::Ordering::Relaxed);
            size = window_fixed().unwrap_or_else(|| first.max(goal).min(size.saturating_mul(2)));
        }
    });
    rx
}

fn run_on_inner<X: Send>(r: &Resolved, mut feed: Feed<'_>, tgt: &Target, opts: RunOptions, output: Output<X>,
                         th: crate::seq::pool::Threads, obs: &mut impl Observer) -> Result<usize, String> {
    let o = &r.core;
    let run = Run::new(r, tgt, th)?;
    let scoring = run.scoring(o);
    let oids = tgt.oids();
    let first_size = first_window(run.threads);
    let mut w0 = feed.next(first_size)?.unwrap_or_else(|| QueryWindow::new(0, Vec::new()));
    let mut records_lazy = None;
    // the database against the memory budget: resident or not, the loop
    // order (docs/plans/big_db.md)
    let fit = bigdb::fit(tgt, run.threads);
    if timing::on() {
        eprintln!("{}", fit.report());
    }
    let mut env = RunEnv { r, run: &run, tgt, oids: &oids, scoring: &scoring, space: &run.space, lo: &run.lo,
                           chunk: run.chunk, overlap: run.overlap, opts, seed: None, fit };
    // the first window's plan (default mode: the measured parts A and B
    // run on it), and how the windows after it are cut
    let (win0, plan, later) = if per_query(r) {
        // the first window's masks; it grows until the contiguous table
        // rule (BLAST's choice for the whole input) is the whole file's
        let t = std::time::Instant::now();
        let lo = &run.lo;
        let ws = o.word_size as usize;
        let masks = |w: &QueryWindow| -> Result<Vec<Vec<(u32, u32)>>, String> {
            run.map(w.records(), |x| query_layer::stored_masks(x, lo)).into_iter().collect()
        };
        let mut stored = masks(&w0)?;
        let rule = o.mb_template_length == 0;
        let mut eof = feed.at_end()?;
        // a worker process: the parent's choice for the whole input
        let given = feed.seed.take();
        // a caller's source that flushed has nothing more for now (it may
        // be waiting on this search): the choice is made on what it gave
        while given.is_none() && !eof && rule && !feed.flushed() && !seed_settled(w0.records(), &stored, lo, ws) {
            timing::add(2, t);
            let t0 = std::time::Instant::now();
            // a caller's source may say "not at end" and then end
            let Some(more) = feed.next(first_size)? else {
                timing::add(0, t0);
                eof = true;
                break;
            };
            timing::add(0, t0);
            stored.extend(masks(&more)?);
            w0.append(more);
            eof = feed.at_end()?;
        }
        env.seed = match given {
            Some(seed) => seed,
            None if rule => Some(run_seed_rule(w0.records(), &stored, lo, ws)?),
            None => None,
        };
        timing::add(2, t);
        // how much input there is per first window's weight (the file
        // size: a hint for the part count's floor)
        let weight: usize = w0.iter().map(crate::query::window::weight).sum();
        let scale = match (eof, feed.size) {
            (true, _) => 1.0,
            (false, Some(n)) => (n as f64 / weight.max(1) as f64).max(1.0),
            (false, None) => f64::INFINITY,
        };
        let win0 = Win { stored: Some(Stored { base: w0.start(), v: stored }), w: w0 };
        let (plan, later) = default_plan(r, &run, tgt, &oids, &win0, eof, scale, &fit)?;
        (win0, plan, later)
    } else if let Some(lazy) = feed.lazy.take() {
        // a worker process's -warts-and-all partitions (the parent read
        // the file)
        records_lazy = Some(lazy.records);
        let plan = lazy.plan();
        (Win { w: QueryWindow::new(0, Vec::new()), stored: None }, plan, None)
    } else if let Some(lazy) = LazyParts::new(r, &run, &feed, matches!(output, Output::Drain(..)))? {
        // -warts-and-all on a plain file, drained: P parts, each reading
        // its own records batch by batch
        let t = std::time::Instant::now();
        let lazy = lazy.scan(r)?;
        timing::add(0, t);
        records_lazy = Some(lazy.records);
        // nothing left for the reader thread
        feed = Feed::records(r, Vec::new());
        let plan = lazy.plan();
        (Win { w: QueryWindow::new(0, Vec::new()), stored: None }, plan, None)
    } else {
        // -warts-and-all: P parts over the whole file
        feed.rest_into(&mut w0)?;
        let plan = warts_plan(r, &run, &w0)?;
        (Win { w: w0, stored: None }, plan, None)
    };
    let win0 = std::sync::Arc::new(win0);
    let want = std::sync::atomic::AtomicUsize::new(0);
    let records = std::thread::scope(|s| -> Result<usize, String> {
        // (a lock: whichever search thread finds parts short takes the next window)
        let caller_waits = feed.source.is_some();
        let windows = std::sync::Mutex::new(spawn_reader(s, feed, first_size, &want));
        let mut end = records_lazy.unwrap_or(win0.w.end());
        // the next window from the reader and its parts
        let mut next = |cut: &Later, block: bool| -> Result<Next<std::sync::Arc<Win>>, String> {
            let windows = windows.lock().unwrap_or_else(|e| e.into_inner());
            let w = if block {
                match windows.recv() {
                    Ok(w) => w?,
                    Err(_) => return Ok(Next::End),
                }
            } else {
                match windows.try_recv() {
                    Ok(w) => w?,
                    Err(std::sync::mpsc::TryRecvError::Empty) => return Ok(Next::Later),
                    Err(std::sync::mpsc::TryRecvError::Disconnected) => return Ok(Next::End),
                }
            };
            end = w.end();
            let win = std::sync::Arc::new(Win { w, stored: None });
            let parts = cut.plan(&env.on(&win))?;
            Ok(Next::Parts(win, parts))
        };
        match output {
            Output::Sink(out, sink) => {
                let later = run_first(&env, &win0, plan, later, out, obs, sink, None, &want)?;
                drop(win0);
                if let Some(cut) = later {
                    while let Next::Parts(win, parts) = next(&cut, true)? {
                        let plan = Plan { target: parts.len(), parts, warts: false, rest: None, lazy: None };
                        run_plan(&env.on(&win), &plan, out, obs, sink, None)?;
                    }
                }
            }
            Output::Drain(each, sink, cap) => {
                let once = &run.once;
                let (tx, rx) = std::sync::mpsc::sync_channel::<X>(cap);
                let writer = s.spawn(move || -> Result<(), String> {
                    for x in rx {
                        let t = std::time::Instant::now();
                        // output work, not the parts': out of the sizing
                        // measure (`sizing::Once`)
                        once.timed(|| sink(tgt, x))?;
                        timing::add(6, t);
                    }
                    Ok(())
                });
                let emit = |w: &QueryWindow, range: std::ops::Range<usize>, hits: Vec<QueryHits>| -> Result<(), String> {
                    let x = each(tgt, w, range, &hits)?;
                    // the hit lists are freed here, before the queue
                    drop(hits);
                    tx.send(x).map_err(|_| "the output writer stopped".to_string())
                };
                let searched = (|| -> Result<(), String> {
                    let out = OutOptions { unordered: true, spill: None };
                    let mut no_sink = |_: &Target, _: &QueryWindow, _, _| Err("drained output: no caller sink".into());
                    // -warts-and-all: its P parts in one plan
                    // stretch-major: a window's parts in one pass (run_plan)
                    let streamed = !digests(obs) && prelim::chaos_seed().is_none() && !plan.warts
                        && env.fit.order != bigdb::Order::Stretch;
                    if !streamed {
                        // in order, a window at a time
                        let later = run_first(&env, &win0, plan, later, &out, obs, &mut no_sink, Some(&emit), &want)?;
                        drop(win0);
                        if let Some(cut) = later {
                            while let Next::Parts(win, parts) = next(&cut, true)? {
                                let plan = Plan { target: parts.len(), parts, warts: false, rest: None, lazy: None };
                                run_plan(&env.on(&win), &plan, &out, obs, &mut no_sink, Some(&emit))?;
                            }
                        }
                        return Ok(());
                    }
                    // the measured parts first; then every part of every
                    // window through one stream, no barrier between windows
                    let (first, later) = match plan.rest.is_some() {
                        true => {
                            let one = Plan { parts: plan.parts.clone(), target: plan.target, warts: false, rest: None, lazy: None };
                            let rest = plan.rest.as_ref().unwrap();
                            let b = env.on(&win0);
                            match run_measured(&b, &one, rest, &out, obs, &mut no_sink, Some(&emit))? {
                                Some((parts, size)) => (parts, later.map(|_| Later::Size(raw_size(&win0, size)))),
                                None => (Vec::new(), None),
                            }
                        }
                        false => (plan.parts.clone(), later),
                    };
                    if let Some(l) = &later {
                        want.store(window_for(run.threads, l.bases()), std::sync::atomic::Ordering::Relaxed);
                    }
                    if later.is_none() {
                        // every record in the first window: its parts are
                        // all known, so they run as one plan (caller first,
                        // and a part alone, or the last ones, get the idle
                        // threads' help inside: the stream runs each part
                        // on one thread)
                        let n = first.len();
                        let rest = Plan { parts: first, target: n.max(plan.target), warts: false, rest: None,
                                          lazy: None };
                        return run_plan(&env.on(&win0), &rest, &out, obs, &mut no_sink, Some(&emit));
                    }
                    run_stream(&env, plan.target, plan.warts, (win0, first), later.as_ref().map(|c| {
                        move |block: bool| next(c, block)
                    }), &emit, caller_waits)
                })();
                drop(tx);
                let written = writer.join().unwrap_or_else(|_| Err("the output writer panicked".into()));
                // the writer's own error explains a search stopped by it
                written.and(searched)?;
            }
        }
        Ok(end)
    })?;
    Ok(records)
}

/// What a run's next window gives: its parts, nothing yet (the reader is
/// still on it), or the end.
enum Next<W> {
    Parts(W, Vec<Part>),
    Later,
    End,
}

/// How the windows after the first are cut: into parts of a size
/// (unmasked bases, measured; the later windows' masks are made by their
/// parts, so cut by searched bases scaled by the first window's ratio), or
/// into a count of parts each (`BLAST_RS_PARTS`, the axis and load rules).
/// The cut never changes output (default mode).
#[derive(Clone, Copy, Debug)]
enum Later {
    Size(usize),
    Count(usize),
}

impl Later {
    fn bases(&self) -> usize {
        match self {
            Later::Size(n) => *n,
            Later::Count(_) => sizing::cache_bases(),
        }
    }

    fn plan(&self, b: &BatchEnv) -> Result<Vec<Part>, String> {
        let size = match *self {
            Later::Size(n) => Size::Bases(n),
            Later::Count(g) => Size::Count(g),
        };
        let max = Batcher::new(b.run.mega, b.run.db_total)?.max_size();
        let gapped = b.r.core.gapped_calculation && !b.r.perf_mode;
        let recs = b.recs;
        let searched = |i: usize| recs[i].len();
        Ok(plan_parts(recs, &searched, recs.start(), max, b.chunk, b.overlap, gapped, size)?
            .into_iter()
            .map(|(range, split)| Part { range, runner: Runner::Batch { split } })
            .collect())
    }
}

/// `size` unmasked bases as searched bases, at the first window's ratio.
fn raw_size(win: &Win, size: usize) -> usize {
    let st = win.stored.as_ref().expect("the first window's masks");
    let (mut raw, mut um) = (0usize, 0usize);
    for (k, x) in win.w.iter().enumerate() {
        raw += x.len();
        um += query_layer::unmasked_len(x, &st.v[k]);
    }
    if um == 0 {
        return size.max(1);
    }
    ((size as f64) * (raw as f64 / um as f64)).ceil().max(1.0) as usize
}

/// Runs the first window's plan (default mode: parts A and B measured, then
/// the rest of the window at the measured size); returns how the windows
/// after it are cut (`None`: every record was in the first window) and
/// sets the reader's window size.
#[allow(clippy::too_many_arguments)]
fn run_first(env: &RunEnv, win0: &Win, plan: Plan, later: Option<Later>, out: &OutOptions, obs: &mut impl Observer,
             sink: &mut BatchSink, drain: Option<&DrainEmit>, want: &std::sync::atomic::AtomicUsize)
             -> Result<Option<Later>, String> {
    let b = env.on(win0);
    let set = |l: &Option<Later>| {
        if let Some(l) = l {
            want.store(window_for(env.run.threads, l.bases()), std::sync::atomic::Ordering::Relaxed);
        }
    };
    let Some(rest) = &plan.rest else {
        set(&later);
        run_plan(&b, &plan, out, obs, sink, drain)?;
        return Ok(later);
    };
    let one = Plan { parts: plan.parts.clone(), target: plan.target, warts: false, rest: None, lazy: None };
    let Some((parts, size)) = run_measured(&b, &one, rest, out, obs, sink, drain)? else { return Ok(None) };
    let later = later.map(|_| Later::Size(raw_size(win0, size)));
    set(&later);
    let n = parts.len();
    run_plan(&b, &Plan { parts, target: n, warts: false, rest: None, lazy: None }, out, obs, sink, drain)?;
    Ok(later)
}

/// The default mode's parts after the measured ones, through one stream
/// ([`crate::seq::sched::stream`]): the first window's rest, then each
/// window's parts as the reader delivers it (`more`), run by the caller and
/// the pool's helpers in query order as they come, each part's batches to
/// `emit` from its own thread. A window's records are freed once its last
/// part is done. No barrier between windows: the next window's parts queue
/// behind the current one's while fewer than two per thread wait.
fn run_stream<M>(env: &RunEnv, target: usize, warts: bool, first: (std::sync::Arc<Win>, Vec<Part>), more: Option<M>,
                 emit: &DrainEmit, caller_waits: bool) -> Result<(), String>
where
    M: FnMut(bool) -> Result<Next<std::sync::Arc<Win>>, String> + Send,
{
    type Job = (std::sync::Arc<Win>, Part, usize);
    let diag = timing::on().then(|| timing::PartDiag::new(0));
    let sizes: std::sync::Mutex<Vec<(usize, usize, usize, usize, bool)>> = Default::default();
    let mut k = 0usize;
    let mut jobs = |win: std::sync::Arc<Win>, parts: Vec<Part>| -> Vec<Job> {
        if diag.is_some() {
            let plan = Plan { parts: parts.clone(), target, warts, rest: None, lazy: None };
            sizes.lock().unwrap_or_else(|e| e.into_inner()).extend(part_sizes(&env.on(&win), &plan));
        }
        parts.into_iter().map(|p| { k += 1; (win.clone(), p, k - 1) }).collect()
    };
    let mut pending = Some(jobs(first.0, first.1));
    let mut more = more;
    use crate::seq::sched::More;
    let feed = |block: bool| -> Result<More<Job>, String> {
        if let Some(v) = pending.take() {
            return Ok(More::Jobs(v));
        }
        let Some(m) = more.as_mut() else { return Ok(More::End) };
        Ok(match m(block)? {
            Next::Parts(win, parts) => More::Jobs(jobs(win, parts)),
            Next::Later => More::Later,
            Next::End => More::End,
        })
    };
    let run = |(win, part, k): Job| -> Result<(), String> {
        let b = env.on(&win);
        let go = || run_part(&b, &part, None, &mut (), &mut (-1, -1), &mut |w, rg, h| emit(w, rg, h));
        match &diag {
            Some(d) => d.part(k, go),
            None => go(),
        }
    };
    let low = 2 * env.run.threads;
    let pool = env.run.th.pool();
    let st = if caller_waits {
        // a caller's source may block on the caller: the stream runs on the
        // calling thread, which alone waits for it (never a pool worker)
        crate::seq::sched::stream_with(pool, env.run.th.helpers(), low, feed, run, false)?
    } else {
        crate::seq::sched::on_pool(pool, || crate::seq::sched::stream(pool, env.run.th.helpers(), low, feed, run))?
    };
    crate::seq::sched::record(&st);
    if let Some(d) = &diag {
        let db_bases: usize = env.oids.iter().map(|&x| env.tgt.plan_len(x)).sum();
        let sizes = sizes.into_inner().unwrap_or_else(|e| e.into_inner());
        eprintln!("timing parts G {target} parts {} split {} threads {} window stream db_bases {db_bases} min_unit {} \
                   warts {}", sizes.len(), sizes.iter().filter(|x| x.4).count(), env.run.threads,
                  prelim::MIN_UNIT_BASES, u8::from(warts));
        eprintln!("timing parts spilled 0 bytes 0 unordered 1 drained 1 streamed 1");
        d.report(&sizes);
    }
    Ok(())
}

/// `-part-rule measure`: parts A (the plan's one part) and B (the next
/// records, the cache size) run alone and measured; returns the parts of
/// the rest of the window, cut at the size the two give
/// ([`sizing::rest_bases`]), and that size (`None`: nothing is left).
/// With at most one cache-sized part per thread after A in a window that
/// holds every record, B is not measured: the rest is cut at the cache
/// size, within A's memory cap.
fn run_measured(b: &BatchEnv, first: &Plan, rest: &Rest, out: &OutOptions, obs: &mut impl Observer,
                sink: &mut BatchSink, drain: Option<&DrainEmit>) -> Result<Option<(Vec<Part>, usize)>, String> {
    // a cold database is read here, not by part A
    sizing::touch(b.run, b.tgt, b.oids);
    let stored = b.stored.expect("the default mode's masks");
    let end = b.recs.end();
    let unmasked = |r: std::ops::Range<usize>| -> usize {
        r.filter(|&i| b.recs[i].range.is_some()).map(|i| query_layer::unmasked_len(&b.recs[i], &stored[i])).sum()
    };
    let um = |i: usize| query_layer::unmasked_len(&b.recs[i], &stored[i]);
    // one plan run alone: its CPU seconds less the one-time costs, and the
    // bytes of its hit lists
    let mut measure = |plan: &Plan, sink: &mut BatchSink| -> Result<(f64, usize), String> {
        let (cpu0, once0, t0) = (sizing::cpu_secs(), b.run.once.secs(), std::time::Instant::now());
        let bytes = std::sync::atomic::AtomicUsize::new(0);
        let counted = drain.map(|d| {
            let bytes = &bytes;
            move |w: &QueryWindow, range: std::ops::Range<usize>, hits: Vec<QueryHits>| {
                bytes.fetch_add(spill::size_of(&hits), std::sync::atomic::Ordering::Relaxed);
                b.run.once.timed(|| d(w, range, hits))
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
    let rest_parts = |from: usize, size: usize| -> Result<Vec<Part>, String> {
        Ok(plan_parts(b.recs, &um, from, rest.max, b.chunk, b.overlap, rest.gapped, Size::Bases(size))?
            .into_iter()
            .map(|(range, split)| Part { range, runner: Runner::Batch { split } })
            .collect())
    };
    // at most one cache-sized part per thread left in the whole input:
    // they run at once, so their size needs no measuring (and B alone
    // would idle threads)
    let free = unmasked(rest.from..end);
    if rest.eof && free <= b.run.threads * sizing::second_bases() {
        let size = sizing::rest_bases_unmeasured(&sa).min(free.div_ceil(rest.axis).max(1));
        if timing::on() {
            eprintln!("timing sizing a_q {} a_cpu {:.3} bytes {} cache {} rest_bases {} (b not measured)", sa.q, sa.cpu,
                      sa.bytes, sizing::cache_bases(), size);
        }
        return Ok(Some((rest_parts(rest.from, size)?, size)));
    }
    let one = |range: std::ops::Range<usize>, split: bool| Plan {
        parts: vec![Part { range, runner: Runner::Batch { split } }], target: 1, warts: false, rest: None, lazy: None };
    // part B
    let mut cut = plan_parts(b.recs, &um, rest.from, rest.max, b.chunk, b.overlap, rest.gapped,
                             Size::Bases(sizing::second_bases()))?;
    if cut.is_empty() {
        // the window ends with A: the rest at the cache size
        return Ok((!rest.eof).then(|| (Vec::new(), sizing::rest_bases_unmeasured(&sa))));
    }
    let (rb, split) = cut.swap_remove(0);
    let (from, qb) = (rb.end, unmasked(rb.clone()));
    let (cpu, bytes) = measure(&one(rb, split), sink)?;
    let sb = sizing::Sample { q: qb, cpu, bytes };
    let measured = sizing::rest_bases(&sa, &sb);
    if from >= end && rest.eof {
        return Ok(None);
    }
    // the measured size, and at least the axis rule's count of parts (the
    // input's bases after B estimated from the file size when it is longer
    // than the window)
    let free = unmasked(from..end);
    let free = if rest.scale.is_finite() { (free as f64 * rest.scale) as usize } else { usize::MAX };
    let size = measured.min(free.div_ceil(rest.axis).max(1));
    if timing::on() {
        let (fixed, per) = sizing::fit(&sa, &sb);
        eprintln!("timing sizing a_q {} a_cpu {:.3} b_q {} b_cpu {:.3} once {:.3} fixed {:.3} per_kb {:.4} bytes {}+{} \
                   cache {} rest_bases {}", sa.q, sa.cpu, sb.q, sb.cpu, b.run.once.secs(), fixed, per * 1e3, sa.bytes,
                  sb.bytes, sizing::cache_bases(), size);
    }
    Ok(Some((rest_parts(from, size)?, size)))
}

/// What every batch of a run shares, window aside ([`RunEnv::on`]).
struct RunEnv<'a> {
    r: &'a Resolved,
    run: &'a Run<'a>,
    tgt: &'a Target,
    oids: &'a [usize],
    scoring: &'a params::Scoring<'a>,
    space: &'a params::SearchSpace,
    lo: &'a LayerOptions,
    chunk: i64,
    overlap: i64,
    opts: RunOptions,
    /// the run's contiguous table choice (default mode); `None`: each
    /// setup's own (BLAST's)
    seed: Option<(LutType, usize)>,
    /// the database against the memory budget ([`bigdb::fit`])
    fit: bigdb::DbFit,
}

impl<'a> RunEnv<'a> {
    /// The batches of window `win`.
    fn on<'b>(&'b self, win: &'b Win) -> BatchEnv<'b> {
        let RunEnv { r, run, tgt, oids, scoring, space, lo, chunk, overlap, opts, seed, fit } = *self;
        BatchEnv { r, run, tgt, oids, recs: &win.w, scoring, space, lo, chunk, overlap, opts, stored: win.stored.as_ref(),
                   seed, fit }
    }
}

impl BatchEnv<'_> {
    /// These batches' environment on window `win`.
    fn with_window<'b>(&'b self, win: &'b Win) -> BatchEnv<'b> {
        let BatchEnv { r, run, tgt, oids, scoring, space, lo, chunk, overlap, opts, seed, fit, .. } = *self;
        BatchEnv { r, run, tgt, oids, recs: &win.w, scoring, space, lo, chunk, overlap, opts, stored: win.stored.as_ref(),
                   seed, fit }
    }
}

/// What every batch of a window shares.
struct BatchEnv<'a> {
    r: &'a Resolved,
    run: &'a Run<'a>,
    tgt: &'a Target,
    oids: &'a [usize],
    /// the window's records, indexed by record index
    recs: &'a QueryWindow,
    scoring: &'a params::Scoring<'a>,
    space: &'a params::SearchSpace,
    lo: &'a LayerOptions,
    chunk: i64,
    overlap: i64,
    opts: RunOptions,
    /// the window's records' stored masks, computed up front (the default
    /// mode's first window); `None`: per batch
    stored: Option<&'a Stored>,
    /// the run's contiguous table choice (default mode); `None`: each
    /// setup's own (BLAST's)
    seed: Option<(LutType, usize)>,
    /// the database against the memory budget ([`bigdb::fit`])
    fit: bigdb::DbFit,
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
    let BatchEnv { r, run, tgt, oids, opts, seed, .. } = *b;
    let Some(p) = prep_batch(b, range, split)? else {
        return Ok(BatchOut { hits: Some(Vec::new()), extensions: 0 });
    };
    let mut saved_total = 0i64;
    // a split batch's chunk setups are independent (each its own
    // lookup, diagonal state and lists, merged afterwards in chunk
    // order): run them at once, unless the observer records stage
    // digests, which number setups in order
    let lists: Vec<Option<Vec<Vec<List<PHsp>>>>> = if p.plan.is_some() && !digests(obs) {
        run.map(&p.jobs, |(_, setup, bp)| {
            let (mut dg, mut saved) = ((-1, -1), 0i64);
            prelim::run_setup(r, run, tgt, oids, setup, bp, seed, opts, &mut (), &mut dg, &mut saved)
        })
        .into_iter()
        .collect::<Result<_, _>>()?
    } else {
        let mut v = Vec::with_capacity(p.jobs.len());
        for (_, setup, bp) in &p.jobs {
            v.push(prelim::run_setup(r, run, tgt, oids, setup, bp, seed, opts, obs, dg, &mut saved_total)?);
        }
        v
    };
    finish_batch(b, p, lists, saved_total, obs)
}

/// A query batch ready to search ([`prep_batch`]): its kept records, BLAST's
/// chunk plan when it is split, and the setups to search.
struct Prep {
    /// the kept records' indices
    idx: Vec<usize>,
    plan: Option<Vec<query_layer::Chunk>>,
    ctxs: Vec<Vec<Option<(i32, i32)>>>,
    /// (chunk index, setup, parameters) of each setup to search, in order:
    /// unsplit, the full setup alone; split, each chunk whose contexts are
    /// not all invalid ("search cannot proceed due to errors in all
    /// contexts": BLAST skips the chunk)
    jobs: Vec<(usize, QueryBatch, BatchParams)>,
    /// split: the full setup and its parameters (traceback, statistics)
    full: Option<(BatchParams, QueryBatch)>,
}

/// Records `range`'s masks and setups (`None`: no record kept).
fn prep_batch(b: &BatchEnv, range: std::ops::Range<usize>, split: bool) -> Result<Option<Prep>, String> {
    let BatchEnv { r, run, recs, scoring, space, lo, chunk, overlap, stored, .. } = *b;
    let o = &r.core;
    let idx: Vec<usize> = range.clone().filter(|&i| recs[i].range.is_some()).collect();
    if idx.is_empty() {
        return Ok(None);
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
    let mut jobs = Vec::with_capacity(setups.len());
    for (ci, setup) in setups.into_iter().enumerate() {
        let bp = run.with_contexts(&setup.query, |c| params::derive_batch_searchsp(&scoring, c, &space, &chunk_sp))?;
        if plan.is_some() && !bp.context.valid.iter().any(|&v| v) {
            continue;
        }
        jobs.push((ci, setup, bp));
    }
    timing::add(2, t_setup);
    Ok(Some(Prep { idx, plan, ctxs, jobs, full: full_setup }))
}

/// A prepared batch's setups' hit lists (`lists[k]` of `p.jobs[k]`; `None`
/// under `prelim_only`) merged (a split batch's chunks, `stream_merge`),
/// then the traceback.
fn finish_batch(b: &BatchEnv, p: Prep, lists: Vec<Option<Vec<Vec<List<PHsp>>>>>, saved_total: i64,
                obs: &mut impl Observer) -> Result<BatchOut, String> {
    let BatchEnv { r, run, tgt, overlap, opts, .. } = *b;
    let o = &r.core;
    let phl = prelim_hitlist_size(o.hitlist_size, o.gapped_calculation);
    let Prep { idx, plan, ctxs, jobs, full } = p;
    let mut global: Vec<Vec<List<PHsp>>> = (0..idx.len()).map(|_| Vec::new()).collect();
    let mut batch_bp: Option<(BatchParams, QueryBatch)> = full;
    for ((ci, setup, bp), l) in jobs.into_iter().zip(lists) {
        let Some(l) = l else { continue };
        match &plan {
            None => {
                global = l;
                batch_bp = Some((bp, setup));
            }
            Some(chunks) => stream_merge(&mut global, l, &chunks[ci].parts, &ctxs[ci], overlap as i32, phl),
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
    /// [`Runner::Chain`] over partition `j` of [`LazyParts`], its records
    /// read from the query file batch by batch as the chain takes them
    /// ([`warts_lazy`])
    Lazy { j: usize },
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
    /// [`Runner::Lazy`]'s parts: where they read their records
    lazy: Option<std::sync::Arc<LazyParts>>,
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
    /// the window holds every record
    eof: bool,
    /// the whole input's size per the window's (1 at `eof`; estimated
    /// from the file size, infinite when unknown)
    scale: f64,
}

/// The default mode's plan (`-perf-mode` too) for the first window (its
/// masks made, `eof`: it holds every record): the parts of the axis rule,
/// each a [`Runner::Batch`] (per-query semantics: the cut never changes
/// output), and how the windows after it are cut (`None` at `eof`).
///
/// What BLAST decides per batch, decided independently of the parts:
/// - query splitting: each query BLAST would split searched alone is a part
///   of its own, split as stock splits it alone ([`plan_parts`]);
/// - the contiguous table type and `lut`: BLAST's choice for the whole
///   input as one batch ([`run_seed_rule`], on the first window grown until
///   it is the whole input's; per query, as alone, under
///   `BLAST_RS_SEED_RULE=query`: `prelim::seed_classes`).
#[allow(clippy::too_many_arguments)]
fn default_plan(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], win: &Win, eof: bool, scale: f64,
                fit: &bigdb::DbFit) -> Result<(Plan, Option<Later>), String> {
    let o = &r.core;
    let recs = &win.w;
    let stored = win.stored.as_ref().expect("the first window's masks");
    let um = |i: usize| query_layer::unmasked_len(&recs[i], &stored[i]);
    let units = db_units(tgt, oids);
    // -part-rule load: the query load too (unmasked bases; of the first
    // window when the input is longer)
    let free: usize = recs.range().filter(|&i| recs[i].range.is_some()).map(um).sum();
    let load = (r.part_rule == crate::cli::frontend::PartRule::Load).then_some(free);
    let g = part_count(units, run.threads, load);
    let batcher = Batcher::new(run.mega, run.db_total)?;
    // -perf-mode: the default without query splitting
    let gapped = o.gapped_calculation && !r.perf_mode;
    let rule = r.part_rule == crate::cli::frontend::PartRule::Measure && std::env::var_os("BLAST_RS_PARTS").is_none();
    // a database that cannot stay in memory (or a stretch-major pass): no
    // pre-read and no parts measured alone (each would read the whole
    // database from storage); the parts are cut at the cache size
    // (docs/plans/big_db.md)
    let big = rule && (!fit.resident || fit.order == bigdb::Order::Stretch);
    let measure = rule && !big;
    // an input of at most two first parts is one part: measuring would cut
    // a second part off, and a part costs a database scan (blastn-short vs
    // gator: about 145 CPU-s, a quarter of a 20 kb partition's search)
    let small = rule && eof && free <= 2 * sizing::first_bases();
    let size = if small {
        Size::Bases(usize::MAX)
    } else if measure {
        Size::Bases(sizing::first_bases())
    } else if big {
        Size::Bases(sizing::cache_bases())
    } else {
        Size::Count(g)
    };
    let mut cut = plan_parts(recs, &um, recs.start(), batcher.max_size(), run.chunk, run.overlap, gapped, size)?;
    let rest = if measure && !small && (cut.len() > 1 || !eof) {
        cut.truncate(1);
        let first = cut[0].0.clone();
        let first_q = first.clone().filter(|&i| recs[i].range.is_some()).map(um).sum();
        Some(Rest { from: first.end, axis: g, max: batcher.max_size(), gapped, first_q, eof, scale })
    } else {
        None
    };
    let later = (!eof).then_some(if measure {
        Later::Size(0)
    } else if big {
        Later::Size(raw_size(win, sizing::cache_bases()))
    } else {
        Later::Count(g)
    });
    let parts = cut.into_iter().map(|(range, split)| Part { range, runner: Runner::Batch { split } }).collect();
    Ok((Plan { parts, target: g, warts: false, rest, lazy: None }, later))
}

/// `-warts-and-all`'s plan: P = `r.query_parts` contiguous parts balanced
/// by bases ([`crate::query::batch::query_parts`], the benchmark's
/// partition rule), each a [`Runner::Chain`]: stock on P partition files.
/// Under `$BATCH_SIZE` every batch boundary is known up front, so each
/// part's fixed batches become parts of their own ([`Runner::Batch`]).
fn warts_plan(r: &Resolved, run: &Run, recs: &QueryWindow) -> Result<Plan, String> {
    let base = recs.start();
    let whole: Vec<usize> = recs.iter().map(|x| x.residues.len()).collect();
    let mut parts = Vec::new();
    for range in crate::query::batch::query_parts(&whole, r.query_parts) {
        let range = base + range.start..base + range.end;
        let mut batcher = Batcher::new(run.mega, run.db_total)?;
        if !batcher.is_fixed() {
            parts.push(Part { range, runner: Runner::Chain });
            continue;
        }
        let lens = batch_lens(recs.records());
        let mut size = batcher.first();
        let mut at = range.start;
        while at < range.end {
            let n = take_batch(&lens[at - base..range.end - base], size);
            if n == 0 {
                return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
            }
            parts.push(Part { range: at..at + n, runner: Runner::Batch { split: true } });
            at += n;
            size = batcher.next(0);
        }
    }
    Ok(Plan { parts, target: r.query_parts, warts: true, rest: None, lazy: None })
}

/// The lengths BLAST's batch reader adds up (0 for a record `-query_loc`
/// drops).
fn batch_lens(recs: &[QueryRecord]) -> Vec<usize> {
    recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect()
}

/// One part through its runner: each finished batch's hit lists to `emit`
/// in order (none under `prelim_only`).
fn run_part(b: &BatchEnv, part: &Part, lazy: Option<&LazyParts>, obs: &mut impl Observer, dg: &mut (i64, i64),
            emit: &mut Emit) -> Result<(), String> {
    match part.runner {
        Runner::Batch { split } => {
            if let Some(hits) = search_batch(b, part.range.clone(), split, obs, dg)?.hits {
                emit(b.recs, part.range.clone(), hits)?;
            }
            Ok(())
        }
        Runner::Chain => warts_chain(b, part.range.clone(), obs, dg, emit),
        Runner::Lazy { j } => warts_lazy(b, lazy.expect("the lazy parts"), j, obs, dg, emit),
    }
}

/// A finished batch: its window, records and hit lists.
type Emit<'e> = dyn FnMut(&QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 'e;

/// `-warts-and-all`'s P parts read lazily (docs: the query file is read
/// once to find the parts, keeping a [`Checkpoint`] every
/// [`LazyParts::EVERY`] records; each part then reads its own records from
/// the checkpoint before it, batch by batch as its chain takes them, so a
/// run holds about one batch per part in flight instead of the file).
/// Record `i` (residues `l`, `cum` before it) is in partition
/// `min(p - 1, (2 cum + l) p / (2 total))`, [`crate::query::batch::query_parts`]'s
/// rule, so a partition's records are found from the totals alone.
#[derive(Debug)]
struct LazyParts {
    path: String,
    loc: Option<crate::query::Range>,
    parse: bool,
    /// RMBlast's reader (the rmblastn program)
    rmblast: bool,
    p: usize,
    records: usize,
    total: u128,
    checks: Vec<Checkpoint>,
    /// a worker process's partitions (`None`: all)
    mine: Option<std::ops::Range<usize>>,
}

impl LazyParts {
    /// Records between checkpoints (a part skips at most this many).
    const EVERY: usize = 4096;

    /// The lazy parts of a `-warts-and-all` run, when they apply: drained
    /// output, a file read again from its checkpoints (blastn's reader: a
    /// plain FASTA/FASTQ file; RMBlast's: any regular file), BLAST's own
    /// batch sizes (`$BATCH_SIZE` cuts fixed batches from the whole file).
    fn new(r: &Resolved, run: &Run, feed: &Feed<'_>, drained: bool) -> Result<Option<LazyParts>, String> {
        let rmblast = r.program == crate::cli::frontend::Program::Rmblastn;
        let file = r.query != "-" && std::fs::metadata(&r.query).map(|m| m.is_file()).unwrap_or(false);
        let ok = drained
            && feed.reader.is_some()
            && !Batcher::new(run.mega, run.db_total)?.is_fixed()
            && if rmblast { file } else { crate::query::window::seekable(&r.query) };
        Ok(ok.then(|| LazyParts { path: r.query.clone(), loc: r.query_loc, parse: r.parse_deflines, rmblast,
                                  p: r.query_parts.max(1), records: 0, total: 0, checks: Vec::new(),
                                  mine: None }))
    }

    /// Reads the file once ([`crate::query::window::prescan`]; `-parse_deflines`
    /// ids checked here, before any search).
    fn scan(mut self, r: &Resolved) -> Result<LazyParts, String> {
        let mut ids = r.parse_deflines.then(crate::output::tabular::IdState::default);
        let pre = if self.rmblast {
            crate::query::window::prescan_rmblast(&self.path, ids.as_mut(), Self::EVERY)?
        } else {
            crate::query::window::prescan(&self.path, ids.as_mut(), Self::EVERY)?
        };
        (self.records, self.total, self.checks) = (pre.records, pre.total, pre.checks);
        Ok(self)
    }

    /// Record (`cum` before it, `l` residues)'s partition.
    fn part_of(&self, cum: u128, l: usize) -> usize {
        let (p, tot) = (self.p as u128, self.total.max(1));
        ((2 * cum + l as u128) * p / (2 * tot)).min(p - 1) as usize
    }

    /// The checkpoint partition `j` reads from: the last one every record
    /// before which is in an earlier partition (`cum p < total j`).
    fn check(&self, j: usize) -> &Checkpoint {
        let (p, tot) = (self.p as u128, self.total.max(1));
        let k = self.checks.partition_point(|c| c.cum * p < tot * j as u128);
        &self.checks[k.saturating_sub(1)]
    }

    /// The parts: one per partition (an empty one reads nothing).
    fn plan(self) -> Plan {
        let p = if self.checks.is_empty() { 0 } else { self.p };
        let parts = self.mine.clone().unwrap_or(0..p).filter(|&j| j < p).map(|j| {
            let at = self.check(j).index;
            Part { range: at..at, runner: Runner::Lazy { j } }
        }).collect();
        Plan { parts, target: self.p, warts: true, rest: None, lazy: Some(std::sync::Arc::new(self)) }
    }
}

/// [`warts_chain`] over partition `j` of `lz`: its records read from the
/// query file as the chain takes them, each batch a window of its own.
fn warts_lazy(b: &BatchEnv, lz: &LazyParts, j: usize, obs: &mut impl Observer, dg: &mut (i64, i64), emit: &mut Emit)
              -> Result<(), String> {
    let c = lz.check(j);
    let mut rd = QueryReader::open_at(&lz.path, c, lz.rmblast, lz.loc)?;
    let mut ids = lz.parse.then(|| crate::output::tabular::IdState::resume(c.anon));
    let mut cum = c.cum;
    // the partition's next record (`None`: it has no more)
    let pull = |rd: &mut QueryReader, cum: &mut u128| -> Result<Option<QueryRecord>, String> {
        let Some(rec) = rd.next_record()? else { return Ok(None) };
        let l = rec.residues.len();
        if lz.part_of(*cum, l) != j {
            return Ok(None);
        }
        *cum += l as u128;
        Ok(Some(rec))
    };
    // the records before the partition
    let mut peek = loop {
        let Some(rec) = rd.next_record()? else { return Ok(()) };
        let l = rec.residues.len();
        match lz.part_of(cum, l).cmp(&j) {
            std::cmp::Ordering::Greater => return Ok(()),
            std::cmp::Ordering::Equal => {
                cum += l as u128;
                break Some(rec);
            }
            std::cmp::Ordering::Less => {
                cum += l as u128;
                if let Some(st) = ids.as_mut() {
                    // the records without an id numbered on
                    st.parse(std::slice::from_ref(&rec))?;
                }
            }
        }
    };
    let blen = |x: &QueryRecord| if x.range.is_some() { x.residues.len() } else { 0 };
    let mut batcher = Batcher::new(b.run.mega, b.run.db_total)?;
    let mut size = batcher.first();
    while peek.is_some() {
        // take_batch: records while fewer than the batch size's residues
        let cap = size as u32 as usize;
        let (mut recs, mut read) = (Vec::new(), 0usize);
        while let Some(x) = peek.take() {
            if read >= cap {
                peek = Some(x);
                break;
            }
            read += blen(&x);
            recs.push(x);
            peek = pull(&mut rd, &mut cum)?;
        }
        if recs.is_empty() {
            return Err("a query batch size that reads nothing (CHUNK_SIZE 1000?)".into());
        }
        let mut w = QueryWindow::new(recs[0].n - 1, recs);
        if let Some(st) = ids.as_mut() {
            w.set_ids(st.parse(w.records())?);
        }
        let win = Win { w, stored: None };
        let bw = b.with_window(&win);
        let range = win.w.range();
        let out = search_batch(&bw, range.clone(), true, obs, dg)?;
        size = batcher.next(out.extensions);
        if let Some(hits) = out.hits {
            emit(&win.w, range, hits)?;
        }
    }
    Ok(())
}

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
            emit(b.recs, range, hits)?;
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
    let lazy = plan.lazy.as_deref();
    let mut to_sink = |w: &QueryWindow, range: std::ops::Range<usize>, hits: Vec<QueryHits>| -> Result<(), String> {
        if let Some(d) = drain {
            return d(w, range, hits);
        }
        let t = std::time::Instant::now();
        sink(tgt, w, range, hits)?;
        timing::add(6, t);
        Ok(())
    };
    if stretched(b, plan, obs) {
        return run_plan_stretched(b, plan, &mut to_sink);
    }
    if let (Some(d), false) = (drain, digests(obs)) {
        return run_plan_drained(b, plan, d);
    }
    if digests(obs) {
        let mut dg: (i64, i64) = (-1, -1);
        for part in parts {
            run_part(b, part, lazy, obs, &mut dg, &mut to_sink)?;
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
        let db_bases: usize = b.oids.iter().map(|&x| tgt.plan_len(x)).sum();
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
            // held parts are committed with the plan's window (a lazy
            // part's batches are drained, never held)
            run_part(b, &parts[k], lazy, &mut (), &mut (-1, -1), &mut |_, rg, h| {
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
                        to_sink(recs, rg, h)?;
                    }
                }
                Held::Disk(f) => f.replay(&mut |rg, h| to_sink(recs, rg, h))?,
            }
            return Ok(());
        }
        for k in ks {
            let mut go = || run_part(b, &parts[k], lazy, &mut (), &mut (-1, -1), &mut to_sink);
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

/// Whether a plan runs stretch-major (docs/plans/big_db.md): the run's
/// order says so ([`bigdb::fit`]), the target is a database, there is more
/// than one part, every part is one setup batch ([`Runner::Batch`]; a
/// warts batch chain sizes each batch from the last one's whole pass), and
/// no digest observer numbers events in setup order (nor the chaos
/// schedule).
fn stretched(b: &BatchEnv, plan: &Plan, obs: &impl Observer) -> bool {
    b.fit.order == bigdb::Order::Stretch
        && matches!(b.tgt, Target::Db(_))
        && plan.parts.len() > 1
        && plan.parts.iter().all(|p| matches!(p.runner, Runner::Batch { .. }))
        && !digests(obs)
        && prelim::chaos_seed().is_none()
}

/// The plan's parts stretch-major (docs/plans/big_db.md): every part's
/// setups built at once, then the database stretch by stretch (searched
/// OIDs cut at subject boundaries, [`bigdb::stretches`]), each setup's
/// search state ([`prelim::State`]) fed every stretch in OID order with no
/// barrier between stretches ([`prelim::scan_stretched`]: items claimed in
/// (stretch, setup, unit) order by every thread, each setup committed in
/// order), the next stretch brought in when one is first claimed and a
/// finished one released ([`bigdb::Pages`]); then each part merged and
/// traced back ([`finish_batch`]) and emitted in query order. Each setup
/// commits the subjects of a query-major run in the same order, so its hit
/// lists are the same.
///
/// Memory: every setup of the plan at once (tables, kernels, writers:
/// about `s_q` bytes per unmasked query base, plus the held prelim lists),
/// word finders (at most `ceil(threads / setups) + 1` per setup, `s_wf`
/// bytes per query base of the setup), at most [`bigdb::DbFit::in_flight`]
/// + 1 stretches' pages (the database's quarter of the budget), and every part's hits until the last part's
/// traceback.
fn run_plan_stretched(b: &BatchEnv, plan: &Plan,
                      emit: &mut dyn FnMut(&QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String>)
                      -> Result<(), String> {
    let BatchEnv { r, run, tgt, oids, opts, seed, .. } = *b;
    let parts = &plan.parts;
    // every part's masks and setups (parts in parallel)
    let preps: Vec<Option<Prep>> = run
        .map(parts, |p| match p.runner {
            Runner::Batch { split } => prep_batch(b, p.range.clone(), split),
            _ => Err("stretch-major: a part that is not one batch".into()),
        })
        .into_iter()
        .collect::<Result<_, _>>()?;
    let jobs: Vec<(usize, usize)> = preps
        .iter()
        .enumerate()
        .flat_map(|(pi, p)| (0..p.as_ref().map_or(0, |p| p.jobs.len())).map(move |ji| (pi, ji)))
        .collect();
    let job = |&(pi, ji): &(usize, usize)| -> &(usize, QueryBatch, BatchParams) {
        &preps[pi].as_ref().expect("a part with setups").jobs[ji]
    };
    // each setup's tables, then its search state (they borrow the tables)
    let tables: Vec<prelim::Tables> = run
        .map(&jobs, |j| {
            let (_, setup, bp) = job(j);
            prelim::tables(r, run, setup, bp, seed, &mut ())
        })
        .into_iter()
        .collect::<Result<_, _>>()?;
    let states: Vec<prelim::State> = jobs.iter().zip(&tables).map(|(j, t)| prelim::State::new(r, run, t, &job(j).1)).collect();
    let cuts = bigdb::stretches(tgt, oids, b.fit.stretch_bytes);
    if timing::on() {
        eprintln!("timing stretch parts {} setups {} stretches {} stretch_bytes {}", parts.len(), jobs.len(), cuts.len(),
                  b.fit.stretch_bytes);
    }
    let setups: Vec<(&QueryBatch, &BatchParams)> = jobs.iter().map(|j| (&job(j).1, &job(j).2)).collect();
    let t_pass = std::time::Instant::now();
    let cpu_pass = timing::on().then(sizing::cpu_secs).flatten();
    // the pass: no barrier between stretches (prelim::scan_stretched); a
    // stretch's first claim brings in the next, its last commit releases it
    let done = std::thread::scope(|s| -> Result<Vec<(prelim::State, i64)>, String> {
        let pages = std::sync::Mutex::new(bigdb::Pages::new(tgt, oids, s));
        let lk = || pages.lock().unwrap_or_else(|e| e.into_inner());
        lk().start(cuts.first().cloned());
        let open = |k: usize| lk().start(cuts.get(k + 1).cloned());
        let close = |k: usize| lk().release(cuts[k].clone());
        let out = prelim::scan_stretched(r, run, tgt, oids, &cuts, &setups, &tables, states, opts, b.fit.in_flight(run.threads),
                                         &open, &close);
        lk().wait();
        out
    })?;
    if timing::on() {
        let wall = t_pass.elapsed().as_secs_f64();
        // the pass's core use: process CPU over threads x wall
        let cpu = cpu_pass.zip(sizing::cpu_secs()).map_or(0.0, |(a, b)| b - a);
        eprintln!("timing stretch pass {:.3} s cpu {:.3} s use {:.3}", wall, cpu, cpu / (run.threads.max(1) as f64 * wall.max(1e-9)));
    }
    // the setups' lists (states first: they borrow the tables)
    let mut lists: Vec<Vec<(Option<Vec<Vec<List<PHsp>>>>, i64)>> = (0..parts.len()).map(|_| Vec::new()).collect();
    for ((st, saved), j) in done.into_iter().zip(&jobs) {
        lists[j.0].push((st.finish(job(j).1.records.len(), opts), saved));
    }
    for t in tables {
        t.recycle(run);
    }
    if timing::on() {
        // what the window holds into the traceback (its prelim lists), the
        // resident set now, and the high-water mark of the setups and the
        // pass; the run's final `timing peak rss` against it says whether
        // the peak came in the pass or in the traceback after it
        let held: usize = lists
            .iter()
            .flatten()
            .filter_map(|(l, _)| l.as_ref())
            .flatten()
            .flatten()
            .map(|l| std::mem::size_of::<List<PHsp>>() + l.hsps.capacity() * std::mem::size_of::<PHsp>())
            .sum();
        let (hwm, rss) = timing::rss_kb();
        eprintln!("timing stretch end held_prelim_mb {:.1} rss_mb {:.1} pass_peak_rss_mb {:.1}", held as f64 / (1 << 20) as f64,
                  rss as f64 / 1024.0, hwm as f64 / 1024.0);
    }
    // each part merged and traced back (parts in parallel), emitted in order
    let work: Vec<std::sync::Mutex<Option<(Prep, Vec<(Option<Vec<Vec<List<PHsp>>>>, i64)>)>>> = preps
        .into_iter()
        .zip(lists)
        .map(|(p, l)| std::sync::Mutex::new(p.map(|p| (p, l))))
        .collect();
    let outs: Vec<Result<BatchOut, String>> = run.map(&work, |w| {
        match w.lock().unwrap_or_else(|e| e.into_inner()).take() {
            None => Ok(BatchOut { hits: Some(Vec::new()), extensions: 0 }),
            Some((p, l)) => {
                let saved: i64 = l.iter().map(|x| x.1).sum();
                finish_batch(b, p, l.into_iter().map(|x| x.0).collect(), saved, &mut ())
            }
        }
    });
    for (part, out) in parts.iter().zip(outs) {
        if let Some(hits) = out?.hits {
            emit(b.recs, part.range.clone(), hits)?;
        }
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
        let db_bases: usize = b.oids.iter().map(|&x| b.tgt.plan_len(x)).sum();
        eprintln!("timing parts G {} parts {} split {} threads {} window {} db_bases {} min_unit {} warts {}",
                  plan.target, parts.len(), parts.iter().filter(|p| p.runner == Runner::Batch { split: true } && !plan.warts).count(),
                  b.run.threads, parts.len(), db_bases, prelim::MIN_UNIT_BASES, u8::from(plan.warts));
    }
    let run = |k: usize| -> Result<(), String> {
        let go = || run_part(b, &parts[k], plan.lazy.as_deref(), &mut (), &mut (-1, -1), &mut |w, rg, h| emit(w, rg, h));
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
        None => {
            let pool = b.run.th.pool();
            crate::seq::sched::on_pool(pool, || {
                crate::seq::sched::caller_first_unordered(pool, b.run.th.helpers(), parts.len(), one, step)
            })?
        }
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
        let n = tgt.plan_len(o);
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
fn plan_parts(recs: &QueryWindow, unmasked: &dyn Fn(usize) -> usize, from: usize, max: i32, chunk: i64,
              overlap: i64, gapped: bool, size: Size) -> Result<Vec<(std::ops::Range<usize>, bool)>, String> {
    let end = recs.end();
    // every query BLAST would split searched alone
    let forced: Vec<std::ops::Range<usize>> = (from..end)
        .filter(|&i| recs[i].range.is_some() && query_layer::plan_chunks(&[recs[i].len()], chunk, overlap, gapped).is_some())
        .map(|i| i..i + 1)
        .collect();
    let target = match size {
        Size::Count(g) => {
            let mut free_total = (from..end).map(unmasked).sum::<usize>();
            for f in &forced {
                free_total -= f.clone().map(unmasked).sum::<usize>();
            }
            free_total.div_ceil(g)
        }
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
            um += unmasked(i);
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
    cut_free(at, end, &mut out);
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

/// Whether [`run_seed_rule`] on `recs` gives what it gives on any input
/// that starts with them: the estimate is past 32767 entries and past the
/// word size's last threshold (the choice only grows with the estimate,
/// and is constant past that).
fn seed_settled(recs: &[QueryRecord], stored: &[Vec<(u32, u32)>], lo: &LayerOptions, ws: usize) -> bool {
    let approx: usize = recs
        .iter()
        .zip(stored)
        .filter(|(x, _)| x.range.is_some())
        .map(|(x, m)| query_layer::query_estimate(x, m, lo).0)
        .sum();
    approx >= 32767 && crate::seed::choose_lookup(ws, approx, 0) == crate::seed::choose_lookup(ws, usize::MAX >> 8, 0)
}

/// Whether queries are searched as if alone (exact per-query state, parts):
/// the default and `-perf-mode`; `-warts-and-all` alone keeps BLAST's
/// batches.
pub(crate) fn per_query(r: &Resolved) -> bool {
    !r.warts_and_all || r.perf_mode
}
