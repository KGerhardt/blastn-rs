//! The blastn search engine: one pipeline for every task, from the
//! resolved command line to each query's hit lists in output order.
//!
//! By default every query is searched as if alone, with its own diagonal
//! state and containment trees, so records can be cut into parts purely
//! for scheduling (`default_plan`). `-warts-and-all` keeps BLAST's
//! batches, which couple the queries within a batch. It cuts the query file
//! into `-query-parts` parts (default: the thread count) and searches each
//! with BLAST's whole-file semantics in parallel (`warts_plan`,
//! `warts_chain`). The output equals stock BLAST run on those partition
//! files and concatenated.
//!
//! Both modes share one parts framework (`run_plan`): contiguous parts,
//! each with a `Runner`, scheduled caller first and committed in query
//! order.
//!
//! Per query batch:
//! 1. Set up the batch (`query_layer::build`). A batch longer than the
//!    chunk size is split and each chunk is set up and searched on its own.
//! 2. Per subject chunk, scan (`scan::Lookup`) and extend ungapped
//!    (`ungapped::WordFinder`), then run the prelim gapped stage in SIMD
//!    waves (`gapped::run_subjects_waves`) or greedy per subject.
//! 3. Per subject, purge common endpoints, sort by score, compute prelim
//!    e-values and reap, then add to each query's hit list (`HitHeap`, as
//!    `Blast_HitListUpdate`). Chunk results of a split batch are mapped to
//!    the full query and merged (`stream_merge`, as `BlastHSPStreamMerge`).
//! 4. Traceback on the full query per (subject, query) list in BLAST's
//!    order (OID ascending, query descending), then the second hit-list
//!    heap, final sort and prune, and per-list e-value sort.
//!
//! `-perf-mode` is the default mode without query splitting, also under
//! `-warts-and-all`.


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
use crate::extend::ungapped::{NaCutoffs, NaExtension, NaWordParams, QueryKernels, SubjectView, WordFinder};

pub use crate::db::target::Target;

/// Engine options outside the command line.
#[derive(Clone, Copy, Debug, Default)]
pub struct RunOptions {
    /// Stop after the prelim gapped stage.
    pub prelim_only: bool,
}

// ---------------------------------------------------------------------------
// Entry points

/// How finished parts reach the sink. By default they are delivered in
/// query order and held in memory until then.
#[derive(Clone, Debug, Default)]
pub struct OutOptions {
    /// Deliver parts as soon as they finish, in any order, for consumers
    /// that sort afterwards. Ignored under -warts-and-all.
    pub unordered: bool,
    /// Spill held parts to disk past a size. None keeps them in memory.
    pub spill: Option<spill::Spill>,
}

/// Receives each finished query batch: the target, the query window, the
/// batch's record range, and the hit lists of records that have hits.
pub type BatchSink<'s> = dyn FnMut(&Target, &QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 's;

/// Called with each finished batch on the thread that ran it, in any order.
/// The result is passed to the [`SendSink`].
pub type EachHook<'e, X> = dyn Fn(&Target, &QueryWindow, std::ops::Range<usize>, &[QueryHits]) -> Result<X, String>
    + Sync + 'e;

/// Runs on the writer thread and receives the [`EachHook`] results in
/// completion order.
pub type SendSink<'s, X> = dyn FnMut(&Target, X) -> Result<(), String> + Send + 's;

type DrainEmit<'e> = dyn Fn(&QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + Sync + 'e;

/// How a run hands out its batches.
enum Output<'o, 's, X> {
    /// Deliver on the calling thread, ordered and spilled per the options.
    Sink(&'o OutOptions, &'o mut BatchSink<'s>),
    /// Run `each` on the batch's thread, then pass the result through a
    /// queue of at most `cap` batches to `sink` on a writer thread. Nothing
    /// is held for ordering.
    Drain(&'o EachHook<'s, X>, &'o mut SendSink<'s, X>, usize),
}

/// Runs the search with drained output. Each finished batch goes to `each`
/// on the thread that ran it, and the result goes to `sink` on a writer
/// thread through a queue of at most `cap` batches. A full queue blocks
/// the search, which keeps memory bounded.
///
/// Batches arrive in completion order. Each covers a contiguous record
/// range and together they cover every record once, so the consumer must
/// restore the order. Returns the number of query records.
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

/// [`run_drained`] on an already opened target with the given threads.
/// Returns the number of records.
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

/// [`run_file_drained`] on records from an iterator instead of the query
/// file. The iterator may block until the next record is available.
/// Returns the number of records.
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

/// [`run_file_drained`] on FASTA/FASTQ text read from `src` instead of the
/// query file. `size` is its length in bytes if known, used as a sizing
/// hint. Returns the number of records.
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

/// [`run_with_out`] on an already opened target with the given threads.
/// Returns the number of records.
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

/// Runs the search and returns the hit lists of every record with hits, in
/// output order.
pub fn run(r: &Resolved, opts: RunOptions, obs: &mut impl Observer) -> Result<Vec<QueryHits>, String> {
    let mut all = Vec::new();
    run_with(r, opts, obs, &mut |_, _, _, h| {
        all.extend(h);
        Ok(())
    })?;
    Ok(all)
}

/// Runs the search, passing each batch's results to `sink` as soon as it is
/// done. Returns the number of query records.
pub fn run_with(r: &Resolved, opts: RunOptions, obs: &mut impl Observer, sink: &mut BatchSink)
                -> Result<usize, String> {
    run_with_out(r, opts, &OutOptions::default(), obs, sink)
}

/// [`run_with`] with output ordering and spilling options.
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

/// [`run_with`] on records already read and a target already opened, so
/// the target can be reused across calls.
pub fn run_on(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, obs: &mut impl Observer,
              sink: &mut BatchSink) -> Result<usize, String> {
    run_on_in(r, recs, tgt, opts, crate::seq::pool::Threads::process(r.threads)?, obs, sink)
}

/// [`run_on`] with the given threads, e.g. from a caller's own pool.
pub fn run_on_in(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, th: crate::seq::pool::Threads,
                 obs: &mut impl Observer, sink: &mut BatchSink) -> Result<usize, String> {
    run_on_in_out(r, recs, tgt, opts, &OutOptions::default(), th, obs, sink)
}

/// [`run_on_in`] with output ordering and spilling options.
#[allow(clippy::too_many_arguments)]
pub fn run_on_in_out(r: &Resolved, recs: Vec<QueryRecord>, tgt: &Target, opts: RunOptions, out: &OutOptions,
                     th: crate::seq::pool::Threads, obs: &mut impl Observer, sink: &mut BatchSink)
                     -> Result<usize, String> {
    let out = run_on_inner::<()>(r, Feed::records(r, recs), tgt, opts, Output::Sink(out, sink), th, obs);
    // ULTRA's models are large, so free them after the run.
    crate::query::mask::ultra::release();
    out
}

// ---------------------------------------------------------------------------
// Query windows

/// Minimum window weight in residue and title bytes: 4 MB.
/// BLAST_RS_QUERY_WINDOW fixes every window to the given size.
fn window_floor() -> usize {
    window_fixed().unwrap_or(4 << 20)
}

fn window_fixed() -> Option<usize> {
    std::env::var("BLAST_RS_QUERY_WINDOW").ok().and_then(|v| v.parse::<usize>().ok()).map(|v| v.max(1))
}

/// First window weight: two cache-sized parts per thread, since the real
/// part size has not been measured yet.
fn first_window(threads: usize) -> usize {
    window_fixed().unwrap_or_else(|| window_floor().max(2 * threads.max(1) * sizing::cache_bases()))
}

/// Later windows: two parts of `part` bases per thread.
fn window_for(threads: usize, part: usize) -> usize {
    window_fixed().unwrap_or_else(|| window_floor().max(2 * threads.max(1) * part))
}

/// Source of a run's query records, one window at a time. -parse_deflines
/// ids are assigned window by window, in order, before a window is searched.
pub(crate) struct Feed<'f> {
    first: Option<QueryWindow>,
    reader: Option<QueryReader>,
    ids: Option<crate::output::tabular::IdState>,
    /// Size of the query file, a hint of how much input is left.
    size: Option<u64>,
    /// A worker process's units of the query file. Each unit gets its own
    /// reader, so windows never span units.
    units: Option<procs::Units>,
    /// Last window size asked for.
    want: usize,
    /// A worker's table choice from the parent. `Some(None)` means no rule.
    seed: Option<Option<(LutType, usize)>>,
    /// A worker's -warts-and-all partitions.
    lazy: Option<LazyParts>,
    /// Records from a library caller.
    source: Option<crate::query::window::SourceReader<'f>>,
}

impl<'f> Feed<'f> {
    /// Opens the query file and reads the first window.
    fn open(r: &Resolved) -> Result<Feed<'static>, String> {
        if let Some(sel) = &r.query_db {
            // the FASTA blastdbcmd would print, read like a query file
            let text = sel.fasta()?;
            let size = Some(text.len() as u64);
            return Feed::reader(r, Box::new(std::io::Cursor::new(text)), size);
        }
        let reader = QueryReader::open(&r.query, r.program == crate::cli::frontend::Program::Rmblastn, r.query_loc)?;
        let size = (r.query != "-").then(|| std::fs::metadata(&r.query).ok()).flatten().filter(|m| m.is_file())
            .map(|m| m.len());
        let mut f = Feed { reader: Some(reader), ids: r.parse_deflines.then(Default::default), size,
                           ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    /// Reads query text from `src` like a query file.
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

    fn source(r: &Resolved, src: crate::query::window::SourceReader<'f>) -> Result<Feed<'f>, String> {
        let mut f = Feed { source: Some(src), ids: r.parse_deflines.then(Default::default), ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    /// Records already read, as one window.
    fn records(r: &Resolved, recs: Vec<QueryRecord>) -> Feed<'f> {
        let w = (!recs.is_empty()).then(|| QueryWindow::new(0, recs));
        Feed { first: w, ids: r.parse_deflines.then(Default::default), ..Feed::empty() }
    }

    /// A worker process's feed: units of the query file from the parent, or
    /// its partitions under -warts-and-all.
    fn worker(r: &Resolved, units: procs::Units, seed: Option<Option<(LutType, usize)>>, lazy: Option<LazyParts>,
              size: Option<u64>) -> Result<Feed<'f>, String> {
        if lazy.is_some() {
            return Ok(Feed { lazy, ..Feed::empty() });
        }
        let mut f = Feed { units: Some(units), seed, size, ..Feed::empty() };
        f.first = f.read(first_window(r.threads))?;
        Ok(f)
    }

    /// Loads the next unit from the parent. Returns false when none are left.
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
                        // Reject ids -parse_deflines cannot read before searching.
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

    /// The next window of at least `size`, or None at the end.
    fn next(&mut self, size: usize) -> Result<Option<QueryWindow>, String> {
        let mut w = match self.first.take() {
            Some(w) => Some(w),
            None => self.read(size)?,
        };
        if let (Some(w), Some(st), None, None) = (w.as_mut(), self.ids.as_mut(), self.reader.as_ref(), self.source.as_ref()) {
            // records passed in directly
            w.set_ids(st.parse(w.records())?);
        }
        Ok(w)
    }

    /// True if a caller's source ended its last window on a flush.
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

    /// Appends every remaining record to `w`.
    fn rest_into(&mut self, w: &mut QueryWindow) -> Result<(), String> {
        while let Some(more) = self.next(usize::MAX)? {
            w.append(more);
        }
        Ok(())
    }
}

/// A window with its records' stored masks. Only the default mode's first
/// window has them; later windows compute masks in their parts.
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

/// Reads windows on a separate thread, one ahead of the search. Sizes
/// double from `first` up to `want` so that the parts after the measured
/// ones can start early.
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
    // Decide whether the database stays resident and the loop order.
    let fit = bigdb::fit(tgt, run.threads);
    if timing::on() {
        eprintln!("{}", fit.report());
    }
    let mut env = RunEnv { r, run: &run, tgt, oids: &oids, scoring: &scoring, space: &run.space, lo: &run.lo,
                           chunk: run.chunk, overlap: run.overlap, opts, seed: None, fit };
    // Plan the first window (in default mode the measured parts run on it)
    // and decide how later windows are cut.
    let (win0, plan, later) = if per_query(r) {
        // Grow the first window until the lookup table choice, which BLAST
        // makes for the whole input, can no longer change.
        let t = std::time::Instant::now();
        let lo = &run.lo;
        let ws = o.word_size as usize;
        let masks = |w: &QueryWindow| -> Result<Vec<Vec<(u32, u32)>>, String> {
            run.map(w.records(), |x| query_layer::stored_masks(x, lo)).into_iter().collect()
        };
        let mut stored = masks(&w0)?;
        let rule = o.mb_template_length == 0;
        let mut eof = feed.at_end()?;
        // A worker process gets the choice from its parent.
        let given = feed.seed.take();
        // A caller's source that flushed may be waiting on this search, so
        // decide on what it has given so far.
        while given.is_none() && !eof && rule && !feed.flushed() && !seed_settled(w0.records(), &stored, lo, ws) {
            timing::add(2, t);
            let t0 = std::time::Instant::now();
            // A caller's source may report more input and then end.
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
        // Estimate total input relative to the first window, as a hint for
        // the part count.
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
        // A worker process's -warts-and-all partitions, read by the parent.
        records_lazy = Some(lazy.records);
        let plan = lazy.plan();
        (Win { w: QueryWindow::new(0, Vec::new()), stored: None }, plan, None)
    } else if let Some(lazy) = LazyParts::new(r, &run, &feed, matches!(output, Output::Drain(..)))? {
        // -warts-and-all on a plain file with drained output: P parts,
        // each reading its own records batch by batch.
        let t = std::time::Instant::now();
        let lazy = lazy.scan(r)?;
        timing::add(0, t);
        records_lazy = Some(lazy.records);
        // The parts read the file themselves; leave the reader thread nothing.
        feed = Feed::records(r, Vec::new());
        let plan = lazy.plan();
        (Win { w: QueryWindow::new(0, Vec::new()), stored: None }, plan, None)
    } else {
        // -warts-and-all: P parts over the whole file.
        feed.rest_into(&mut w0)?;
        let plan = warts_plan(r, &run, &w0)?;
        (Win { w: w0, stored: None }, plan, None)
    };
    let win0 = std::sync::Arc::new(win0);
    let want = std::sync::atomic::AtomicUsize::new(0);
    let records = std::thread::scope(|s| -> Result<usize, String> {
        // Locked so that whichever search thread runs out of parts takes
        // the next window.
        let caller_waits = feed.source.is_some();
        let windows = std::sync::Mutex::new(spawn_reader(s, feed, first_size, &want));
        let mut end = records_lazy.unwrap_or(win0.w.end());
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
                        // Output work is excluded from the part sizing
                        // measurement.
                        once.timed(|| sink(tgt, x))?;
                        timing::add(6, t);
                    }
                    Ok(())
                });
                let emit = |w: &QueryWindow, range: std::ops::Range<usize>, hits: Vec<QueryHits>| -> Result<(), String> {
                    let x = each(tgt, w, range, &hits)?;
                    // Free the hit lists before queueing.
                    drop(hits);
                    tx.send(x).map_err(|_| "the output writer stopped".to_string())
                };
                let searched = (|| -> Result<(), String> {
                    let out = OutOptions { unordered: true, spill: None };
                    let mut no_sink = |_: &Target, _: &QueryWindow, _, _| Err("drained output: no caller sink".into());
                    // -warts-and-all runs its P parts as one plan, and
                    // stretch-major runs a window's parts in one pass, so
                    // neither streams.
                    let streamed = !digests(obs) && prelim::chaos_seed().is_none() && !plan.warts
                        && env.fit.order != bigdb::Order::Stretch;
                    if !streamed {
                        // In order, one window at a time.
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
                    // Run the measured parts first, then every part of every
                    // window through one stream with no barrier between
                    // windows.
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
                        // Everything fit in the first window, so run its
                        // parts as one plan. Unlike the stream, a plan lets
                        // idle threads help inside the last parts.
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
                // Report the writer's error first; it explains why the
                // search stopped.
                written.and(searched)?;
            }
        }
        Ok(end)
    })?;
    Ok(records)
}

/// The next window's parts, `Later` if the reader is not done yet, or the end.
enum Next<W> {
    Parts(W, Vec<Part>),
    Later,
    End,
}

/// How windows after the first are cut: into parts of a measured size, or
/// into a fixed number of parts (BLAST_RS_PARTS). Later windows have no
/// masks yet, so sizes are in searched bases scaled by the first window's
/// masked ratio. The cut never changes the output.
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

/// Converts `size` unmasked bases to searched bases at the first window's
/// ratio.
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

/// Runs the first window's plan. In default mode that measures parts A and
/// B, then runs the rest at the measured size. Returns how later windows
/// are cut, or None if every record was in the first window, and sets the
/// reader's window size.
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

/// Runs the default mode's parts after the measured ones through one
/// stream: the rest of the first window, then each window's parts as the
/// reader delivers them. Parts run in query order on the caller and the
/// pool's helpers, and each sends its batches to `emit` from its own
/// thread. A window's records are freed after its last part. There is no
/// barrier between windows; the next window's parts are queued while fewer
/// than two per thread are waiting.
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
        // A caller's source may block on the caller, so only the calling
        // thread may wait on it, never a pool worker.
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

/// Runs and measures part A (the plan's one part) and part B (the next
/// cache-sized records) alone. Returns the rest of the window cut at the
/// resulting size, and that size, or None if nothing is left. If the whole
/// input has at most one cache-sized part per thread left after A, B is
/// skipped and the rest is cut at the cache size.
fn run_measured(b: &BatchEnv, first: &Plan, rest: &Rest, out: &OutOptions, obs: &mut impl Observer,
                sink: &mut BatchSink, drain: Option<&DrainEmit>) -> Result<Option<(Vec<Part>, usize)>, String> {
    // Read a cold database now so it is not charged to part A.
    sizing::touch(b.run, b.tgt, b.oids);
    let stored = b.stored.expect("the default mode's masks");
    let end = b.recs.end();
    let unmasked = |r: std::ops::Range<usize>| -> usize {
        r.filter(|&i| b.recs[i].range.is_some()).map(|i| query_layer::unmasked_len(&b.recs[i], &stored[i])).sum()
    };
    let um = |i: usize| query_layer::unmasked_len(&b.recs[i], &stored[i]);
    // Runs a plan alone and returns its CPU seconds minus one-time costs,
    // and the bytes of its hit lists.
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
    // With at most one cache-sized part per thread left, they all run at
    // once and need no measuring. Running B alone would idle threads.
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
        // The window ends with A, so cut the rest at the cache size.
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
    // Use the measured size, but make at least the axis rule's count of
    // parts. Remaining input is estimated from the file size when the file
    // is longer than the window.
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

/// Run-wide state shared by every batch, apart from the window.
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
    /// Run-wide lookup table choice in default mode. None lets each setup
    /// choose, as BLAST does.
    seed: Option<(LutType, usize)>,
    fit: bigdb::DbFit,
}

impl<'a> RunEnv<'a> {
    fn on<'b>(&'b self, win: &'b Win) -> BatchEnv<'b> {
        let RunEnv { r, run, tgt, oids, scoring, space, lo, chunk, overlap, opts, seed, fit } = *self;
        BatchEnv { r, run, tgt, oids, recs: &win.w, scoring, space, lo, chunk, overlap, opts, stored: win.stored.as_ref(),
                   seed, fit }
    }
}

impl BatchEnv<'_> {
    fn with_window<'b>(&'b self, win: &'b Win) -> BatchEnv<'b> {
        let BatchEnv { r, run, tgt, oids, scoring, space, lo, chunk, overlap, opts, seed, fit, .. } = *self;
        BatchEnv { r, run, tgt, oids, recs: &win.w, scoring, space, lo, chunk, overlap, opts, stored: win.stored.as_ref(),
                   seed, fit }
    }
}

/// State shared by every batch of a window.
struct BatchEnv<'a> {
    r: &'a Resolved,
    run: &'a Run<'a>,
    tgt: &'a Target,
    oids: &'a [usize],
    /// The window's records, indexed by record index.
    recs: &'a QueryWindow,
    scoring: &'a params::Scoring<'a>,
    space: &'a params::SearchSpace,
    lo: &'a LayerOptions,
    chunk: i64,
    overlap: i64,
    opts: RunOptions,
    /// Stored masks computed up front for the default mode's first window.
    /// None means each batch computes its own.
    stored: Option<&'a Stored>,
    seed: Option<(LutType, usize)>,
    fit: bigdb::DbFit,
}

/// One batch's results. `hits` is None under `prelim_only`. `extensions`
/// counts saved ungapped extensions for the batch-size chain and is 0 for
/// a split batch.
struct BatchOut {
    hits: Option<Vec<QueryHits>>,
    extensions: i32,
}

/// Searches the query batch `range`: masks, setups, prelim search and
/// traceback. `split` enables BLAST's query splitting.
fn search_batch(b: &BatchEnv, range: std::ops::Range<usize>, split: bool, obs: &mut impl Observer,
                dg: &mut (i64, i64)) -> Result<BatchOut, String> {
    let BatchEnv { r, run, tgt, oids, opts, seed, .. } = *b;
    let Some(p) = prep_batch(b, range, split)? else {
        return Ok(BatchOut { hits: Some(Vec::new()), extensions: 0 });
    };
    let mut saved_total = 0i64;
    // A split batch's chunk setups are independent and merged afterwards in
    // chunk order, so run them in parallel. Observers that record digests
    // need the setups in order.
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

/// A query batch ready to search.
struct Prep {
    /// Indices of the kept records.
    idx: Vec<usize>,
    plan: Option<Vec<query_layer::Chunk>>,
    ctxs: Vec<Vec<Option<(i32, i32)>>>,
    /// (chunk index, setup, parameters) per setup to search. Unsplit, this
    /// is the full setup alone. Split, it holds every chunk with at least
    /// one valid context; BLAST skips the others.
    jobs: Vec<(usize, QueryBatch, BatchParams)>,
    /// When split, the full setup and its parameters, used for the
    /// traceback and statistics.
    full: Option<(BatchParams, QueryBatch)>,
}

/// Builds masks and setups for `range`. Returns None if no record is kept.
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
    // Compute each record's masks once, in parallel. The full setup and
    // every chunk setup share them.
    let stored: Vec<Vec<(u32, u32)>> = match stored {
        Some(all) => idx.iter().map(|&i| all[i].clone()).collect(),
        None => run.map(&kept, |x| query_layer::stored_masks(x, lo)).into_iter().collect::<Result<_, _>>()?,
    };
    let full = query_layer::build_masked_in(&kept, &stored, lo, &mut run.keep.get())?;
    // A split batch gets the full setup for traceback and statistics, then
    // one setup per chunk, as in CBlastPrelimSearch::Run.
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

/// Merges a prepared batch's hit lists (`lists[k]` belongs to `p.jobs[k]`)
/// and runs the traceback.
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
// Parts framework

/// What runs inside a part. Every mode, task and API goes through
/// [`run_plan`] with one of these.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
enum Runner {
    /// One setup batch over the part's records. Used by the default mode,
    /// -perf-mode, and fixed BATCH_SIZE batches under -warts-and-all.
    /// `split` enables BLAST's query splitting.
    Batch { split: bool },
    /// BLAST's batch chain over the part, as if it were the whole query
    /// file (-warts-and-all).
    Chain,
    /// [`Runner::Chain`] over partition `j` of [`LazyParts`], reading its
    /// records from the query file batch by batch.
    Lazy { j: usize },
}

/// A contiguous run of records and its runner.
#[derive(Clone, Debug)]
struct Part {
    range: std::ops::Range<usize>,
    runner: Runner,
}

/// Parts in query order.
struct Plan {
    parts: Vec<Part>,
    /// Target part count (G in default mode, P under -warts-and-all).
    target: usize,
    warts: bool,
    /// When set, `parts` holds only the first part and the remaining
    /// records are cut after it has been measured.
    rest: Option<Rest>,
    /// Where [`Runner::Lazy`] parts read their records.
    lazy: Option<std::sync::Arc<LazyParts>>,
}

/// Inputs for cutting the records after the measured first part.
struct Rest {
    from: usize,
    /// Axis rule part count, used as a floor.
    axis: usize,
    max: i32,
    gapped: bool,
    /// Unmasked bases of the first part.
    first_q: usize,
    /// The window holds every record.
    eof: bool,
    /// Whole input size relative to the window: 1 at `eof`, estimated from
    /// the file size otherwise, infinite when unknown.
    scale: f64,
}

/// Plans the first window in default mode (and -perf-mode). Returns its
/// parts and how later windows are cut (None if `eof`, i.e. the window
/// holds every record). The cut never changes the output.
///
/// Decisions BLAST makes per batch are made independently of the parts. A
/// query BLAST would split gets a part of its own and is split the same
/// way ([`plan_parts`]). The lookup table type is BLAST's choice for the
/// whole input as one batch ([`run_seed_rule`]).
#[allow(clippy::too_many_arguments)]
fn default_plan(r: &Resolved, run: &Run, tgt: &Target, oids: &[usize], win: &Win, eof: bool, scale: f64,
                fit: &bigdb::DbFit) -> Result<(Plan, Option<Later>), String> {
    let o = &r.core;
    let recs = &win.w;
    let stored = win.stored.as_ref().expect("the first window's masks");
    let um = |i: usize| query_layer::unmasked_len(&recs[i], &stored[i]);
    let units = db_units(tgt, oids);
    // -part-rule load also counts the query load in unmasked bases.
    let free: usize = recs.range().filter(|&i| recs[i].range.is_some()).map(um).sum();
    let load = (r.part_rule == crate::cli::frontend::PartRule::Load).then_some(free);
    let g = part_count(units, run.threads, load);
    let batcher = Batcher::new(run.mega, run.db_total)?;
    // -perf-mode is the default mode without query splitting.
    let gapped = o.gapped_calculation && !r.perf_mode;
    let rule = r.part_rule == crate::cli::frontend::PartRule::Measure && std::env::var_os("BLAST_RS_PARTS").is_none();
    // If the database cannot stay in memory, measured parts would each read
    // it from storage, so skip measuring and cut at the cache size.
    let big = rule && (!fit.resident || fit.order == bigdb::Order::Stretch);
    let measure = rule && !big;
    // An input of at most two first parts becomes one part. Measuring would
    // split off a second part, and every part costs a full database scan.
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

/// Plans -warts-and-all: `r.query_parts` contiguous parts balanced by
/// bases, each run as a [`Runner::Chain`]. With BATCH_SIZE set every batch
/// boundary is known up front, so each fixed batch becomes its own part.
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

/// Lengths BLAST's batch reader adds up; 0 for records -query_loc drops.
fn batch_lens(recs: &[QueryRecord]) -> Vec<usize> {
    recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect()
}

/// Runs one part, passing each finished batch's hit lists to `emit` in
/// order.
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

type Emit<'e> = dyn FnMut(&QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String> + 'e;

/// -warts-and-all parts that read their records lazily. The query file is
/// scanned once, keeping a [`Checkpoint`] every [`LazyParts::EVERY`]
/// records. Each part then reads its own records from the checkpoint
/// before it, batch by batch, so only about one batch per part is in
/// memory. A record with `l` residues and `cum` residues before it is in
/// partition `min(p - 1, (2 cum + l) p / (2 total))`, the same rule as
/// [`crate::query::batch::query_parts`].
#[derive(Debug)]
struct LazyParts {
    path: String,
    loc: Option<crate::query::Range>,
    parse: bool,
    /// Use RMBlast's reader.
    rmblast: bool,
    p: usize,
    records: usize,
    total: u128,
    checks: Vec<Checkpoint>,
    /// A worker process's partitions; None means all.
    mine: Option<std::ops::Range<usize>>,
}

impl LazyParts {
    /// Records between checkpoints, the most a part has to skip.
    const EVERY: usize = 4096;

    /// Lazy parts for a -warts-and-all run, if they apply. That needs
    /// drained output, a query file that can be reopened at checkpoints,
    /// and no fixed BATCH_SIZE.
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

    /// Scans the file once. -parse_deflines ids are checked here, before
    /// any search.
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

    /// Partition of a record with `l` residues and `cum` residues before it.
    fn part_of(&self, cum: u128, l: usize) -> usize {
        let (p, tot) = (self.p as u128, self.total.max(1));
        ((2 * cum + l as u128) * p / (2 * tot)).min(p - 1) as usize
    }

    /// The checkpoint partition `j` starts reading from: the last one with
    /// every earlier record in an earlier partition (`cum p < total j`).
    fn check(&self, j: usize) -> &Checkpoint {
        let (p, tot) = (self.p as u128, self.total.max(1));
        let k = self.checks.partition_point(|c| c.cum * p < tot * j as u128);
        &self.checks[k.saturating_sub(1)]
    }

    /// One part per partition.
    fn plan(self) -> Plan {
        let p = if self.checks.is_empty() { 0 } else { self.p };
        let parts = self.mine.clone().unwrap_or(0..p).filter(|&j| j < p).map(|j| {
            let at = self.check(j).index;
            Part { range: at..at, runner: Runner::Lazy { j } }
        }).collect();
        Plan { parts, target: self.p, warts: true, rest: None, lazy: Some(std::sync::Arc::new(self)) }
    }
}

/// [`warts_chain`] over partition `j` of `lz`, reading records from the
/// query file as needed. Each batch is its own window.
fn warts_lazy(b: &BatchEnv, lz: &LazyParts, j: usize, obs: &mut impl Observer, dg: &mut (i64, i64), emit: &mut Emit)
              -> Result<(), String> {
    let c = lz.check(j);
    let mut rd = QueryReader::open_at(&lz.path, c, lz.rmblast, lz.loc)?;
    let mut ids = lz.parse.then(|| crate::output::tabular::IdState::resume(c.anon));
    let mut cum = c.cum;
    // Next record of the partition, or None at its end.
    let pull = |rd: &mut QueryReader, cum: &mut u128| -> Result<Option<QueryRecord>, String> {
        let Some(rec) = rd.next_record()? else { return Ok(None) };
        let l = rec.residues.len();
        if lz.part_of(*cum, l) != j {
            return Ok(None);
        }
        *cum += l as u128;
        Ok(Some(rec))
    };
    // Skip the records before the partition.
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
                    // Keep numbering records that have no id.
                    st.parse(std::slice::from_ref(&rec))?;
                }
            }
        }
    };
    let blen = |x: &QueryRecord| if x.range.is_some() { x.residues.len() } else { 0 };
    let mut batcher = Batcher::new(b.run.mega, b.run.db_total)?;
    let mut size = batcher.first();
    while peek.is_some() {
        // Same rule as take_batch: add records while under the batch size.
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

/// BLAST's batch chain over records `part`, searched as stock BLAST would
/// search a query file holding just those records.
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

/// Runs a plan's parts in parallel, caller first, and commits them to the
/// sink in query order. Parts the caller runs stream their batches
/// straight to the sink. A helper's part holds its hit lists until commit,
/// in memory or in a spill file past `out.spill`'s size. With
/// `out.unordered`, helper parts are committed as soon as the caller can
/// take them. Digest observers need setups in order, so then the parts run
/// one after another on the caller.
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
    // How far helpers may run ahead of the commit. With spilling, finished
    // parts can wait on disk, so a slow head part never idles the helpers.
    // Without it, 4T parts are held in memory.
    let window = if out.spill.is_some() { parts.len().max(1) } else { 4 * b.run.threads };
    let diag = timing::on().then(|| timing::PartDiag::new(parts.len()));
    if diag.is_some() {
        let db_bases: usize = b.oids.iter().map(|&x| tgt.plan_len(x)).sum();
        eprintln!("timing parts G {} parts {} split {} threads {} window {} db_bases {} min_unit {} warts {}",
                  plan.target, parts.len(), parts.iter().filter(|p| p.runner == Runner::Batch { split: true } && !plan.warts).count(),
                  b.run.threads, window, db_bases, prelim::MIN_UNIT_BASES, u8::from(plan.warts));
    }
    enum Held {
        /// Batches and their estimated bytes.
        Mem(spill::Batches, usize),
        Disk(spill::SpillFile),
    }
    let spilled = (std::sync::atomic::AtomicU64::new(0), std::sync::atomic::AtomicU64::new(0));
    // Finished parts in memory are capped at 4T times the per-part
    // threshold; past that a part spills.
    let held_mem = std::sync::atomic::AtomicUsize::new(0);
    let budget = out.spill.as_ref().map_or(usize::MAX, |sp| 4 * b.run.threads * sp.bytes.max(1));
    let one = |k: usize| -> Result<Held, String> {
        let go = || {
            let (mut held, mut size, mut file): (spill::Batches, usize, Option<spill::SpillFile>) = (Vec::new(), 0, None);
            // Lazy parts are drained and never held.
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

/// Whether a plan runs stretch-major. That requires the stretch order, a
/// database target, more than one part, and every part a single batch. A
/// warts batch chain cannot be used because each batch size depends on
/// the previous batch's full pass. Digest observers and the chaos schedule
/// also need setup order.
fn stretched(b: &BatchEnv, plan: &Plan, obs: &impl Observer) -> bool {
    b.fit.order == bigdb::Order::Stretch
        && matches!(b.tgt, Target::Db(_))
        && plan.parts.len() > 1
        && plan.parts.iter().all(|p| matches!(p.runner, Runner::Batch { .. }))
        && !digests(obs)
        && prelim::chaos_seed().is_none()
}

/// Runs the plan's parts stretch-major. All setups are built up front,
/// then the database is walked stretch by stretch ([`prelim::scan_stretched`])
/// while [`bigdb::Pages`] reads ahead and releases finished stretches.
/// Finally each part is merged, traced back and emitted in query order.
/// Each setup commits subjects in the same order as a query-major run, so
/// the hit lists are the same.
///
/// Memory holds every setup of the plan at once, the word finders, the
/// pages of up to [`bigdb::DbFit::in_flight`] plus one stretches, and every
/// part's hits until the last traceback.
fn run_plan_stretched(b: &BatchEnv, plan: &Plan,
                      emit: &mut dyn FnMut(&QueryWindow, std::ops::Range<usize>, Vec<QueryHits>) -> Result<(), String>)
                      -> Result<(), String> {
    let BatchEnv { r, run, tgt, oids, opts, seed, .. } = *b;
    let parts = &plan.parts;
    // Build every part's masks and setups in parallel.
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
    // Tables first; the search states borrow them.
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
    // A stretch's first claim starts reading the next one, and its last
    // commit releases it.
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
        // core use: process CPU over threads x wall
        let cpu = cpu_pass.zip(sizing::cpu_secs()).map_or(0.0, |(a, b)| b - a);
        eprintln!("timing stretch pass {:.3} s cpu {:.3} s use {:.3}", wall, cpu, cpu / (run.threads.max(1) as f64 * wall.max(1e-9)));
    }
    // Finish the states before recycling the tables they borrow.
    let mut lists: Vec<Vec<(Option<Vec<Vec<List<PHsp>>>>, i64)>> = (0..parts.len()).map(|_| Vec::new()).collect();
    for ((st, saved), j) in done.into_iter().zip(&jobs) {
        lists[j.0].push((st.finish(job(j).1.records.len(), opts), saved));
    }
    for t in tables {
        t.recycle(run);
    }
    if timing::on() {
        // Prelim lists held into the traceback, current RSS, and the peak
        // so far. Compared with the final peak this shows whether the peak
        // came in the pass or in the traceback.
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
    // Merge and trace back the parts in parallel, then emit in order.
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

/// (first record, records, bases, unmasked bases, split) per part, for the
/// timing report.
fn part_sizes(b: &BatchEnv, plan: &Plan) -> Vec<(usize, usize, usize, usize, bool)> {
    let recs = b.recs;
    plan.parts
        .iter()
        .map(|p| {
            let rg = p.range.clone();
            let bases = rg.clone().map(|i| recs[i].len()).sum();
            // unmasked bases, where the masks are known up front
            let um = match b.stored {
                Some(st) => rg.clone().map(|i| query_layer::unmasked_len(&recs[i], &st[i])).sum(),
                None => bases,
            };
            (rg.start, rg.len(), bases, um, p.runner == Runner::Batch { split: true } && !plan.warts)
        })
        .collect()
}

/// [`run_plan`] with drained output. Every part sends each batch to `emit`
/// from its own thread as soon as it is done, so nothing is held and
/// helpers can run arbitrarily far ahead of the caller.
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

/// Part count by the axis rule: enough parts, together with the database's
/// subject units, to give the scheduler 4 items per thread. This is 1 when
/// the database alone has enough units, which avoids rescans.
/// BLAST_RS_PARTS sets the count; output does not depend on it.
///
/// With `-part-rule load`, `load` is the run's unmasked query bases and the
/// count is raised to fill parts of [`part_min_bases`] each, up to 4T.
/// That lets an expensive stretch of queries spread over threads by query
/// as well as by subject, while each part keeps enough query work to pay
/// for its setup and database scan.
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

/// Number of units the database can be cut into at the smallest unit size.
/// Long subjects count one per chunk; short ones are grouped.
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

/// Smallest part under -part-rule load: 256 kb of unmasked query, or
/// BLAST_RS_PART_MIN_BASES.
fn part_min_bases() -> usize {
    std::env::var("BLAST_RS_PART_MIN_BASES").ok().and_then(|v| v.parse::<usize>().ok()).unwrap_or(256 << 10).max(1)
}

/// Cuts the default mode's parts as `(records, split)`. A query that BLAST
/// would split when searched alone becomes its own split part, so its
/// chunks match stock BLAST. The records in between are cut into
/// contiguous parts balanced by unmasked bases, each at most `max`
/// searched bases or one record.
#[allow(clippy::too_many_arguments)]
fn plan_parts(recs: &QueryWindow, unmasked: &dyn Fn(usize) -> usize, from: usize, max: i32, chunk: i64,
              overlap: i64, gapped: bool, size: Size) -> Result<Vec<(std::ops::Range<usize>, bool)>, String> {
    let end = recs.end();
    // queries BLAST would split when searched alone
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

/// How [`plan_parts`] sizes the parts between forced ones: a total count,
/// or unmasked bases per part.
#[derive(Clone, Copy, Debug)]
enum Size {
    Count(usize),
    Bases(usize),
}

/// The default mode's lookup table choice: what BLAST would choose for the
/// whole input as one batch, so it never depends on the parts. From 32767
/// estimated entries the estimate alone decides and SmallNa is excluded.
/// Smaller inputs are built whole and the table is chosen as BLAST does,
/// including the SmallNa overflow fallback.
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

/// Whether [`run_seed_rule`] on `recs` already gives the result for any
/// longer input. The choice only grows with the estimate, so it is settled
/// once the estimate passes 32767 and the word size's last threshold.
fn seed_settled(recs: &[QueryRecord], stored: &[Vec<(u32, u32)>], lo: &LayerOptions, ws: usize) -> bool {
    let approx: usize = recs
        .iter()
        .zip(stored)
        .filter(|(x, _)| x.range.is_some())
        .map(|(x, m)| query_layer::query_estimate(x, m, lo).0)
        .sum();
    approx >= 32767 && crate::seed::choose_lookup(ws, approx, 0) == crate::seed::choose_lookup(ws, usize::MAX >> 8, 0)
}

/// Whether queries are searched as if alone. True except under
/// -warts-and-all without -perf-mode.
pub(crate) fn per_query(r: &Resolved) -> bool {
    !r.warts_and_all || r.perf_mode
}
