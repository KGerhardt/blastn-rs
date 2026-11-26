//! One rmblastn call as RepeatMasker makes it, in process: its argument
//! vector and query FASTA in, its standard output (tabular rows) out,
//! byte-identical to RMBlast's `rmblastn`. Callers that run many searches
//! (MaskerAide, a separate tool) call it directly and keep opened
//! libraries in a [`Libraries`] cache.
//!
//! The search is the one engine (`blastn::engine`, task rmblastn) with
//! BLAST's front end: rmblastn's options, verdicts and exit codes.

use crate::{engine::Target, cli::frontend::Resolved};
pub use super::hits::{Dec2, RmAlignment, RmHit, RmHits, RmQuery, RmSubject};
pub use crate::query::window::{Query, QueryRef};
pub use crate::output::tabular::{Col, parse_columns};
use super::hits::HitsBuilder;
use std::{
    collections::HashMap,
    path::Path,
    sync::{Arc, Mutex},
};

/// What `rmblastn -version` prints: RepeatMasker reads the version after
/// "rmblastn:" and needs 2.13 or later for tabular output.
pub fn version() -> String {
    format!("rmblastn: 2.17.1+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"))
}

/// Opened libraries, shared by every call (and thread) that opens the same
/// target: the same `-db` path with the same database filters (`-gilist`,
/// `-seqidlist`, taxonomy lists, `-db_soft_mask`/`-db_hard_mask`, and
/// `-warts-and-all`, which changes how filters apply). A database or list
/// file rebuilt at the same path (size or modification time changed) is
/// opened again, and the entries for its old version are dropped.
#[derive(Default)]
pub struct Libraries {
    targets: Mutex<HashMap<TargetKey, Arc<Target>>>,
}

/// What `Target::open` builds a database target from.
#[derive(Clone, PartialEq, Eq, Hash)]
struct TargetKey {
    db: String,
    stamp: Option<Stamp>,
    /// the filter options as resolved, and the stamps of the files they name
    filters: String,
}

type Stamp = (u64, std::time::SystemTime);

fn file_stamp(path: &Path) -> Option<Stamp> {
    std::fs::metadata(path).ok().and_then(|m| Some((m.len(), m.modified().ok()?)))
}

fn stamp(prefix: &Path) -> Option<Stamp> {
    let mut nsq = prefix.as_os_str().to_owned();
    nsq.push(".nsq");
    file_stamp(Path::new(&nsq))
}

impl TargetKey {
    fn new(r: &Resolved, db: &str) -> Self {
        let mut files: Vec<Option<Stamp>> = Vec::new();
        if let Some(l) = &r.id_list {
            files.push(file_stamp(Path::new(&l.path)));
        }
        if let Some(crate::cli::frontend::TaxArg { ids: crate::cli::frontend::TaxIds::File(p), .. }) = &r.tax {
            files.push(file_stamp(Path::new(p)));
        }
        let filters = format!("{:?}", (&r.id_list, &r.tax, &r.db_mask, r.warts_and_all, files));
        TargetKey { db: db.to_string(), stamp: stamp(Path::new(db)), filters }
    }
}

impl Libraries {
    /// The engine's target for this call's `-db`, opened on first use.
    pub(crate) fn target(&self, r: &Resolved) -> Result<Arc<Target>, String> {
        let name = match &r.target {
            crate::cli::frontend::Target::Db(n) => n.clone(),
            _ => return Err("-db is required".into()),
        };
        let key = TargetKey::new(r, &name);
        if let Some(t) = self.targets.lock().unwrap().get(&key) {
            return Ok(t.clone());
        }
        let t = Arc::new(Target::open(r)?);
        let mut m = self.targets.lock().unwrap();
        // a rebuilt database: its old version's entries go
        m.retain(|k, _| k.db != key.db || k.stamp == key.stamp);
        Ok(m.entry(key).or_insert(t).clone())
    }
}

/// The value of option `name` ("-name value" or "-name=value").
fn opt<'a>(args: &'a [String], name: &str) -> Option<&'a str> {
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == name {
            return it.next().map(|s| s.as_str());
        }
        if let Some(v) = a.strip_prefix(name).and_then(|r| r.strip_prefix('=')) {
            return Some(v);
        }
    }
    None
}

/// The call's output file (`-out`), if any; else its rows go to stdout.
pub fn out_path(args: &[String]) -> Option<&str> {
    opt(args, "-out")
}

/// The call's query: `Some(path)` for `-query <file>`, `None` for
/// standard input (`-query -` or no `-query`).
pub fn query_path(args: &[String]) -> Option<&str> {
    opt(args, "-query").filter(|&p| p != "-")
}

/// One call: `args` as rmblastn gets them (without the program name), the
/// matrix directory (`$BLASTMAT`), and the query FASTA text. Returns the
/// tabular rows, or the error rmblastn would exit on.
///
/// With `-num_threads N` (> 1) the search uses up to N threads: the calling
/// thread and helpers from the process's pool of N workers.
pub fn call(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<Vec<u8>, String> {
    call_with(args, matrix_dir, query, libs, None, Text)
}

/// [`call`] with helpers from the caller's `pool` instead (re-exported as
/// `blast_rs::rayon`): up to `-num_threads` threads, the calling thread
/// included, and never more helpers than the pool has idle workers to
/// spare. Helper jobs that no idle worker picks up never run: the call
/// then costs its one-thread time on the calling thread, so many calls
/// can share one pool (each with `-num_threads` up to the pool size)
/// without oversubscribing it. Output is the same as [`call`]'s.
pub fn call_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, pool: &rayon::ThreadPool)
               -> Result<Vec<u8>, String> {
    call_with(args, matrix_dir, query, libs, Some(pool), Text)
}

/// [`call`] returning the rows as typed hits ([`RmHits`]) instead of text:
/// the same search, option verdicts and errors; every value is the one
/// the row prints ([`RmHits::write_tabular`] prints `call`'s bytes). The
/// alignments are kept when `-outfmt` lists `qseq`, `sseq` or `btop`.
/// `-out` is refused (the hits are returned) and so is an `-outfmt` other
/// than 6.
pub fn call_hits(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<RmHits, String> {
    call_with(args, matrix_dir, query, libs, None, Hits)
}

/// [`call_hits`] with helpers from the caller's `pool`, as [`call_in`].
pub fn call_hits_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, pool: &rayon::ThreadPool)
                    -> Result<RmHits, String> {
    call_with(args, matrix_dir, query, libs, Some(pool), Hits)
}

/// One call of [`call_many`]: what [`call`] takes.
#[derive(Clone, Copy)]
pub struct Call<'a> {
    pub args: &'a [String],
    pub matrix_dir: &'a Path,
    pub query: &'a [u8],
}

/// Many calls on one pool, results in the order given. Each worker of
/// `pool` takes the next call not yet started and runs it with
/// [`call_in`]; only when no call is left to start do idle workers help
/// inside the calls still running (each up to its `-num_threads`). So new
/// calls come first (one thread per call, no speculation) and the tail of
/// a few long calls is spread over the idle workers. Calls start longest
/// first by an input-size estimate (query length times the library's
/// `.nsq` size), which keeps that tail short. Output is the same as
/// running the calls one by one.
pub fn call_many(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool) -> Vec<Result<Vec<u8>, String>> {
    many(calls, libs, pool, Text)
}

/// [`call_many`] returning typed hits ([`call_hits`]).
pub fn call_hits_many(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool) -> Vec<Result<RmHits, String>> {
    many(calls, libs, pool, Hits)
}

fn many<S: Sink>(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool, sink: S) -> Vec<Result<S::Out, String>> {
    let out: Vec<Mutex<Option<Result<S::Out, String>>>> = calls.iter().map(|_| Mutex::new(None)).collect();
    each(calls, libs, pool, sink, |i, r| *out[i].lock().unwrap_or_else(|e| e.into_inner()) = Some(r));
    out.into_iter()
        .map(|m| m.into_inner().unwrap_or_else(|e| e.into_inner()).unwrap_or_else(|| Err("call not run".into())))
        .collect()
}

/// [`call_many`] streaming: `done(i, result)` gets call `i`'s output as soon
/// as that call finishes, on the worker that ran it, in completion order
/// (not call order), so a caller can write or consume each output and
/// nothing accumulates. Scheduling as in [`call_many`].
pub fn call_each(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool,
                 done: impl Fn(usize, Result<Vec<u8>, String>) + Sync) {
    each(calls, libs, pool, Text, done)
}

/// [`call_each`] returning typed hits ([`call_hits`]).
pub fn call_hits_each(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool,
                      done: impl Fn(usize, Result<RmHits, String>) + Sync) {
    each(calls, libs, pool, Hits, done)
}

fn each<S: Sink>(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool, sink: S,
                 done: impl Fn(usize, Result<S::Out, String>) + Sync) {
    use std::sync::atomic::{AtomicUsize, Ordering::Relaxed};
    let size = |c: &Call| {
        let db = opt(c.args, "-db").map_or(0, |d| {
            let mut nsq = std::ffi::OsString::from(d.trim());
            nsq.push(".nsq");
            std::fs::metadata(nsq).map_or(0, |m| m.len())
        });
        c.query.len() as u128 * db.max(1) as u128
    };
    let mut order: Vec<usize> = (0..calls.len()).collect();
    order.sort_by_cached_key(|&i| std::cmp::Reverse(size(&calls[i])));
    let next = AtomicUsize::new(0);
    let work = || loop {
        let Some(&i) = order.get(next.fetch_add(1, Relaxed)) else { break };
        let c = &calls[i];
        let r = call_with(c.args, c.matrix_dir, c.query, libs, Some(pool), sink).map(S::shrink);
        done(i, r);
    };
    pool.in_place_scope(|s| {
        for _ in 0..pool.current_num_threads().min(calls.len()) {
            s.spawn(|_| work());
        }
    });
}

/// What a call returns: tabular text, or typed hits.
trait Sink: Copy + Sync {
    type Out: Send;
    /// typed hits (else text)
    const HITS: bool;
    fn finish(text: Vec<u8>, hits: RmHits) -> Self::Out;
    fn shrink(o: Self::Out) -> Self::Out;
}

#[derive(Clone, Copy)]
struct Text;
#[derive(Clone, Copy)]
struct Hits;

impl Sink for Text {
    type Out = Vec<u8>;
    const HITS: bool = false;
    fn finish(text: Vec<u8>, _: RmHits) -> Vec<u8> {
        text
    }
    fn shrink(mut v: Vec<u8>) -> Vec<u8> {
        v.shrink_to_fit();
        v
    }
}

impl Sink for Hits {
    type Out = RmHits;
    const HITS: bool = true;
    fn finish(_: Vec<u8>, hits: RmHits) -> RmHits {
        hits
    }
    fn shrink(mut h: RmHits) -> RmHits {
        h.hits.shrink_to_fit();
        h
    }
}

/// One call writing a result database (`-outfmt "parquet|arrow|sqlite
/// [columns]"`, or an `-out` with a database extension;
/// [`crate::output::store`]) instead of returning rows: `args` as the
/// command line gave them (recorded in the file), the search as [`call`]'s.
#[cfg(feature = "store")]
pub fn call_store(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<(), String> {
    use crate::{engine, cli::frontend, query::layer as query_layer, output::store, seq::pool::Threads};
    let (argv, spec) = store::from_argv(args)?;
    let spec = spec.ok_or("call_store needs -outfmt parquet|arrow|sqlite or a database -out")?;
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, &argv).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    let recs = query_layer::read_bytes_rmblast(query, r.query_loc);
    let db_arg = match &r.target {
        frontend::Target::Db(n) => n.trim().to_string(),
        frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    };
    let th = Threads::process(r.threads)?;
    let meta = store::run_metadata("rmblastn", &r, args, &db_arg, &spec.columns);
    let mut sw = store::StoreWriter::new(&r, &spec, meta)?.with_threads(th.clone());
    engine::run_on_in(&r, recs, &tgt, engine::RunOptions::default(), th, &mut (), &mut |t, recs, range, qh| {
        sw.batch(t, recs, range, &qh)
    })?;
    sw.finish()
}

/// One call keeping its result database `kept` (Parquet; with the
/// queries table under `-outfmt 7`), as the rmblastn binary's text output
/// does (docs/plans/output_spill.md): with `stream`, the text rows also go
/// to `stream` as the search commits them (query order); without, the
/// caller renders the text from `kept` afterwards ([`crate::results::view`]
/// with [`crate::cli::frontend::OutFmt::spec`]). `args`: the call's
/// command line (its `-out` is not opened here).
#[cfg(feature = "store")]
pub fn call_kept(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, kept: &str,
                 mut stream: Option<&mut dyn std::io::Write>) -> Result<(), String> {
    use crate::{engine, cli::frontend, query::layer as query_layer, output::{store, tabular}, seq::pool::Threads};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    let recs = query_layer::read_bytes_rmblast(query, r.query_loc);
    let db_arg = match &r.target {
        frontend::Target::Db(n) => n.trim().to_string(),
        frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    };
    let th = Threads::process(r.threads)?;
    let spec = store::StoreSpec { format: store::Format::Parquet, path: kept.to_string(),
                                  columns: r.outfmt.columns.clone(), queries: r.outfmt.kind == 7 };
    let meta = store::run_metadata("rmblastn", &r, args, &db_arg, &spec.columns);
    let mut sw = store::StoreWriter::new(&r, &spec, meta).map_err(|e| format!("{kept}: {e}"))?.with_threads(th.clone());
    let io = |e: std::io::Error| format!("cannot write output: {e}");
    let mut tw = stream.is_some().then(|| tabular::TabularWriter::new(&r, &db_arg).with_threads(th.clone()));
    let mut buf = Vec::new();
    if let (Some(tw), Some(w)) = (tw.as_ref(), stream.as_mut()) {
        tw.start(&mut buf);
        w.write_all(&buf).map_err(io)?;
    }
    engine::run_on_in(&r, recs, &tgt, engine::RunOptions::default(), th, &mut (), &mut |t, recs, range, qh| {
        if let (Some(tw), Some(w)) = (tw.as_mut(), stream.as_mut()) {
            buf.clear();
            tw.batch(&mut buf, t, recs, range.clone(), &qh)?;
            w.write_all(&buf).and_then(|_| w.flush()).map_err(io)?;
        }
        sw.batch(t, recs, range, &qh)
    })?;
    if let (Some(tw), Some(w)) = (tw.as_ref(), stream.as_mut()) {
        buf.clear();
        tw.finish(&mut buf);
        w.write_all(&buf).and_then(|_| w.flush()).map_err(io)?;
    }
    sw.finish()
}

/// [`call_store`] reading the query from `-query`'s file in windows as the
/// search goes (the rmblastn binary; RMBlast's reader), rows built on the
/// search threads and written in completion order (the file's order index
/// puts them back in query order).
#[cfg(feature = "store")]
pub fn call_store_file(args: &[String], matrix_dir: &Path, libs: &Libraries) -> Result<(), String> {
    use crate::{cli::frontend, output::store};
    let (argv, spec) = store::from_argv(args)?;
    let spec = spec.ok_or("call_store_file needs -outfmt parquet|arrow|sqlite or a database -out")?;
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, &argv).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    let db_arg = db_arg(&r);
    let meta = store::run_metadata("rmblastn", &r, args, &db_arg, &spec.columns);
    let sw = store::StoreWriter::new(&r, &spec, meta)?;
    store::drain::search(&r, Some(&tgt), sw, &spec)
}

/// [`call_kept`] without `stream`, reading the query from `-query`'s file
/// in windows as the search goes (the rmblastn binary's text output: the
/// caller renders the text from `kept`).
#[cfg(feature = "store")]
pub fn call_kept_file(args: &[String], matrix_dir: &Path, libs: &Libraries, kept: &str) -> Result<(), String> {
    use crate::{cli::frontend, output::store};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    let db_arg = db_arg(&r);
    let spec = store::StoreSpec { format: store::Format::Parquet, path: kept.to_string(),
                                  columns: r.outfmt.columns.clone(), queries: r.outfmt.kind == 7 };
    let meta = store::run_metadata("rmblastn", &r, args, &db_arg, &spec.columns);
    let sw = store::StoreWriter::new(&r, &spec, meta).map_err(|e| format!("{kept}: {e}"))?;
    store::drain::search(&r, Some(&tgt), sw, &spec)
}

/// [`call_kept`] with `stream`, reading the query from `-query`'s file in
/// windows (searched a window at a time, the text rows streamed and the
/// rows written in query order).
#[cfg(feature = "store")]
pub fn call_kept_file_stream(args: &[String], matrix_dir: &Path, libs: &Libraries, kept: &str,
                             stream: &mut dyn std::io::Write) -> Result<(), String> {
    use crate::{engine, cli::frontend, output::{store, tabular}, seq::pool::Threads};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    let db_arg = db_arg(&r);
    let th = Threads::process(r.threads)?;
    let spec = store::StoreSpec { format: store::Format::Parquet, path: kept.to_string(),
                                  columns: r.outfmt.columns.clone(), queries: r.outfmt.kind == 7 };
    let meta = store::run_metadata("rmblastn", &r, args, &db_arg, &spec.columns);
    let mut sw = store::StoreWriter::new(&r, &spec, meta).map_err(|e| format!("{kept}: {e}"))?.with_threads(th.clone());
    let io = |e: std::io::Error| format!("cannot write output: {e}");
    let mut tw = tabular::TabularWriter::new(&r, &db_arg).with_threads(th.clone());
    let mut buf = Vec::new();
    tw.start(&mut buf);
    stream.write_all(&buf).map_err(io)?;
    engine::run_file_in_out(&r, &tgt, engine::RunOptions::default(), &engine::OutOptions::default(), th, &mut (),
                            &mut |t, recs, range, qh| {
        buf.clear();
        tw.batch(&mut buf, t, recs, range.clone(), &qh)?;
        stream.write_all(&buf).and_then(|_| stream.flush()).map_err(io)?;
        sw.batch(t, recs, range, &qh)
    })?;
    buf.clear();
    tw.finish(&mut buf);
    stream.write_all(&buf).and_then(|_| stream.flush()).map_err(io)?;
    sw.finish()
}

/// One search over a library caller's records (docs/plans/library_api.md
/// S4), in the default mode's streamed windows: `queries` are borrowed
/// ([`QueryRef`]: a defline and residues in the caller's memory, read with
/// RMBlast's rules; or [`Query::Owned`], handed over) and pulled a window at
/// a time as the search goes; the iterator may block until the caller has
/// the next record, and [`Query::Flush`] cuts the window in progress (a
/// caller that feeds the search as its own work allows). Nothing of the
/// caller's data is copied beyond the windows in flight.
///
/// - `hits(first, n, h)` gets the typed hits ([`call_hits`]'s) of the next
///   `n` records in the order given, starting at record `first` (0-based),
///   complete and in order: finished batches are held until every earlier
///   record's are in, while the search threads move on. It runs on the
///   writer thread; `h.queries` lists those records (less any `-query_loc`
///   leaves empty), every row in BLAST's order.
/// - `kept`: the result database (Parquet), built on the search threads,
///   as the rmblastn program keeps it ([`call_kept_file`]).
/// - `pool`: helpers from the caller's pool, as [`call_in`]; else the
///   process's.
///
/// `args` as [`call_hits`] takes them (`-query` ignored, `-out` refused,
/// `-outfmt 6`). Returns the number of records.
#[cfg(feature = "store")]
pub fn search<'a>(args: &[String], matrix_dir: &Path, libs: &Libraries, pool: Option<&rayon::ThreadPool>,
                  queries: impl Iterator<Item = impl Into<Query<'a>>> + Send + 'a, kept: &str,
                  mut hits: impl FnMut(usize, usize, RmHits) -> Result<(), String> + Send)
                  -> Result<usize, String> {
    use crate::{cli::frontend, engine, output::{store, tabular}, seq::pool::Threads};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    if out_path(args).is_some() {
        return Err("search returns its hits: -out is not accepted".into());
    }
    if r.outfmt.kind != 6 {
        return Err(format!("search needs -outfmt 6, not {}", r.outfmt.kind));
    }
    let r = r;
    let cols = tabular::parse_columns(&r.outfmt.columns);
    let keep = cols.iter().any(|c| matches!(c, tabular::Col::Qseq | tabular::Col::Sseq | tabular::Col::Btop));
    let tgt = libs.target(&r)?;
    let db_arg = db_arg(&r);
    let th = match pool {
        Some(p) => Threads::in_pool(p, r.threads),
        None => Threads::process(r.threads)?,
    };
    let spec = store::StoreSpec { format: store::Format::Parquet, path: kept.to_string(), columns: r.outfmt.columns.clone(),
                                  queries: false };
    let meta = store::run_metadata("rmblastn", &r, args, &db_arg, &spec.columns);
    let mut sw = store::StoreWriter::new(&r, &spec, meta).map_err(|e| format!("{kept}: {e}"))?;
    let builders = store::drain::Builders::new(&sw, r.threads)?;
    // a batch's typed hits, on its search thread (one thread: the batch is
    // already one of many running at once)
    let one = Threads::process(1)?;
    let each = |t: &engine::Target, w: &crate::query::window::QueryWindow, range: std::ops::Range<usize>,
                qh: &[engine::QueryHits]| -> Result<(store::writer::StoreBatch, usize, usize, RmHits), String> {
        let rows = builders.build(t, w, range.clone(), qh)?;
        let mut b = HitsBuilder::new(keep);
        tabular::TabularWriter::new(&r, &db_arg).with_threads(one.clone()).hits_batch(&mut b, t, w, range.clone(), qh)?;
        Ok((rows, range.start, range.len(), b.out))
    };
    // finished batches waiting for an earlier one, by first record
    let mut held: std::collections::BTreeMap<usize, (usize, RmHits)> = Default::default();
    let mut next = 0usize;
    let mut sink = |t: &engine::Target, (rows, first, n, h): (store::writer::StoreBatch, usize, usize, RmHits)|
                   -> Result<(), String> {
        sw.append(t, rows)?;
        held.insert(first, (n, h));
        while let Some((n, h)) = held.remove(&next) {
            hits(next, n, h)?;
            next += n;
        }
        Ok(())
    };
    let records = engine::run_source_drained(&r, &tgt, th, engine::RunOptions::default(), Box::new(queries.map(Into::into)), &mut (),
                                             &each, &mut sink, 2 * r.threads.max(1))?;
    // every record's batch is in: nothing may be left held
    if let Some((&first, _)) = held.iter().next() {
        return Err(format!("search: records {next}..{first} never came back"));
    }
    sw.finish()?;
    Ok(records)
}

/// `-db`'s text in the output (`# Database:`, the store's metadata).
fn db_arg(r: &Resolved) -> String {
    match &r.target {
        crate::cli::frontend::Target::Db(n) => n.trim().to_string(),
        crate::cli::frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    }
}

/// A `-procs` worker process of the rmblastn program
/// ([`crate::engine::procs`]): `r` as the program resolved it.
#[cfg(feature = "store")]
pub fn procs_worker(mut r: Resolved, matrix_dir: &Path, libs: &Libraries) -> Result<(), String> {
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    crate::output::store::drain::worker(r, Some(&tgt))
}

/// [`call_hits`] for a library session ([`crate::output::store::session`]):
/// the hits, and the call's rows for the session's store, which the caller
/// appends ([`Session::append`](crate::output::store::session::Session::append))
/// when and in the order it chooses (MaskerAide: at its ordered emitter).
/// The session's columns are the first call's `-outfmt` list; a call with
/// another list is refused.
#[cfg(feature = "store")]
pub fn call_hits_rows(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries,
                      session: &crate::output::store::session::Session)
                      -> Result<(RmHits, crate::output::store::session::CallRows), String> {
    let (h, rows) = call_rows(args, matrix_dir, query, libs, None, Hits, Some(session))?;
    Ok((h, rows.expect("rows for a session")))
}

/// [`call_hits_rows`] with helpers from the caller's `pool`, as [`call_in`].
#[cfg(feature = "store")]
pub fn call_hits_rows_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, pool: &rayon::ThreadPool,
                         session: &crate::output::store::session::Session)
                         -> Result<(RmHits, crate::output::store::session::CallRows), String> {
    let (h, rows) = call_rows(args, matrix_dir, query, libs, Some(pool), Hits, Some(session))?;
    Ok((h, rows.expect("rows for a session")))
}

fn call_with<S: Sink>(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries,
                      pool: Option<&rayon::ThreadPool>, sink: S) -> Result<S::Out, String> {
    call_rows(args, matrix_dir, query, libs, pool, sink, None).map(|r| r.0)
}

/// A call's store rows (a library session's), and the session.
#[cfg(feature = "store")]
type RowsOut = crate::output::store::session::CallRows;
#[cfg(feature = "store")]
type SessionArg = crate::output::store::session::Session;
#[cfg(not(feature = "store"))]
type RowsOut = ();
#[cfg(not(feature = "store"))]
type SessionArg = ();

/// One call; with a `session`, its store rows are built too.
fn call_rows<S: Sink>(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries,
                      pool: Option<&rayon::ThreadPool>, _sink: S, session: Option<&SessionArg>)
                      -> Result<(S::Out, Option<RowsOut>), String> {
    use crate::{engine, cli::frontend, query::layer as query_layer, output::tabular, seq::pool::Threads};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let hits = S::HITS;
    let cols = tabular::parse_columns(&r.outfmt.columns);
    if hits {
        if out_path(args).is_some() {
            return Err("call_hits returns its hits: -out is not accepted".into());
        }
        if r.outfmt.kind != 6 {
            return Err(format!("call_hits needs -outfmt 6, not {}", r.outfmt.kind));
        }
    }
    let tgt = libs.target(&r)?;
    let recs = query_layer::read_bytes_rmblast(query, r.query_loc);
    let db_arg = match &r.target {
        frontend::Target::Db(n) => n.trim().to_string(),
        frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    };
    let th = match pool {
        Some(p) => Threads::in_pool(p, r.threads),
        None => Threads::process(r.threads)?,
    };
    let mut tw = tabular::TabularWriter::new(&r, &db_arg).with_threads(th.clone());
    let mut out = Vec::new();
    let keep = cols.iter().any(|c| matches!(c, tabular::Col::Qseq | tabular::Col::Sseq | tabular::Col::Btop));
    let mut b = HitsBuilder::new(keep);
    if !hits {
        tw.start(&mut out);
    }
    // a session's rows, built as the batches commit (query order)
    #[cfg(feature = "store")]
    let (mut store_rows, mut batches, meta) = match session {
        Some(s) => {
            let hs = s.schema_for(&r)?;
            let rows = crate::output::store::writer::StoreRows::standalone(&r, &r.outfmt.columns, hs, th.clone())?;
            let (argset, _) = crate::cli::take_opt(args.to_vec(), "-query");
            let (argset, _) = crate::cli::take_opt(argset, "-out");
            let mut m = crate::output::store::run_metadata("rmblastn", &r, args, &db_arg, &r.outfmt.columns);
            let options = m.remove("options").map(|v| v.to_string()).unwrap_or_default();
            let len: u64 = recs.iter().map(|q| q.residues.len() as u64).sum();
            (Some(rows), Vec::new(), Some((argset, options, recs.len() as u32, len)))
        }
        None => (None, Vec::new(), None),
    };
    #[cfg(not(feature = "store"))]
    let _ = session;
    engine::run_on_in(&r, recs, &tgt, engine::RunOptions::default(), th, &mut (), &mut |t, recs, range, qh| {
        #[cfg(feature = "store")]
        if let Some(sr) = store_rows.as_mut() {
            if let Some(h) = sr.build(t, recs, range.clone(), &qh)?.into_hits() {
                batches.push(h);
            }
        }
        if hits { tw.hits_batch(&mut b, t, recs, range, &qh) } else { tw.batch(&mut out, t, recs, range, &qh) }
    })?;
    if !hits {
        tw.finish(&mut out);
    }
    #[cfg(feature = "store")]
    let rows = meta.map(|(argset, options, query_records, query_length)| {
        drop(store_rows.take());
        let rows = batches.iter().map(|b| b.num_rows() as u64).sum();
        crate::output::store::session::CallRows {
            hits: std::mem::take(&mut batches), rows, db: db_arg.clone(), query_records, query_length, argset, options,
        }
    });
    #[cfg(not(feature = "store"))]
    let rows = None;
    Ok((S::finish(out, b.out), rows))
}
