//! In-process rmblastn calls. A call takes the argument vector and query
//! FASTA and returns what RMBlast's `rmblastn` would write to stdout.
//! Callers that run many searches keep opened libraries in a
//! [`Libraries`] cache.
//!
//! The search runs on the shared engine with rmblastn's option handling,
//! messages and exit codes.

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

/// What `rmblastn -version` prints. RepeatMasker parses the version after
/// "rmblastn:" and needs 2.13 or later for tabular output.
pub fn version() -> String {
    format!("rmblastn: 2.17.1+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"))
}

/// Cache of opened libraries, shared across calls and threads. Calls share
/// an entry when they use the same `-db` with the same database filters. A
/// database or list file whose size or modification time has changed is
/// reopened and the stale entries are dropped.
#[derive(Default)]
pub struct Libraries {
    targets: Mutex<HashMap<TargetKey, Arc<Target>>>,
}

#[derive(Clone, PartialEq, Eq, Hash)]
struct TargetKey {
    db: String,
    stamp: Option<Stamp>,
    /// The resolved filter options plus stamps of the files they name.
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
    /// The target for this call's `-db`, opened on first use.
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
        // Drop entries for an older build of the same database.
        m.retain(|k, _| k.db != key.db || k.stamp == key.stamp);
        Ok(m.entry(key).or_insert(t).clone())
    }
}

/// Value of option `name`, given as "-name value" or "-name=value".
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

/// The `-out` file, if any.
pub fn out_path(args: &[String]) -> Option<&str> {
    opt(args, "-out")
}

/// The `-query` file, or `None` for standard input.
pub fn query_path(args: &[String]) -> Option<&str> {
    opt(args, "-query").filter(|&p| p != "-")
}

/// Runs one rmblastn call. `args` excludes the program name, `matrix_dir`
/// is what `$BLASTMAT` would be, and `query` is FASTA text. Returns the
/// tabular output, or the error rmblastn would exit with.
///
/// With `-num_threads N` the calling thread is joined by helpers from the
/// process's pool of N workers.
pub fn call(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<Vec<u8>, String> {
    call_with(args, matrix_dir, query, libs, None, Text)
}

/// [`call`] taking helper threads from the caller's `pool` (rayon is
/// re-exported as `blast_rs::rayon`). Only idle workers help, so many calls
/// can share one pool without oversubscribing it. Output is the same as
/// [`call`].
pub fn call_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, pool: &rayon::ThreadPool)
               -> Result<Vec<u8>, String> {
    call_with(args, matrix_dir, query, libs, Some(pool), Text)
}

/// [`call`] returning typed hits instead of text. Alignments are kept when
/// `-outfmt` lists `qseq`, `sseq` or `btop`. Requires `-outfmt 6` and
/// rejects `-out`.
pub fn call_hits(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<RmHits, String> {
    call_with(args, matrix_dir, query, libs, None, Hits)
}

/// [`call_hits`] using the caller's `pool`, as in [`call_in`].
pub fn call_hits_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, pool: &rayon::ThreadPool)
                    -> Result<RmHits, String> {
    call_with(args, matrix_dir, query, libs, Some(pool), Hits)
}

/// One call for [`call_many`].
#[derive(Clone, Copy)]
pub struct Call<'a> {
    pub args: &'a [String],
    pub matrix_dir: &'a Path,
    pub query: &'a [u8],
}

/// Runs many calls on one pool and returns results in input order. Each
/// worker starts the next unstarted call; once none are left, idle workers
/// help the calls still running, up to each call's `-num_threads`. Calls
/// start largest first, estimated as query length times the library's
/// `.nsq` size, to keep the tail short. Output matches running the calls one
/// by one.
pub fn call_many(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool) -> Vec<Result<Vec<u8>, String>> {
    many(calls, libs, pool, Text)
}

/// [`call_many`] returning typed hits.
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

/// Streaming [`call_many`]. `done(i, result)` runs on the worker as soon as
/// call `i` finishes, in completion order, so results need not accumulate.
pub fn call_each(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool,
                 done: impl Fn(usize, Result<Vec<u8>, String>) + Sync) {
    each(calls, libs, pool, Text, done)
}

/// [`call_each`] returning typed hits.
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

/// Tabular text or typed hits.
trait Sink: Copy + Sync {
    type Out: Send;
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

/// Runs a call that writes a result database (`-outfmt parquet|arrow|sqlite`,
/// or an `-out` with a database extension) instead of returning rows.
/// `args` are recorded in the file.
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

/// Runs a call that keeps its results in the Parquet file `kept`, as the
/// rmblastn binary does for text output. With `stream`, text rows are also
/// written there in query order as batches finish; otherwise the caller
/// renders text from `kept` afterwards ([`crate::results::view`]). `-out`
/// is not opened here.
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

/// [`call_store`] reading `-query` from file in windows as the search goes.
/// Rows are written in completion order; the file's order index restores
/// query order.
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

/// [`call_kept`] without `stream`, reading `-query` from file in windows.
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

/// [`call_kept`] with `stream`, reading `-query` from file in windows.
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

/// Searches records supplied by the caller, pulling them a window at a time.
/// `queries` may borrow the caller's memory ([`QueryRef`]) or hand over
/// owned records ([`Query::Owned`]). The iterator may block until the next
/// record is ready, and [`Query::Flush`] ends the current window early.
/// Only the windows in flight are copied.
///
/// `hits(first, n, h)` receives the typed hits of records `first..first+n`
/// (0-based) strictly in input order; finished batches wait until all
/// earlier ones are delivered. `kept` is the Parquet result file, as
/// [`call_kept_file`] writes it. Without `pool`, the process's pool is used.
///
/// `args` follow [`call_hits`]: `-query` is ignored, `-out` is rejected and
/// `-outfmt 6` is required. Returns the number of records.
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
    // Typed hits are built on the batch's search thread. One thread is
    // enough since many batches already run at once.
    let one = Threads::process(1)?;
    let each = |t: &engine::Target, w: &crate::query::window::QueryWindow, range: std::ops::Range<usize>,
                qh: &[engine::QueryHits]| -> Result<(store::writer::StoreBatch, usize, usize, RmHits), String> {
        let rows = builders.build(t, w, range.clone(), qh)?;
        let mut b = HitsBuilder::new(keep);
        tabular::TabularWriter::new(&r, &db_arg).with_threads(one.clone()).hits_batch(&mut b, t, w, range.clone(), qh)?;
        Ok((rows, range.start, range.len(), b.out))
    };
    // Finished batches waiting for an earlier one, keyed by first record.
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
    // All batches are in, so nothing should still be held.
    if let Some((&first, _)) = held.iter().next() {
        return Err(format!("search: records {next}..{first} never came back"));
    }
    sw.finish()?;
    Ok(records)
}

/// How `-db` appears in `# Database:` lines and store metadata.
fn db_arg(r: &Resolved) -> String {
    match &r.target {
        crate::cli::frontend::Target::Db(n) => n.trim().to_string(),
        crate::cli::frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    }
}

/// Body of a `-procs` worker process ([`crate::engine::procs`]).
#[cfg(feature = "store")]
pub fn procs_worker(mut r: Resolved, matrix_dir: &Path, libs: &Libraries) -> Result<(), String> {
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    crate::output::store::drain::worker(r, Some(&tgt))
}

/// [`call_hits`] that also returns the call's rows for a session store
/// ([`crate::output::store::session`]). The caller appends them with
/// [`Session::append`](crate::output::store::session::Session::append) in
/// whatever order it likes. All calls in a session must use the same
/// `-outfmt` columns as the first.
#[cfg(feature = "store")]
pub fn call_hits_rows(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries,
                      session: &crate::output::store::session::Session)
                      -> Result<(RmHits, crate::output::store::session::CallRows), String> {
    let (h, rows) = call_rows(args, matrix_dir, query, libs, None, Hits, Some(session))?;
    Ok((h, rows.expect("rows for a session")))
}

/// [`call_hits_rows`] using the caller's `pool`, as in [`call_in`].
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

#[cfg(feature = "store")]
type RowsOut = crate::output::store::session::CallRows;
#[cfg(feature = "store")]
type SessionArg = crate::output::store::session::Session;
#[cfg(not(feature = "store"))]
type RowsOut = ();
#[cfg(not(feature = "store"))]
type SessionArg = ();

/// Runs one call, also building store rows when `session` is given.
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
    // Session rows, built in query order as batches commit.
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
