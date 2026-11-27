//! blastn with BLAST 2.17's command line, task defaults, option checks and
//! exit codes, writing tabular output (`-outfmt 6/7/10/20`, default 6 std).
//!
//! With `BLAST_RS_DIGEST=<path>` it appends the resolved options as an `O`
//! line and a verdict line `V <class> <message>`, then exits without
//! searching. This is for comparing the front end with an instrumented
//! BLAST.

use blast_rs::engine::{self, RunOptions};
use blast_rs::{cli, cli::frontend::{Program, Resolved, Target}, query::layer as query_layer, output::tabular};
use blast_rs::query::window::QueryWindow;
use rayon::prelude::*;
use std::io::Write;
use std::{env, process::exit};

/// Writes `-mask-out FILE`, one BED line per final mask interval of each
/// query in full-query coordinates. The masks are the `-mask-algo` maskers
/// combined by `-mask-combine`, plus lower-case runs with `-lcase_masking`.
fn write_masks(r: &Resolved, path: &str) -> Result<(), String> {
    let (recs, _rep) = query_layer::read(&r.query, r.query_loc)?;
    let lo = query_layer::LayerOptions::from_resolved(r);
    let f = std::fs::File::create(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out = std::io::BufWriter::new(f);
    // Records run in parallel on the run's pool, or serially at one thread.
    // Never use rayon's global pool.
    let one = |rec| query_layer::query_masks(rec, &lo);
    let masks: Vec<Vec<(u32, u32)>> = if blast_rs::seq::pool::join_ok() {
        recs.par_iter().map(one).collect::<Result<_, String>>()?
    } else {
        recs.iter().map(one).collect::<Result<_, String>>()?
    };
    for (rec, m) in recs.iter().zip(masks) {
        let (Some(range), id) = (&rec.range, rec.id()) else { continue };
        for (a, b) in m {
            writeln!(out, "{id}\t{}\t{}", a as usize + range.start, b as usize + 1 + range.start)
                .map_err(|e| e.to_string())?;
        }
    }
    out.flush().map_err(|e| e.to_string())
}

blast_rs::binary_allocator!();

fn main() {
    blast_rs::alloc::startup();
    let given: Vec<String> = env::args().skip(1).collect();
    // Our own flags. -stream writes text to stdout during the run, and `-out`
    // then names the result database. `-outfmt parquet|arrow|sqlite` or a
    // database `-out` extension writes a result database instead of text.
    // -store PATH sets where the result database behind text output goes.
    #[cfg(feature = "store")]
    let blast_rs::output::store::SearchArgs { argv, stream, stream_out, store, store_arg } =
        blast_rs::output::store::split_search_args(&given).unwrap_or_else(|e| {
            eprintln!("Command line argument error: {e}");
            exit(1)
        });
    #[cfg(feature = "store")]
    if stream && store.is_some() {
        eprintln!("Command line argument error: -stream writes text (-outfmt 6, 7, 10 or 20) to standard output");
        exit(1);
    }
    #[cfg(not(feature = "store"))]
    let (argv, stream, stream_out, store_arg) = {
        let (given_s, stream) = blast_rs::cli::take_flag(given.clone(), "-stream");
        let (given_s, stream_out) = if stream { blast_rs::cli::take_opt(given_s, "-out") } else { (given_s, None) };
        let (argv, store_arg) = take_store_flag(given_s).unwrap_or_else(|e| {
            eprintln!("Command line argument error: {e}");
            exit(1)
        });
        (argv, stream, stream_out, store_arg)
    };
    if argv.iter().any(|a| a == "-h" || a == "-help") {
        println!("USAGE\n  blastn [options]: BLAST 2.17 blastn options; see `blastn -help` of NCBI BLAST+ 2.17.");
        println!("  blast-rs adds: -task rmblastn with RMBlast's -matrix, -complexity_adjust, -mask_level,");
        println!("  -mask_level_algo, -matrix_lambda/_k/_alpha/_beta; -clean-input (repair problem input);");
        println!("  -outfmt \"parquet|arrow|sqlite [columns]\" -out FILE (a result database; -query-table also lists");
        println!("  every searched query); see blastres.");
        println!("  Text output is rendered at the end of the run from the run's result database, which is");
        println!("  kept (<out>.parquet; -store FILE). -stream: text to standard output during the run instead,");
        println!("  -out FILE then names the result database.");
        println!("  -procs K|auto: the -num_threads threads shared among K worker processes (auto: one per 8");
        println!("  threads); output never depends on K.");
        println!("  -outfmt 0 (BLAST's pairwise report) is a conversion of that database:");
        println!("  `blastres view <store> -outfmt 0` (blastn itself writes tabular formats only).");
        return;
    }
    if argv.iter().any(|a| a == "-version") {
        println!("blastn: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return;
    }
    blast_rs::seq::pool::pin_global();
    let res = cli::resolve_or_exit(Program::Blastn, &argv);
    // A -procs worker runs only the search and sends its batches to the
    // parent process.
    #[cfg(feature = "store")]
    if engine::procs::is_worker() {
        if let Err(e) = blast_rs::output::store::drain::worker(res, None) {
            engine::procs::worker_exit(&e);
        }
        return;
    }
    engine::procs::binary(&given);
    for w in &res.warnings {
        eprintln!("Warning: [blastn] {w}");
    }
    if let Some(path) = &res.mask_out {
        // Masking runs on -num_threads threads. The masks do not depend on
        // the thread count.
        let r = match blast_rs::seq::pool::get(res.threads) {
            Ok(Some(pool)) => pool.install(|| write_masks(&res, path)),
            Ok(None) => write_masks(&res, path),
            Err(e) => Err(e),
        };
        if let Err(e) = r {
            eprintln!("BLAST query/options error: {e}");
            exit(1);
        }
    }
    // With BLAST_RS_DIGEST only the resolved options are needed.
    if env::var_os("BLAST_RS_DIGEST").is_some() {
        exit(1);
    }
    #[cfg(feature = "store")]
    if let Some(spec) = store {
        finish(search_store(&res, &spec, &given));
        return;
    }
    #[cfg(feature = "store")]
    let kept = blast_rs::output::store::kept_path(&res, store_arg.as_deref().or(stream_out.as_deref()));
    if stream {
        engine::procs::note(&res, "-stream renders its text in one process");
        #[cfg(feature = "store")]
        finish(search(&res, Box::new(std::io::stdout()), Some((kept, given.as_slice()))));
        #[cfg(not(feature = "store"))]
        finish(search(&res, Box::new(std::io::stdout()), None));
        return;
    }
    // Open -out before the search, as BLAST's argument check does.
    let out: Box<dyn Write + Send> = if res.out == "-" {
        Box::new(std::io::stdout())
    } else {
        match std::fs::File::create(&res.out) {
            Ok(f) => Box::new(std::io::BufWriter::new(f)),
            Err(_) => {
                eprintln!("Command line argument error: Argument \"out\". File is not accessible:  `{}'", res.out);
                exit(1);
            }
        }
    };
    #[cfg(feature = "store")]
    finish(search_final(&res, out, &kept, &given));
    #[cfg(not(feature = "store"))]
    {
        let _ = store_arg;
        engine::procs::note(&res, "this build has no result database (feature store) to carry the workers' rows");
        finish(search(&res, out, None));
    }
}

/// Takes `-store PATH` out of a command line.
#[cfg(not(feature = "store"))]
fn take_store_flag(argv: Vec<String>) -> Result<(Vec<String>, Option<String>), String> {
    let mut out = Vec::with_capacity(argv.len());
    let mut path = None;
    let mut it = argv.into_iter();
    while let Some(a) = it.next() {
        if a == "-store" {
            path = Some(it.next().ok_or("-store needs a file path")?);
        } else if let Some(p) = a.strip_prefix("-store=") {
            path = Some(p.to_string());
        } else {
            out.push(a);
        }
    }
    Ok((out, path))
}

/// Reports the search's outcome with BLAST's messages and exit codes.
fn finish(r: Result<(), String>) {
    blast_rs::extend::gapped::report_wave_counts();
    if let Err(e) = r {
        if e.starts_with(blast_rs::db::mask::OPTIONS_ERROR) {
            eprintln!("{e}");
            exit(1);
        }
        if e.starts_with(engine::DB_ERROR) {
            eprintln!("{e}");
            exit(2);
        }
        eprintln!("BLAST engine error: {e}");
        exit(3);
    }
}

fn db_arg(res: &Resolved) -> String {
    match &res.target {
        Target::Db(name) => name.trim().to_string(),
        Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    }
}

/// Searches into a result database (Parquet, Arrow IPC or SQLite). The
/// writer runs on its own thread, fed in completion order.
#[cfg(feature = "store")]
fn search_store(res: &Resolved, spec: &blast_rs::output::store::StoreSpec, argv: &[String]) -> Result<(), String> {
    use blast_rs::output::store;
    let db_arg = db_arg(res);
    let meta = store::run_metadata("blastn", res, argv, &db_arg, &spec.columns);
    let sw = store::StoreWriter::new(res, spec, meta).unwrap_or_else(|e| {
        eprintln!("Command line argument error: Argument \"out\". File is not accessible:  `{}' ({e})", spec.path);
        exit(1);
    });
    store::drain::search(res, None, sw, spec)
}

/// Default text output. The search writes a Parquet result database
/// (`kept`) in completion order, and the text is rendered from it in BLAST's
/// order once the search ends.
#[cfg(feature = "store")]
fn search_final(res: &Resolved, mut out: Box<dyn Write + Send>, kept: &str, argv: &[String]) -> Result<(), String> {
    use blast_rs::output::store;
    let db_arg = db_arg(res);
    let spec = store::StoreSpec { format: store::Format::Parquet, path: kept.to_string(),
                                  columns: res.outfmt.columns.clone(), queries: res.outfmt.kind == 7 };
    let meta = store::run_metadata("blastn", res, argv, &db_arg, &spec.columns);
    let sw = store::StoreWriter::new(res, &spec, meta).map_err(|e| format!("{kept}: {e}"))?;
    store::drain::search(res, None, sw, &spec)?;
    let r = blast_rs::results::Results::open(kept)?;
    blast_rs::results::view_with(&r, &res.outfmt.spec(), &mut *out,
                                   &blast_rs::results::ViewOptions { threads: res.threads, ..Default::default() })?;
    out.flush().map_err(|e| e.to_string())
}

/// Row builders for a result file, one per search thread. They are made up
/// front because their writer lives on the writer thread.
#[cfg(feature = "store")]
struct StoreBuilders<'a> {
    free: std::sync::Mutex<Vec<blast_rs::output::store::writer::StoreRows<'a>>>,
}

#[cfg(feature = "store")]
impl<'a> StoreBuilders<'a> {
    fn new(sw: &blast_rs::output::store::StoreWriter<'a>, res: &Resolved) -> Result<Self, String> {
        // One per search thread, plus the caller.
        let n = res.threads.max(1) + 1;
        let free = (0..n).map(|_| sw.rows()).collect::<Result<Vec<_>, String>>()?;
        Ok(StoreBuilders { free: std::sync::Mutex::new(free) })
    }

    fn build(&self, tgt: &engine::Target, recs: &QueryWindow, range: std::ops::Range<usize>, hits: &[engine::QueryHits])
             -> Result<blast_rs::output::store::writer::StoreBatch, String> {
        let mut b = self.free.lock().unwrap_or_else(|e| e.into_inner()).pop().ok_or("no free row builder")?;
        let r = b.build(tgt, recs, range, hits);
        self.free.lock().unwrap_or_else(|e| e.into_inner()).push(b);
        r
    }
}

/// A batch's result database rows, passed from a search thread to the
/// writer thread.
#[cfg(feature = "store")]
type Built = Option<blast_rs::output::store::writer::StoreBatch>;
#[cfg(not(feature = "store"))]
type Built = Option<()>;

/// Maximum batches queued for the writer thread. A full queue blocks the
/// search thread handing over.
fn drain_cap(res: &Resolved) -> usize {
    2 * res.threads.max(1)
}

/// Work directory next to the output, or in the working directory for
/// stdout. Never /tmp. Removed on drop, whether the run succeeded or not.
struct WorkDir(std::path::PathBuf);

impl WorkDir {
    fn beside(out: &str) -> Result<WorkDir, String> {
        let parent = match std::path::Path::new(out).parent() {
            Some(p) if out != "-" && !p.as_os_str().is_empty() => p.to_path_buf(),
            _ => std::path::PathBuf::from("."),
        };
        let dir = parent.join(format!(".blast_rs.{}.work", std::process::id()));
        std::fs::create_dir_all(&dir).map_err(|e| format!("{}: {e}", dir.display()))?;
        Ok(WorkDir(dir))
    }
}

impl Drop for WorkDir {
    fn drop(&mut self) {
        let _ = std::fs::remove_dir_all(&self.0);
    }
}

/// A rendered batch for the streamer. `text` is a file in the work
/// directory, or `None` if the batch has no text. `processed` counts queries
/// for the `-outfmt 7` footer.
struct Rendered {
    range: std::ops::Range<usize>,
    text: Option<std::path::PathBuf>,
    processed: usize,
}

/// Writes rendered batches to `w` in record order as they become
/// contiguous, deleting each file once copied. Batches tile the records, so
/// the next one starts where the last ended. Returns where the written
/// records end and how many batches were left unwritten.
fn stream(rx: std::sync::mpsc::Receiver<Rendered>, w: &mut dyn Write, head: &[u8],
          foot: &dyn Fn(usize) -> Vec<u8>) -> Result<(usize, usize), String> {
    let io = |e: std::io::Error| e.to_string();
    w.write_all(head).map_err(io)?;
    let mut pending: std::collections::BTreeMap<usize, Rendered> = Default::default();
    let (mut next, mut processed) = (0usize, 0usize);
    for r in rx {
        pending.insert(r.range.start, r);
        while let Some(r) = pending.remove(&next) {
            if let Some(p) = &r.text {
                let mut f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
                std::io::copy(&mut f, w).map_err(io)?;
                let _ = std::fs::remove_file(p);
            }
            w.flush().map_err(io)?;
            processed += r.processed;
            next = r.range.end;
        }
    }
    if !pending.is_empty() {
        return Ok((next, pending.len()));
    }
    w.write_all(&foot(processed)).and_then(|_| w.flush()).map_err(io)?;
    Ok((next, 0))
}

/// Search with streamed tabular output. Each finished batch is rendered
/// into a file in the work directory by the thread that ran it, and a
/// streamer thread copies the files to the output in query order. The
/// result database (`store`), if any, is written in completion order on the
/// engine's writer thread.
fn search(res: &Resolved, w: Box<dyn Write + Send>, store: Option<(String, &[String])>) -> Result<(), String> {
    let db_arg = db_arg(res);
    let work = WorkDir::beside(&res.out)?;
    let proto = tabular::TabularWriter::new(res, &db_arg);
    let mut head = Vec::new();
    proto.start(&mut head);
    // One writer per concurrent batch.
    let writers: std::sync::Mutex<Vec<tabular::TabularWriter>> = Default::default();
    let (tx, rx) = std::sync::mpsc::channel::<Rendered>();
    // Taken when the search ends, which closes the stream.
    let tx = std::sync::Mutex::new(Some(tx));
    #[cfg(feature = "store")]
    let mut sw = match &store {
        Some((path, argv)) => {
            use blast_rs::output::store;
            let spec = store::StoreSpec { format: store::Format::Parquet, path: path.clone(),
                                          columns: res.outfmt.columns.clone(), queries: false };
            let meta = store::run_metadata("blastn", res, argv, &db_arg, &spec.columns);
            Some(store::StoreWriter::new(res, &spec, meta).map_err(|e| format!("{path}: {e}"))?)
        }
        None => None,
    };
    #[cfg(feature = "store")]
    let builders = match &sw {
        Some(sw) => Some(StoreBuilders::new(sw, res)?),
        None => None,
    };
    #[cfg(not(feature = "store"))]
    let _ = &store;
    let each = |tgt: &engine::Target, recs: &QueryWindow, range: std::ops::Range<usize>,
                hits: &[engine::QueryHits]| -> Result<Built, String> {
        let mut tw = match writers.lock().unwrap_or_else(|e| e.into_inner()).pop() {
            Some(tw) => tw,
            None => tabular::TabularWriter::new(res, &db_arg)
                .with_threads(blast_rs::seq::pool::Threads::process(1)?),
        };
        let before = tw.processed();
        // Format in slices of about 64k rows so a large batch's text is
        // never held in memory whole.
        const ROWS: usize = 1 << 16;
        let mut file: Option<(std::path::PathBuf, std::io::BufWriter<std::fs::File>)> = None;
        let mut buf = Vec::new();
        let mut put = |buf: &mut Vec<u8>| -> Result<(), String> {
            if buf.is_empty() {
                return Ok(());
            }
            if file.is_none() {
                let p = work.0.join(format!("{}.txt", range.start));
                let f = std::fs::File::create(&p).map_err(|e| format!("{}: {e}", p.display()))?;
                file = Some((p, std::io::BufWriter::new(f)));
            }
            file.as_mut().unwrap().1.write_all(buf).map_err(|e| e.to_string())?;
            buf.clear();
            Ok(())
        };
        let (mut start, mut a, mut rows) = (range.start, 0usize, 0usize);
        let r = (|| {
            for (i, h) in hits.iter().enumerate() {
                rows += h.lists.iter().map(|l| l.hsps.len()).sum::<usize>();
                if rows >= ROWS && i + 1 < hits.len() {
                    let end = h.record + 1;
                    tw.batch(&mut buf, tgt, recs, start..end, &hits[a..=i])?;
                    put(&mut buf)?;
                    (start, a, rows) = (end, i + 1, 0);
                }
            }
            tw.batch(&mut buf, tgt, recs, start..range.end, &hits[a..])?;
            put(&mut buf)
        })();
        let processed = tw.processed() - before;
        writers.lock().unwrap_or_else(|e| e.into_inner()).push(tw);
        r?;
        let text = match file {
            Some((p, mut f)) => {
                f.flush().map_err(|e| e.to_string())?;
                Some(p)
            }
            None => None,
        };
        let msg = Rendered { range: range.clone(), text, processed };
        {
            let tx = tx.lock().unwrap_or_else(|e| e.into_inner());
            tx.as_ref().map_or(Err(()), |t| t.send(msg).map_err(|_| ())).map_err(|_| "the output streamer stopped".to_string())?;
        }
        // Build the result database rows here as well.
        #[cfg(feature = "store")]
        if let Some(b) = &builders {
            return b.build(tgt, recs, range, hits).map(Some);
        }
        Ok(None)
    };
    let foot = |n: usize| {
        let mut v = Vec::new();
        proto.finish_n(&mut v, n);
        v
    };
    std::thread::scope(|s| -> Result<(), String> {
        let streamer = s.spawn(move || {
            let mut w = w;
            stream(rx, &mut *w, &head, &foot)
        });
        let searched = engine::run_drained(res, RunOptions::default(), &mut (), &each, &mut |tgt, b| {
            #[cfg(feature = "store")]
            if let (Some(sw), Some(b)) = (sw.as_mut(), b) {
                return sw.append(tgt, b);
            }
            #[cfg(not(feature = "store"))]
            let _ = (tgt, b);
            Ok(())
        }, drain_cap(res));
        tx.lock().unwrap_or_else(|e| e.into_inner()).take();
        let streamed = streamer.join().unwrap_or_else(|_| Err("the output streamer panicked".into()));
        let total = searched?;
        let (next, left) = streamed?;
        if next != total || left > 0 {
            return Err(format!("output: batches end at record {next} of {total} ({left} not written)"));
        }
        Ok(())
    })?;
    #[cfg(feature = "store")]
    if let Some(sw) = sw {
        sw.finish()?;
    }
    drop(work);
    Ok(())
}
