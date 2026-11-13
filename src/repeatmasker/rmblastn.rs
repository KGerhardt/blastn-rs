//! One rmblastn call as RepeatMasker makes it, in process: its argument
//! vector and query FASTA in, its standard output (tabular rows) out,
//! byte-identical to RMBlast's `rmblastn`. Callers that run many searches
//! (MaskerAide, a separate tool) call it directly and keep opened
//! libraries in a [`Libraries`] cache.
//!
//! The search is the one engine (`blastn::engine`, task rmblastn) with
//! BLAST's front end: rmblastn's options, verdicts and exit codes.

use crate::{engine::Target, cli::frontend::Resolved};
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

/// Opened libraries by `-db` path, shared by every call (and thread) that
/// names the same one. A database rebuilt at the same path (its `.nsq`
/// size or modification time changed) is opened again.
#[derive(Default)]
pub struct Libraries {
    targets: Mutex<HashMap<(String, Option<(u64, std::time::SystemTime)>), Arc<Target>>>,
}

fn stamp(prefix: &Path) -> Option<(u64, std::time::SystemTime)> {
    let mut nsq = prefix.as_os_str().to_owned();
    nsq.push(".nsq");
    std::fs::metadata(&nsq).ok().and_then(|m| Some((m.len(), m.modified().ok()?)))
}

impl Libraries {
    /// The engine's target for this call's `-db`, opened on first use.
    fn target(&self, r: &Resolved) -> Result<Arc<Target>, String> {
        let name = match &r.target {
            crate::cli::frontend::Target::Db(n) => n.clone(),
            _ => return Err("-db is required".into()),
        };
        let key = (name.clone(), stamp(Path::new(&name)));
        if let Some(t) = self.targets.lock().unwrap().get(&key) {
            return Ok(t.clone());
        }
        let t = Arc::new(Target::open(r)?);
        Ok(self.targets.lock().unwrap().entry(key).or_insert(t).clone())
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
    call_with(args, matrix_dir, query, libs, None)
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
    call_with(args, matrix_dir, query, libs, Some(pool))
}

fn call_with(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries, pool: Option<&rayon::ThreadPool>)
             -> Result<Vec<u8>, String> {
    use crate::{engine, cli::frontend, query::layer as query_layer, output::tabular, seq::pool::Threads};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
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
    tw.start(&mut out);
    engine::run_on_in(&r, recs, &tgt, engine::RunOptions::default(), th, &mut (), &mut |t, recs, range, hits| {
        tw.batch(&mut out, t, recs, range, &hits)
    })?;
    tw.finish(&mut out);
    Ok(out)
}
