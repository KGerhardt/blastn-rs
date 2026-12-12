//! Library entry point for blastn (any -task) and rmblastn, also used by the
//! Python package. Arguments are the programs' command-line arguments and go
//! through the same front end and database search as the binaries, so the
//! result is what the program would write.
//!
//! The query is the -query file or FASTA/FASTQ text from a reader. The result
//! is written to the Parquet, Arrow or SQLite file named by -out, or kept in
//! memory. Text output is rendered from the result by [`crate::results::view`].

use std::path::Path;

use crate::cli::frontend::{self, Program, Resolved};
use crate::output::store::{self, StoreSpec};
use crate::results::Results;

pub use crate::repeatmasker::rmblastn::Libraries;

/// Where the query comes from.
pub enum Input {
    /// The -query file from the arguments. Standard input (`-`) is refused.
    Args,
    /// FASTA/FASTQ text, read like a query file. `size` is its length in
    /// bytes if known, used to pick the number of parts. The arguments must
    /// not contain -query.
    Reader { src: Box<dyn std::io::Read + Send>, size: Option<u64> },
}

/// Where the result goes.
pub enum Output {
    /// The result file named by -out.
    Args,
    /// Returned as [`Results`], in BLAST's order. The arguments must not
    /// contain -out.
    Memory,
}

/// A search. `args` is the command line without the program name.
/// `matrix_dir` holds RMBlast's -matrix files and defaults to $BLASTMAT.
/// `libs` keeps databases open across calls; without it they are opened per call.
pub struct Search<'a> {
    pub program: Program,
    pub args: &'a [String],
    pub matrix_dir: Option<&'a Path>,
    pub libs: Option<&'a Libraries>,
}

/// Options the binaries accept but the library does not, with the reason.
fn refused(args: &[String]) -> Option<String> {
    let given = |n: &str| args.iter().any(|a| a == n || a.starts_with(&format!("{n}=")));
    for (flag, why) in [
        ("-stream", "streams text to standard output; ask for a database and view it"),
        ("-store", "names the database a text run keeps; give the database as -out"),
        ("-mask-out", "is the blastn program's (masks as BED); not in the library yet"),
    ] {
        if given(flag) {
            return Some(format!("{flag} {why}"));
        }
    }
    None
}

/// Runs the search. Returns the tables for [`Output::Memory`], otherwise
/// `None` after writing the result file.
pub fn search(s: &Search, input: Input, output: Output) -> Result<Option<Results>, String> {
    if let Some(e) = refused(s.args) {
        return Err(e);
    }
    let name = match s.program {
        Program::Blastn => "blastn",
        Program::Rmblastn => "rmblastn",
    };
    let (argv, spec) = match output {
        Output::Args => {
            let (argv, spec) = store::from_argv(s.args)?;
            let spec = spec.ok_or(
                "a search writes a result database: -out FILE with a .parquet, .arrow/.feather or .sqlite extension \
                 (or -outfmt \"parquet|arrow|sqlite [columns]\" -out FILE); for text, view the database",
            )?;
            (argv, spec)
        }
        Output::Memory => {
            if crate::rmblastn::out_path(s.args).is_some() {
                return Err("an in-memory search writes no file: -out is not accepted".into());
            }
            let queries = s.args.iter().any(|a| a == store::QUERY_TABLE_FLAG);
            let argv: Vec<String> = s.args.iter().filter(|a| *a != store::QUERY_TABLE_FLAG).cloned().collect();
            (argv, StoreSpec { format: store::Format::Arrow, path: String::new(), columns: Vec::new(), queries })
        }
    };
    let mut r = frontend::resolve_program(s.program, &argv).map_err(|e| e.msg)?;
    crate::engine::procs::in_process(&r)?;
    if r.outfmt.kind != 6 {
        return Err(format!("a result database holds -outfmt 6's rows (any columns), not -outfmt {}", r.outfmt.kind));
    }
    let spec = StoreSpec { columns: r.outfmt.columns.clone(), ..spec };
    if let Some(d) = s.matrix_dir {
        r.matrix_dir = Some(d.to_string_lossy().into_owned());
    } else if s.program == Program::Rmblastn {
        r.matrix_dir = Some(std::env::var("BLASTMAT").unwrap_or_else(|_| ".".into()));
    }
    match &input {
        Input::Args if r.query == "-" && r.query_db.is_none() => {
            return Err("no query: give -query FILE, or the query text in memory".into());
        }
        Input::Reader { .. } if crate::rmblastn::query_path(&argv).is_some() || r.query_db.is_some() => {
            return Err("the query is given in memory: -query is not accepted".into());
        }
        _ => {}
    }
    for w in &r.warnings {
        eprintln!("Warning: [{name}] {w}");
    }
    let r = r;
    let db_arg = match &r.target {
        frontend::Target::Db(n) => n.trim().to_string(),
        frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    };
    let meta = store::run_metadata(name, &r, s.args, &db_arg, &spec.columns);
    let (sw, mem) = match output {
        Output::Args => (store::StoreWriter::new(&r, &spec, meta).map_err(|e| format!("{}: {e}", spec.path))?, None),
        Output::Memory => {
            let (sink, mem) = store::sink::memory(spec.queries);
            (store::StoreWriter::with_sink(&r, &spec, meta, sink)?, Some(mem))
        }
    };
    let tgt = match s.libs {
        Some(l) => Some(l.target(&r)?),
        None => None,
    };
    match input {
        Input::Args => store::drain::search(&r, tgt.as_deref(), sw, &spec)?,
        Input::Reader { src, size } => store::drain::search_reader(&r, tgt.as_deref(), sw, src, size)?,
    }
    let Some(mem) = mem else { return Ok(None) };
    let t = std::mem::take(&mut *mem.lock().unwrap_or_else(|e| e.into_inner()));
    if !t.finished {
        return Err("the search did not finish its result".into());
    }
    let t = t.into_query_order()?;
    let meta: std::collections::HashMap<String, String> = t.kv.into_iter().collect();
    let hs = in_memory_schema(&r, &spec)?;
    let queries = spec.queries.then_some(t.queries);
    Ok(Some(Results::from_batches(hs, t.hits, queries, meta)))
}

/// Schema of the hits table, also needed when there are no rows.
fn in_memory_schema(r: &Resolved, spec: &StoreSpec) -> Result<arrow_schema::SchemaRef, String> {
    let names = store::writer::stored_names(r, &spec.columns);
    let refs: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
    store::schema::schema(&refs, Default::default())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn refuses_what_the_library_cannot_do() {
        let err = |v: &[&str], o| {
            let args: Vec<String> = v.iter().map(|s| s.to_string()).collect();
            let s = Search { program: Program::Blastn, args: &args, matrix_dir: None, libs: None };
            search(&s, Input::Args, o).err().unwrap()
        };
        let e = err(&["-query", "x.fa", "-db", "d", "-stream"], Output::Memory);
        assert!(e.starts_with("-stream"), "{e}");
        let e = err(&["-query", "x.fa", "-db", "d", "-out", "x.tsv"], Output::Args);
        assert!(e.contains("result database"), "{e}");
        let e = err(&["-query", "x.fa", "-db", "d", "-out", "x.parquet"], Output::Memory);
        assert!(e.contains("-out is not accepted"), "{e}");
    }
}
