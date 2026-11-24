//! Database result files (docs/plans/output_db.md): a search's hits as a
//! typed table in Parquet, Arrow IPC (Feather v2) or SQLite, instead of
//! tabular text. Text stays the default (`-outfmt 6`); a database file is
//! asked for with `-outfmt "parquet [columns]"` (`arrow`, `feather`,
//! `sqlite`), or by an `-out` extension (`.parquet`, `.arrow`,
//! `.feather`, `.sqlite`, `.db`) when `-outfmt` is not given.
//!
//! - [`schema`]: the tables and their columns (schema version 1);
//! - [`writer::StoreWriter`]: fed by the engine like the tabular writer;
//! - [`sink`]: the three formats, all fed the same Arrow batches;
//! - [`build`]: Arrow builders by schema.
//!
//! Reading, converting and rendering stored files back to text:
//! [`crate::results`].

pub mod build;
pub mod drain;
pub mod pq;
pub mod schema;
pub mod session;
pub mod sink;
pub mod writer;

pub use sink::{Format, companion};
pub use writer::StoreWriter;

use crate::cli::frontend::Resolved;
use serde_json::{Map, Value, json};

/// A database output request: format, file, the `-outfmt` column list
/// (empty: `std`), and whether to write the queries table.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StoreSpec {
    pub format: Format,
    pub path: String,
    pub columns: Vec<String>,
    /// `-query-table`: also write the `queries` table (every searched query,
    /// with or without hits; `<out>.queries` beside a Parquet or Arrow
    /// file, a second table in SQLite). Off by default: a query without
    /// rows had no alignments.
    pub queries: bool,
}

/// The flag asking for the queries table.
pub const QUERY_TABLE_FLAG: &str = "-query-table";

/// The value of `-name` in `argv` ("-name value" or "-name=value") and
/// where it is.
fn find_opt(argv: &[String], name: &str) -> Option<(usize, bool)> {
    let eq = format!("{name}=");
    argv.iter().position(|a| a == name || a.starts_with(&eq)).map(|i| (i, argv[i] != name))
}

/// Takes a database output request out of a command line: `-outfmt
/// "<format> [columns]"` becomes `-outfmt "6 [columns]"` (the rows are
/// then exactly those of `-outfmt 6` with these columns); without
/// `-outfmt`, an `-out` path with a database extension asks for that
/// format with the default columns (the command line is unchanged, so the
/// search is the default one). `-query-table` (blast-rs) is taken out and
/// asks for the queries table. Returns the command line to resolve.
pub fn from_argv(argv: &[String]) -> Result<(Vec<String>, Option<StoreSpec>), String> {
    let queries = argv.iter().any(|a| a == QUERY_TABLE_FLAG);
    let argv: Vec<String> = argv.iter().filter(|a| *a != QUERY_TABLE_FLAG).cloned().collect();
    let argv = argv.as_slice();
    let (v, spec) = from_argv_inner(argv)?;
    match spec {
        Some(mut s) => {
            s.queries = queries;
            Ok((v, Some(s)))
        }
        None if queries => Err(format!(
            "{QUERY_TABLE_FLAG} needs a database output (-outfmt parquet|arrow|sqlite, or -out with such an extension)"
        )),
        None => Ok((v, None)),
    }
}

fn from_argv_inner(argv: &[String]) -> Result<(Vec<String>, Option<StoreSpec>), String> {
    let mut v = argv.to_vec();
    let out = find_opt(argv, "-out").and_then(|(i, eq)| {
        if eq { argv[i].split_once('=').map(|x| x.1.to_string()) } else { argv.get(i + 1).cloned() }
    });
    match find_opt(argv, "-outfmt") {
        Some((i, eq)) => {
            let at = if eq { i } else { i + 1 };
            let Some(val) = argv.get(at) else { return Ok((v, None)) };
            let val = if eq { val.split_once('=').unwrap().1 } else { val.as_str() };
            let mut toks = val.split_whitespace();
            let Some(fmt) = toks.next().and_then(Format::from_name) else { return Ok((v, None)) };
            let rest: Vec<String> = toks.map(String::from).collect();
            let path = out.ok_or_else(|| format!("-outfmt {} needs -out <file>", fmt.name()))?;
            let six = std::iter::once("6".to_string()).chain(rest.iter().cloned()).collect::<Vec<_>>().join(" ");
            v[at] = if eq { format!("-outfmt={six}") } else { six };
            Ok((v, Some(StoreSpec { format: fmt, path, columns: rest, queries: false })))
        }
        None => match out.as_deref().and_then(|p| Format::from_path(std::path::Path::new(p)).map(|f| (p, f))) {
            Some((p, f)) => Ok((v, Some(StoreSpec { format: f, path: p.to_string(), columns: Vec::new(), queries: false }))),
            None => Ok((v, None)),
        },
    }
}

/// Where a text run keeps its result database (docs/plans/output_spill.md):
/// `given` (`-store PATH`, or `-out` under `-stream`), else `<out>.parquet`
/// beside the text, else (text on standard output)
/// `<query>.vs.<db>.parquet` in the working directory.
pub fn kept_path(r: &Resolved, given: Option<&str>) -> String {
    if let Some(p) = given {
        return p.to_string();
    }
    if r.out != "-" {
        return format!("{}.parquet", r.out);
    }
    let stem = |p: &str| {
        std::path::Path::new(p.trim()).file_stem().map(|s| s.to_string_lossy().into_owned()).unwrap_or_else(|| "stdin".into())
    };
    let q = if r.query == "-" || r.query.is_empty() { "stdin".to_string() } else { stem(&r.query) };
    let db = match &r.target {
        crate::cli::frontend::Target::Db(name) => {
            std::path::Path::new(name.trim()).file_name().map_or("db".into(), |s| s.to_string_lossy().into_owned())
        }
        crate::cli::frontend::Target::Subject { path, .. } => stem(path),
    };
    format!("{q}.vs.{db}.parquet")
}

/// The time now, RFC 3339 (UTC, seconds).
/// An input file's identity, for finding and checking it later
/// (docs/plans/alignment_output.md §4): its canonical absolute path, size
/// and modification time (seconds since the epoch). `null` for stdin or a
/// path that cannot be read.
pub fn file_id(path: &str) -> Value {
    if path.is_empty() || path == "-" {
        return Value::Null;
    }
    let p = std::path::Path::new(path);
    let (Ok(abs), Ok(meta)) = (std::fs::canonicalize(p), std::fs::metadata(p)) else {
        return Value::Null;
    };
    let mtime = meta.modified().ok().and_then(|t| t.duration_since(std::time::UNIX_EPOCH).ok()).map(|d| d.as_secs());
    json!({"abs": abs.to_string_lossy(), "size": meta.len(), "mtime": mtime})
}

/// The files that identify a BLAST database `name` (each volume's index and
/// sequence files, or the alias file): [`file_id`] of each that exists.
fn db_files(name: &str) -> Value {
    let mut out = Vec::new();
    for ext in ["nal", "nin", "nsq", "00.nin", "00.nsq"] {
        let f = format!("{name}.{ext}");
        if std::path::Path::new(&f).is_file() {
            out.push(file_id(&f));
        }
    }
    Value::Array(out)
}

pub fn now() -> String {
    chrono::Utc::now().to_rfc3339_opts(chrono::SecondsFormat::Secs, true)
}

/// A run's metadata: program, version, command line, resolved options,
/// database and query (the writer adds totals, hit counts and the finish
/// time). No host or user names: the file is meant to be shared.
pub fn run_metadata(program: &str, r: &Resolved, argv: &[String], db_arg: &str, columns: &[String])
                    -> Map<String, Value> {
    // the instrumented BLAST option dump: "O\tkey=value\t..."
    let mut core = Map::new();
    for kv in r.core.dump().split('\t').skip(1) {
        if let Some((k, v)) = kv.split_once('=') {
            core.insert(k.to_string(), Value::String(v.to_string()));
        }
    }
    let opts = json!({
        "task": format!("{:?}", r.task).to_lowercase(),
        "strand": format!("{:?}", r.strand).to_lowercase(),
        "query_loc": r.query_loc.map(|l| format!("{}-{}", l.from, l.to)),
        "lcase_masking": r.lcase_masking,
        "parse_deflines": r.parse_deflines,
        "id_list": r.id_list.as_ref().map(|l| format!("{l:?}")),
        "taxonomy_filter": r.tax.as_ref().map(|t| format!("{t:?}")),
        "db_mask": r.db_mask.as_ref().map(|m| format!("{m:?}")),
        "masking": format!("{:?}", r.masking),
        "warts_and_all": r.warts_and_all,
        "perf_mode": r.perf_mode,
        // -warts-and-all's query parts (output depends on them)
        "query_parts": if r.warts_and_all && !r.perf_mode { r.query_parts } else { 1 },
        "threads": r.threads,
        "core": core,
    });
    let target = match &r.target {
        crate::cli::frontend::Target::Db(name) => {
            json!({"arg": db_arg, "db": name.trim(), "files": db_files(name.trim())})
        }
        crate::cli::frontend::Target::Subject { path, .. } => {
            json!({"arg": db_arg, "subject": path, "file": file_id(path)})
        }
    };
    let mut m = Map::new();
    m.insert("source".into(), json!("search"));
    m.insert("program".into(), json!(program));
    m.insert("task".into(), json!(format!("{:?}", r.task).to_lowercase()));
    m.insert("version".into(), json!(env!("CARGO_PKG_VERSION")));
    m.insert("blast_version".into(), json!("2.17.0"));
    m.insert("command_line".into(), json!(argv));
    m.insert("columns".into(), json!(columns));
    m.insert("options".into(), opts);
    m.insert("database".into(), target);
    m.insert("query".into(), json!({"path": r.query, "file": file_id(&r.query)}));
    m.insert("cwd".into(), json!(std::env::current_dir().ok().map(|d| d.to_string_lossy().into_owned())));
    m.insert("started".into(), json!(now()));
    m
}

/// A search command line split as blastn reads it: `-stream` (and, with
/// it, `-out`: the result database), a database output (`-outfmt
/// parquet|…`, `-query-table`), `-store PATH`, and the rest, which the
/// front end resolves.
pub struct SearchArgs {
    pub argv: Vec<String>,
    pub stream: bool,
    pub stream_out: Option<String>,
    pub store: Option<StoreSpec>,
    pub store_arg: Option<String>,
}

/// Splits a blastn command line ([`SearchArgs`]); `Err`: BLAST's
/// "Command line argument error" message.
pub fn split_search_args(given: &[String]) -> Result<SearchArgs, String> {
    let (argv, stream) = crate::cli::take_flag(given.to_vec(), "-stream");
    let (argv, stream_out) = if stream { crate::cli::take_opt(argv, "-out") } else { (argv, None) };
    let (argv, store) = from_argv(&argv)?;
    let (argv, store_arg) = take_store_flag(argv)?;
    Ok(SearchArgs { argv, stream, stream_out, store, store_arg })
}

/// Takes `-store PATH` (or `-store=PATH`) out of a command line.
pub fn take_store_flag(argv: Vec<String>) -> Result<(Vec<String>, Option<String>), String> {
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
