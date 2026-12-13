//! Result files: a search's hits as a typed table in Parquet, Arrow IPC
//! (Feather v2) or SQLite instead of tabular text. Text stays the default.
//! A result file is requested with `-outfmt "parquet [columns]"` (or
//! `arrow`, `feather`, `sqlite`), or by the `-out` extension when
//! `-outfmt` is not given.
//!
//! Reading stored files back and rendering them as text is in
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

/// A result file request. An empty column list means `std`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct StoreSpec {
    pub format: Format,
    pub path: String,
    pub columns: Vec<String>,
    /// `-query-table`: also write a `queries` table listing every searched
    /// query, with or without hits. It goes to `<out>.queries` beside a
    /// Parquet or Arrow file, or into a second table in SQLite.
    pub queries: bool,
}

pub const QUERY_TABLE_FLAG: &str = "-query-table";

/// Finds `-name value` or `-name=value`. Returns the index and whether the
/// `=` form was used.
fn find_opt(argv: &[String], name: &str) -> Option<(usize, bool)> {
    let eq = format!("{name}=");
    argv.iter().position(|a| a == name || a.starts_with(&eq)).map(|i| (i, argv[i] != name))
}

/// Takes a result file request out of a command line and returns the
/// command line to resolve. `-outfmt "<format> [columns]"` is rewritten to
/// `-outfmt "6 [columns]"`, so the rows are those of `-outfmt 6`. Without
/// `-outfmt`, an `-out` path with a database extension selects that format
/// with the default columns. `-query-table` is removed.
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

/// Where a text run keeps its result file. Uses `given` (`-store PATH`, or
/// `-out` under `-stream`) if set, else `<out>.parquet`, else
/// `<query>.vs.<db>.parquet` in the working directory when text goes to
/// standard output.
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
    let q = match &r.query_db {
        Some(sel) => stem(&sel.db),
        None if r.query == "-" || r.query.is_empty() => "stdin".to_string(),
        None => stem(&r.query),
    };
    let db = match &r.target {
        crate::cli::frontend::Target::Db(name) => {
            std::path::Path::new(name.trim()).file_name().map_or("db".into(), |s| s.to_string_lossy().into_owned())
        }
        crate::cli::frontend::Target::Subject { path, .. } => stem(path),
    };
    format!("{q}.vs.{db}.parquet")
}

/// The result file behind a text run. The search writes it under a name
/// private to this process ([`Self::tmp`]), the text is rendered from that
/// file, and [`Self::settle`] then renames it into place atomically, or
/// removes it when nothing is to be kept. Concurrent runs sharing a default
/// name therefore never read or damage each other's results; the last one
/// to finish owns the kept file.
#[derive(Clone, Debug)]
pub struct Kept {
    /// Where the search writes, unique to this process and call.
    pub tmp: String,
    /// Where the file is kept, or `None` to remove it after the run.
    pub keep: Option<String>,
}

/// True when `path` names a regular file (after following links). Pipes,
/// `/dev/fd/N` process substitutions, `-` and empty paths are not.
pub fn is_regular_file(path: &str) -> bool {
    !path.is_empty() && path != "-" && std::fs::metadata(path).map(|m| m.is_file()).unwrap_or(false)
}

/// Plans the result file of a text run. `given` is `-store PATH` (or `-out`
/// under `-stream`), always kept. Without it the default of [`kept_path`] is
/// kept only when the queries come from a regular file or a database: a
/// query on a pipe, process substitution or standard input keeps nothing,
/// since such calls usually run many at once under one name.
pub fn kept_plan(r: &Resolved, given: Option<&str>) -> Kept {
    let path = kept_path(r, given);
    let keep = given.is_some() || r.query_db.is_some() || is_regular_file(&r.query);
    Kept { tmp: private_name(&path), keep: keep.then_some(path) }
}

/// `<path>.<pid>-<n>.tmp`, unique among live processes and calls.
fn private_name(path: &str) -> String {
    static N: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
    let n = N.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
    format!("{path}.{}-{n}.tmp", std::process::id())
}

impl Kept {
    /// Moves the finished file (and its `.queries` companion, if written)
    /// into place, or removes them when nothing is kept.
    pub fn settle(&self) -> Result<(), String> {
        let tmp = std::path::Path::new(&self.tmp);
        let pairs = [(tmp.to_path_buf(), self.keep.as_ref().map(std::path::PathBuf::from)),
                     (companion(tmp), self.keep.as_ref().map(|k| companion(std::path::Path::new(k))))];
        let mut first_err = None;
        for (from, to) in pairs {
            if !from.exists() {
                continue;
            }
            let r = match to {
                Some(to) => std::fs::rename(&from, &to)
                    .map_err(|e| format!("cannot move {} to {}: {e}", from.display(), to.display())),
                None => std::fs::remove_file(&from).map_err(|e| format!("cannot remove {}: {e}", from.display())),
            };
            if let Err(e) = r {
                first_err.get_or_insert(e);
            }
        }
        first_err.map_or(Ok(()), Err)
    }

    /// Removes whatever a failed run left under the private name.
    pub fn discard(&self) {
        let tmp = std::path::Path::new(&self.tmp);
        for p in [tmp.to_path_buf(), companion(tmp)] {
            let _ = std::fs::remove_file(sink::partial(&p));
            let _ = std::fs::remove_file(&p);
        }
    }

    /// Settles after a successful run and discards after a failed one,
    /// returning the run's error first.
    pub fn close<T>(&self, r: Result<T, String>) -> Result<T, String> {
        match r {
            Ok(v) => self.settle().map(|_| v),
            Err(e) => {
                self.discard();
                Err(e)
            }
        }
    }
}

/// Canonical path, size and mtime of an input file, so it can be found and
/// checked later. `null` for stdin or an unreadable path.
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

/// [`file_id`] of the index, sequence and alias files of a BLAST database
/// that exist.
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

/// Current time, RFC 3339 in UTC to the second.
pub fn now() -> String {
    chrono::Utc::now().to_rfc3339_opts(chrono::SecondsFormat::Secs, true)
}

/// A run's metadata. The writer adds totals and the finish time later.
/// Host and user names are left out on purpose since the file is meant to
/// be shared.
pub fn run_metadata(program: &str, r: &Resolved, argv: &[String], db_arg: &str, columns: &[String])
                    -> Map<String, Value> {
    // The core option dump has the form "O\tkey=value\t...".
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
        // Under -warts-and-all the output depends on the query parts.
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

/// A search command line with the result file options taken out. `argv`
/// is the rest, for the front end to resolve. With `-stream`, `-out` names
/// the result file.
pub struct SearchArgs {
    pub argv: Vec<String>,
    pub stream: bool,
    pub stream_out: Option<String>,
    pub store: Option<StoreSpec>,
    pub store_arg: Option<String>,
}

/// Splits a blastn command line. Errors are BLAST's "Command line argument
/// error" message.
pub fn split_search_args(given: &[String]) -> Result<SearchArgs, String> {
    let (argv, stream) = crate::cli::take_flag(given.to_vec(), "-stream");
    let (argv, stream_out) = if stream { crate::cli::take_opt(argv, "-out") } else { (argv, None) };
    let (argv, store) = from_argv(&argv)?;
    let (argv, store_arg) = take_store_flag(argv)?;
    Ok(SearchArgs { argv, stream, stream_out, store, store_arg })
}

/// Takes `-store PATH` or `-store=PATH` out of a command line.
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
