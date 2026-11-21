//! A library session's result store (docs/plans/output_spill.md, "Library
//! session store"): one Parquet file for many library calls (MaskerAide's
//! rmblastn calls), each call appended whole by the caller, in the order
//! the caller chooses, and numbered (`run`) at append. A call's rows come
//! complete and in BLAST's order (the engine's ordered commit), so the
//! file is sorted by (run, query_index, subject_rank, hsp_rank) by
//! construction: no order index, no post-pass; row groups fill by size.
//!
//! - the hits table: the calls' `-outfmt` columns (fixed by the first call;
//!   a call with other columns is refused);
//! - `<path>.calls`: one row per call ([`schema::CALLS`]), calls without
//!   hits included;
//! - footer [`schema::KEY_SESSION`]: the sort order and the distinct
//!   argument sets the calls table refers to.
//!
//! Opt-in: callers that keep no session build no rows.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use arrow_array::{ArrayRef, RecordBatch, UInt32Array};
use arrow_schema::SchemaRef;

use super::build::Builders;
use super::schema;
use super::sink::{self, Sink};
use crate::cli::frontend::Resolved;

/// The rows of one call, built by the call ([`crate::repeatmasker::rmblastn::call_hits_rows`])
/// for [`Session::append`].
pub struct CallRows {
    pub(crate) hits: Vec<RecordBatch>,
    pub(crate) rows: u64,
    pub(crate) db: String,
    pub(crate) query_records: u32,
    pub(crate) query_length: u64,
    /// the argument set: the call's arguments without its query and output
    /// files (`-query`, `-out`), and its resolved options (JSON)
    pub(crate) argset: Vec<String>,
    pub(crate) options: String,
}

impl CallRows {
    /// The rows held (bytes of the Arrow buffers): what a caller holding
    /// calls until it appends them counts against its memory cap.
    pub fn bytes(&self) -> usize {
        self.hits.iter().map(|b| b.get_array_memory_size()).sum()
    }

    /// The call's rows.
    pub fn rows(&self) -> u64 {
        self.rows
    }
}

/// A library session's store, shared by every call of the run (`Sync`;
/// appends are serialised).
pub struct Session {
    path: PathBuf,
    /// the hits columns (`-outfmt` list as given) and schema, fixed by the
    /// first call that builds rows
    layout: OnceLock<(Vec<String>, SchemaRef)>,
    inner: Mutex<Inner>,
}

struct Inner {
    hits: Option<Box<dyn Sink>>,
    calls: Builders,
    calls_sink: Box<dyn Sink>,
    argsets: Vec<serde_json::Value>,
    argset_ids: HashMap<Vec<String>, u32>,
    next_run: u32,
    run_col: Option<usize>,
}

/// Calls rows per written batch of the calls table.
const CALLS_ROWS: usize = 1 << 16;

impl Session {
    /// Opens a session store at `path` (written as `<path>.partial` and
    /// moved into place by [`Self::finish`]; the calls table beside it,
    /// `<path>.calls`).
    pub fn open(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref().to_path_buf();
        let names: Vec<&str> = schema::CALLS.iter().map(|c| c.0).collect();
        let mut meta = HashMap::new();
        meta.insert(schema::KEY_SCHEMA.to_string(), schema::SCHEMA_VERSION.to_string());
        let cs = schema::schema(&names, meta)?;
        let calls_sink = sink::parquet_table(&calls_path(&path), cs.clone(), "calls")?;
        Ok(Session {
            path,
            layout: OnceLock::new(),
            inner: Mutex::new(Inner {
                hits: None,
                calls: Builders::new(cs)?,
                calls_sink,
                argsets: Vec::new(),
                argset_ids: HashMap::new(),
                next_run: 0,
                run_col: None,
            }),
        })
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The hits schema for a call's columns: the session's (set by the
    /// first call), or an error when this call asks for other columns.
    pub(crate) fn schema_for(&self, r: &Resolved) -> Result<SchemaRef, String> {
        let (cols, hs) = self.layout.get_or_init(|| {
            let names = super::writer::stored_names(r, &r.outfmt.columns);
            let refs: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
            (r.outfmt.columns.clone(), schema::schema(&refs, HashMap::new()).expect("known columns"))
        });
        if *cols != r.outfmt.columns {
            return Err(format!("the session stores -outfmt \"6 {}\"; this call asks for \"6 {}\"",
                               cols.join(" "), r.outfmt.columns.join(" ")));
        }
        Ok(hs.clone())
    }

    /// Appends one call's rows (whole) under the caller's `key`; returns
    /// its `run` number (calls are numbered in append order).
    pub fn append(&self, key: &str, c: CallRows) -> Result<u32, String> {
        let mut g = self.inner.lock().unwrap_or_else(|e| e.into_inner());
        let inner = &mut *g;
        let run = inner.next_run;
        inner.next_run += 1;
        if !c.hits.is_empty() && inner.hits.is_none() {
            let (_, hs) = self.layout.get().ok_or("a call's rows before the session's columns")?;
            inner.run_col = hs.index_of("run").ok();
            inner.hits = Some(sink::create(super::Format::Parquet, &self.path, hs.clone(), None)?);
        }
        for b in &c.hits {
            // the call's rows carry run 0: numbered here, at append
            let b = match inner.run_col {
                Some(i) => {
                    let mut cols: Vec<ArrayRef> = b.columns().to_vec();
                    cols[i] = Arc::new(UInt32Array::from(vec![run; b.num_rows()]));
                    RecordBatch::try_new(b.schema(), cols).map_err(|e| e.to_string())?
                }
                None => b.clone(),
            };
            inner.hits.as_mut().unwrap().hits(&b)?;
        }
        let next = inner.argsets.len() as u32;
        let set = *inner.argset_ids.entry(c.argset.clone()).or_insert(next);
        if set == next {
            let options: serde_json::Value = serde_json::from_str(&c.options).unwrap_or(serde_json::Value::Null);
            inner.argsets.push(serde_json::json!({"args": c.argset, "options": options}));
        }
        let q = &mut inner.calls.cols;
        q[0].int(Some(run as i64));
        q[1].str(Some(key));
        q[2].int(Some(set as i64));
        q[3].str(Some(&c.db));
        q[4].int(Some(c.query_records as i64));
        q[5].int(Some(c.query_length as i64));
        q[6].int(Some(c.rows as i64));
        inner.calls.rows += 1;
        if inner.calls.rows >= CALLS_ROWS {
            let b = inner.calls.take()?;
            inner.calls_sink.hits(&b)?;
        }
        Ok(run)
    }

    /// Closes the session: the calls table and the hits file get the
    /// footer and move into place. A session whose calls had no hits
    /// still gets its (empty) hits file.
    pub fn finish(self) -> Result<(), String> {
        let Session { path, layout, inner } = self;
        let mut inner = inner.into_inner().unwrap_or_else(|e| e.into_inner());
        let meta = serde_json::json!({
            "sorted": ["run", "query_index", "subject_rank", "hsp_rank"],
            "argsets": inner.argsets,
        })
        .to_string();
        let kv = vec![
            (schema::KEY_SCHEMA.to_string(), schema::SCHEMA_VERSION.to_string()),
            (schema::KEY_SESSION.to_string(), meta),
        ];
        if inner.calls.rows > 0 {
            let b = inner.calls.take()?;
            inner.calls_sink.hits(&b)?;
        }
        inner.calls_sink.finish(&kv)?;
        let hits = match inner.hits.take() {
            Some(h) => h,
            None => {
                // no rows: the columns of the calls if known, else the core
                let hs = match layout.into_inner() {
                    Some((_, hs)) => hs,
                    None => {
                        let core: Vec<&str> = schema::CORE.iter().map(|c| c.0).collect();
                        schema::schema(&core, HashMap::new())?
                    }
                };
                sink::create(super::Format::Parquet, &path, hs, None)?
            }
        };
        hits.finish(&kv)
    }
}

/// A session store's calls table: `<path>.calls`.
pub fn calls_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".calls");
    PathBuf::from(s)
}
