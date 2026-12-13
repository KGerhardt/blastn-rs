//! A session store: one Parquet file collecting the results of many
//! library calls, such as a series of rmblastn calls. Each call is
//! appended whole and numbered (`run`) in append order. Since a call's
//! rows arrive complete and in BLAST's order, the file ends up sorted by
//! (run, query_index, subject_rank, hsp_rank) without an order index.
//!
//! All calls must use the same `-outfmt` columns as the first. A second
//! file, `<path>.calls`, has one row per call, including calls without
//! hits. The footer ([`schema::KEY_SESSION`]) records the sort order and
//! the distinct argument sets.

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::{Arc, Mutex, OnceLock};

use arrow_array::{ArrayRef, RecordBatch, UInt32Array};
use arrow_schema::SchemaRef;

use super::build::Builders;
use super::schema;
use super::sink::{self, Sink};
use crate::cli::frontend::Resolved;

/// One call's rows, built by [`crate::repeatmasker::rmblastn::call_hits_rows`]
/// for [`Session::append`].
pub struct CallRows {
    pub(crate) hits: Vec<RecordBatch>,
    pub(crate) rows: u64,
    pub(crate) db: String,
    pub(crate) query_records: u32,
    pub(crate) query_length: u64,
    /// The call's arguments without `-query` and `-out`.
    pub(crate) argset: Vec<String>,
    /// Resolved options as JSON.
    pub(crate) options: String,
}

impl CallRows {
    /// Size of the held Arrow buffers in bytes, for callers that hold calls
    /// before appending them and need to count memory.
    pub fn bytes(&self) -> usize {
        self.hits.iter().map(|b| b.get_array_memory_size()).sum()
    }

    /// Number of rows.
    pub fn rows(&self) -> u64 {
        self.rows
    }
}

/// A session store shared by all calls of a run. Appends are serialised.
pub struct Session {
    path: PathBuf,
    /// `-outfmt` columns and schema, fixed by the first call that builds
    /// rows.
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

/// Rows per written batch of the calls table.
const CALLS_ROWS: usize = 1 << 16;

impl Session {
    /// Opens a session store at `path`. The file is written as
    /// `<path>.<pid>.partial` and moved into place by [`Self::finish`].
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

    /// The session's hits schema. Errors if this call asks for different
    /// columns than the first call.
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

    /// Appends one call's rows under the caller's `key` and returns its
    /// `run` number.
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
            // Rows arrive with run 0; the real number is set here.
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

    /// Writes the footers and moves both files into place. A session with
    /// no hits still gets an empty hits file.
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
                // No rows. Use the calls' columns if known, else the core set.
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

/// Path of a session's calls table, `<path>.calls`.
pub fn calls_path(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".calls");
    PathBuf::from(s)
}
