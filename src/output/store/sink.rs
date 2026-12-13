//! Output sinks for result tables: Parquet, Arrow IPC (Feather v2), SQLite
//! or memory. All take the same Arrow record batches, so files convert
//! between formats without loss.
//!
//! Files are written as `<path>.<pid>.partial` and renamed on [`Sink::finish`],
//! so a failed or killed run never leaves a file that looks complete. The
//! optional `queries` table goes into a [`companion`] file for Parquet and
//! Arrow, and into a second table for SQLite.

use arrow_array::RecordBatch;
#[cfg(feature = "sqlite")]
use arrow_array::Array;
#[cfg(feature = "sqlite")]
use arrow_schema::DataType;
use arrow_schema::SchemaRef;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::pq::{self, Encoded, Encoder};
use super::schema;

/// A result file format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Parquet,
    /// Arrow IPC file format (Feather v2).
    Arrow,
    Sqlite,
}

impl Format {
    /// Format from a name such as `parquet`, `feather` or `sqlite`.
    pub fn from_name(s: &str) -> Option<Format> {
        Some(match s.to_ascii_lowercase().as_str() {
            "parquet" | "pq" => Format::Parquet,
            "arrow" | "feather" | "ipc" => Format::Arrow,
            "sqlite" | "sqlite3" => Format::Sqlite,
            _ => return None,
        })
    }

    /// Format from the file extension.
    pub fn from_path(p: &Path) -> Option<Format> {
        let e = p.extension()?.to_str()?.to_ascii_lowercase();
        if e == "db" {
            return Some(Format::Sqlite);
        }
        Format::from_name(&e)
    }

    /// Format from the file's magic bytes.
    pub fn detect(p: &Path) -> Result<Format, String> {
        use std::io::Read;
        let mut head = [0u8; 16];
        let mut f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
        let n = f.read(&mut head).map_err(|e| format!("{}: {e}", p.display()))?;
        let h = &head[..n];
        if h.starts_with(b"PAR1") {
            Ok(Format::Parquet)
        } else if h.starts_with(b"ARROW1") {
            Ok(Format::Arrow)
        } else if h.starts_with(b"SQLite format 3\0") {
            Ok(Format::Sqlite)
        } else {
            Err(format!("{}: not a Parquet, Arrow or SQLite file", p.display()))
        }
    }

    pub fn name(self) -> &'static str {
        match self {
            Format::Parquet => "parquet",
            Format::Arrow => "arrow",
            Format::Sqlite => "sqlite",
        }
    }
}

/// Path of the file holding the `queries` table of a Parquet or Arrow
/// result, `<path>.queries`. Not `x.queries.parquet`, because a
/// `*.parquet` glob would then read two different tables as one.
pub fn companion(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".queries");
    PathBuf::from(s)
}

/// `<path>.<pid>.partial`, where a file is written before it is renamed
/// into place. The process id keeps runs writing the same path at once
/// from sharing (and corrupting) one partial file.
pub(crate) fn partial(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(format!(".{}.partial", std::process::id()));
    PathBuf::from(s)
}

/// A result file being written.
pub trait Sink: Send {
    /// Writes rows of the `hits` table.
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String>;
    /// Writes rows of the `queries` table. Errors if the sink has none.
    fn queries(&mut self, b: &RecordBatch) -> Result<(), String>;
    /// Writes the file-level metadata `kv`, closes and renames into place.
    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String>;
    /// Ends a segment of the order index ([`schema::KEY_ORDER`]). Parquet
    /// closes the current row group. Arrow already writes each batch
    /// separately, and SQLite has no layout to keep.
    fn end_segment(&mut self, _queries: bool) -> Result<(), String> {
        Ok(())
    }
    /// Encoders for the hits and queries tables, if this sink accepts row
    /// groups encoded on other threads (Parquet only).
    fn encoders(&self) -> Option<(Arc<Encoder>, Option<Arc<Encoder>>)> {
        None
    }
    /// Appends row groups made by [`Self::encoders`].
    fn encoded(&mut self, _queries: bool, _e: Encoded) -> Result<(), String> {
        Err("this format takes no encoded row groups".into())
    }
}

/// Creates a sink for `path`. `queries` is `None` when there is no queries
/// table. Schema metadata is written up front where the format needs it
/// (Arrow IPC), but the complete set is the `kv` given to [`Sink::finish`].
pub fn create(fmt: Format, path: &Path, hits: SchemaRef, queries: Option<SchemaRef>) -> Result<Box<dyn Sink>, String> {
    Ok(match fmt {
        Format::Parquet => Box::new(ParquetSink::new(path, hits, queries, "hits")?),
        Format::Arrow => Box::new(IpcSink::new(path, hits, queries)?),
        #[cfg(feature = "sqlite")]
        Format::Sqlite => Box::new(SqliteSink::new(path, &hits, queries.as_ref())?),
        #[cfg(not(feature = "sqlite"))]
        Format::Sqlite => return Err(crate::no_sqlite("the sqlite result format")),
    })
}

fn create_file(p: &Path) -> Result<std::io::BufWriter<std::fs::File>, String> {
    std::fs::File::create(p).map(|f| std::io::BufWriter::with_capacity(1 << 20, f)).map_err(|e| format!("{}: {e}", p.display()))
}

fn no_queries() -> String {
    "this file has no queries table".into()
}

fn rename(from: &Path, to: &Path) -> Result<(), String> {
    std::fs::rename(from, to).map_err(|e| format!("cannot move {} to {}: {e}", from.display(), to.display()))
}

// ---------------------------------------------------------------------------
// Parquet

struct ParquetSink {
    path: PathBuf,
    hits: PqTable,
    queries: Option<PqTable>,
}

/// One Parquet file being written. The encoder is shared with threads that
/// encode row groups ([`Sink::encoders`]).
struct PqTable {
    fw: parquet::file::writer::SerializedFileWriter<std::io::BufWriter<std::fs::File>>,
    enc: Arc<Encoder>,
    open: Option<pq::Group>,
}

impl PqTable {
    fn new(p: &Path, s: &SchemaRef, table: &str) -> Result<Self, String> {
        let (enc, fw) = Encoder::open(create_file(&partial(p))?, s, table)?;
        Ok(PqTable { fw, enc: Arc::new(enc), open: None })
    }

    /// Writes into the open row group and closes it at the row group limit,
    /// as `ArrowWriter::write` does.
    fn write(&mut self, b: &RecordBatch) -> Result<(), String> {
        let max = self.enc.max_rows();
        let mut at = 0;
        while at < b.num_rows() {
            let g = match self.open.as_mut() {
                Some(g) => g,
                None => self.open.insert(self.enc.group()?),
            };
            let n = (b.num_rows() - at).min(max - g.rows);
            g.write(&self.enc, &b.slice(at, n))?;
            at += n;
            if g.rows >= max {
                self.flush()?;
            }
        }
        Ok(())
    }

    /// Closes the open row group.
    fn flush(&mut self) -> Result<(), String> {
        match self.open.take() {
            Some(g) => Encoded::Chunks(vec![g.close()?]).append(&mut self.fw),
            None => Ok(()),
        }
    }

    fn append(&mut self, e: Encoded) -> Result<(), String> {
        self.flush()?;
        e.append(&mut self.fw)
    }

    fn finish(mut self, kv: &[(String, String)]) -> Result<(), String> {
        use parquet::file::metadata::KeyValue;
        self.flush()?;
        for (k, v) in kv {
            self.fw.append_key_value_metadata(KeyValue::new(k.clone(), v.clone()));
        }
        self.fw.into_inner().map_err(|e| e.to_string())?.into_inner().map_err(|e| e.to_string())?.sync_all().ok();
        Ok(())
    }
}

impl ParquetSink {
    fn new(path: &Path, hits: SchemaRef, queries: Option<SchemaRef>, table: &str) -> Result<Self, String> {
        Ok(ParquetSink {
            hits: PqTable::new(path, &hits, table)?,
            queries: queries.map(|q| PqTable::new(&companion(path), &q, "queries")).transpose()?,
            path: path.to_path_buf(),
        })
    }

    fn table(&mut self, queries: bool) -> Result<&mut PqTable, String> {
        if queries { self.queries.as_mut().ok_or_else(no_queries) } else { Ok(&mut self.hits) }
    }
}

/// A Parquet file with a single table, written through [`Sink::hits`].
/// Used for a session's `calls` table.
pub fn parquet_table(path: &Path, schema: SchemaRef, table: &str) -> Result<Box<dyn Sink>, String> {
    Ok(Box::new(ParquetSink::new(path, schema, None, table)?))
}

impl Sink for ParquetSink {
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.hits.write(b)
    }

    fn queries(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.table(true)?.write(b)
    }

    fn end_segment(&mut self, queries: bool) -> Result<(), String> {
        self.table(queries)?.flush()
    }

    fn encoders(&self) -> Option<(Arc<Encoder>, Option<Arc<Encoder>>)> {
        Some((self.hits.enc.clone(), self.queries.as_ref().map(|q| q.enc.clone())))
    }

    fn encoded(&mut self, queries: bool, e: Encoded) -> Result<(), String> {
        self.table(queries)?.append(e)
    }

    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String> {
        let ParquetSink { path, hits, queries } = *self;
        let has_q = queries.is_some();
        hits.finish(kv)?;
        if let Some(q) = queries {
            q.finish(kv)?;
        }
        if has_q {
            let q = companion(&path);
            rename(&partial(&q), &q)?;
        }
        rename(&partial(&path), &path)
    }
}

// ---------------------------------------------------------------------------
// Arrow IPC

struct IpcSink {
    path: PathBuf,
    hits: arrow_ipc::writer::FileWriter<std::io::BufWriter<std::fs::File>>,
    queries: Option<arrow_ipc::writer::FileWriter<std::io::BufWriter<std::fs::File>>>,
}

impl IpcSink {
    fn new(path: &Path, hits: SchemaRef, queries: Option<SchemaRef>) -> Result<Self, String> {
        use arrow_ipc::writer::{FileWriter, IpcWriteOptions};
        let open = |p: &Path, s: &SchemaRef, table: &str| -> Result<FileWriter<_>, String> {
            let o = IpcWriteOptions::default()
                .try_with_compression(Some(arrow_ipc::CompressionType::ZSTD))
                .map_err(|e| e.to_string())?;
            let mut meta = s.metadata().clone();
            meta.insert(schema::KEY_TABLE.to_string(), table.to_string());
            let s = s.as_ref().clone().with_metadata(meta);
            FileWriter::try_new_with_options(create_file(&partial(p))?, &s, o).map_err(|e| e.to_string())
        };
        Ok(IpcSink {
            hits: open(path, &hits, "hits")?,
            queries: queries.map(|q| open(&companion(path), &q, "queries")).transpose()?,
            path: path.to_path_buf(),
        })
    }
}

impl Sink for IpcSink {
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.hits.write(b).map_err(|e| e.to_string())
    }

    fn queries(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.queries.as_mut().ok_or_else(no_queries)?.write(b).map_err(|e| e.to_string())
    }

    /// Schema metadata was written at the start. The complete `kv`, which
    /// includes the finish time, goes into the footer's custom metadata,
    /// and our readers prefer it.
    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String> {
        let IpcSink { path, hits, queries } = *self;
        let has_q = queries.is_some();
        for mut w in std::iter::once(hits).chain(queries) {
            for (k, v) in kv {
                w.write_metadata(k.clone(), v.clone());
            }
            w.finish().map_err(|e| e.to_string())?;
            w.into_inner().map_err(|e| e.to_string())?.into_inner().map_err(|e| e.to_string())?.sync_all().ok();
        }
        if has_q {
            let q = companion(&path);
            rename(&partial(&q), &q)?;
        }
        rename(&partial(&path), &path)
    }
}

// ---------------------------------------------------------------------------
// memory

/// Result tables kept in memory, for library callers that want no file.
/// Batches are in completion order; see [`MemoryTables::into_query_order`].
#[derive(Default)]
pub struct MemoryTables {
    pub hits: Vec<RecordBatch>,
    pub queries: Vec<RecordBatch>,
    pub kv: Vec<(String, String)>,
    pub finished: bool,
}

impl MemoryTables {
    /// Puts the tables in BLAST's order. Each batch covers a contiguous
    /// range of query records with all their rows, so sorting batches by
    /// their first `query_index` is enough and nothing is copied.
    pub fn into_query_order(mut self) -> Result<Self, String> {
        for t in [&mut self.hits, &mut self.queries] {
            t.retain(|b| b.num_rows() > 0);
            let mut keyed = t
                .drain(..)
                .map(|b| first_query_index(&b).map(|k| (k, b)))
                .collect::<Result<Vec<_>, String>>()?;
            keyed.sort_by_key(|(k, _)| *k);
            t.extend(keyed.into_iter().map(|(_, b)| b));
        }
        Ok(self)
    }
}

fn first_query_index(b: &RecordBatch) -> Result<u32, String> {
    use arrow_array::cast::AsArray;
    let c = b.column_by_name("query_index").ok_or("a result batch without query_index")?;
    let v = c.as_primitive_opt::<arrow_array::types::UInt32Type>().ok_or("query_index is not UInt32")?;
    Ok(v.value(0))
}

struct MemorySink {
    out: Arc<std::sync::Mutex<MemoryTables>>,
    has_queries: bool,
}

/// A sink that keeps the tables in memory, uncompressed, until the caller
/// takes them from the returned handle after the writer finishes.
pub fn memory(queries: bool) -> (Box<dyn Sink>, Arc<std::sync::Mutex<MemoryTables>>) {
    let out: Arc<std::sync::Mutex<MemoryTables>> = Default::default();
    (Box::new(MemorySink { out: out.clone(), has_queries: queries }), out)
}

impl Sink for MemorySink {
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.out.lock().unwrap_or_else(|e| e.into_inner()).hits.push(b.clone());
        Ok(())
    }

    fn queries(&mut self, b: &RecordBatch) -> Result<(), String> {
        if !self.has_queries {
            return Err(no_queries());
        }
        self.out.lock().unwrap_or_else(|e| e.into_inner()).queries.push(b.clone());
        Ok(())
    }

    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String> {
        let mut t = self.out.lock().unwrap_or_else(|e| e.into_inner());
        t.kv = kv.to_vec();
        t.finished = true;
        Ok(())
    }
}

// ---------------------------------------------------------------------------
// SQLite (feature "sqlite")

#[cfg(feature = "sqlite")]
struct SqliteSink {
    path: PathBuf,
    db: rusqlite::Connection,
    hits_cols: Vec<String>,
    /// `None` if there is no queries table.
    query_cols: Option<Vec<String>>,
}

/// Quotes a column name as an SQL identifier.
#[cfg(feature = "sqlite")]
pub(crate) fn ident(s: &str) -> String {
    format!("\"{}\"", s.replace('"', "\"\""))
}

#[cfg(feature = "sqlite")]
fn sql_cols(s: &SchemaRef) -> Result<String, String> {
    s.fields()
        .iter()
        .map(|f| {
            let t = schema::ty_of(f.name()).ok_or_else(|| format!("unknown column {}", f.name()))?;
            Ok(format!("{} {}", ident(f.name()), t.sql()))
        })
        .collect::<Result<Vec<_>, String>>()
        .map(|v| v.join(", "))
}

#[cfg(feature = "sqlite")]
impl SqliteSink {
    fn new(path: &Path, hits: &SchemaRef, queries: Option<&SchemaRef>) -> Result<Self, String> {
        let p = partial(path);
        let _ = std::fs::remove_file(&p);
        let db = rusqlite::Connection::open(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        // No journal needed, since the file is only renamed into place
        // when complete.
        db.execute_batch("PRAGMA journal_mode = OFF; PRAGMA synchronous = OFF; PRAGMA page_size = 65536;")
            .map_err(|e| e.to_string())?;
        let mut ddl = format!("CREATE TABLE hits ({}); CREATE TABLE meta (key TEXT PRIMARY KEY, value TEXT);", sql_cols(hits)?);
        if let Some(q) = queries {
            ddl += &format!(" CREATE TABLE queries ({});", sql_cols(q)?);
        }
        db.execute_batch(&ddl).map_err(|e| e.to_string())?;
        let names = |s: &SchemaRef| s.fields().iter().map(|f| f.name().clone()).collect::<Vec<_>>();
        Ok(SqliteSink { path: path.to_path_buf(), db, hits_cols: names(hits), query_cols: queries.map(names) })
    }

    fn insert(&mut self, table: &str, cols: &[String], b: &RecordBatch) -> Result<(), String> {
        use arrow_array::cast::AsArray;
        use arrow_array::types::*;
        use rusqlite::types::{ToSqlOutput, Value, ValueRef};
        let sql = format!(
            "INSERT INTO {table} ({}) VALUES ({})",
            cols.iter().map(|c| ident(c)).collect::<Vec<_>>().join(", "),
            vec!["?"; cols.len()].join(", ")
        );
        let tx = self.db.transaction().map_err(|e| e.to_string())?;
        {
            let mut st = tx.prepare_cached(&sql).map_err(|e| e.to_string())?;
            let arrays: Vec<&dyn Array> = cols
                .iter()
                .map(|c| b.column_by_name(c).map(|a| a.as_ref()).ok_or_else(|| format!("batch lacks column {c}")))
                .collect::<Result<_, _>>()?;
            let mut vals: Vec<ToSqlOutput> = Vec::with_capacity(cols.len());
            for row in 0..b.num_rows() {
                vals.clear();
                for a in &arrays {
                    vals.push(if a.is_null(row) {
                        ToSqlOutput::Owned(Value::Null)
                    } else {
                        match a.data_type() {
                            DataType::UInt32 => ToSqlOutput::Owned(Value::Integer(a.as_primitive::<UInt32Type>().value(row) as i64)),
                            DataType::Int32 => ToSqlOutput::Owned(Value::Integer(a.as_primitive::<Int32Type>().value(row) as i64)),
                            DataType::Int64 => ToSqlOutput::Owned(Value::Integer(a.as_primitive::<Int64Type>().value(row))),
                            DataType::Float64 => ToSqlOutput::Owned(Value::Real(a.as_primitive::<Float64Type>().value(row))),
                            DataType::Utf8 => ToSqlOutput::Borrowed(ValueRef::Text(a.as_string::<i32>().value(row).as_bytes())),
                            t => return Err(format!("column type {t} cannot be stored")),
                        }
                    });
                }
                st.execute(rusqlite::params_from_iter(vals.iter())).map_err(|e| e.to_string())?;
            }
        }
        tx.commit().map_err(|e| e.to_string())
    }
}

#[cfg(feature = "sqlite")]
impl Sink for SqliteSink {
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String> {
        let cols = std::mem::take(&mut self.hits_cols);
        let r = self.insert("hits", &cols, b);
        self.hits_cols = cols;
        r
    }

    fn queries(&mut self, b: &RecordBatch) -> Result<(), String> {
        let cols = self.query_cols.take().ok_or_else(no_queries)?;
        let r = self.insert("queries", &cols, b);
        self.query_cols = Some(cols);
        r
    }

    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String> {
        let SqliteSink { path, db, hits_cols, query_cols } = *self;
        let e = |e: rusqlite::Error| e.to_string();
        let has = |c: &str| hits_cols.iter().any(|x| x == c);
        let mut idx = vec!["CREATE INDEX hits_query ON hits (run, query_index);".to_string()];
        for c in ["qseqid", "sseqid", "qaccver", "saccver"] {
            if has(c) {
                idx.push(format!("CREATE INDEX hits_{c} ON hits ({c});"));
            }
        }
        if query_cols.is_some() {
            idx.push("CREATE INDEX queries_query ON queries (run, query_index);".into());
        }
        db.execute_batch(&idx.join("\n")).map_err(e)?;
        {
            let mut st = db.prepare("INSERT INTO meta (key, value) VALUES (?1, ?2)").map_err(e)?;
            for (k, v) in kv {
                st.execute([k, v]).map_err(e)?;
            }
        }
        // Runs as a table for convenience; the `meta` row is the lossless copy.
        db.execute_batch(
            "CREATE TABLE runs (run INTEGER PRIMARY KEY, program TEXT, task TEXT, version TEXT, source TEXT, \
             database TEXT, started TEXT, finished TEXT, metadata TEXT);",
        )
        .map_err(e)?;
        if let Some((_, v)) = kv.iter().find(|(k, _)| k == schema::KEY_RUNS) {
            let runs: Vec<serde_json::Value> = serde_json::from_str(v).map_err(|e| format!("runs metadata: {e}"))?;
            let mut st = db.prepare("INSERT INTO runs VALUES (?1, ?2, ?3, ?4, ?5, ?6, ?7, ?8, ?9)").map_err(e)?;
            for (i, r) in runs.iter().enumerate() {
                let s = |k: &str| r.get(k).and_then(|v| v.as_str()).map(String::from);
                let db_arg = r.get("database").and_then(|d| d.get("arg")).and_then(|v| v.as_str()).map(String::from);
                st.execute(rusqlite::params![i as i64, s("program"), s("task"), s("version"), s("source"), db_arg,
                                             s("started"), s("finished"), r.to_string()])
                    .map_err(e)?;
            }
        }
        db.close().map_err(|(_, err)| err.to_string())?;
        rename(&partial(&path), &path)
    }
}
