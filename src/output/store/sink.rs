//! Where result tables go: Parquet (zstd, row-group statistics, declared
//! sort order), Arrow IPC (the Feather v2 file format, zstd buffers) or
//! SQLite (one transaction per batch, indexes made at the end). All three
//! take the same Arrow record batches, so a file converts losslessly.
//!
//! Every sink writes `<path>.partial` (and its companion) and renames on
//! [`Sink::finish`]: a failed or killed run never leaves a file that looks
//! complete. The `queries` table is optional (`-query-table`): Parquet and
//! Arrow files keep it in a companion file of the same format,
//! [`companion`]; SQLite keeps it as a second table in the same file.

use arrow_array::{Array, RecordBatch};
use arrow_schema::{DataType, SchemaRef};
use std::path::{Path, PathBuf};
use std::sync::Arc;

use super::schema;

/// A database result format.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Format {
    Parquet,
    /// Arrow IPC file format (Feather v2)
    Arrow,
    Sqlite,
}

impl Format {
    /// `parquet`, `arrow` / `feather` / `ipc`, `sqlite` / `sqlite3`.
    pub fn from_name(s: &str) -> Option<Format> {
        Some(match s.to_ascii_lowercase().as_str() {
            "parquet" | "pq" => Format::Parquet,
            "arrow" | "feather" | "ipc" => Format::Arrow,
            "sqlite" | "sqlite3" => Format::Sqlite,
            _ => return None,
        })
    }

    /// By extension: `.parquet` / `.pq`, `.arrow` / `.feather` / `.ipc`,
    /// `.sqlite` / `.sqlite3` / `.db`.
    pub fn from_path(p: &Path) -> Option<Format> {
        let e = p.extension()?.to_str()?.to_ascii_lowercase();
        if e == "db" {
            return Some(Format::Sqlite);
        }
        Format::from_name(&e)
    }

    /// By the file's first bytes.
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

/// The companion file holding the `queries` table of a Parquet or Arrow
/// result file: `<path>.queries`, in the same format. (Not `x.queries.parquet`:
/// a `*.parquet` glob would then read two different tables as one.)
pub fn companion(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".queries");
    PathBuf::from(s)
}

fn partial(path: &Path) -> PathBuf {
    let mut s = path.as_os_str().to_owned();
    s.push(".partial");
    PathBuf::from(s)
}

/// A result file being written.
pub trait Sink: Send {
    /// Rows of the `hits` table (its schema as given at creation).
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String>;
    /// Rows of the `queries` table (an error when the sink has none).
    fn queries(&mut self, b: &RecordBatch) -> Result<(), String>;
    /// Writes the file-level metadata `kv`, closes and renames into place.
    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String>;
    /// Ends a segment of the order index ([`schema::KEY_ORDER`]) in the
    /// `hits` (or `queries`) table: Parquet closes the row group in
    /// progress, so the next rows start a new one. Arrow writes every
    /// batch as its own record batch already; SQLite has no layout to keep.
    fn end_segment(&mut self, _queries: bool) -> Result<(), String> {
        Ok(())
    }
}

/// A sink for `path` in `fmt`. `hits` / `queries`: the tables' schemas
/// (`queries` `None`: no queries table); their metadata is written at the
/// start where the format needs it then (Arrow IPC's schema);
/// [`Sink::finish`]'s `kv` is the complete set.
pub fn create(fmt: Format, path: &Path, hits: SchemaRef, queries: Option<SchemaRef>) -> Result<Box<dyn Sink>, String> {
    Ok(match fmt {
        Format::Parquet => Box::new(ParquetSink::new(path, hits, queries, "hits")?),
        Format::Arrow => Box::new(IpcSink::new(path, hits, queries)?),
        Format::Sqlite => Box::new(SqliteSink::new(path, &hits, queries.as_ref())?),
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
    hits: parquet::arrow::ArrowWriter<std::io::BufWriter<std::fs::File>>,
    queries: Option<parquet::arrow::ArrowWriter<std::io::BufWriter<std::fs::File>>>,
}

/// No `sorting_columns`: a search writes the queries in the order their
/// parts finish (each query's rows together, in BLAST's order), so the
/// rows are not sorted by `query_index`; readers sort (`results::view`).
fn parquet_props(table: &str) -> parquet::file::properties::WriterProperties {
    use parquet::basic::{Compression, ZstdLevel};
    use parquet::file::metadata::KeyValue;
    use parquet::file::properties::{EnabledStatistics, WriterProperties};
    let mut p = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3).unwrap()))
        .set_max_row_group_row_count(Some(1 << 20))
        .set_statistics_enabled(EnabledStatistics::Page)
        .set_key_value_metadata(Some(vec![KeyValue::new(schema::KEY_TABLE.into(), table.to_string())]));
    // per-row strings: dictionaries only waste time
    for c in ["btop", "qseq", "sseq", "cigar", "cigar_eqx"] {
        p = p.set_column_dictionary_enabled(c.into(), false);
    }
    p.build()
}

impl ParquetSink {
    fn new(path: &Path, hits: SchemaRef, queries: Option<SchemaRef>, table: &str) -> Result<Self, String> {
        let open = |p: &Path, s: SchemaRef, table: &str| {
            let props = parquet_props(table);
            // the footer's key/value map holds the metadata (at finish)
            let s = Arc::new(s.as_ref().clone().with_metadata(std::collections::HashMap::<String, String>::new()));
            parquet::arrow::ArrowWriter::try_new(create_file(&partial(p))?, s, Some(props)).map_err(|e| e.to_string())
        };
        Ok(ParquetSink {
            hits: open(path, hits, table)?,
            queries: queries.map(|q| open(&companion(path), q, "queries")).transpose()?,
            path: path.to_path_buf(),
        })
    }
}

/// A Parquet file holding one table of `schema` named `table` (written
/// through [`Sink::hits`]): a library session's `calls` companion.
pub fn parquet_table(path: &Path, schema: SchemaRef, table: &str) -> Result<Box<dyn Sink>, String> {
    Ok(Box::new(ParquetSink::new(path, schema, None, table)?))
}

impl Sink for ParquetSink {
    fn hits(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.hits.write(b).map_err(|e| e.to_string())
    }

    fn queries(&mut self, b: &RecordBatch) -> Result<(), String> {
        self.queries.as_mut().ok_or_else(no_queries)?.write(b).map_err(|e| e.to_string())
    }

    fn end_segment(&mut self, queries: bool) -> Result<(), String> {
        let w = if queries { self.queries.as_mut().ok_or_else(no_queries)? } else { &mut self.hits };
        w.flush().map_err(|e| e.to_string())
    }

    fn finish(self: Box<Self>, kv: &[(String, String)]) -> Result<(), String> {
        use parquet::file::metadata::KeyValue;
        let ParquetSink { path, hits, queries } = *self;
        let has_q = queries.is_some();
        for mut w in std::iter::once(hits).chain(queries) {
            for (k, v) in kv {
                w.append_key_value_metadata(KeyValue::new(k.clone(), v.clone()));
            }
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

    /// The schema metadata was written at the start; `kv` (complete, e.g.
    /// with the finish time) goes into the file footer's custom metadata,
    /// which readers here prefer.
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
// SQLite

struct SqliteSink {
    path: PathBuf,
    db: rusqlite::Connection,
    hits_cols: Vec<String>,
    /// `None`: no queries table
    query_cols: Option<Vec<String>>,
}

/// A column name as an SQL identifier.
pub(crate) fn ident(s: &str) -> String {
    format!("\"{}\"", s.replace('"', "\"\""))
}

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

impl SqliteSink {
    fn new(path: &Path, hits: &SchemaRef, queries: Option<&SchemaRef>) -> Result<Self, String> {
        let p = partial(path);
        let _ = std::fs::remove_file(&p);
        let db = rusqlite::Connection::open(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        // the file is renamed into place only when complete: no journal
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
        // the runs as a table too (the `meta` row is the lossless copy)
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
