//! Reading result files. Opens Parquet, Arrow IPC or SQLite results (the
//! format is detected) or imports BLAST text output into the same tables,
//! and filters, summarises, converts, merges and renders them as text.
//!
//! ```no_run
//! use blast_rs::results::{Results, Filter};
//! let r = Results::open("hits.parquet")?;
//! let good = r.read(&Filter { max_evalue: Some(1e-10), ..Default::default() })?;
//! let best = blast_rs::results::best_hits(&r, &Filter::default(), 1, false)?;
//! let mut text = Vec::new();
//! blast_rs::results::view(&r, "6 std", &mut text)?;
//! # Ok::<(), String>(())
//! ```
//!
//! [`Results`] is an opened file and [`Filter`] selects rows and columns.
//! [`best_hits`], [`subject_summary`] and [`query_coverage`] answer common
//! questions as tables. [`convert`] and [`merge`] write new files, [`view()`]
//! renders `-outfmt 6/7/10/20`, SAM or PAF, and [`import()`] reads BLAST
//! tabular, SAM and PAF text.

mod analysis;
pub mod import;
mod pairwise;
mod view;

pub use analysis::{best_hits, convert, differences, merge, query_coverage, subject_summary, write};
pub use import::{TextFormat, import};
pub use view::{ViewOptions, view, view_with};

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int32Type, UInt32Type};
use arrow_array::{Array, BooleanArray, RecordBatch};
use arrow_schema::SchemaRef;
use std::collections::HashMap;
use std::ops::Range;
use std::path::{Path, PathBuf};

#[cfg(feature = "sqlite")]
use crate::output::store::build::Builders;
pub use crate::output::store::{Format, schema};

/// Which rows and columns to read. All conditions must hold. Ids match any
/// of the file's id columns (qseqid, qaccver or qacc for queries, and the
/// s* equivalents for subjects).
#[derive(Clone, Debug, Default)]
pub struct Filter {
    /// Columns to return, or all. `cigar` and `cigar_eqx` can be requested
    /// when the file has `btop`.
    pub columns: Option<Vec<String>>,
    pub queries: Option<Vec<String>>,
    pub subjects: Option<Vec<String>>,
    pub max_evalue: Option<f64>,
    pub min_bitscore: Option<f64>,
    pub min_pident: Option<f64>,
    pub min_length: Option<u32>,
    /// Keep HSPs overlapping this query interval (1-based, inclusive).
    pub query_range: Option<(u32, u32)>,
    /// Keep HSPs overlapping this subject interval (1-based, inclusive,
    /// either strand).
    pub subject_range: Option<(u32, u32)>,
}

impl Filter {
    fn is_empty(&self) -> bool {
        self.queries.is_none() && self.subjects.is_none() && self.max_evalue.is_none() && self.min_bitscore.is_none()
            && self.min_pident.is_none() && self.min_length.is_none() && self.query_range.is_none()
            && self.subject_range.is_none()
    }

    fn needs(&self, schema: &SchemaRef) -> Vec<String> {
        let mut v: Vec<&str> = Vec::new();
        if self.queries.is_some() {
            v.extend(["qseqid", "qaccver", "qacc"]);
        }
        if self.subjects.is_some() {
            v.extend(["sseqid", "saccver", "sacc"]);
        }
        if self.max_evalue.is_some() {
            v.push("evalue");
        }
        if self.min_bitscore.is_some() {
            v.push("bitscore");
        }
        if self.min_pident.is_some() {
            v.push("pident");
        }
        if self.min_length.is_some() {
            v.push("length");
        }
        if self.query_range.is_some() {
            v.extend(["qstart", "qend"]);
        }
        if self.subject_range.is_some() {
            v.extend(["sstart", "send"]);
        }
        v.into_iter().filter(|c| schema.index_of(c).is_ok()).map(String::from).collect()
    }

    fn mask(&self, b: &RecordBatch) -> Result<BooleanArray, String> {
        let n = b.num_rows();
        let mut keep = vec![true; n];
        let ids = |names: &[&str], want: &[String], keep: &mut [bool]| -> Result<(), String> {
            let cols: Vec<_> = names.iter().filter_map(|c| b.column_by_name(c)).map(|a| a.as_string::<i32>()).collect();
            if cols.is_empty() {
                return Err(format!("the file has no id column ({})", names.join(", ")));
            }
            let want: std::collections::HashSet<&str> = want.iter().map(|s| s.as_str()).collect();
            for (i, k) in keep.iter_mut().enumerate() {
                *k &= cols.iter().any(|c| c.is_valid(i) && want.contains(c.value(i)));
            }
            Ok(())
        };
        if let Some(q) = &self.queries {
            ids(&["qseqid", "qaccver", "qacc"], q, &mut keep)?;
        }
        if let Some(s) = &self.subjects {
            ids(&["sseqid", "saccver", "sacc"], s, &mut keep)?;
        }
        let f64col = |name: &str| -> Result<_, String> {
            b.column_by_name(name).map(|a| a.as_primitive::<Float64Type>()).ok_or_else(|| format!("the file has no {name} column"))
        };
        let u32col = |name: &str| -> Result<_, String> {
            b.column_by_name(name).map(|a| a.as_primitive::<UInt32Type>()).ok_or_else(|| format!("the file has no {name} column"))
        };
        let mut num = |name: &str, ok: &dyn Fn(f64) -> bool| -> Result<(), String> {
            let a = f64col(name)?;
            for (i, k) in keep.iter_mut().enumerate() {
                *k &= a.is_valid(i) && ok(a.value(i));
            }
            Ok(())
        };
        if let Some(x) = self.max_evalue {
            num("evalue", &|v| v <= x)?;
        }
        if let Some(x) = self.min_bitscore {
            num("bitscore", &|v| v >= x)?;
        }
        if let Some(x) = self.min_pident {
            num("pident", &|v| v >= x)?;
        }
        if let Some(x) = self.min_length {
            let a = u32col("length")?;
            for (i, k) in keep.iter_mut().enumerate() {
                *k &= a.is_valid(i) && a.value(i) >= x;
            }
        }
        for (range, (c1, c2)) in [(self.query_range, ("qstart", "qend")), (self.subject_range, ("sstart", "send"))] {
            if let Some((lo, hi)) = range {
                let (a, z) = (u32col(c1)?, u32col(c2)?);
                for (i, k) in keep.iter_mut().enumerate() {
                    let (x, y) = (a.value(i).min(z.value(i)), a.value(i).max(z.value(i)));
                    *k &= a.is_valid(i) && z.is_valid(i) && x <= hi && y >= lo;
                }
            }
        }
        Ok(BooleanArray::from(keep))
    }

    /// The filter as an SQL WHERE clause plus its parameters.
    #[cfg(feature = "sqlite")]
    fn sql(&self, schema: &SchemaRef) -> (String, Vec<rusqlite::types::Value>) {
        use rusqlite::types::Value as V;
        let mut w: Vec<String> = Vec::new();
        let mut p: Vec<V> = Vec::new();
        let has = |c: &str| schema.index_of(c).is_ok();
        let ids = |names: &[&str], want: &[String], w: &mut Vec<String>, p: &mut Vec<V>| {
            let cols: Vec<&&str> = names.iter().filter(|c| has(c)).collect();
            let list = vec!["?"; want.len()].join(",");
            let one: Vec<String> = cols.iter().map(|c| format!("{c} IN ({list})")).collect();
            for _ in &cols {
                p.extend(want.iter().map(|s| V::Text(s.clone())));
            }
            w.push(if one.is_empty() { "0".into() } else { format!("({})", one.join(" OR ")) });
        };
        if let Some(q) = &self.queries {
            ids(&["qseqid", "qaccver", "qacc"], q, &mut w, &mut p);
        }
        if let Some(s) = &self.subjects {
            ids(&["sseqid", "saccver", "sacc"], s, &mut w, &mut p);
        }
        let mut cmp = |c: &str, op: &str, v: V| {
            w.push(format!("{c} {op} ?"));
            p.push(v);
        };
        if let Some(x) = self.max_evalue {
            cmp("evalue", "<=", V::Real(x));
        }
        if let Some(x) = self.min_bitscore {
            cmp("bitscore", ">=", V::Real(x));
        }
        if let Some(x) = self.min_pident {
            cmp("pident", ">=", V::Real(x));
        }
        if let Some(x) = self.min_length {
            cmp("length", ">=", V::Integer(x as i64));
        }
        for (range, (c1, c2)) in [(self.query_range, ("qstart", "qend")), (self.subject_range, ("sstart", "send"))] {
            if let Some((lo, hi)) = range {
                w.push(format!("MIN({c1}, {c2}) <= ? AND MAX({c1}, {c2}) >= ?"));
                p.push(V::Integer(hi as i64));
                p.push(V::Integer(lo as i64));
            }
        }
        (if w.is_empty() { String::new() } else { format!(" WHERE {}", w.join(" AND ")) }, p)
    }
}

enum Backing {
    File(Format),
    /// Imported text or tables built in memory.
    Memory { hits: Vec<RecordBatch>, queries: Option<Vec<RecordBatch>> },
}

/// An opened result file, or imported text held in the same tables.
pub struct Results {
    path: PathBuf,
    backing: Backing,
    schema: SchemaRef,
    meta: HashMap<String, String>,
}

const BATCH: usize = 1 << 16;

type BatchIter = Box<dyn Iterator<Item = Result<RecordBatch, String>>>;

/// A table's rows in query order, split into units that can be read
/// independently on any thread.
pub(crate) struct OrderedUnits {
    path: PathBuf,
    src: UnitSrc,
}

enum UnitSrc {
    /// (row group, first row, row count)
    Parquet(parquet::arrow::arrow_reader::ArrowReaderMetadata, Vec<(usize, usize, usize)>),
    Arrow(Vec<usize>),
}

impl OrderedUnits {
    pub(crate) fn len(&self) -> usize {
        match &self.src {
            UnitSrc::Parquet(_, u) => u.len(),
            UnitSrc::Arrow(u) => u.len(),
        }
    }

    pub(crate) fn read(&self, k: usize) -> Result<Vec<RecordBatch>, String> {
        let path = &self.path;
        match &self.src {
            UnitSrc::Parquet(md, units) => {
                use parquet::arrow::arrow_reader::{ParquetRecordBatchReaderBuilder, RowSelection, RowSelector};
                let (g, a, n) = units[k];
                let f = std::fs::File::open(path).map_err(|e| format!("{}: {e}", path.display()))?;
                let mut b = ParquetRecordBatchReaderBuilder::new_with_metadata(f, md.clone())
                    .with_row_groups(vec![g])
                    .with_batch_size(BATCH);
                if n < md.metadata().row_group(g).num_rows() as usize {
                    b = b.with_row_selection(RowSelection::from(vec![RowSelector::skip(a), RowSelector::select(n)]));
                }
                b.build().map_err(|e| e.to_string())?.map(|r| r.map_err(|e| e.to_string())).collect()
            }
            UnitSrc::Arrow(units) => {
                let mut r = ipc_reader(path, None)?;
                r.set_index(units[k]).map_err(|e| e.to_string())?;
                r.next().ok_or_else(|| format!("{}: record batch {} missing", path.display(), units[k]))?
                    .map(|b| vec![b]).map_err(|e| e.to_string())
            }
        }
    }
}

impl Results {
    /// Opens a Parquet, Arrow IPC or SQLite result file, detected from its
    /// first bytes. For BLAST text, see [`import()`].
    pub fn open(path: impl AsRef<Path>) -> Result<Self, String> {
        let path = path.as_ref().to_path_buf();
        let fmt = Format::detect(&path)?;
        let (schema, meta) = match fmt {
            Format::Parquet => {
                let b = parquet_builder(&path)?;
                let kv = b
                    .metadata()
                    .file_metadata()
                    .key_value_metadata()
                    .map(|v| v.iter().filter_map(|k| Some((k.key.clone(), k.value.clone()?))).collect())
                    .unwrap_or_default();
                (strip_meta(b.schema()), kv)
            }
            Format::Arrow => {
                let r = ipc_reader(&path, None)?;
                let mut kv: HashMap<String, String> =
                    r.schema().metadata().iter().map(|(k, v)| (k.clone(), v.clone())).collect();
                kv.extend(r.custom_metadata().iter().map(|(k, v)| (k.clone(), v.clone())));
                (strip_meta(&r.schema()), kv)
            }
            #[cfg(not(feature = "sqlite"))]
            Format::Sqlite => return Err(crate::no_sqlite("reading a sqlite result file")),
            #[cfg(feature = "sqlite")]
            Format::Sqlite => {
                let db = sqlite(&path)?;
                let cols = sqlite_cols(&db, "hits")?;
                let refs: Vec<&str> = cols.iter().map(|s| s.as_str()).collect();
                let mut kv = HashMap::new();
                let mut st = db.prepare("SELECT key, value FROM meta").map_err(|e| e.to_string())?;
                let rows = st
                    .query_map([], |r| Ok((r.get::<_, String>(0)?, r.get::<_, String>(1)?)))
                    .map_err(|e| e.to_string())?;
                for r in rows {
                    let (k, v) = r.map_err(|e| e.to_string())?;
                    kv.insert(k, v);
                }
                (schema::schema(&refs, HashMap::new())?, kv)
            }
        };
        Ok(Results { path, backing: Backing::File(fmt), schema, meta })
    }

    /// Wraps tables already in memory. Batches must use the [`schema`]
    /// columns.
    pub fn from_batches(schema: SchemaRef, hits: Vec<RecordBatch>, queries: Option<Vec<RecordBatch>>,
                        meta: HashMap<String, String>) -> Self {
        Results { path: PathBuf::new(), backing: Backing::Memory { hits, queries }, schema: strip_meta(&schema), meta }
    }

    /// The file format, or None for in-memory tables.
    pub fn format(&self) -> Option<Format> {
        match self.backing {
            Backing::File(f) => Some(f),
            Backing::Memory { .. } => None,
        }
    }

    pub fn path(&self) -> &Path {
        &self.path
    }

    /// The hits table schema, without metadata.
    pub fn schema(&self) -> SchemaRef {
        self.schema.clone()
    }

    /// File-level metadata, including `blast_rs.schema_version` and
    /// `blast_rs.runs` (a JSON array with one object per run).
    pub fn metadata(&self) -> &HashMap<String, String> {
        &self.meta
    }

    /// Per-run metadata objects, in run order.
    pub fn runs(&self) -> Vec<serde_json::Value> {
        self.meta
            .get(schema::KEY_RUNS)
            .and_then(|s| serde_json::from_str::<Vec<serde_json::Value>>(s).ok())
            .unwrap_or_default()
    }

    /// Iterates over the hits rows passing `f`, in file order.
    pub fn scan(&self, f: &Filter) -> Result<BatchIter, String> {
        // Read the requested columns, btop and sstrand for derived ones,
        // and whatever the filter needs.
        let derived = ["cigar", "cigar_eqx"];
        let mut want: Vec<String> = match &f.columns {
            Some(c) => {
                for n in c {
                    if self.schema.index_of(n).is_err() && !(derived.contains(&n.as_str()) && self.has("btop")) {
                        return Err(format!("no column {n} in {} (it has: {})", self.path.display(), self.column_names().join(" ")));
                    }
                }
                c.clone()
            }
            None => self.column_names(),
        };
        let out_cols = want.clone();
        let derive: Vec<String> =
            out_cols.iter().filter(|c| self.schema.index_of(c).is_err()).cloned().collect();
        if !derive.is_empty() {
            want.extend(["btop".to_string(), "sstrand".to_string()]);
        }
        want.extend(f.needs(&self.schema));
        let mut read: Vec<String> = Vec::new();
        for c in want {
            if self.schema.index_of(&c).is_ok() && !read.contains(&c) {
                read.push(c);
            }
        }
        let raw = self.read_cols(&read, f)?;
        let filter = (!f.is_empty()).then(|| f.clone());
        let sqlite = matches!(self.backing, Backing::File(Format::Sqlite));
        Ok(Box::new(raw.map(move |b| {
            let mut b = b?;
            if let (Some(f), false) = (&filter, sqlite) {
                let m = f.mask(&b)?;
                b = arrow_select::filter::filter_record_batch(&b, &m).map_err(|e| e.to_string())?;
            }
            finish_cols(&b, &out_cols)
        })))
    }

    /// Like [`Self::scan`], collected.
    pub fn read(&self, f: &Filter) -> Result<Vec<RecordBatch>, String> {
        self.scan(f)?.collect()
    }

    /// Whether the file has a queries table (written with -query-table; a
    /// companion `<file>.queries` for Parquet and Arrow). Without it only
    /// queries with hits are known.
    pub fn has_queries(&self) -> bool {
        match &self.backing {
            Backing::Memory { queries, .. } => queries.is_some(),
            #[cfg(not(feature = "sqlite"))]
            Backing::File(Format::Sqlite) => false,
            #[cfg(feature = "sqlite")]
            Backing::File(Format::Sqlite) => sqlite(&self.path).is_ok_and(|db| {
                db.query_row("SELECT count(*) FROM sqlite_master WHERE type = 'table' AND name = 'queries'", [],
                             |r| r.get::<_, i64>(0))
                    .is_ok_and(|n| n > 0)
            }),
            Backing::File(_) => crate::output::store::companion(&self.path).exists(),
        }
    }

    /// The queries table, empty if the file has none.
    pub fn queries(&self) -> Result<Vec<RecordBatch>, String> {
        if !self.has_queries() {
            return Ok(Vec::new());
        }
        match &self.backing {
            Backing::Memory { queries, .. } => Ok(queries.clone().unwrap_or_default()),
            Backing::File(fmt) => {
                match fmt {
                    #[cfg(not(feature = "sqlite"))]
                    Format::Sqlite => Err(crate::no_sqlite("reading a sqlite result file")),
                    #[cfg(feature = "sqlite")]
                    Format::Sqlite => {
                        let db = sqlite(&self.path)?;
                        let cols = sqlite_cols(&db, "queries")?;
                        sqlite_read(&db, "queries", &cols, "", vec![])
                    }
                    _ => {
                        let c = crate::output::store::companion(&self.path);
                        if !c.exists() {
                            return Ok(Vec::new());
                        }
                        let q = Results::open(&c)?;
                        q.read(&Filter::default())
                    }
                }
            }
        }
    }

    /// The hits in BLAST's query order, read one segment at a time through
    /// the file's order index ([`schema::KEY_ORDER`]) without sorting.
    /// Returns None when the file has no index, which is the case for
    /// SQLite and for converted or merged files.
    pub fn ordered_hits(&self) -> Result<Option<BatchIter>, String> {
        self.ordered_table("hits")
    }

    /// The queries table in query order, like [`Self::ordered_hits`].
    pub fn ordered_queries(&self) -> Result<Option<BatchIter>, String> {
        match self.backing {
            Backing::File(Format::Parquet | Format::Arrow) if self.has_queries() => {
                Results::open(crate::output::store::companion(&self.path))?.ordered_table("queries")
            }
            _ => Ok(None),
        }
    }

    fn ordered_table(&self, table: &str) -> Result<Option<BatchIter>, String> {
        let Some(u) = self.ordered_units(table)? else { return Ok(None) };
        Ok(Some(Box::new((0..u.len()).flat_map(move |k| -> BatchIter {
            match u.read(k) {
                Ok(v) => Box::new(v.into_iter().map(Ok)),
                Err(e) => Box::new(std::iter::once(Err(e))),
            }
        }))))
    }

    /// [`Self::ordered_hits`] split into units that can be read
    /// independently.
    pub(crate) fn ordered_hit_units(&self) -> Result<Option<OrderedUnits>, String> {
        self.ordered_units("hits")
    }

    /// Units are Parquet row groups, sliced to at most [`BATCH`] rows, or
    /// Arrow record batches.
    fn ordered_units(&self, table: &str) -> Result<Option<OrderedUnits>, String> {
        let Some(idx) = self.meta.get(schema::KEY_ORDER) else { return Ok(None) };
        if self.runs().len() > 1 {
            return Ok(None);
        }
        let v: serde_json::Value = serde_json::from_str(idx).map_err(|e| format!("{}: order index: {e}", self.path.display()))?;
        let segs: Vec<[u64; 4]> = serde_json::from_value(v.get(table).cloned().unwrap_or(serde_json::Value::Array(vec![])))
            .map_err(|e| format!("{}: order index: {e}", self.path.display()))?;
        let bad = || format!("{}: the order index does not match the file's layout", self.path.display());
        // Map each index segment to a run of whole units in file order.
        let plan = |units: &[u64], size: &dyn Fn(&[u64; 4]) -> u64| -> Result<Vec<(u64, Range<usize>)>, String> {
            let (mut u, mut plan) = (0usize, Vec::new());
            for s in &segs {
                while units.get(u) == Some(&0) {
                    u += 1;
                }
                let (u0, mut n) = (u, 0u64);
                while n < size(s) {
                    n += *units.get(u).ok_or_else(bad)?;
                    u += 1;
                }
                if n != size(s) {
                    return Err(bad());
                }
                plan.push((s[0], u0..u));
            }
            if units[u..].iter().any(|&x| x > 0) {
                return Err(bad());
            }
            plan.sort_by_key(|p| p.0);
            Ok(plan)
        };
        let path = self.path.clone();
        match self.backing {
            Backing::File(Format::Parquet) => {
                use parquet::arrow::arrow_reader::{ArrowReaderMetadata, ArrowReaderOptions};
                use parquet::file::metadata::PageIndexPolicy;
                let f = std::fs::File::open(&path).map_err(|e| format!("{}: {e}", path.display()))?;
                // The page index lets a row group slice skip pages.
                let o = ArrowReaderOptions::new().with_page_index_policy(PageIndexPolicy::Optional);
                let md = ArrowReaderMetadata::load(&f, o).map_err(|e| e.to_string())?;
                let groups: Vec<u64> = md.metadata().row_groups().iter().map(|g| g.num_rows() as u64).collect();
                let mut units = Vec::new();
                for (_, gs) in plan(&groups, &|s| s[2])? {
                    for g in gs {
                        let n = groups[g] as usize;
                        units.extend((0..n).step_by(BATCH).map(|a| (g, a, BATCH.min(n - a))));
                    }
                }
                Ok(Some(OrderedUnits { path, src: UnitSrc::Parquet(md, units) }))
            }
            Backing::File(Format::Arrow) => {
                let n = ipc_reader(&path, None)?.num_batches();
                // For Arrow the index counts record batches, not rows.
                let units = plan(&vec![1; n], &|s| s[3])?.into_iter().flat_map(|(_, bs)| bs).collect();
                Ok(Some(OrderedUnits { path, src: UnitSrc::Arrow(units) }))
            }
            _ => Ok(None),
        }
    }

    pub fn column_names(&self) -> Vec<String> {
        self.schema.fields().iter().map(|f| f.name().clone()).collect()
    }

    pub fn has(&self, c: &str) -> bool {
        self.schema.index_of(c).is_ok()
    }

    fn read_cols(&self, cols: &[String], f: &Filter) -> Result<BatchIter, String> {
        let idx: Vec<usize> = cols.iter().map(|c| self.schema.index_of(c).unwrap()).collect();
        match &self.backing {
            Backing::Memory { hits, .. } => {
                let v: Vec<Result<RecordBatch, String>> =
                    hits.iter().map(|b| b.project(&idx).map_err(|e| e.to_string())).collect();
                Ok(Box::new(v.into_iter()))
            }
            Backing::File(Format::Parquet) => {
                let b = parquet_builder(&self.path)?;
                let mask = parquet::arrow::ProjectionMask::roots(b.parquet_schema(), idx.iter().copied());
                let r = b.with_projection(mask).with_batch_size(BATCH).build().map_err(|e| e.to_string())?;
                // The projection keeps file order, so reorder to match cols.
                let order = cols.to_vec();
                Ok(Box::new(r.map(move |b| reorder(&b.map_err(|e| e.to_string())?, &order))))
            }
            Backing::File(Format::Arrow) => {
                let r = ipc_reader(&self.path, Some(idx))?;
                Ok(Box::new(r.map(|b| b.map_err(|e| e.to_string()))))
            }
            #[cfg(not(feature = "sqlite"))]
            Backing::File(Format::Sqlite) => {
                let _ = f;
                Err(crate::no_sqlite("reading a sqlite result file"))
            }
            #[cfg(feature = "sqlite")]
            Backing::File(Format::Sqlite) => {
                let db = sqlite(&self.path)?;
                let (w, p) = f.sql(&self.schema);
                Ok(Box::new(sqlite_read(&db, "hits", cols, &w, p)?.into_iter().map(Ok)))
            }
        }
    }
}

fn strip_meta(s: &SchemaRef) -> SchemaRef {
    std::sync::Arc::new(s.as_ref().clone().with_metadata(HashMap::<String, String>::new()))
}

fn reorder(b: &RecordBatch, cols: &[String]) -> Result<RecordBatch, String> {
    let idx: Vec<usize> = cols.iter().map(|c| b.schema().index_of(c).map_err(|e| e.to_string())).collect::<Result<_, _>>()?;
    b.project(&idx).map_err(|e| e.to_string())
}

/// Selects `cols` from `b`, computing `cigar` and `cigar_eqx` from btop and
/// sstrand.
fn finish_cols(b: &RecordBatch, cols: &[String]) -> Result<RecordBatch, String> {
    use arrow_array::ArrayRef;
    let mut fields = Vec::new();
    let mut arrays: Vec<ArrayRef> = Vec::new();
    for c in cols {
        if let Some(a) = b.column_by_name(c) {
            fields.push(b.schema().field_with_name(c).unwrap().clone());
            arrays.push(a.clone());
            continue;
        }
        let eqx = c == "cigar_eqx";
        let bt = b.column_by_name("btop").ok_or("cigar needs btop")?.as_string::<i32>();
        let st = b.column_by_name("sstrand").ok_or("cigar needs sstrand")?.as_string::<i32>();
        let v: arrow_array::StringArray = (0..b.num_rows())
            .map(|i| (bt.is_valid(i)).then(|| view::btop_cigar(bt.value(i), st.value(i) == "minus", eqx)))
            .collect();
        fields.push(arrow_schema::Field::new(c, arrow_schema::DataType::Utf8, true));
        arrays.push(std::sync::Arc::new(v));
    }
    RecordBatch::try_new(std::sync::Arc::new(arrow_schema::Schema::new(fields)), arrays).map_err(|e| e.to_string())
}

fn parquet_builder(p: &Path) -> Result<parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder<std::fs::File>, String> {
    let f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
    parquet::arrow::arrow_reader::ParquetRecordBatchReaderBuilder::try_new(f).map_err(|e| format!("{}: {e}", p.display()))
}

fn ipc_reader(p: &Path, proj: Option<Vec<usize>>)
              -> Result<arrow_ipc::reader::FileReader<std::io::BufReader<std::fs::File>>, String> {
    let f = std::fs::File::open(p).map_err(|e| format!("{}: {e}", p.display()))?;
    arrow_ipc::reader::FileReader::try_new(std::io::BufReader::new(f), proj).map_err(|e| format!("{}: {e}", p.display()))
}

#[cfg(feature = "sqlite")]
fn sqlite(p: &Path) -> Result<rusqlite::Connection, String> {
    rusqlite::Connection::open_with_flags(p, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY)
        .map_err(|e| format!("{}: {e}", p.display()))
}

#[cfg(feature = "sqlite")]
fn sqlite_cols(db: &rusqlite::Connection, table: &str) -> Result<Vec<String>, String> {
    let st = db.prepare(&format!("SELECT * FROM {table} LIMIT 0")).map_err(|e| e.to_string())?;
    Ok(st.column_names().into_iter().map(String::from).collect())
}

#[cfg(feature = "sqlite")]
fn sqlite_read(db: &rusqlite::Connection, table: &str, cols: &[String], cond: &str, params: Vec<rusqlite::types::Value>)
               -> Result<Vec<RecordBatch>, String> {
    use crate::output::store::build::ColB;
    let refs: Vec<&str> = cols.iter().map(|s| s.as_str()).collect();
    let s = schema::schema(&refs, HashMap::new())?;
    let mut b = Builders::new(s)?;
    let list: Vec<String> = cols.iter().map(|c| crate::output::store::sink::ident(c)).collect();
    let sql = format!("SELECT {} FROM {table}{cond} ORDER BY rowid", list.join(", "));
    let mut st = db.prepare(&sql).map_err(|e| e.to_string())?;
    let mut rows = st.query(rusqlite::params_from_iter(params)).map_err(|e| e.to_string())?;
    let mut out = Vec::new();
    while let Some(r) = rows.next().map_err(|e| e.to_string())? {
        for (i, c) in b.cols.iter_mut().enumerate() {
            use rusqlite::types::ValueRef as V;
            match r.get_ref(i).map_err(|e| e.to_string())? {
                V::Null => c.null(),
                V::Integer(x) => match c {
                    ColB::F64(_) => c.f64(Some(x as f64)),
                    _ => c.int(Some(x)),
                },
                V::Real(x) => c.f64(Some(x)),
                V::Text(t) => c.str(Some(std::str::from_utf8(t).map_err(|e| e.to_string())?)),
                V::Blob(_) => return Err(format!("{table}: unexpected blob")),
            }
        }
        b.rows += 1;
        if b.rows >= BATCH {
            out.push(b.take()?);
        }
    }
    if b.rows > 0 || out.is_empty() {
        out.push(b.take()?);
    }
    Ok(out)
}

pub(crate) fn u32s(b: &RecordBatch, c: &str) -> Option<arrow_array::UInt32Array> {
    b.column_by_name(c).map(|a| a.as_primitive::<UInt32Type>().clone())
}

#[allow(dead_code)]
pub(crate) fn i32s(b: &RecordBatch, c: &str) -> Option<arrow_array::Int32Array> {
    b.column_by_name(c).map(|a| a.as_primitive::<Int32Type>().clone())
}
