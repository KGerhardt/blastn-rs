//! `blast_rs._native`: the Rust side of the `blast_rs` Python package.
//! Tables cross into Python through the Arrow C stream interface (an
//! object with `__arrow_c_stream__`, which polars, pyarrow, DuckDB and
//! pandas read without copying), so the package depends on no particular
//! polars or pyarrow version. The Python layer (`blast_rs/__init__.py`)
//! turns them into polars DataFrames.

use std::collections::HashMap;
use std::path::Path;
use std::sync::Arc;

use arrow_array::ffi_stream::{RecordBatchStreamReader, FFI_ArrowArrayStream};
use arrow_array::{RecordBatch, RecordBatchIterator};
use arrow_schema::{DataType, Field, Schema, SchemaRef};
use blast_rs::results::{self, Filter, Format, Results, TextFormat, schema};
use pyo3::exceptions::{PyRuntimeError, PyValueError};
use pyo3::prelude::*;
use pyo3::types::{PyCapsule, PyDict};

/// jemalloc for this extension's Rust allocations (Python's own and other
/// extensions' keep theirs): blast-rs's programs' allocator
/// (`blast_rs::alloc`). Arrow buffers handed to Python are freed through
/// their release callbacks, so by this allocator.
#[global_allocator]
static GLOBAL: tikv_jemallocator::Jemalloc = tikv_jemallocator::Jemalloc;

fn err(e: impl std::fmt::Display) -> PyErr {
    PyRuntimeError::new_err(e.to_string())
}

/// A table on its way to Python: read once through `__arrow_c_stream__`.
#[pyclass(module = "blast_rs._native")]
struct ArrowStream {
    schema: SchemaRef,
    batches: Option<Vec<RecordBatch>>,
}

#[pymethods]
impl ArrowStream {
    #[pyo3(signature = (requested_schema = None))]
    fn __arrow_c_stream__<'py>(&mut self, py: Python<'py>, requested_schema: Option<Bound<'py, PyAny>>)
                               -> PyResult<Bound<'py, PyCapsule>> {
        let _ = requested_schema;
        let batches = self.batches.take().ok_or_else(|| PyValueError::new_err("this table was already read"))?;
        let reader = RecordBatchIterator::new(batches.into_iter().map(Ok), self.schema.clone());
        let stream = FFI_ArrowArrayStream::new(Box::new(reader));
        PyCapsule::new_with_value(py, stream, c"arrow_array_stream")
    }

    /// Rows in the table.
    fn __len__(&self) -> usize {
        self.batches.as_ref().map_or(0, |b| b.iter().map(|b| b.num_rows()).sum())
    }
}

fn stream(schema: SchemaRef, batches: Vec<RecordBatch>) -> ArrowStream {
    ArrowStream { schema, batches: Some(batches) }
}

fn stream_of(batches: Vec<RecordBatch>, fallback: SchemaRef) -> ArrowStream {
    let s = batches.first().map(|b| b.schema()).unwrap_or(fallback);
    stream(s, batches)
}

/// Arrow types from other writers (polars' string views, large strings,
/// other integer widths) as the result schema has them.
fn normalize(b: &RecordBatch) -> Result<RecordBatch, String> {
    let mut fields = Vec::new();
    let mut cols = Vec::new();
    for (f, a) in b.schema().fields().iter().zip(b.columns()) {
        let want = match schema::ty_of(f.name()) {
            Some(t) => t.arrow(),
            None => match f.data_type() {
                DataType::Utf8View | DataType::LargeUtf8 => DataType::Utf8,
                t => t.clone(),
            },
        };
        let a = if a.data_type() == &want { a.clone() } else { arrow_cast::cast(a, &want).map_err(|e| e.to_string())? };
        fields.push(Field::new(f.name(), want, true));
        cols.push(a);
    }
    RecordBatch::try_new(Arc::new(Schema::new(fields)), cols).map_err(|e| e.to_string())
}

/// A file (database, or text read as `fmt`), or an object exporting an
/// Arrow stream (a polars DataFrame), as [`Results`].
fn source(src: &Bound<'_, PyAny>, fmt: Option<&str>) -> PyResult<Results> {
    if src.hasattr("__arrow_c_stream__")? {
        let cap = src.call_method0("__arrow_c_stream__")?;
        let cap = cap.cast::<PyCapsule>().map_err(|_| PyValueError::new_err("__arrow_c_stream__ did not return a capsule"))?;
        let ptr = cap.pointer_checked(Some(c"arrow_array_stream"))?.as_ptr() as *mut FFI_ArrowArrayStream;
        // the capsule's stream is moved out (released in the capsule)
        let reader = unsafe { RecordBatchStreamReader::from_raw(ptr) }.map_err(err)?;
        let batches: Vec<RecordBatch> =
            reader.map(|b| normalize(&b.map_err(err)?).map_err(err)).collect::<PyResult<_>>()?;
        let s = batches.first().map(|b| b.schema()).unwrap_or_else(|| Arc::new(Schema::empty()));
        return Ok(Results::from_batches(s, batches, None, HashMap::new()));
    }
    let path: std::path::PathBuf = src.extract()?;
    // opening may parse a whole text file: without the GIL
    src.py().detach(|| open(&path, fmt))
}

fn open(path: &Path, fmt: Option<&str>) -> PyResult<Results> {
    match fmt {
        Some(f) if Format::from_name(f).is_none() => {
            let tf = TextFormat::parse(f).map_err(PyValueError::new_err)?;
            results::import(path, &tf).map_err(err)
        }
        _ => {
            if !path.exists() {
                return Err(pyo3::exceptions::PyFileNotFoundError::new_err(path.display().to_string()));
            }
            if Format::detect(path).is_err() {
                // text: BLAST's default tabular layout
                let tf = TextFormat::parse("6").unwrap();
                return results::import(path, &tf).map_err(err);
            }
            Results::open(path).map_err(err)
        }
    }
}

#[allow(clippy::too_many_arguments)]
fn filter(columns: Option<Vec<String>>, query: Option<Bound<'_, PyAny>>, subject: Option<Bound<'_, PyAny>>,
          max_evalue: Option<f64>, min_bitscore: Option<f64>, min_pident: Option<f64>, min_length: Option<u32>,
          query_range: Option<(u32, u32)>, subject_range: Option<(u32, u32)>) -> PyResult<Filter> {
    let ids = |v: Option<Bound<'_, PyAny>>| -> PyResult<Option<Vec<String>>> {
        match v {
            None => Ok(None),
            Some(x) => match x.extract::<String>() {
                Ok(s) => Ok(Some(vec![s])),
                Err(_) => Ok(Some(x.extract::<Vec<String>>()?)),
            },
        }
    };
    Ok(Filter {
        columns,
        queries: ids(query)?,
        subjects: ids(subject)?,
        max_evalue,
        min_bitscore,
        min_pident,
        min_length,
        query_range,
        subject_range,
    })
}

/// The hits rows passing the filters.
#[pyfunction]
#[pyo3(signature = (src, format = None, columns = None, query = None, subject = None, max_evalue = None,
                    min_bitscore = None, min_pident = None, min_length = None, query_range = None, subject_range = None))]
#[allow(clippy::too_many_arguments)]
fn read(src: &Bound<'_, PyAny>, format: Option<&str>, columns: Option<Vec<String>>, query: Option<Bound<'_, PyAny>>,
        subject: Option<Bound<'_, PyAny>>, max_evalue: Option<f64>, min_bitscore: Option<f64>, min_pident: Option<f64>,
        min_length: Option<u32>, query_range: Option<(u32, u32)>, subject_range: Option<(u32, u32)>)
        -> PyResult<ArrowStream> {
    let py = src.py();
    let r = source(src, format)?;
    let f = filter(columns, query, subject, max_evalue, min_bitscore, min_pident, min_length, query_range, subject_range)?;
    let b = py.detach(|| r.read(&f)).map_err(err)?;
    Ok(stream_of(b, r.schema()))
}

/// The queries table (a ValueError when the file has none).
#[pyfunction]
#[pyo3(signature = (src, format = None))]
fn queries(src: &Bound<'_, PyAny>, format: Option<&str>) -> PyResult<ArrowStream> {
    let r = source(src, format)?;
    if !r.has_queries() {
        return Err(PyValueError::new_err(
            "this file has no queries table: search with -query-table to list every query (with or without hits); \
             without it, a query with no rows had no hits",
        ));
    }
    let names: Vec<&str> = schema::QUERIES.iter().map(|c| c.0).collect();
    let s = schema::schema(&names, HashMap::new()).map_err(err)?;
    let q = src.py().detach(|| r.queries()).map_err(err)?;
    Ok(stream_of(q, s))
}

/// The file-level metadata (values as stored: JSON text for the runs).
#[pyfunction]
#[pyo3(signature = (src, format = None))]
fn metadata(src: &Bound<'_, PyAny>, format: Option<&str>) -> PyResult<HashMap<String, String>> {
    let r = source(src, format)?;
    Ok(r.metadata().iter().filter(|(k, _)| k.starts_with("blast_rs.")).map(|(k, v)| (k.clone(), v.clone())).collect())
}

/// Whether the file has the queries table (`-query-table`).
#[pyfunction]
#[pyo3(signature = (src, format = None))]
fn has_queries(src: &Bound<'_, PyAny>, format: Option<&str>) -> PyResult<bool> {
    Ok(source(src, format)?.has_queries())
}

/// The file's format: parquet, arrow, sqlite, or text.
#[pyfunction]
fn detect(path: std::path::PathBuf) -> String {
    Format::detect(&path).map_or("text".into(), |f| f.name().into())
}

#[pyfunction]
#[pyo3(signature = (src, n = 1, per_subject = false, format = None, columns = None, query = None, subject = None,
                    max_evalue = None, min_bitscore = None, min_pident = None, min_length = None))]
#[allow(clippy::too_many_arguments)]
fn best_hits(src: &Bound<'_, PyAny>, n: usize, per_subject: bool, format: Option<&str>, columns: Option<Vec<String>>,
             query: Option<Bound<'_, PyAny>>, subject: Option<Bound<'_, PyAny>>, max_evalue: Option<f64>,
             min_bitscore: Option<f64>, min_pident: Option<f64>, min_length: Option<u32>) -> PyResult<ArrowStream> {
    let r = source(src, format)?;
    let f = filter(columns, query, subject, max_evalue, min_bitscore, min_pident, min_length, None, None)?;
    let b = src.py().detach(|| results::best_hits(&r, &f, n, per_subject)).map_err(err)?;
    Ok(stream(b.schema(), vec![b]))
}

#[pyfunction]
#[pyo3(signature = (src, format = None, query = None, subject = None, max_evalue = None, min_bitscore = None,
                    min_pident = None, min_length = None))]
#[allow(clippy::too_many_arguments)]
fn subject_summary(src: &Bound<'_, PyAny>, format: Option<&str>, query: Option<Bound<'_, PyAny>>,
                   subject: Option<Bound<'_, PyAny>>, max_evalue: Option<f64>, min_bitscore: Option<f64>,
                   min_pident: Option<f64>, min_length: Option<u32>) -> PyResult<ArrowStream> {
    let r = source(src, format)?;
    let f = filter(None, query, subject, max_evalue, min_bitscore, min_pident, min_length, None, None)?;
    let b = src.py().detach(|| results::subject_summary(&r, &f)).map_err(err)?;
    Ok(stream(b.schema(), vec![b]))
}

#[pyfunction]
#[pyo3(signature = (src, format = None, query = None, subject = None, max_evalue = None, min_bitscore = None,
                    min_pident = None, min_length = None))]
#[allow(clippy::too_many_arguments)]
fn query_coverage(src: &Bound<'_, PyAny>, format: Option<&str>, query: Option<Bound<'_, PyAny>>,
                  subject: Option<Bound<'_, PyAny>>, max_evalue: Option<f64>, min_bitscore: Option<f64>,
                  min_pident: Option<f64>, min_length: Option<u32>) -> PyResult<ArrowStream> {
    let r = source(src, format)?;
    let f = filter(None, query, subject, max_evalue, min_bitscore, min_pident, min_length, None, None)?;
    let b = src.py().detach(|| results::query_coverage(&r, &f)).map_err(err)?;
    Ok(stream(b.schema(), vec![b]))
}

/// Text: `-outfmt 6/7/10/20 [columns]`, `sam` or `paf`, rendered on
/// `threads` threads (the output never depends on it).
#[pyfunction]
#[pyo3(signature = (src, outfmt = "6", format = None, out = None, threads = 1))]
fn view(src: &Bound<'_, PyAny>, outfmt: &str, format: Option<&str>, out: Option<std::path::PathBuf>, threads: usize)
        -> PyResult<Option<String>> {
    let r = source(src, format)?;
    let o = results::ViewOptions { threads: threads.max(1), ..Default::default() };
    src.py().detach(|| match out {
        Some(p) => {
            let f = std::fs::File::create(&p).map_err(err)?;
            let mut w = std::io::BufWriter::new(f);
            results::view_with(&r, outfmt, &mut w, &o).map_err(err)?;
            std::io::Write::flush(&mut w).map_err(err)?;
            Ok(None)
        }
        None => {
            let mut v = Vec::new();
            results::view_with(&r, outfmt, &mut v, &o).map_err(err)?;
            Ok(Some(String::from_utf8(v).map_err(err)?))
        }
    })
}

fn to_format(to: Option<&str>) -> PyResult<Option<Format>> {
    to.map(|t| Format::from_name(t).ok_or_else(|| PyValueError::new_err(format!("to={t}: parquet, arrow or sqlite"))))
        .transpose()
}

#[pyfunction]
#[pyo3(signature = (src, dst, to = None, format = None))]
fn convert(src: &Bound<'_, PyAny>, dst: std::path::PathBuf, to: Option<&str>, format: Option<&str>) -> PyResult<()> {
    let r = source(src, format)?;
    let to = to_format(to)?;
    src.py().detach(|| results::convert(&r, &dst, to)).map_err(err)
}

#[pyfunction]
#[pyo3(signature = (srcs, dst, to = None))]
fn merge(py: Python<'_>, srcs: Vec<Bound<'_, PyAny>>, dst: std::path::PathBuf, to: Option<&str>) -> PyResult<()> {
    let rs: Vec<Results> = srcs.iter().map(|s| source(s, None)).collect::<PyResult<_>>()?;
    let to = to_format(to)?;
    py.detach(|| results::merge(&rs, &dst, to)).map_err(err)
}

/// Differences between two result files (empty: lossless copies).
#[pyfunction]
fn compare(a: &Bound<'_, PyAny>, b: &Bound<'_, PyAny>) -> PyResult<Vec<String>> {
    let (ra, rb) = (source(a, None)?, source(b, None)?);
    a.py().detach(|| results::differences(&ra, &rb)).map_err(err)
}

// ---------------------------------------------------------------------------
// searches and databases

/// Databases kept open across searches (`blast_rs.Databases`): a search
/// given this handle opens each database (with its filters) once and
/// reuses it while its files are unchanged. Memory: what an open database
/// holds (its index and the filters' oid lists; the sequence files are
/// memory-mapped), for as long as the handle lives.
#[pyclass(module = "blast_rs._native", frozen)]
struct Databases(blast_rs::search::Libraries);

#[pymethods]
impl Databases {
    #[new]
    fn new() -> Self {
        Databases(Default::default())
    }
}

/// Query text in a Python `bytes` object, read in place (no copy): the
/// object is held for the reader's life, and `bytes` never changes.
struct PyBytesReader {
    _obj: Py<pyo3::types::PyBytes>,
    ptr: *const u8,
    len: usize,
    at: usize,
}

// SAFETY: the bytes object is immutable and kept alive by `_obj`; the
// pointer is only read
unsafe impl Send for PyBytesReader {}

impl std::io::Read for PyBytesReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        let n = buf.len().min(self.len - self.at);
        // SAFETY: at + n <= len, inside the live bytes object
        buf[..n].copy_from_slice(unsafe { std::slice::from_raw_parts(self.ptr.add(self.at), n) });
        self.at += n;
        Ok(n)
    }
}

/// Records `(title, sequence)` as FASTA text, made a record at a time as
/// the search reads (the records themselves are held, not their text).
struct RecordsReader {
    recs: std::vec::IntoIter<(Vec<u8>, Vec<u8>)>,
    cur: Vec<u8>,
    at: usize,
}

impl std::io::Read for RecordsReader {
    fn read(&mut self, buf: &mut [u8]) -> std::io::Result<usize> {
        while self.at == self.cur.len() {
            let Some((t, q)) = self.recs.next() else { return Ok(0) };
            self.cur.clear();
            self.cur.push(b'>');
            self.cur.extend_from_slice(&t);
            self.cur.push(b'\n');
            self.cur.extend_from_slice(&q);
            self.cur.push(b'\n');
            self.at = 0;
        }
        let n = buf.len().min(self.cur.len() - self.at);
        buf[..n].copy_from_slice(&self.cur[self.at..self.at + n]);
        self.at += n;
        Ok(n)
    }
}

fn text_of(x: &Bound<'_, PyAny>) -> PyResult<Vec<u8>> {
    if let Ok(b) = x.cast::<pyo3::types::PyBytes>() {
        return Ok(b.as_bytes().to_vec());
    }
    Ok(x.extract::<String>()?.into_bytes())
}

/// The query of a search: `None` (the arguments' -query), `bytes` (read in
/// place), `str` (FASTA text, copied once), or a sequence of `(title,
/// sequence)` pairs (copied once; FASTA made a record at a time).
fn query_input(q: Option<&Bound<'_, PyAny>>) -> PyResult<blast_rs::search::Input> {
    use blast_rs::search::Input;
    let Some(q) = q else { return Ok(Input::Args) };
    if let Ok(b) = q.cast::<pyo3::types::PyBytes>() {
        let (ptr, len) = (b.as_bytes().as_ptr(), b.as_bytes().len());
        let r = PyBytesReader { _obj: b.clone().unbind(), ptr, len, at: 0 };
        return Ok(Input::Reader { src: Box::new(r), size: Some(len as u64) });
    }
    if let Ok(t) = q.extract::<String>() {
        let n = t.len() as u64;
        return Ok(Input::Reader { src: Box::new(std::io::Cursor::new(t.into_bytes())), size: Some(n) });
    }
    let mut recs = Vec::new();
    let mut size = 0u64;
    for item in q.try_iter()? {
        let item = item?;
        let (t, s): (Bound<'_, PyAny>, Bound<'_, PyAny>) = item.extract().map_err(|_| {
            PyValueError::new_err("query records are (title, sequence) pairs")
        })?;
        let (t, s) = (text_of(&t)?, text_of(&s)?);
        if t.contains(&b'\n') || s.contains(&b'>') {
            return Err(PyValueError::new_err("a query record's title has a line break, or its sequence a '>'"));
        }
        size += (t.len() + s.len() + 3) as u64;
        recs.push((t, s));
    }
    Ok(Input::Reader { src: Box::new(RecordsReader { recs: recs.into_iter(), cur: Vec::new(), at: 0 }), size: Some(size) })
}

/// A search (blast_rs.search / blast_rs.rmblastn): `program` "blastn" or
/// "rmblastn" with `args` as its command line. `memory`: the tables in
/// memory (returned: hits, queries or None, metadata), else the database
/// the arguments name (returns None).
#[pyfunction]
#[pyo3(signature = (program, args, query = None, memory = false, matrix_dir = None, databases = None))]
#[allow(clippy::type_complexity)]
fn search(py: Python<'_>, program: &str, args: Vec<String>, query: Option<Bound<'_, PyAny>>, memory: bool,
          matrix_dir: Option<std::path::PathBuf>, databases: Option<Py<Databases>>)
          -> PyResult<Option<(ArrowStream, Option<ArrowStream>, HashMap<String, String>)>> {
    use blast_rs::cli::frontend::Program;
    use blast_rs::search::{Output, Search};
    let program = match program {
        "blastn" => Program::Blastn,
        "rmblastn" => Program::Rmblastn,
        p => return Err(PyValueError::new_err(format!("program {p}: blastn or rmblastn"))),
    };
    let input = query_input(query.as_ref())?;
    let output = if memory { Output::Memory } else { Output::Args };
    let dbs = databases.as_ref().map(|d| d.get());
    let s = Search { program, args: &args, matrix_dir: matrix_dir.as_deref(), libs: dbs.map(|d| &d.0) };
    let res = py.detach(|| blast_rs::search::search(&s, input, output)).map_err(err)?;
    let Some(r) = res else { return Ok(None) };
    let hits = py.detach(|| r.read(&Filter::default())).map_err(err)?;
    let q = if r.has_queries() {
        let names: Vec<&str> = schema::QUERIES.iter().map(|c| c.0).collect();
        let s = schema::schema(&names, HashMap::new()).map_err(err)?;
        Some(stream_of(r.queries().map_err(err)?, s))
    } else {
        None
    };
    let meta = r.metadata().iter().filter(|(k, _)| k.starts_with("blast_rs.")).map(|(k, v)| (k.clone(), v.clone())).collect();
    Ok(Some((stream_of(hits, r.schema()), q, meta)))
}

/// A program's options: (name, takes a value) for each (`blastn` or
/// `rmblastn`), as its command line spells them.
#[pyfunction]
fn options(program: &str) -> PyResult<Vec<(String, bool)>> {
    let t = match program {
        "blastn" => blast_rs::cli::args::OPTIONS,
        "rmblastn" => blast_rs::cli::args::rmblastn_options(),
        p => return Err(PyValueError::new_err(format!("program {p}: blastn or rmblastn"))),
    };
    Ok(t.iter().map(|d| (d.name.to_string(), d.ty.is_some())).collect())
}

/// makeblastdb's command line (`-dbtype nucl -in FASTA [-out PREFIX]
/// [-title T] [-num_threads N]`); returns its log text.
#[pyfunction]
fn makeblastdb(py: Python<'_>, args: Vec<String>) -> PyResult<String> {
    let time = blast_rs::makeblastdb::BuildTime::now();
    py.detach(|| blast_rs::makeblastdb::run(&args, time)).map_err(err)
}

/// Every known column and its type (the schema reference).
#[pyfunction]
fn columns(py: Python<'_>) -> PyResult<Bound<'_, PyDict>> {
    let d = PyDict::new(py);
    for (n, t) in schema::CORE.iter().chain(schema::OPTIONAL) {
        d.set_item(n, format!("{:?}", t.arrow()))?;
    }
    Ok(d)
}

#[pymodule]
fn _native(m: &Bound<'_, PyModule>) -> PyResult<()> {
    m.add_class::<ArrowStream>()?;
    m.add_class::<Databases>()?;
    m.add_function(wrap_pyfunction!(search, m)?)?;
    m.add_function(wrap_pyfunction!(makeblastdb, m)?)?;
    m.add_function(wrap_pyfunction!(options, m)?)?;
    m.add_function(wrap_pyfunction!(read, m)?)?;
    m.add_function(wrap_pyfunction!(queries, m)?)?;
    m.add_function(wrap_pyfunction!(metadata, m)?)?;
    m.add_function(wrap_pyfunction!(has_queries, m)?)?;
    m.add_function(wrap_pyfunction!(detect, m)?)?;
    m.add_function(wrap_pyfunction!(best_hits, m)?)?;
    m.add_function(wrap_pyfunction!(subject_summary, m)?)?;
    m.add_function(wrap_pyfunction!(query_coverage, m)?)?;
    m.add_function(wrap_pyfunction!(view, m)?)?;
    m.add_function(wrap_pyfunction!(convert, m)?)?;
    m.add_function(wrap_pyfunction!(merge, m)?)?;
    m.add_function(wrap_pyfunction!(compare, m)?)?;
    m.add_function(wrap_pyfunction!(columns, m)?)?;
    m.add("SCHEMA_VERSION", schema::SCHEMA_VERSION)?;
    Ok(())
}
