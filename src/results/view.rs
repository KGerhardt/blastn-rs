//! A result file rendered as text: `-outfmt 6/7/10/20` with any column
//! list (each value printed as the search's text output prints it: the
//! same number formatting, coverage and taxonomy conventions, RMBlast's
//! column swap), or SAM / PAF through the alignment converter
//! ([`crate::output::alnfmt`]).

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int32Type, Int64Type, UInt32Type};
use arrow_array::{Array, RecordBatch};
use arrow_schema::DataType;
use std::io::Write;
use std::sync::Arc;

use super::{Filter, Results};
use crate::output::tabular::{self, Col, TaxCols};
use crate::output::{tabular_bit_score, tabular_evalue};

/// A text layout: kind (6, 7, 10, 20), delimiter, columns.
struct Layout {
    kind: i32,
    delim: String,
    cols: Vec<Col>,
}

/// `-outfmt` text as BLAST reads it: the number, `delim=X`, the columns.
fn layout(s: &str) -> Result<Layout, String> {
    let s = s.trim();
    let (choice, spec) = s.split_once(' ').unwrap_or((s, ""));
    let kind: i32 = choice.parse().map_err(|_| format!("'{choice}' is not an output format (6, 7, 10, 20, sam, paf)"))?;
    if !matches!(kind, 6 | 7 | 10 | 20) {
        return Err(format!("-outfmt {kind}: view writes 6, 7, 10, 20, sam and paf"));
    }
    let mut spec = spec.to_string();
    let mut delim = String::new();
    if spec.starts_with("delim") {
        let first = spec.split(' ').next().unwrap_or("").to_string();
        let (_, d) = first.split_once('=').ok_or("Delimiter format is invalid. Valid format is delim=<delimiter value>")?;
        delim = d.to_string();
        spec = spec.replace(&first, "").trim().to_string();
    }
    if delim.is_empty() {
        delim = if matches!(kind, 10 | 20) { ",".into() } else { "\t".into() };
    }
    let toks: Vec<String> = spec.split(' ').filter(|t| !t.is_empty()).map(String::from).collect();
    Ok(Layout { kind, delim, cols: tabular::parse_columns(&toks) })
}

/// `btop` (query on its plus strand, printed order) as a CIGAR along the
/// subject's forward strand: the `cigar` (`eqx` false) and `cigar_eqx`
/// columns.
pub(crate) fn btop_cigar(btop: &str, minus: bool, eqx: bool) -> String {
    let b = btop.as_bytes();
    let mut ops: Vec<(u8, u64)> = Vec::new();
    let mut push = |op: u8, n: u64| match ops.last_mut() {
        Some(l) if l.0 == op => l.1 += n,
        _ => ops.push((op, n)),
    };
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_digit() {
            let mut n = 0u64;
            while i < b.len() && b[i].is_ascii_digit() {
                n = n * 10 + (b[i] - b'0') as u64;
                i += 1;
            }
            push(if eqx { b'=' } else { b'M' }, n);
        } else {
            let (q, s) = (b[i], b.get(i + 1).copied().unwrap_or(b'-'));
            i += 2;
            push(if q == b'-' { b'D' } else if s == b'-' { b'I' } else if eqx { b'X' } else { b'M' }, 1);
        }
    }
    if minus {
        ops.reverse();
    }
    ops.iter().map(|(o, n)| format!("{n}{}", *o as char)).collect()
}

type Cell<'a> = Box<dyn Fn(usize, &mut Vec<u8>) + 'a>;

/// What a run's text needs from its metadata.
#[derive(Clone)]
struct RunInfo {
    db_arg: String,
    program_line: String,
    parse_deflines: bool,
    /// an imported run: the columns its text had (the others are null)
    present: Option<Vec<String>>,
    /// the search's query records, for columns rebuilt from btop
    /// (qseq, sseq) and SAM's SEQ ([`ViewOptions::query`])
    query: Option<Arc<QuerySeqs>>,
}

fn run_info(run: Option<&serde_json::Value>) -> RunInfo {
    let s = |v: Option<&serde_json::Value>| v.and_then(|x| x.as_str()).map(String::from);
    let r = run.cloned().unwrap_or_default();
    RunInfo {
        db_arg: s(r.get("database").and_then(|d| d.get("arg"))).unwrap_or_default(),
        program_line: s(r.get("program_line")).unwrap_or_else(|| "BLASTN 2.17.0+".into()),
        parse_deflines: r.get("options").and_then(|o| o.get("parse_deflines")).and_then(|v| v.as_bool()).unwrap_or(false),
        present: r.get("columns_present").and_then(|v| v.as_array()).map(|a| {
            a.iter().filter_map(|x| x.as_str().map(String::from)).collect()
        }),
        query: None,
    }
}

/// Options of [`view_with`].
#[derive(Clone, Debug, Default)]
pub struct ViewOptions {
    /// the query FASTA the search read, for `qseq`/`sseq` rebuilt from
    /// btop when the file does not store them, and SAM's SEQ
    /// (docs/plans/alignment_output.md §2). `None`: the path the run's
    /// metadata records, used only when its size and modification time
    /// still match.
    pub query: Option<String>,
    /// `-outfmt 0`: the database (else the run's own)
    pub db: Option<String>,
    /// `-outfmt 0`: `-num_descriptions` / `-num_alignments` (else BLAST's
    /// defaults for the run's hit-list size)
    pub num_descriptions: Option<usize>,
    pub num_alignments: Option<usize>,
    /// threads reading and rendering a search's own file (tabular
    /// formats; 0 or 1: this thread alone). Output never depends on it
    pub threads: usize,
}

/// A run's query records as the search prints them (upper-case IUPAC, U
/// as T), indexed by `query_index`, plus a slot for the first letter
/// disagreement a printer finds (a printer cannot fail; [`view_with`]
/// reports it afterwards).
pub(crate) struct QuerySeqs {
    /// the query index of `residues[0]` (a slice of the file: [`QuerySource`])
    base: usize,
    residues: Vec<Arc<Vec<u8>>>,
    /// the records' ids (a slice's; empty for the whole file, which has
    /// `ids`)
    names: Vec<String>,
    /// id → record index; `None` for an id more than one record has
    ids: std::collections::HashMap<String, Option<usize>>,
    error: std::sync::Mutex<Option<String>>,
}

impl QuerySeqs {
    /// Whether query record `qi`'s id is `id` (a slice's records; the
    /// whole file's by its id map).
    fn is_named(&self, qi: usize, id: &str) -> bool {
        match qi.checked_sub(self.base).and_then(|k| self.names.get(k)) {
            Some(n) => n == id,
            None => self.names.is_empty() && self.ids.get(id) == Some(&Some(qi)),
        }
    }

    /// Query record `qi`'s letters.
    fn record(&self, qi: usize) -> Result<&Arc<Vec<u8>>, String> {
        qi.checked_sub(self.base)
            .and_then(|k| self.residues.get(k))
            .ok_or_else(|| format!("query record {} is not in the query file", qi + 1))
    }

    fn fail(&self, msg: String) {
        let mut e = self.error.lock().unwrap();
        if e.is_none() {
            *e = Some(msg);
        }
    }

    pub(crate) fn check(&self) -> Result<(), String> {
        match self.error.lock().unwrap().take() {
            Some(e) => Err(e),
            None => Ok(()),
        }
    }

    /// The aligned query and subject strings of one HSP from its btop and
    /// query start (1-based, plus strand), as the search's text prints
    /// them: query on its plus strand, gaps as `-`. Checks btop's query
    /// letters against the record.
    pub(crate) fn aligned(&self, qi: usize, qstart: u32, btop: &str) -> Result<(Vec<u8>, Vec<u8>), String> {
        let res = self.record(qi)?;
        let b = btop.as_bytes();
        let (mut qa, mut sa) = (Vec::with_capacity(b.len()), Vec::with_capacity(b.len()));
        let mut p = (qstart as usize).checked_sub(1).ok_or("qstart 0")?;
        let mut i = 0;
        while i < b.len() {
            if b[i].is_ascii_digit() {
                let mut n = 0usize;
                while i < b.len() && b[i].is_ascii_digit() {
                    n = n * 10 + (b[i] - b'0') as usize;
                    i += 1;
                }
                let run = res.get(p..p + n).ok_or_else(|| format!("query record {}: the alignment runs past its end", qi + 1))?;
                qa.extend_from_slice(run);
                sa.extend_from_slice(run);
                p += n;
            } else {
                let (q, sl) = (b[i], b.get(i + 1).copied().unwrap_or(b'-'));
                i += 2;
                if q != b'-' {
                    let have = *res.get(p).ok_or_else(|| format!("query record {}: the alignment runs past its end", qi + 1))?;
                    if !have.eq_ignore_ascii_case(&q) {
                        return Err(format!(
                            "query record {} position {}: the query file has {} where the alignment has {} \
                             (not the query file this search read)",
                            qi + 1, p + 1, have as char, q as char
                        ));
                    }
                    p += 1;
                }
                qa.push(q);
                sa.push(sl);
            }
        }
        Ok((qa, sa))
    }
}

/// A run's query records for the units of a view: the whole file read
/// once (a file that can't be read again from an offset), or a seekable
/// file's checkpoints, each unit reading only its own records.
enum QuerySource {
    Whole(Arc<QuerySeqs>),
    File { path: String, rmblast: bool, checks: Vec<crate::query::window::Checkpoint> },
}

/// Records between checkpoints: a unit reads at most this many records
/// before its own.
const QUERY_EVERY: usize = 1024;

impl QuerySource {
    /// The query file of `run` (or `given`) as [`load_queries`] finds it.
    fn open(run: Option<&serde_json::Value>, given: Option<&str>) -> Result<QuerySource, String> {
        let r = run.cloned().unwrap_or_default();
        let path = match given {
            Some(p) => p.to_string(),
            None => recorded_query(&r)?,
        };
        let rmblast = r.get("program").and_then(|v| v.as_str()) == Some("rmblastn");
        use crate::query::window;
        let regular = std::fs::metadata(&path).map(|m| m.is_file()).unwrap_or(false);
        if path == "-" || !regular || (!rmblast && !window::seekable(&path)) {
            return load_queries(run, given).map(QuerySource::Whole);
        }
        let pre = if rmblast { window::prescan_rmblast(&path, None, QUERY_EVERY) } else { window::prescan(&path, None, QUERY_EVERY) }
            .map_err(|e| format!("{path}: {e}"))?;
        Ok(QuerySource::File { path, rmblast, checks: pre.checks })
    }

    /// Records `lo..=hi` (query indexes).
    fn slice(&self, lo: usize, hi: usize) -> Result<Arc<QuerySeqs>, String> {
        let (path, rmblast, checks) = match self {
            QuerySource::Whole(q) => return Ok(q.clone()),
            QuerySource::File { path, rmblast, checks } => (path, *rmblast, checks),
        };
        let at = checks.partition_point(|c| c.index <= lo);
        let c = checks.get(at.wrapping_sub(1)).ok_or_else(|| format!("query record {} is not in the query file", lo + 1))?;
        let mut rd = crate::query::window::QueryReader::open_at(path, c, rmblast, None)?;
        let (mut residues, mut names) = (Vec::with_capacity(hi + 1 - lo), Vec::with_capacity(hi + 1 - lo));
        let mut i = c.index;
        while i <= hi {
            let rec = rd.next_record()?.ok_or_else(|| format!("query record {} is not in the query file", i + 1))?;
            if i >= lo {
                residues.push(Arc::new(rec.residues.iter().map(|&c| crate::seq::alphabet::BLASTNA[crate::query::encode(c) as usize]).collect()));
                names.push(rec.id());
            }
            i += 1;
        }
        Ok(Arc::new(QuerySeqs { base: lo, residues, names, ids: Default::default(), error: std::sync::Mutex::new(None) }))
    }
}

/// Reads the query file of `run` (or `given`), as the search's program
/// read it. With no `given` path, the recorded file must still have the
/// size and modification time the search saw.
fn load_queries(run: Option<&serde_json::Value>, given: Option<&str>) -> Result<Arc<QuerySeqs>, String> {
    let r = run.cloned().unwrap_or_default();
    let path = match given {
        Some(p) => p.to_string(),
        None => recorded_query(&r)?,
    };
    let program = r.get("program").and_then(|v| v.as_str()).unwrap_or("blastn");
    let recs = if program == "rmblastn" {
        let text = std::fs::read(&path).map_err(|e| format!("{path}: {e}"))?;
        crate::query::layer::read_bytes_rmblast(&text, None)
    } else {
        crate::query::layer::read(&path, None)?.0
    };
    Ok(Arc::new(QuerySeqs::from_records(&recs)))
}

/// The query file a run recorded (its absolute path), if it still has the
/// size and modification time the search saw.
pub(crate) fn recorded_query(run: &serde_json::Value) -> Result<String, String> {
    let q = run.get("query").cloned().unwrap_or_default();
    let f = q.get("file").filter(|f| !f.is_null()).ok_or(
        "the file does not record the query file (written before blast-rs recorded it, or read from stdin): \
         give the query FASTA (-query)",
    )?;
    let abs = f.get("abs").and_then(|v| v.as_str()).ok_or("no query path recorded")?.to_string();
    let now = crate::output::store::file_id(&abs);
    if now.is_null() {
        return Err(format!("the search's query file {abs} is not readable: give the query FASTA (-query)"));
    }
    if now.get("size") != f.get("size") || now.get("mtime") != f.get("mtime") {
        return Err(format!(
            "the search's query file {abs} has changed since the search (size or modification time): \
             give the query FASTA (-query) to use it anyway"
        ));
    }
    Ok(abs)
}

impl QuerySeqs {
    /// The records' letters as the search prints them.
    pub(crate) fn from_records(recs: &[crate::query::layer::QueryRecord]) -> QuerySeqs {
        let mut ids = std::collections::HashMap::new();
        for (k, rec) in recs.iter().enumerate() {
            ids.entry(rec.id()).and_modify(|v: &mut Option<usize>| *v = None).or_insert(Some(k));
        }
        QuerySeqs {
            base: 0,
            names: Vec::new(),
            // the letters the search prints (src/output/tabular.rs, Row::new):
            // each residue through the blastna encoding and back
            residues: recs
                .iter()
                .map(|r| {
                    Arc::new(r.residues.iter().map(|&c| crate::seq::alphabet::BLASTNA[crate::query::encode(c) as usize]).collect())
                })
                .collect(),
            ids,
            error: std::sync::Mutex::new(None),
        }
    }
}

/// The printers of `cols` over batch `b` (`csv`: a "," delimiter).
fn cells<'a>(b: &'a RecordBatch, cols: &[Col], csv: bool, info: &RunInfo) -> Result<Vec<Cell<'a>>, String> {
    // an imported run's columns are those its text had
    let get = |n: &str| {
        let shadow = n.ends_with("_text");
        match &info.present {
            Some(p) if !shadow && !p.iter().any(|x| x == n) => None,
            _ => b.column_by_name(n),
        }
    };
    let missing = |c: Col| {
        format!("column {} is not stored in this file (stored: {})", tabular::name(c),
                b.schema().fields().iter().map(|f| f.name().as_str()).collect::<Vec<_>>().join(" "))
    };
    // a stored column printed as is: text, integers ("N/A" when null), or
    // `fmt` for floats (the `_text` shadow when an import kept one)
    let plain = |name: &str, c: Col| -> Result<Cell<'a>, String> {
        let a = get(name).ok_or_else(|| missing(c))?;
        let shadow = get(&format!("{name}_text")).map(|s| s.as_string::<i32>());
        Ok(match a.data_type() {
            DataType::Utf8 => {
                let a = a.as_string::<i32>();
                Box::new(move |i, o: &mut Vec<u8>| o.extend_from_slice(if a.is_valid(i) { a.value(i) } else { "N/A" }.as_bytes()))
            }
            DataType::UInt32 => {
                let a = a.as_primitive::<UInt32Type>();
                Box::new(move |i, o: &mut Vec<u8>| na(o, a.is_valid(i).then(|| a.value(i) as i64)))
            }
            DataType::Int32 => {
                let a = a.as_primitive::<Int32Type>();
                Box::new(move |i, o: &mut Vec<u8>| na(o, a.is_valid(i).then(|| a.value(i) as i64)))
            }
            DataType::Int64 => {
                let a = a.as_primitive::<Int64Type>();
                Box::new(move |i, o: &mut Vec<u8>| na(o, a.is_valid(i).then(|| a.value(i))))
            }
            DataType::Float64 => {
                let a = a.as_primitive::<Float64Type>();
                let f: fn(f64) -> String = match c {
                    Col::Evalue => tabular_evalue,
                    Col::Bitscore => tabular_bit_score,
                    Col::Pident => |v| format!("{v:.3}"),
                    _ => |v| format!("{v:.2}"),
                };
                Box::new(move |i, o: &mut Vec<u8>| match shadow.filter(|s| s.is_valid(i)) {
                    Some(s) => o.extend_from_slice(s.value(i).as_bytes()),
                    None if a.is_valid(i) => o.extend_from_slice(f(a.value(i)).as_bytes()),
                    None => o.extend_from_slice(b"N/A"),
                })
            }
            t => return Err(format!("column {name}: unexpected type {t}")),
        })
    };
    let u32c = |n: &str| get(n).map(|a| a.as_primitive::<UInt32Type>());
    let strc = |n: &str| get(n).map(|a| a.as_string::<i32>());
    let mut v: Vec<Cell<'a>> = Vec::new();
    for &c in cols {
        let name = tabular::name(c);
        if get(name).is_some() && !matches!(c, Col::Transi | Col::Transv | Col::CpgSites | Col::Pident | Col::Ppos) {
            v.push(match c {
                Col::Ssciname | Col::Scomname | Col::Sblastname | Col::Sskingdom => {
                    let a = strc(name).unwrap();
                    let q = csv && c != Col::Sskingdom;
                    Box::new(move |i, o: &mut Vec<u8>| {
                        o.extend_from_slice(TaxCols::one(if a.is_valid(i) { a.value(i) } else { "" }, q).as_bytes())
                    })
                }
                Col::Sscinames | Col::Scomnames | Col::Sblastnames => {
                    let a = strc(name).unwrap();
                    Box::new(move |i, o: &mut Vec<u8>| {
                        o.extend_from_slice(TaxCols::list(if a.is_valid(i) { a.value(i) } else { "N/A" }, csv).as_bytes())
                    })
                }
                _ => plain(name, c)?,
            });
            continue;
        }
        v.push(match c {
            // RMBlast's printed swap of the stored true counts
            Col::Transi => plain("transversions", c)?,
            Col::Transv => plain("cpg_sites", c)?,
            Col::CpgSites => plain("transitions", c)?,
            // percentages: as the text writer computes them when the counts
            // are there (a zero-length row prints 0), else as stored
            Col::Pident | Col::Ppos => {
                let digits = if c == Col::Pident { 3 } else { 2 };
                match (u32c("nident"), u32c("length")) {
                    (Some(n), Some(l)) if get(name).is_none() || get(&format!("{name}_text")).is_none() => {
                        Box::new(move |i, o: &mut Vec<u8>| {
                            let (n, l) = (n.value(i), l.value(i));
                            let s = if l > 0 { format!("{:.*}", digits, n as f64 / l as f64 * 100.0) } else { "0".into() };
                            o.extend_from_slice(s.as_bytes())
                        })
                    }
                    _ => plain(name, c)?,
                }
            }
            Col::Positive => plain("nident", c)?,
            Col::Qframe => Box::new(|_, o: &mut Vec<u8>| o.push(b'1')),
            Col::Frames | Col::Sframe => {
                let (s, e) = (u32c("sstart").ok_or_else(|| missing(c))?, u32c("send").ok_or_else(|| missing(c))?);
                let fr = c == Col::Frames;
                Box::new(move |i, o: &mut Vec<u8>| {
                    let m = s.value(i) > e.value(i);
                    o.extend_from_slice(match (fr, m) {
                        (true, true) => b"1/-1".as_slice(),
                        (true, false) => b"1/1",
                        (false, true) => b"-1",
                        (false, false) => b"1",
                    })
                })
            }
            Col::Cigar | Col::CigarEqx => {
                let (bt, st) = (strc("btop").ok_or_else(|| missing(c))?, strc("sstrand").ok_or_else(|| missing(c))?);
                let eqx = c == Col::CigarEqx;
                Box::new(move |i, o: &mut Vec<u8>| {
                    o.extend_from_slice(btop_cigar(bt.value(i), st.value(i) == "minus", eqx).as_bytes())
                })
            }
            // rebuilt from btop and the query records (docs/plans/alignment_output.md §2)
            Col::Qseq | Col::Sseq if info.query.is_some() => {
                let (bt, qs, qi) = (strc("btop").ok_or_else(|| missing(c))?, u32c("qstart").ok_or_else(|| missing(c))?,
                                    u32c("query_index").ok_or_else(|| missing(c))?);
                let seqs = info.query.clone().unwrap();
                let subject = c == Col::Sseq;
                Box::new(move |i, o: &mut Vec<u8>| match seqs.aligned(qi.value(i) as usize, qs.value(i), bt.value(i)) {
                    Ok((qa, sa)) => o.extend_from_slice(if subject { &sa } else { &qa }),
                    Err(e) => seqs.fail(e),
                })
            }
            // without -parse_deflines a query's ids are all its first word
            Col::Qacc | Col::Qaccver if !info.parse_deflines && get("qseqid").is_some() => plain("qseqid", c)?,
            Col::Qgi if !info.parse_deflines && get("qseqid").is_some() => Box::new(|_, o: &mut Vec<u8>| o.push(b'0')),
            _ => return Err(missing(c)),
        });
    }
    Ok(v)
}

/// The batch's first query id column.
fn query_ids(b: &RecordBatch) -> Option<arrow_array::StringArray> {
    ["qseqid", "qaccver", "qacc"].iter().find_map(|c| b.column_by_name(c)).map(|a| a.as_string::<i32>().clone())
}

fn na(o: &mut Vec<u8>, v: Option<i64>) {
    match v {
        Some(x) => {
            let _ = write!(o, "{x}");
        }
        None => o.extend_from_slice(b"N/A"),
    }
}

/// One run's rows and queries.
struct Run {
    hits: Vec<RecordBatch>,
    queries: Vec<RecordBatch>,
}

/// The file's runs (hits and queries split by the `run` column).
fn by_run(res: &Results) -> Result<Vec<Run>, String> {
    let hits = res.read(&Filter::default())?;
    let queries = res.queries()?;
    let mut runs: Vec<Run> = Vec::new();
    let mut split = |batches: Vec<RecordBatch>, q: bool| -> Result<(), String> {
        for b in batches {
            if b.num_rows() == 0 {
                continue;
            }
            let r = super::u32s(&b, "run").ok_or("no run column")?;
            let mut start = 0;
            for i in 1..=b.num_rows() {
                if i == b.num_rows() || r.value(i) != r.value(start) {
                    let k = r.value(start) as usize;
                    while runs.len() <= k {
                        runs.push(Run { hits: Vec::new(), queries: Vec::new() });
                    }
                    let part = b.slice(start, i - start);
                    if q { runs[k].queries.push(part) } else { runs[k].hits.push(part) }
                    start = i;
                }
            }
        }
        Ok(())
    };
    split(hits, false)?;
    split(queries, true)?;
    if runs.is_empty() {
        runs.push(Run { hits: Vec::new(), queries: Vec::new() });
    }
    Ok(runs)
}

/// Renders `res` as `outfmt`: `-outfmt` text (`"6 std"`, `"7 qseqid sseqid
/// btop"`, `"10 delim=; std"`, …) or `sam` / `paf`.
///
/// `-outfmt 7` lists every searched query from the queries table
/// (`-query-table`). A file without it gives the queries with hits only,
/// each titled by its id (`# Query: <qseqid>`, not the definition line),
/// and `# BLAST processed N queries` counts those; the rows are the same.
pub fn view(res: &Results, outfmt: &str, out: &mut dyn Write) -> Result<(), String> {
    view_with(res, outfmt, out, &ViewOptions::default())
}

/// [`view`] with options: the query FASTA for columns rebuilt from btop.
pub fn view_with(res: &Results, outfmt: &str, out: &mut dyn Write, o: &ViewOptions) -> Result<(), String> {
    let w = |out: &mut dyn Write, b: &[u8]| out.write_all(b).map_err(|e| e.to_string());
    match outfmt.trim() {
        "sam" | "paf" => {
            if let Some(units) = res.ordered_hit_units()? {
                return alignment_ordered(res, &units, outfmt.trim(), o, out);
            }
            return w(out, alignment_text(res, outfmt.trim(), o)?.as_bytes());
        }
        "0" => return super::pairwise::render(res, out, o),
        _ => {}
    }
    // the `bb` preset, as the search reads it
    let expanded;
    let outfmt = match outfmt.trim().split_once(' ').map_or((outfmt.trim(), ""), |(a, b)| (a, b)) {
        (crate::cli::frontend::BB_PRESET, rest) => {
            expanded = format!("6 {} {rest}", crate::cli::frontend::BB_COLUMNS);
            expanded.trim_end()
        }
        _ => outfmt,
    };
    let l = layout(outfmt)?;
    let csv = l.delim == ",";
    let runs_meta = res.runs();
    // qseq / sseq the file does not store: rebuilt from btop and the query
    let rebuild = l.cols.iter().any(|&c| matches!(c, Col::Qseq | Col::Sseq) && !res.has(tabular::name(c)))
        && res.has("btop");
    // a library session's file: sorted by run by construction, streamed
    if let Some(infos) = session_infos(res)? {
        return view_session(&l, res, &infos, out);
    }
    let query = |k: usize| -> Result<Option<Arc<QuerySeqs>>, String> {
        if !rebuild {
            return Ok(None);
        }
        if runs_meta.len() > 1 && o.query.is_some() {
            return Err("this file holds several runs: qseq/sseq are rebuilt from each run's own query file \
                        (-query names one file)".into());
        }
        load_queries(runs_meta.get(k), o.query.as_deref()).map(Some)
    };
    // a search's own file: streamed in BLAST's order by its order index
    if let Some(units) = res.ordered_hit_units()? {
        let queries = if l.kind == 7 { res.ordered_queries()? } else { None };
        let info = run_info(runs_meta.first());
        let src = if rebuild { Some(QuerySource::open(runs_meta.first(), o.query.as_deref())?) } else { None };
        return view_ordered(&l, &info, Hits::Units(&units, o.threads.max(1), src.as_ref()), queries, out);
    }
    for (k, run) in by_run(res)?.iter().enumerate() {
        let mut info = run_info(runs_meta.get(k));
        info.query = query(k)?;
        let mut buf: Vec<u8> = Vec::with_capacity(1 << 20);
        if l.kind == 20 {
            let names: Vec<&str> = l.cols.iter().map(|&c| tabular::name(c)).collect();
            buf.extend_from_slice(names.join(&l.delim).as_bytes());
            buf.push(b'\n');
        }
        // each row's text, query by query
        let mut rows: Vec<(u32, usize, usize)> = Vec::new(); // (query_index, batch, row)
        let printers: Vec<Vec<Cell>> =
            run.hits.iter().map(|b| cells(b, &l.cols, csv, &info)).collect::<Result<_, _>>()?;
        for (bi, b) in run.hits.iter().enumerate() {
            let qi = super::u32s(b, "query_index").ok_or("no query_index column")?;
            rows.extend((0..b.num_rows()).map(|i| (qi.value(i), bi, i)));
        }
        // BLAST's order: a search writes each query's rows together and in
        // order (subject rank, HSP rank) but the queries in the order their
        // parts finished, so a stable sort by query index restores it
        rows.sort_by_key(|r| r.0);
        let row = |buf: &mut Vec<u8>, bi: usize, i: usize| {
            for (k, p) in printers[bi].iter().enumerate() {
                if k > 0 {
                    buf.extend_from_slice(l.delim.as_bytes());
                }
                p(i, buf);
            }
            buf.push(b'\n');
        };
        if l.kind != 7 {
            for &(_, bi, i) in &rows {
                row(&mut buf, bi, i);
                if buf.len() > 1 << 20 {
                    w(out, &buf)?;
                    buf.clear();
                }
            }
            w(out, &buf)?;
            if let Some(q) = &info.query {
                q.check()?;
            }
            continue;
        }
        // -outfmt 7: every searched query (the queries table), its rows
        let labels: Vec<&str> = l.cols.iter().map(|&c| tabular::label(c)).collect();
        let mut queries: Vec<(u32, String)> = Vec::new();
        for b in &run.queries {
            let (qi, t) = (super::u32s(b, "query_index").ok_or("no query_index")?, b.column_by_name("query_title").ok_or("no query_title")?);
            let t = t.as_string::<i32>();
            queries.extend((0..b.num_rows()).map(|i| (qi.value(i), t.value(i).to_string())));
        }
        queries.sort_by_key(|q| q.0);
        if queries.is_empty() {
            // no queries table: the queries with hits, titled by id
            let ids = run.hits.iter().map(query_ids).collect::<Vec<_>>();
            for &(q, bi, i) in &rows {
                if queries.last().is_none_or(|x| x.0 != q) {
                    queries.push((q, ids[bi].as_ref().map_or(String::new(), |a| a.value(i).to_string())));
                }
            }
        }
        let mut at = 0;
        for (q, title) in &queries {
            let end = at + rows[at..].iter().take_while(|r| r.0 == *q).count();
            let n = end - at;
            let _ = writeln!(buf, "# {}", info.program_line);
            let _ = writeln!(buf, "# Query: {title}");
            let _ = writeln!(buf, "# Database: {}", info.db_arg);
            if n > 0 {
                let _ = writeln!(buf, "# Fields: {}", labels.join(", "));
            }
            let _ = writeln!(buf, "# {n} hits found");
            for &(_, bi, i) in &rows[at..end] {
                row(&mut buf, bi, i);
            }
            at = end;
            if buf.len() > 1 << 20 {
                w(out, &buf)?;
                buf.clear();
            }
        }
        if at != rows.len() {
            return Err("hits rows are not in the queries table's order".into());
        }
        let _ = writeln!(buf, "# BLAST processed {} queries", queries.len());
        w(out, &buf)?;
        if let Some(q) = &info.query {
            q.check()?;
        }
    }
    Ok(())
}

/// Where [`view_ordered`]'s hits rows come from, in query order.
enum Hits<'a> {
    /// batches, rendered as they arrive (one thread)
    Iter(super::BatchIter),
    /// units read and rendered on `.1` threads, written in order; `.2`:
    /// the query records the units' rows need (each unit reads its own)
    Units(&'a super::OrderedUnits, usize, Option<&'a QuerySource>),
}

/// The lowest and highest `query_index` of `batches`' rows.
fn query_span(batches: &[RecordBatch]) -> Result<Option<(usize, usize)>, String> {
    let mut span: Option<(usize, usize)> = None;
    for b in batches {
        let qi = super::u32s(b, "query_index").ok_or("no query_index column")?;
        for i in 0..b.num_rows() {
            let q = qi.value(i) as usize;
            span = Some(span.map_or((q, q), |(lo, hi)| (lo.min(q), hi.max(q))));
        }
    }
    Ok(span)
}

/// `info` for one unit: with its own slice of the query records when the
/// view needs them.
fn unit_info(info: &RunInfo, q: Option<&QuerySource>, batches: &[RecordBatch]) -> Result<RunInfo, String> {
    let mut i = info.clone();
    if let (Some(q), Some((lo, hi))) = (q, query_span(batches)?) {
        i.query = Some(q.slice(lo, hi)?);
    }
    Ok(i)
}

/// `f` of each hits batch, in order, to `consume`: batch by batch for
/// [`Hits::Iter`], unit by unit on threads for [`Hits::Units`].
fn each_batch<T: Send, R>(hits: Hits, info: &RunInfo, f: &(dyn Fn(&RecordBatch, &RunInfo) -> Result<T, String> + Sync),
                          consume: impl FnOnce(&mut dyn Iterator<Item = Result<T, String>>) -> Result<R, String>)
                          -> Result<R, String> {
    match hits {
        Hits::Iter(it) => {
            let r = consume(&mut it.map(|b| b.and_then(|b| f(&b, info))))?;
            info.query.as_ref().map_or(Ok(()), |q| q.check())?;
            Ok(r)
        }
        Hits::Units(u, threads, q) => {
            let unit = |k: usize| -> Result<Vec<T>, String> {
                let batches = u.read(k)?;
                let info = unit_info(info, q, &batches)?;
                let v = batches.iter().map(|b| f(b, &info)).collect::<Result<Vec<T>, String>>()?;
                // a letter disagreement a printer found (in this unit)
                info.query.as_ref().map_or(Ok(()), |q| q.check())?;
                Ok(v)
            };
            ordered(u.len(), threads, unit, |it| {
                consume(&mut it.flat_map(|r| -> Box<dyn Iterator<Item = Result<T, String>>> {
                    match r {
                        Ok(v) => Box::new(v.into_iter().map(Ok)),
                        Err(e) => Box::new(std::iter::once(Err(e))),
                    }
                }))
            })
        }
    }
}

/// `f(0)`, ..., `f(n - 1)` computed on `threads` threads and handed to
/// `consume` in order; a thread starts unit `k` only when `consume` has
/// taken all but `2 x threads` of the units before it, so at most that
/// many results are held.
fn ordered<T: Send, R>(n: usize, threads: usize, f: impl Fn(usize) -> Result<T, String> + Sync,
                       consume: impl FnOnce(&mut dyn Iterator<Item = Result<T, String>>) -> R) -> R {
    use std::sync::atomic::{AtomicBool, AtomicUsize, Ordering::Relaxed};
    use std::sync::{mpsc, Condvar, Mutex};
    let threads = threads.clamp(1, n.max(1));
    if threads == 1 {
        return consume(&mut (0..n).map(&f));
    }
    let window = threads + 2;
    let next = AtomicUsize::new(0);
    // units `consume` has taken
    let taken = Mutex::new(0usize);
    let cv = Condvar::new();
    let stop = AtomicBool::new(false);
    struct InOrder<'s, T> {
        rx: mpsc::Receiver<(usize, Result<T, String>)>,
        pending: std::collections::BTreeMap<usize, Result<T, String>>,
        at: usize,
        n: usize,
        taken: &'s Mutex<usize>,
        cv: &'s Condvar,
    }
    impl<T> Iterator for InOrder<'_, T> {
        type Item = Result<T, String>;
        fn next(&mut self) -> Option<Self::Item> {
            if self.at >= self.n {
                return None;
            }
            loop {
                if let Some(r) = self.pending.remove(&self.at) {
                    self.at += 1;
                    *self.taken.lock().unwrap() = self.at;
                    self.cv.notify_all();
                    return Some(r);
                }
                match self.rx.recv() {
                    Ok((k, r)) => {
                        self.pending.insert(k, r);
                    }
                    Err(_) => {
                        self.at = self.n;
                        return Some(Err("the view's threads ended early".into()));
                    }
                }
            }
        }
    }
    std::thread::scope(|s| {
        let (tx, rx) = mpsc::channel();
        for _ in 0..threads {
            let (tx, next, taken, cv, stop, f) = (tx.clone(), &next, &taken, &cv, &stop, &f);
            s.spawn(move || loop {
                let k = next.fetch_add(1, Relaxed);
                if k >= n {
                    break;
                }
                {
                    let mut t = taken.lock().unwrap();
                    while k >= *t + window && !stop.load(Relaxed) {
                        t = cv.wait(t).unwrap();
                    }
                }
                if stop.load(Relaxed) {
                    break;
                }
                let r = std::panic::catch_unwind(std::panic::AssertUnwindSafe(|| f(k)))
                    .unwrap_or_else(|_| Err("a view thread panicked".into()));
                if tx.send((k, r)).is_err() {
                    break;
                }
            });
        }
        drop(tx);
        let mut it = InOrder { rx, pending: Default::default(), at: 0, n, taken: &taken, cv: &cv };
        let r = consume(&mut it);
        // an early end (an error): wake and stop the threads
        stop.store(true, Relaxed);
        drop(it);
        let _g = taken.lock().unwrap();
        cv.notify_all();
        r
    })
}

/// [`view`] of a file with an order index: `hits` (and, for `-outfmt 7`,
/// `queries`) arrive in query order, so the text is written as it is
/// rendered; with [`Hits::Units`] the rows are read and rendered on
/// threads and written in order (at most 2 x threads units held).
fn view_ordered(l: &Layout, info: &RunInfo, hits: Hits, queries: Option<super::BatchIter>,
                out: &mut dyn Write) -> Result<(), String> {
    let csv = l.delim == ",";
    let w = |out: &mut dyn Write, b: &[u8]| out.write_all(b).map_err(|e| e.to_string());
    let mut buf: Vec<u8> = Vec::with_capacity(1 << 20);
    if l.kind == 20 {
        let names: Vec<&str> = l.cols.iter().map(|&c| tabular::name(c)).collect();
        buf.extend_from_slice(names.join(&l.delim).as_bytes());
        buf.push(b'\n');
    }
    let row = |buf: &mut Vec<u8>, printers: &[Cell], i: usize| {
        for (k, p) in printers.iter().enumerate() {
            if k > 0 {
                buf.extend_from_slice(l.delim.as_bytes());
            }
            p(i, buf);
        }
        buf.push(b'\n');
    };
    if l.kind != 7 {
        let render = |b: &RecordBatch, info: &RunInfo| -> Result<Vec<u8>, String> {
            let printers = cells(b, &l.cols, csv, info)?;
            let mut t = Vec::new();
            for i in 0..b.num_rows() {
                row(&mut t, &printers, i);
            }
            Ok(t)
        };
        return each_batch(hits, info, &render, |texts| {
            for t in texts {
                buf.extend_from_slice(&t?);
                if buf.len() > 1 << 20 {
                    w(out, &buf)?;
                    buf.clear();
                }
            }
            w(out, &buf)
        });
    }
    // -outfmt 7: one block per query; its rows are rendered first (the
    // block's "# N hits found" precedes them)
    let labels: Vec<&str> = l.cols.iter().map(|&c| tabular::label(c)).collect();
    let block = |buf: &mut Vec<u8>, title: &str, n: usize, rows: &[u8]| {
        let _ = writeln!(buf, "# {}", info.program_line);
        let _ = writeln!(buf, "# Query: {title}");
        let _ = writeln!(buf, "# Database: {}", info.db_arg);
        if n > 0 {
            let _ = writeln!(buf, "# Fields: {}", labels.join(", "));
        }
        let _ = writeln!(buf, "# {n} hits found");
        buf.extend_from_slice(rows);
    };
    // the hits as (query index, the row's id when it starts a query's
    // run: titles blocks without a queries table, row text), in order
    type HitRow = (u32, Option<String>, Vec<u8>);
    let render = |b: &RecordBatch, info: &RunInfo| -> Result<Vec<HitRow>, String> {
        let qi = super::u32s(b, "query_index").ok_or("no query_index column")?;
        let ids = query_ids(b);
        let printers = cells(b, &l.cols, csv, info)?;
        let mut v = Vec::with_capacity(b.num_rows());
        for i in 0..b.num_rows() {
            let mut t = Vec::new();
            row(&mut t, &printers, i);
            let first = i == 0 || qi.value(i) != qi.value(i - 1);
            let id = first.then(|| ids.as_ref().map_or(String::new(), |a| a.value(i).to_string()));
            v.push((qi.value(i), id, t));
        }
        Ok(v)
    };
    each_batch(hits, info, &render, |batches| {
    let mut hit_rows = batches.flat_map(|r| -> Box<dyn Iterator<Item = Result<HitRow, String>>> {
        match r {
            Ok(v) => Box::new(v.into_iter().map(Ok)),
            Err(e) => Box::new(std::iter::once(Err(e))),
        }
    }).peekable();
    let mut processed = 0usize;
    let mut rows: Vec<u8> = Vec::new();
    match queries {
        Some(qs) => {
            for b in qs {
                let b = b?;
                let qi = super::u32s(&b, "query_index").ok_or("no query_index")?;
                let t = b.column_by_name("query_title").ok_or("no query_title")?.as_string::<i32>();
                for i in 0..b.num_rows() {
                    let q = qi.value(i);
                    let mut n = 0;
                    rows.clear();
                    while let Some(Ok((hq, _, _))) = hit_rows.peek() {
                        if *hq != q {
                            break;
                        }
                        let (_, _, text) = hit_rows.next().unwrap()?;
                        rows.extend_from_slice(&text);
                        n += 1;
                    }
                    if let Some(Err(_)) = hit_rows.peek() {
                        return Err(hit_rows.next().unwrap().unwrap_err());
                    }
                    block(&mut buf, t.value(i), n, &rows);
                    processed += 1;
                    if buf.len() > 1 << 20 {
                        w(out, &buf)?;
                        buf.clear();
                    }
                }
            }
            if hit_rows.next().is_some() {
                return Err("hits rows are not in the queries table's order".into());
            }
        }
        None => {
            // no queries table: the queries with hits, titled by id
            let mut cur: Option<(u32, String)> = None;
            let mut n = 0;
            for x in hit_rows {
                let (q, id, t) = x?;
                if cur.as_ref().is_none_or(|c| c.0 != q) {
                    if let Some((_, title)) = cur.take() {
                        block(&mut buf, &title, n, &rows);
                        processed += 1;
                    }
                    rows.clear();
                    n = 0;
                    cur = Some((q, id.unwrap_or_default()));
                }
                rows.extend_from_slice(&t);
                n += 1;
                if buf.len() > 1 << 20 {
                    w(out, &buf)?;
                    buf.clear();
                }
            }
            if let Some((_, title)) = cur {
                block(&mut buf, &title, n, &rows);
                processed += 1;
            }
        }
    }
    let _ = writeln!(buf, "# BLAST processed {processed} queries");
    w(out, &buf)
    })
}

/// A session file's per-run text facts (`None`: not a session file), from
/// its calls table and argument sets.
fn session_infos(res: &Results) -> Result<Option<Vec<RunInfo>>, String> {
    let Some(meta) = res.metadata().get(crate::output::store::schema::KEY_SESSION) else { return Ok(None) };
    let v: serde_json::Value = serde_json::from_str(meta).map_err(|e| format!("session metadata: {e}"))?;
    let sets = v.get("argsets").and_then(|a| a.as_array()).cloned().unwrap_or_default();
    let calls = crate::output::store::session::calls_path(res.path());
    let c = Results::open(&calls)?;
    let mut infos = Vec::new();
    for b in c.read(&super::Filter::default())? {
        let run = super::u32s(&b, "run").ok_or("calls: no run column")?;
        let set = super::u32s(&b, "argset").ok_or("calls: no argset column")?;
        let db = b.column_by_name("db").ok_or("calls: no db column")?.as_string::<i32>();
        for i in 0..b.num_rows() {
            if run.value(i) as usize != infos.len() {
                return Err("calls table out of run order".into());
            }
            let opts = sets.get(set.value(i) as usize).and_then(|s| s.get("options"));
            infos.push(RunInfo {
                db_arg: db.value(i).to_string(),
                program_line: "BLASTN 2.17.0+".into(),
                parse_deflines: opts.and_then(|o| o.get("parse_deflines")).and_then(|x| x.as_bool()).unwrap_or(false),
                present: None,
                query: None,
            });
        }
    }
    Ok(Some(infos))
}

/// [`view`] of a session file: rows in file order are already in (run,
/// query, rank) order; each run's text as [`view_ordered`] makes it
/// (`-outfmt 6` and `10` row by row; `7` and `20` one run at a time).
fn view_session(l: &Layout, res: &Results, infos: &[RunInfo], out: &mut dyn Write) -> Result<(), String> {
    let csv = l.delim == ",";
    let w = |out: &mut dyn Write, b: &[u8]| out.write_all(b).map_err(|e| e.to_string());
    let info = |run: u32| infos.get(run as usize).ok_or_else(|| format!("run {run} is not in the calls table"));
    let mut buf: Vec<u8> = Vec::with_capacity(1 << 20);
    let mut pending: Vec<RecordBatch> = Vec::new();
    let mut cur: Option<u32> = None;
    let per_run = matches!(l.kind, 7 | 20);
    let flush = |pending: &mut Vec<RecordBatch>, run: Option<u32>, out: &mut dyn Write| -> Result<(), String> {
        if let Some(r) = run {
            let it: super::BatchIter = Box::new(std::mem::take(pending).into_iter().map(Ok));
            view_ordered(l, info(r)?, Hits::Iter(it), None, out)?;
        }
        Ok(())
    };
    for b in res.scan(&super::Filter::default())? {
        let b = b?;
        let runs = super::u32s(&b, "run").ok_or("no run column")?;
        let mut start = 0;
        for i in 1..=b.num_rows() {
            if i < b.num_rows() && runs.value(i) == runs.value(start) {
                continue;
            }
            let run = runs.value(start);
            let slice = b.slice(start, i - start);
            start = i;
            if per_run {
                if cur != Some(run) {
                    flush(&mut pending, cur, out)?;
                    cur = Some(run);
                }
                pending.push(slice);
                continue;
            }
            let printers = cells(&slice, &l.cols, csv, info(run)?)?;
            for k in 0..slice.num_rows() {
                for (j, p) in printers.iter().enumerate() {
                    if j > 0 {
                        buf.extend_from_slice(l.delim.as_bytes());
                    }
                    p(k, &mut buf);
                }
                buf.push(b'\n');
            }
            if buf.len() > 1 << 20 {
                w(out, &buf)?;
                buf.clear();
            }
        }
    }
    flush(&mut pending, cur, out)?;
    w(out, &buf)
}

/// SAM or PAF of a search's own file (its order index): unit by unit on
/// [`ViewOptions::threads`] threads, written in order. Each unit's rows go
/// through the tabular text of [`alignment_columns`] into records, as
/// [`alignment_text`] does with the whole file; SAM first reads the
/// subjects (its `@SQ` lines) in a pass of their own. A record is SAM's
/// secondary (FLAG 256) when its query's previous row precedes it.
fn alignment_ordered(res: &Results, units: &super::OrderedUnits, to: &str, o: &ViewOptions, out: &mut dyn Write)
                     -> Result<(), String> {
    use crate::output::alnfmt::{self, Format, paf, sam, tabular::Spec};
    let w = |out: &mut dyn Write, b: &[u8]| out.write_all(b).map_err(|e| e.to_string());
    let spec = alignment_columns(res)?;
    let l = layout(&spec)?;
    let fmt = Format::Tabular(Spec::parse(&spec).map_err(|e| e.0)?);
    let runs = res.runs();
    let info = run_info(runs.first());
    let threads = o.threads.max(1);
    let is_sam = to == "sam";
    // SAM's SEQ: the records of -query, else of the search's own query
    // file while it is as the search saw it (else no SEQ, `*`)
    let src = match (is_sam, &o.query) {
        (false, _) => None,
        (true, Some(p)) => Some(QuerySource::open(runs.first(), Some(p))?),
        (true, None) => QuerySource::open(runs.first(), None).ok(),
    };
    let tab_rows = |b: &RecordBatch| -> Result<Vec<alnfmt::Alignment>, String> {
        let printers = cells(b, &l.cols, false, &info)?;
        let mut t = Vec::new();
        for i in 0..b.num_rows() {
            for (k, p) in printers.iter().enumerate() {
                if k > 0 {
                    t.push(b'\t');
                }
                p(i, &mut t);
            }
            t.push(b'\n');
        }
        let t = String::from_utf8(t).map_err(|e| e.to_string())?;
        let recs = alnfmt::read(&fmt, &t).map_err(|e| e.0)?.0;
        if recs.len() != b.num_rows() {
            return Err("a row of the file did not read back as an alignment".into());
        }
        Ok(recs)
    };
    // SAM: the subjects, in first-seen order, and each unit's last query;
    // only the subject id and length columns rendered (as the records'
    // sname and slen read them)
    let mut last: Vec<u32> = Vec::new();
    if is_sam {
        let scol = spec.split_whitespace().nth(2).ok_or("no subject id column")?;
        if !res.has("slen") {
            return Err("SAM needs the subject length for its @SQ line: the file has no slen column".into());
        }
        let sl = layout(&format!("6 {scol} slen"))?;
        let scan = |k: usize| -> Result<(Vec<(String, u64)>, u32), String> {
            let batches = units.read(k)?;
            let (mut subs, mut at) = (Vec::<(String, u64)>::new(), std::collections::HashMap::<String, usize>::new());
            let mut q = 0;
            let mut t = Vec::new();
            for b in &batches {
                let printers = cells(b, &sl.cols, false, &info)?;
                for i in 0..b.num_rows() {
                    t.clear();
                    printers[0](i, &mut t);
                    let name = String::from_utf8_lossy(&t).into_owned();
                    t.clear();
                    printers[1](i, &mut t);
                    let len: u64 = std::str::from_utf8(&t).ok().and_then(|x| x.parse().ok())
                        .ok_or_else(|| format!("subject {name}: no subject length for its @SQ line"))?;
                    match at.get(&name) {
                        Some(&j) if subs[j].1 != len => {
                            return Err(format!("subject {name} has two lengths ({} and {len})", subs[j].1));
                        }
                        Some(_) => {}
                        None => {
                            at.insert(name.clone(), subs.len());
                            subs.push((name, len));
                        }
                    }
                }
                let qi = super::u32s(b, "query_index").ok_or("no query_index column")?;
                if b.num_rows() > 0 {
                    q = qi.value(b.num_rows() - 1);
                }
            }
            Ok((subs, q))
        };
        let mut subjects: Vec<(String, u64)> = Vec::new();
        let mut at: std::collections::HashMap<String, usize> = std::collections::HashMap::new();
        ordered(units.len(), threads, scan, |it| -> Result<(), String> {
            for r in it {
                let (subs, q) = r?;
                for (n, len) in subs {
                    match at.get(&n) {
                        Some(&k) if subjects[k].1 != len => {
                            return Err(format!("subject {n} has two lengths ({} and {len})", subjects[k].1));
                        }
                        Some(_) => {}
                        None => {
                            at.insert(n.clone(), subjects.len());
                            subjects.push((n, len));
                        }
                    }
                }
                last.push(q);
            }
            Ok(())
        })?;
        w(out, sam::header(&subjects).as_bytes())?;
    }
    let unit = |k: usize| -> Result<Vec<u8>, String> {
        let batches = units.read(k)?;
        let qs = match (&src, query_span(&batches)?) {
            (Some(q), Some((lo, hi))) => Some(q.slice(lo, hi)?),
            _ => None,
        };
        let mut prev = k.checked_sub(1).and_then(|j| last.get(j).copied());
        // rows to records to text a piece at a time (records are large)
        const PIECE: usize = 8192;
        let mut text = String::new();
        for b in &batches {
            for at in (0..b.num_rows()).step_by(PIECE) {
                let b = b.slice(at, PIECE.min(b.num_rows() - at));
                let mut recs = tab_rows(&b)?;
                let qi = super::u32s(&b, "query_index").ok_or("no query_index column")?;
                let mut secondary = Vec::with_capacity(recs.len());
                for (i, r) in recs.iter_mut().enumerate() {
                    let q = qi.value(i);
                    secondary.push(prev == Some(q));
                    prev = Some(q);
                    if let Some(qs) = &qs {
                        if !qs.is_named(q as usize, &r.qname) {
                            return Err(format!("query {}: record {} of the query file has another id \
                                                (not the query file this search read)", r.qname, q + 1));
                        }
                        r.add_query_sequence(qs.record(q as usize)?.clone()).map_err(|e| e.0)?;
                    }
                }
                if is_sam {
                    sam::body(&mut text, &recs, &secondary).map_err(|e| e.0)?;
                } else {
                    text += &paf::write(&recs).map_err(|e| e.0)?;
                }
            }
        }
        Ok(text.into_bytes())
    };
    ordered(units.len(), threads, unit, |it| -> Result<(), String> {
        for t in it {
            w(out, &t?)?;
        }
        Ok(())
    })
}

/// The columns SAM and PAF are made from (those the file has; the
/// alignment from qseq/sseq when stored, else btop).
pub(crate) fn alignment_columns(res: &Results) -> Result<String, String> {
    let has = |c: &str| res.has(c);
    let q = ["qseqid", "qaccver", "qacc"].into_iter().find(|c| has(c)).ok_or("no query id column")?;
    let s = ["sseqid", "saccver", "sacc"].into_iter().find(|c| has(c)).ok_or("no subject id column")?;
    let mut v = vec![q, s];
    v.extend(["qlen", "slen", "qstart", "qend", "sstart", "send", "sstrand", "evalue", "bitscore", "score"].into_iter().filter(|c| has(c)));
    if has("qseq") && has("sseq") {
        v.extend(["qseq", "sseq"]);
    } else if has("btop") {
        v.push("btop");
    } else if has("cigar_eqx") {
        v.push("cigar_eqx");
    } else if has("cigar") {
        v.push("cigar");
    } else {
        return Err("SAM and PAF need the alignment: the file has no btop (or qseq and sseq, or cigar) column. \
                    Re-run with the default columns (btop is stored unless -btop is given) or add qseq sseq"
            .into());
    }
    Ok(format!("6 {}", v.join(" ")))
}

/// SAM or PAF: the rows as `-outfmt 6` text with [`alignment_columns`],
/// converted by `alnfmt` (as `alnconvert --from tabular --fields <those
/// columns> --to sam|paf` converts the search's text).
fn alignment_text(res: &Results, to: &str, o: &ViewOptions) -> Result<String, String> {
    use crate::output::alnfmt::{self, Format, tabular::Spec};
    let spec = alignment_columns(res)?;
    let mut text = Vec::new();
    view(res, &spec, &mut text)?;
    let text = String::from_utf8(text).map_err(|e| e.to_string())?;
    let fmt = Format::Tabular(Spec::parse(&spec).map_err(|e| e.0)?);
    let (mut recs, _) = alnfmt::read(&fmt, &text).map_err(|e| e.0)?;
    // SAM's SEQ from the query records: those -query names, else the
    // search's own query file when it is still as the search saw it (no
    // SEQ, `*`, otherwise); one run only (ids are matched within a run)
    let runs = res.runs();
    if to == "sam" && runs.len() == 1 {
        let seqs = match &o.query {
            Some(p) => Some(load_queries(runs.first(), Some(p))?),
            None => load_queries(runs.first(), None).ok(),
        };
        if let Some(q) = seqs {
            for r in &mut recs {
                let k = match q.ids.get(&r.qname) {
                    Some(Some(k)) => *k,
                    Some(None) => return Err(format!("query id {} names more than one record in the query file", r.qname)),
                    None => return Err(format!("query id {} is not in the query file", r.qname)),
                };
                r.add_query_sequence(q.residues[k].clone()).map_err(|e| e.0)?;
            }
        }
    }
    let out = if to == "sam" { Format::Sam } else { Format::Paf };
    alnfmt::write(&out, &recs).map_err(|e| e.0)
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::tabular::Row;

    /// The cigar columns made from btop equal the text writer's.
    #[test]
    fn cigar_from_btop() {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = |m: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % m
        };
        for _ in 0..20000 {
            let n = next(60) as usize + 1;
            let (mut qa, mut sa) = (Vec::new(), Vec::new());
            for _ in 0..n {
                let (q, s) = match next(5) {
                    0 => (b'-', b"ACGTN"[next(5) as usize]),
                    1 => (b"ACGTN"[next(5) as usize], b'-'),
                    _ => (b"ACGTN"[next(5) as usize], b"ACGTN"[next(5) as usize]),
                };
                qa.push(q);
                sa.push(s);
            }
            let row = Row { qa, sa, minus: next(2) == 1, cols: vec![] };
            for eqx in [false, true] {
                assert_eq!(btop_cigar(&row.btop(), row.minus, eqx), row.cigar(eqx));
            }
        }
    }

    #[test]
    fn layouts() {
        let l = layout("10 delim=; qseqid sseqid").unwrap();
        assert_eq!((l.kind, l.delim.as_str(), l.cols.len()), (10, ";", 2));
        assert_eq!(layout("7").unwrap().cols.len(), 12);
        assert!(layout("5").is_err());
    }
}
