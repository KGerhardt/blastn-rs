//! The search's result-file writer: [`StoreWriter`], fed one query batch
//! at a time in the engine's commit order, as [`TabularWriter`] is (same
//! `batch` arguments, same per-row values: ids, coordinates, alignment
//! shape, rendered letters, coverage, taxonomy and RMBlast statistics come
//! from the functions the tabular writer prints from).
//!
//! [`TabularWriter`]: crate::output::tabular::TabularWriter

use std::collections::HashMap;
use std::ops::Range;

use arrow_schema::SchemaRef;

use super::build::{Builders, ColB};
use super::pq::{Encoded, Encoder};
use super::sink::Sink;
use super::{schema, StoreSpec};
use crate::cli::frontend::Resolved;
use crate::engine::{QueryHits, Target};
use crate::output::render::{Cols, Rendered, cigar_m, coords, shape};
use crate::output::tabular::{self, BatchIds, Col, QueryIds, SubjectInfo, TaxCols};
use crate::query::window::QueryWindow;
use crate::query::layer::QueryRecord;

/// A hits column (see [`schema::CORE`], [`schema::OPTIONAL`]).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
enum H {
    Run, QueryIndex, Qseqid, Qlen, SubjectOid, Sseqid, Slen, SubjectRank, HspRank, Qstart, Qend, Sstart, Send, Sstrand,
    Length, Nident, Mismatch, Gapopen, Gaps, Pident, Score, Bitscore, Evalue, Btop, Qgi, Qacc, Qaccver, Sallseqid, Sgi,
    Sallgi, Sacc, Saccver, Sallacc, Stitle, Salltitles, Qseq, Sseq, Positive, Ppos, Frames, Qframe, Sframe, Staxid,
    Ssciname, Scomname, Sblastname, Sskingdom, Staxids, Sscinames, Scomnames, Sblastnames, Sskingdoms, Qcovs, Qcovhsp,
    Qcovus, Cigar, CigarEqx, Kdiv, CpgKdiv, PercSub, PercQueryGap, PercDbGap, Transitions, Transversions, CpgSites,
}

const H_NAMES: [(&str, H); 65] = [
    ("run", H::Run), ("query_index", H::QueryIndex), ("qseqid", H::Qseqid), ("qlen", H::Qlen),
    ("subject_oid", H::SubjectOid), ("sseqid", H::Sseqid), ("slen", H::Slen), ("subject_rank", H::SubjectRank),
    ("hsp_rank", H::HspRank), ("qstart", H::Qstart), ("qend", H::Qend), ("sstart", H::Sstart), ("send", H::Send),
    ("sstrand", H::Sstrand), ("length", H::Length), ("nident", H::Nident), ("mismatch", H::Mismatch),
    ("gapopen", H::Gapopen), ("gaps", H::Gaps), ("pident", H::Pident), ("score", H::Score), ("bitscore", H::Bitscore),
    ("evalue", H::Evalue), ("btop", H::Btop), ("qgi", H::Qgi), ("qacc", H::Qacc), ("qaccver", H::Qaccver),
    ("sallseqid", H::Sallseqid), ("sgi", H::Sgi), ("sallgi", H::Sallgi), ("sacc", H::Sacc), ("saccver", H::Saccver),
    ("sallacc", H::Sallacc), ("stitle", H::Stitle), ("salltitles", H::Salltitles), ("qseq", H::Qseq), ("sseq", H::Sseq),
    ("positive", H::Positive), ("ppos", H::Ppos), ("frames", H::Frames), ("qframe", H::Qframe), ("sframe", H::Sframe),
    ("staxid", H::Staxid), ("ssciname", H::Ssciname), ("scomname", H::Scomname), ("sblastname", H::Sblastname),
    ("sskingdom", H::Sskingdom), ("staxids", H::Staxids), ("sscinames", H::Sscinames), ("scomnames", H::Scomnames),
    ("sblastnames", H::Sblastnames), ("sskingdoms", H::Sskingdoms), ("qcovs", H::Qcovs), ("qcovhsp", H::Qcovhsp),
    ("qcovus", H::Qcovus), ("cigar", H::Cigar), ("cigar_eqx", H::CigarEqx), ("kdiv", H::Kdiv), ("cpg_kdiv", H::CpgKdiv),
    ("perc_sub", H::PercSub), ("perc_query_gap", H::PercQueryGap), ("perc_db_gap", H::PercDbGap),
    ("transitions", H::Transitions), ("transversions", H::Transversions), ("cpg_sites", H::CpgSites),
];

/// The stored hits columns for an `-outfmt` column list (`std` when
/// empty) and program: the core, then each listed column under its stored
/// name. `-btop` drops the default alignment column. rmblastn files always
/// hold RMBlast's statistics.
pub fn stored_columns(list: &[String], rmblast: bool) -> Vec<String> {
    let cols = tabular::parse_columns(list);
    let mut names: Vec<String> = schema::CORE.iter().map(|c| c.0.to_string()).collect();
    if list.iter().any(|t| t == "-btop") {
        names.retain(|n| n != "btop");
    }
    let rm = ["kdiv", "cpg_kdiv", "perc_sub", "perc_query_gap", "perc_db_gap", "transitions", "transversions", "cpg_sites"];
    if rmblast {
        names.extend(rm.iter().map(|s| s.to_string()));
    }
    for c in cols {
        match c {
            // printed swapped by RMBlast: all three are kept
            Col::Transi | Col::Transv | Col::CpgSites => {
                names.extend(["transitions", "transversions", "cpg_sites"].iter().map(|s| s.to_string()))
            }
            c => names.push(tabular::name(c).to_string()),
        }
    }
    schema::canonical_order(&mut names);
    names
}

/// The `-outfmt` columns equivalent to stored columns (what the text
/// writer would compute them under).
fn equivalent_cols(names: &[String]) -> Vec<Col> {
    let mut spec: Vec<String> = Vec::new();
    for n in names {
        let s = match n.as_str() {
            "transitions" => "cpg_sites",
            "transversions" => "transi",
            "cpg_sites" => "transv",
            s => s,
        };
        spec.push(s.to_string());
    }
    // parse_columns drops names it does not know (run, query_index, ...);
    // qseqid is always among the rest
    tabular::parse_columns(&spec)
}

/// One HSP's values (strings in its job's arena).
#[derive(Default)]
struct RowV {
    qs: i32,
    qe: i32,
    ss: i32,
    se: i32,
    minus: bool,
    length: i32,
    nident: i32,
    gaps: i32,
    gapopen: i32,
    score: i32,
    bitscore: f64,
    evalue: f64,
    qcovhsp: i32,
    stats: Option<(f64, f64, i32, i32, i32, f32, f32, f32)>,
    btop: Range<usize>,
    qseq: Range<usize>,
    sseq: Range<usize>,
    cigar: Range<usize>,
    cigar_eqx: Range<usize>,
}

/// One hit list's rows.
struct JobOut {
    rows: Vec<RowV>,
    text: Vec<u8>,
    qcovs: i32,
    qcovus: i32,
}

/// What the rows need computed.
#[derive(Clone, Copy, Default)]
struct Want {
    btop: bool,
    qseq: bool,
    sseq: bool,
    cigar: bool,
    eqx: bool,
    stats: bool,
    qcovs: bool,
    qcovus: bool,
    names: bool,
    /// render the letters
    render: bool,
    /// identities from the letters (else the traceback's)
    letter_ident: bool,
}

/// Writes a search's hits and queries into a result file: the file side
/// (sink, metadata, totals), and for the serial [`Self::batch`] its own
/// [`StoreRows`]. Parallel writers build rows on their own threads
/// ([`Self::rows`], [`StoreRows::build`]) and hand the finished batches to
/// [`Self::append`].
pub struct StoreWriter<'a> {
    r: &'a Resolved,
    kinds: Vec<H>,
    cols: Vec<Col>,
    want: Want,
    hs: SchemaRef,
    qs: Option<SchemaRef>,
    sink: Option<Box<dyn Sink>>,
    /// the hits and queries tables' Parquet encoders, shared with the row
    /// builders (`None`: the rows go to the sink as record batches)
    enc: Option<Encoders>,
    kv: Vec<(String, String)>,
    run: serde_json::Map<String, serde_json::Value>,
    described: bool,
    /// the query records the batches covered, and their residues (the
    /// run's query summary; batches tile the records)
    query_records: u64,
    query_length: u64,
    processed: usize,
    rows: u64,
    th: Option<crate::seq::pool::Threads<'a>>,
    /// the serial path's builder (made on its first batch)
    own: Option<StoreRows<'a>>,
    /// the order index of the hits and queries tables ([`schema::KEY_ORDER`])
    order: [Order; 2],
    /// the serial path's records so far (one segment per table: its rows
    /// are written in record order)
    serial: Option<Range<usize>>,
}

/// Where a [`StoreWriter`]'s tables go.
enum Into {
    /// the file `spec.path`
    File,
    /// a sink given ([`StoreWriter::with_sink`])
    Sink(Box<dyn super::sink::Sink>),
    /// nowhere: a `-procs` worker's batches go to the parent
    Detached,
}

/// One table's order index: closed segments `[first record, end record,
/// rows, batches]` in file order, and the open one.
#[derive(Default)]
struct Order {
    segs: Vec<[u64; 4]>,
    open: Option<[u64; 4]>,
}

/// A Parquet file's encoders: the hits table's and (`-query-table`) the
/// queries table's.
type Encoders = (std::sync::Arc<Encoder>, Option<std::sync::Arc<Encoder>>);

/// Rows a segment may grow to by taking in the next contiguous batches
/// (Parquet's row group limit).
const SEGMENT_ROWS: u64 = 1 << 20;

impl Order {
    /// A batch of `rows` rows (`batches` record batches) for records
    /// `range` is about to be written: extends the open segment when it
    /// ends where `range` starts (and stays within [`SEGMENT_ROWS`]), else
    /// closes it (true: the caller ends the segment in the sink first).
    fn add(&mut self, range: &Range<usize>, rows: u64, batches: u64) -> bool {
        let (a, b) = (range.start as u64, range.end as u64);
        match self.open.as_mut() {
            Some(o) if o[1] == a && (rows == 0 || o[2] + rows <= SEGMENT_ROWS) => {
                o[1] = b;
                o[2] += rows;
                o[3] += batches;
                false
            }
            // rows-less batches elsewhere leave no trace: nothing to read
            _ if rows == 0 => false,
            Some(_) => {
                self.segs.push(self.open.take().unwrap());
                self.open = Some([a, b, rows, batches]);
                true
            }
            None => {
                self.open = Some([a, b, rows, batches]);
                false
            }
        }
    }

    fn done(mut self) -> Vec<[u64; 4]> {
        self.segs.extend(self.open.take());
        self.segs.retain(|s| s[2] > 0);
        self.segs
    }
}

/// Builds a result file's rows from the engine's batches, on whichever
/// thread holds it (one per thread; [`StoreWriter::rows`]).
pub struct StoreRows<'a> {
    r: &'a Resolved,
    kinds: Vec<H>,
    cols: Vec<Col>,
    want: Want,
    hb: Builders,
    /// the queries table (`-query-table`)
    qb: Option<Builders>,
    subjects: HashMap<u32, SubjectInfo>,
    names: HashMap<u32, TaxCols>,
    taxdb: Option<crate::db::seqdb::TaxDb>,
    processed: usize,
    rows: u64,
    th: Option<crate::seq::pool::Threads<'a>>,
    /// encode the rows here into Parquet row groups ([`StoreWriter::rows`])
    enc: Option<Encoders>,
}

/// Puts a worker's batches into bytes ([`StoreWriter::sender`]).
pub struct Sender(Option<Encoders>);

impl Sender {
    /// A batch of the worker's [`StoreRows`] as bytes for the parent's
    /// writer ([`StoreBatch::decode`]).
    pub fn send(&self, b: StoreBatch, out: &mut Vec<u8>) -> Result<(), String> {
        b.encode(out, self.0.as_ref())
    }
}

/// One table's rows of a [`StoreBatch`]: record batches, or Parquet row
/// groups encoded on the thread that built them.
enum Table {
    Rows(arrow_array::RecordBatch),
    Encoded(Encoded, u64),
}

impl Table {
    fn rows(&self) -> u64 {
        match self {
            Table::Rows(b) => b.num_rows() as u64,
            Table::Encoded(_, n) => *n,
        }
    }
}

/// Rows built by [`StoreRows::build`], ready for [`StoreWriter::append`].
pub struct StoreBatch {
    /// the query records the batch covers
    range: Range<usize>,
    hits: Option<Table>,
    queries: Option<Table>,
    rows: u64,
    processed: usize,
    /// the residues of the records `range` covers
    length: u64,
}

/// Rows a table's batch needs to be encoded into Parquet row groups of its
/// own on the thread that built it. Fewer go to the writer as record
/// batches, which joins them to the open row group when they continue it
/// (as every batch did before): a row group's fixed cost (column writers,
/// page headers, statistics, page index; about 25 us and 100-200 bytes per
/// column) stays under about 10% of its rows' encoding, and a run of tiny
/// batches keeps the file layout it had.
const ENCODE_ROWS: usize = 1 << 13;

/// Rows per written batch (Parquet row groups hold up to 1 Mi).
const FLUSH_ROWS: usize = 1 << 16;

/// What a column list stores and computes for a search.
struct Layout {
    names: Vec<String>,
    kinds: Vec<H>,
    cols: Vec<Col>,
    want: Want,
}

fn layout(r: &Resolved, columns: &[String]) -> Layout {
    let rmblast = r.program == crate::cli::frontend::Program::Rmblastn
        || r.task == crate::cli::frontend::Task::Rmblastn;
    let names = stored_columns(columns, rmblast);
    let kinds: Vec<H> = names.iter().map(|n| H_NAMES.iter().find(|h| h.0 == n.as_str()).unwrap().1).collect();
    let cols = equivalent_cols(&names);
    let (_, need_letters, _) = tabular::col_flags(&cols);
    // stock's identity source follows the columns the user asked for, not
    // the stored ones (btop is always stored): under -warts-and-all
    // -db_hard_mask the count is the real letters' only when the request
    // shows a sequence column (blast_bugs.md 1.8)
    let need_seq = tabular::col_flags(&tabular::parse_columns(columns)).0;
    let has = |h: H| kinds.contains(&h);
    let want = Want {
        btop: has(H::Btop),
        qseq: has(H::Qseq),
        sseq: has(H::Sseq),
        cigar: has(H::Cigar),
        eqx: has(H::CigarEqx),
        stats: has(H::Kdiv) || has(H::Transitions),
        qcovs: has(H::Qcovs),
        qcovus: has(H::Qcovus),
        names: kinds.iter().any(|k| {
            matches!(k, H::Ssciname | H::Scomname | H::Sblastname | H::Sskingdom | H::Sscinames | H::Scomnames
                        | H::Sblastnames | H::Sskingdoms)
        }),
        render: need_letters,
        letter_ident: need_seq || !r.warts_and_all,
    };
    Layout { names, kinds, cols, want }
}

/// The stored hits columns of a search's `-outfmt` column list (empty:
/// `std`), as a library session fixes them for all its calls.
pub fn stored_names(r: &Resolved, columns: &[String]) -> Vec<String> {
    layout(r, columns).names
}

impl<'a> StoreRows<'a> {
    /// A row builder outside a [`StoreWriter`] (a library session's call,
    /// [`super::session`]): the rows of `r`'s search under `columns`, in
    /// the batches of `hs` (whose columns must be `stored_names(r,
    /// columns)`), built on `th`.
    pub fn standalone(r: &'a Resolved, columns: &[String], hs: SchemaRef, th: crate::seq::pool::Threads<'a>)
                      -> Result<Self, String> {
        let Layout { names, kinds, cols, want } = layout(r, columns);
        let have: Vec<&str> = hs.fields().iter().map(|f| f.name().as_str()).collect();
        if have != names.iter().map(|s| s.as_str()).collect::<Vec<_>>() {
            return Err(format!("this call's columns ({}) differ from the session's ({})", names.join(" "), have.join(" ")));
        }
        Ok(StoreRows {
            r,
            kinds,
            cols,
            want,
            hb: Builders::new(hs)?,
            qb: None,
            subjects: HashMap::new(),
            names: HashMap::new(),
            taxdb: if want.names { crate::db::seqdb::TaxDb::open() } else { None },
            processed: 0,
            rows: 0,
            th: Some(th),
            enc: None,
        })
    }
}

impl StoreBatch {
    /// The batch's hits rows (`None`: none; a library session's builder
    /// makes record batches).
    pub fn into_hits(self) -> Option<arrow_array::RecordBatch> {
        match self.hits {
            Some(Table::Rows(b)) => Some(b),
            _ => None,
        }
    }

    /// The batch as bytes ([`Self::decode`]; a `-procs` worker's batch on
    /// its way to the parent): its counts, then each table's rows, as an
    /// Arrow IPC stream (`I`) or as a Parquet file of the row groups
    /// encoded already (`P`; `enc`: the worker writer's encoders).
    fn encode(self, out: &mut Vec<u8>, enc: Option<&Encoders>) -> Result<(), String> {
        for x in [self.range.start as u64, self.range.end as u64, self.rows, self.processed as u64, self.length] {
            out.extend_from_slice(&x.to_le_bytes());
        }
        let encs = [enc.map(|e| &e.0), enc.and_then(|e| e.1.as_ref())];
        for (b, e) in [self.hits, self.queries].into_iter().zip(encs) {
            let Some(b) = b else {
                out.extend_from_slice(&u64::MAX.to_le_bytes());
                continue;
            };
            let at = out.len();
            out.extend_from_slice(&0u64.to_le_bytes());
            match b {
                Table::Rows(b) => {
                    out.push(b'I');
                    let mut w = arrow_ipc::writer::StreamWriter::try_new(&mut *out, &b.schema()).map_err(|e| e.to_string())?;
                    w.write(&b).map_err(|e| e.to_string())?;
                    w.finish().map_err(|e| e.to_string())?;
                }
                Table::Encoded(g, _) => {
                    out.push(b'P');
                    g.to_file(e.ok_or("a worker's encoded rows without an encoder")?, out)?;
                }
            }
            let n = (out.len() - at - 8) as u64;
            out[at..at + 8].copy_from_slice(&n.to_le_bytes());
        }
        Ok(())
    }

    /// A batch [`Self::encode`] made, its tables in this writer's schemas
    /// (`hs`, `qs`: [`StoreWriter::schemas`]). Encoded row groups stay
    /// encoded (their footer read here, on the caller's thread).
    pub fn decode(b: &[u8], hs: &SchemaRef, qs: Option<&SchemaRef>) -> Result<StoreBatch, String> {
        let short = || "a worker's batch: short".to_string();
        let mut at = 0usize;
        let u64_at = |at: &mut usize| -> Result<u64, String> {
            let v = b.get(*at..*at + 8).ok_or_else(short)?;
            *at += 8;
            Ok(u64::from_le_bytes(v.try_into().unwrap()))
        };
        let (start, end) = (u64_at(&mut at)? as usize, u64_at(&mut at)? as usize);
        let (rows, processed, length) = (u64_at(&mut at)?, u64_at(&mut at)? as usize, u64_at(&mut at)?);
        let table = |at: &mut usize, schema: Option<&SchemaRef>| -> Result<Option<Table>, String> {
            let n = u64_at(at)?;
            if n == u64::MAX {
                return Ok(None);
            }
            let bytes = b.get(*at..*at + n as usize).ok_or_else(short)?;
            *at += n as usize;
            let schema = schema.ok_or("a worker's batch: a table this file doesn't have")?;
            let (&tag, bytes) = bytes.split_first().ok_or_else(short)?;
            if tag == b'P' {
                let g = Encoded::from_file(bytes.to_vec())?;
                let n = match &g {
                    Encoded::File(_, gs) => gs.iter().map(|c| c.first().map_or(0, |c| c.rows_written)).sum(),
                    Encoded::Chunks(_) => unreachable!(),
                };
                return Ok(Some(Table::Encoded(g, n)));
            }
            let mut rd = arrow_ipc::reader::StreamReader::try_new(std::io::Cursor::new(bytes), None)
                .map_err(|e| e.to_string())?;
            let got = rd.next().ok_or_else(short)?.map_err(|e| e.to_string())?;
            arrow_array::RecordBatch::try_new(schema.clone(), got.columns().to_vec())
                .map(|b| Some(Table::Rows(b)))
                .map_err(|e| e.to_string())
        };
        let hits = table(&mut at, Some(hs))?;
        let queries = table(&mut at, qs)?;
        Ok(StoreBatch { range: start..end, hits, queries, rows, processed, length })
    }
}

impl<'a> StoreWriter<'a> {
    /// Opens `spec.path` (as `<path>.partial`) at once, as BLAST checks
    /// `-out` before searching. `run`: the run's metadata object (see
    /// [`super::run_metadata`]); the writer adds the target, the query
    /// summary and the finish time.
    pub fn new(r: &'a Resolved, spec: &StoreSpec, run: serde_json::Map<String, serde_json::Value>)
               -> Result<Self, String> {
        Self::make(r, spec, run, Into::File)
    }

    /// A writer into `sink` instead of `spec.path` (e.g. [`super::sink::memory`]);
    /// `spec`'s columns and queries table as for a file.
    pub fn with_sink(r: &'a Resolved, spec: &StoreSpec, run: serde_json::Map<String, serde_json::Value>,
                     sink: Box<dyn super::sink::Sink>) -> Result<Self, String> {
        Self::make(r, spec, run, Into::Sink(sink))
    }

    /// A writer without a file (a `-procs` worker's): row builders only
    /// ([`Self::rows`]); its batches go to the parent's writer
    /// ([`Self::sender`]), as Parquet row groups when `spec.format` is
    /// Parquet.
    pub fn detached(r: &'a Resolved, spec: &StoreSpec) -> Result<Self, String> {
        Self::make(r, spec, Default::default(), Into::Detached)
    }

    /// What puts this (detached) writer's batches into bytes for the
    /// parent's writer.
    pub fn sender(&self) -> Sender {
        Sender(self.enc.clone())
    }

    /// The hits and (`-query-table`) queries tables' schemas.
    pub fn schemas(&self) -> (SchemaRef, Option<SchemaRef>) {
        (self.hs.clone(), self.qs.clone())
    }

    fn make(r: &'a Resolved, spec: &StoreSpec, run: serde_json::Map<String, serde_json::Value>, into: Into)
            -> Result<Self, String> {
        let Layout { names, kinds, cols, want } = layout(r, &spec.columns);
        let refs: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
        let mut start = HashMap::new();
        start.insert(schema::KEY_SCHEMA.to_string(), schema::SCHEMA_VERSION.to_string());
        start.insert(schema::KEY_RUNS.to_string(), serde_json::Value::Array(vec![run.clone().into()]).to_string());
        let hs = schema::schema(&refs, start.clone())?;
        let qnames: Vec<&str> = schema::QUERIES.iter().map(|c| c.0).collect();
        let qs: Option<SchemaRef> = if spec.queries { Some(schema::schema(&qnames, start)?) } else { None };
        let sink = match into {
            Into::File => Some(super::sink::create(spec.format, std::path::Path::new(&spec.path), hs.clone(), qs.clone())?),
            Into::Sink(s) => Some(s),
            Into::Detached => None,
        };
        let enc = match &sink {
            Some(s) => s.encoders(),
            None if spec.format == super::Format::Parquet => {
                let q = qs.as_ref().map(|q| Encoder::detached(q, "queries").map(std::sync::Arc::new)).transpose()?;
                Some((std::sync::Arc::new(Encoder::detached(&hs, "hits")?), q))
            }
            None => None,
        };
        Ok(StoreWriter {
            r,
            kinds,
            cols,
            want,
            hs,
            qs,
            sink,
            enc,
            kv: Vec::new(),
            run,
            described: false,
            query_records: 0,
            query_length: 0,
            processed: 0,
            rows: 0,
            th: None,
            own: None,
            order: Default::default(),
            serial: None,
        })
    }

    /// A row builder for this file, formatting on one thread (a search
    /// thread building its own batches).
    pub fn rows(&self) -> Result<StoreRows<'a>, String> {
        Ok(StoreRows {
            r: self.r,
            kinds: self.kinds.clone(),
            cols: self.cols.clone(),
            want: self.want,
            hb: Builders::new(self.hs.clone())?,
            qb: self.qs.clone().map(Builders::new).transpose()?,
            subjects: HashMap::new(),
            names: HashMap::new(),
            taxdb: if self.want.names { crate::db::seqdb::TaxDb::open() } else { None },
            processed: 0,
            rows: 0,
            th: Some(crate::seq::pool::Threads::process(1)?),
            enc: self.enc.clone(),
        })
    }

    /// Writes rows built by a [`StoreRows`] (any order: each row carries
    /// its query index and ranks). `tgt`: the run's, for the metadata.
    pub fn append(&mut self, tgt: &Target, b: StoreBatch) -> Result<(), String> {
        if !self.described {
            self.describe(tgt);
        }
        self.query_records += b.range.len() as u64;
        self.query_length += b.length;
        let sink = self.sink.as_mut().unwrap();
        let n = |x: &Option<Table>| x.as_ref().map_or(0, |b| b.rows());
        // encoded row groups need no segment ends: the next rows start a
        // row group of their own anyway
        if self.order[0].add(&b.range, n(&b.hits), b.hits.is_some() as u64) {
            sink.end_segment(false)?;
        }
        match b.hits {
            Some(Table::Rows(h)) => sink.hits(&h)?,
            Some(Table::Encoded(g, _)) => sink.encoded(false, g)?,
            None => {}
        }
        if self.qs.is_some() && self.order[1].add(&b.range, n(&b.queries), b.queries.is_some() as u64) {
            sink.end_segment(true)?;
        }
        match b.queries {
            Some(Table::Rows(q)) => sink.queries(&q)?,
            Some(Table::Encoded(g, _)) => sink.encoded(true, g)?,
            None => {}
        }
        self.rows += b.rows;
        self.processed += b.processed;
        Ok(())
    }

    /// Work on these threads (a library caller's pool) instead of the
    /// process's.
    pub fn with_threads(mut self, th: crate::seq::pool::Threads<'a>) -> Self {
        self.th = Some(th);
        self
    }

    /// The serial path's pending rows to the file (all, or once a table
    /// holds [`FLUSH_ROWS`]).
    fn flush(&mut self, all: bool) -> Result<(), String> {
        let Some(own) = self.own.as_mut() else { return Ok(()) };
        let sink = self.sink.as_mut().unwrap();
        if own.hb.rows > 0 && (all || own.hb.rows >= FLUSH_ROWS) {
            self.order[0].segs.push([0, 0, own.hb.rows as u64, 1]);
            sink.hits(&own.hb.take()?)?;
        }
        if let Some(qb) = own.qb.as_mut().filter(|q| q.rows > 0 && (all || q.rows >= FLUSH_ROWS)) {
            self.order[1].segs.push([0, 0, qb.rows as u64, 1]);
            sink.queries(&qb.take()?)?;
        }
        Ok(())
    }

    /// One batch: the records `range` of `recs` (a window of the run's
    /// records) and their hit lists, as [`tabular::TabularWriter::batch`]
    /// takes them (built on this writer's threads, written in this order).
    pub fn batch(&mut self, tgt: &Target, recs: &QueryWindow, range: Range<usize>, hits: &[QueryHits])
                 -> Result<(), String> {
        if !self.described {
            self.describe(tgt);
        }
        self.query_records += range.len() as u64;
        self.query_length += length(recs, &range);
        if self.own.is_none() {
            let mut own = self.rows()?;
            own.th = Some(match self.th.clone() {
                Some(th) => th,
                None => crate::seq::pool::Threads::process(self.r.threads)?,
            });
            self.own = Some(own);
        }
        self.serial = Some(match self.serial.take() {
            Some(s) => s.start.min(range.start)..s.end.max(range.end),
            None => range.clone(),
        });
        let own = self.own.as_mut().unwrap();
        let (p0, r0) = (own.processed, own.rows);
        own.add(tgt, recs, range, hits)?;
        self.processed += own.processed - p0;
        self.rows += own.rows - r0;
        self.flush(false)
    }
}

impl<'a> StoreRows<'a> {
    /// One batch's rows as record batches for [`StoreWriter::append`].
    pub fn build(&mut self, tgt: &Target, recs: &QueryWindow, range: Range<usize>, hits: &[QueryHits])
                 -> Result<StoreBatch, String> {
        use crate::engine::timing;
        let t = std::time::Instant::now();
        let length = length(recs, &range);
        let (p0, r0) = (self.processed, self.rows);
        self.add(tgt, recs, range.clone(), hits)?;
        let hits = if self.hb.rows > 0 { Some(self.hb.take()?) } else { None };
        let queries = match self.qb.as_mut() {
            Some(q) if q.rows > 0 => Some(q.take()?),
            _ => None,
        };
        let t = timing::add_output(0, t);
        // Parquet: encoded and compressed here, not on the writer thread,
        // unless too few rows for a row group of their own
        let table = |b: Option<arrow_array::RecordBatch>, e: Option<&std::sync::Arc<Encoder>>| -> Result<Option<Table>, String> {
            Ok(match (b, e) {
                (Some(b), Some(e)) if b.num_rows() >= ENCODE_ROWS => {
                    Some(Table::Encoded(e.encode(&b)?, b.num_rows() as u64))
                }
                (b, _) => b.map(Table::Rows),
            })
        };
        let enc = self.enc.as_ref();
        let hits = table(hits, enc.map(|e| &e.0))?;
        let queries = table(queries, enc.and_then(|e| e.1.as_ref()))?;
        if [&hits, &queries].iter().any(|t| matches!(t, Some(Table::Encoded(..)))) {
            timing::add_output(1, t);
        }
        Ok(StoreBatch { range, hits, queries, rows: self.rows - r0, processed: self.processed - p0, length })
    }

    /// One batch's rows into the builders.
    fn add(&mut self, tgt: &Target, recs: &QueryWindow, range: Range<usize>, hits: &[QueryHits])
           -> Result<(), String> {
        let qids = BatchIds::of(recs, range.clone(), self.r.parse_deflines)?;
        if self.th.is_none() {
            self.th = Some(crate::seq::pool::Threads::process(self.r.threads)?);
        }
        let r = self.r;
        let want = self.want;
        let qids = &qids;
        let by_record: HashMap<usize, &QueryHits> = hits.iter().map(|h| (h.record, h)).collect();
        // per hit list: (record, list, lf, ql, lf_cov, subject rank)
        type Job<'j> = (&'j QueryRecord, &'j crate::hits::HitList, usize, usize, usize, u32);
        let mut jobs: Vec<Job> = Vec::new();
        for rec in &recs[range] {
            let Some(rg) = rec.range.clone() else { continue }; // dropped by -query_loc
            self.processed += 1;
            let qh = by_record.get(&(rec.n - 1)).copied();
            let (lf, ql) = (rg.start, rg.len());
            let lf_cov = tabular::qlen_col(r, rec, ql);
            let qi = &qids[rec.n - 1];
            let (nsubj, nhsp) = qh.map_or((0, 0), |h| (h.lists.len(), h.lists.iter().map(|l| l.hsps.len()).sum()));
            // the queries row: run, query_index, qseqid, query_title, qlen, subjects, hsps
            if let Some(qb) = self.qb.as_mut() {
                let q = &mut qb.cols;
                q[0].int(Some(0));
                q[1].int(Some(rec.n as i64 - 1));
                q[2].str(Some(&qi.seqid));
                q[3].str(Some(&qi.header));
                q[4].int(Some(lf_cov as i64));
                q[5].int(Some(nsubj as i64));
                q[6].int(Some(nhsp as i64));
                qb.rows += 1;
            }
            if let Some(qh) = qh {
                for (k, l) in qh.lists.iter().enumerate() {
                    jobs.push((rec, l, lf, ql, lf_cov, k as u32 + 1));
                }
            }
        }
        let mut oids: Vec<u32> = jobs.iter().map(|j| j.1.oid).collect();
        oids.sort_unstable();
        oids.dedup();
        let th = self.th.as_ref().unwrap();
        tabular::fill_subjects(&mut self.subjects, &oids, th, tgt, r);
        if want.names {
            self.names.retain(|o, _| oids.binary_search(o).is_ok());
            for &o in &oids {
                if !self.names.contains_key(&o) {
                    let tx = TaxCols::new(&self.subjects[&o], self.taxdb.as_ref(), &self.cols);
                    self.names.insert(o, tx);
                }
            }
        }
        // as the text writer: default prints hard-masked subject bases as
        // N (counts as searched); -warts-and-all needs the real letters for
        // stock's count when a sequence column is shown
        let mask_hard = !r.warts_and_all && tgt.hard_masked();
        let render = want.render || (r.warts_and_all && want.letter_ident && tgt.hard_masked());
        let compute = |&(rec, l, lf, ql, lf_cov, _): &Job| -> JobOut {
            let so = tgt.offset(l.oid as usize);
            let views = || l.hsps.iter().map(|h| Cols::new(h, lf, ql, so)).collect::<Vec<Cols>>();
            let qcovs = if want.qcovs {
                let rs: Vec<(u32, u32)> = views().iter().map(|x| x.q_range()).collect();
                tabular::qcovs(&rs, lf_cov)
            } else {
                -1
            };
            let qcovus = if want.qcovus { tabular::qcovus(&views(), lf_cov, r.warts_and_all) } else { -1 };
            let (mut runs, mut win, mut rd) = (Vec::new(), Vec::new(), Rendered::default());
            if render {
                tgt.amb_runs(l.oid as usize, &mut runs);
            }
            let mut text = Vec::new();
            let mut rows = Vec::with_capacity(l.hsps.len());
            let put = |text: &mut Vec<u8>, f: &mut dyn FnMut(&mut Vec<u8>)| -> Range<usize> {
                let a = text.len();
                f(text);
                a..text.len()
            };
            for h in &l.hsps {
                let (length, gaps, gapopen) = shape(h);
                if render {
                    tgt.window_into(l.oid as usize, h.s_off as usize, h.s_end as usize, &runs, &mut win);
                    if mask_hard {
                        tgt.hard_mask_window(l.oid as usize, h.s_off as usize, &mut win);
                    }
                    rd.render(h, &rec.residues, lf, ql, &win, h.s_off);
                }
                let nident = if want.letter_ident && render { rd.identities() } else { h.num_ident };
                let (minus, qs, qe, ss, se) = coords(h, lf, ql, so);
                let mut v = RowV {
                    qs, qe, ss, se, minus, length, nident, gaps, gapopen,
                    score: h.score,
                    bitscore: h.bit_score,
                    evalue: h.evalue,
                    qcovhsp: tabular::pct_int((h.q_end - h.q_off) as f64, ql as f64),
                    ..Default::default()
                };
                if want.stats {
                    v.stats = Some(crate::output::rmblast_stats(&rd.qa, &rd.sa));
                }
                if want.btop {
                    v.btop = put(&mut text, &mut |t| rd.btop(t));
                }
                if want.qseq {
                    v.qseq = put(&mut text, &mut |t| t.extend_from_slice(&rd.qa));
                }
                if want.sseq {
                    v.sseq = put(&mut text, &mut |t| t.extend_from_slice(&rd.sa));
                }
                if want.cigar {
                    v.cigar = put(&mut text, &mut |t| cigar_m(h, t));
                }
                if want.eqx {
                    v.cigar_eqx = put(&mut text, &mut |t| rd.cigar_eqx(t));
                }
                rows.push(v);
            }
            JobOut { rows, text, qcovs, qcovus }
        };
        let outs: Vec<JobOut> = crate::seq::sched::fill(th.pool(), th.helpers(), jobs.len(), |i| compute(&jobs[i]));
        for (j, o) in jobs.iter().zip(&outs) {
            let (rec, l, _, _, lf_cov, srank) = *j;
            let qi = &qids[rec.n - 1];
            let si = &self.subjects[&l.oid];
            let tx = self.names.get(&l.oid);
            for (k, v) in o.rows.iter().enumerate() {
                append(&mut self.hb.cols, &self.kinds, rec, qi, si, tx, l.oid, lf_cov, srank, k as u32 + 1, v, o);
                self.hb.rows += 1;
            }
            self.rows += o.rows.len() as u64;
        }
        Ok(())
    }
}

impl StoreWriter<'_> {
    /// The target summary for the run's metadata (first batch).
    fn describe(&mut self, tgt: &Target) {
        self.described = true;
        use serde_json::json;
        let t = tgt.totals();
        if let Some(serde_json::Value::Object(d)) = self.run.get_mut("database") {
            d.insert("num_seqs".into(), json!(t.num_seqs));
            d.insert("total_length".into(), json!(t.total_length));
        }
    }

    /// The query summary for the run's metadata, once every batch is in
    /// (the batches tile the records).
    fn describe_queries(&mut self) {
        use serde_json::json;
        if !self.described {
            return;
        }
        let (n, len) = (self.query_records, self.query_length);
        if let Some(serde_json::Value::Object(q)) = self.run.get_mut("query") {
            q.insert("records".into(), json!(n));
            q.insert("total_length".into(), json!(len));
        }
    }

    /// After the last batch: the metadata, then the file is closed and
    /// moved into place.
    pub fn finish(mut self) -> Result<(), String> {
        self.flush(true)?;
        self.describe_queries();
        self.run.insert("finished".into(), serde_json::Value::String(super::now()));
        self.run.insert("hits".into(), self.rows.into());
        self.run.insert("queries_searched".into(), self.processed.into());
        self.run.insert("queries_table".into(), self.qs.is_some().into());
        self.kv.push((schema::KEY_SCHEMA.into(), schema::SCHEMA_VERSION.into()));
        // the order index: the serial path's flushes are one segment per
        // table (written in record order)
        let [h, q] = std::mem::take(&mut self.order);
        let (mut h, mut q) = (h.done(), q.done());
        if let Some(r) = self.serial.take() {
            for t in [&mut h, &mut q] {
                let (rows, batches) = t.iter().fold((0, 0), |a, s| (a.0 + s[2], a.1 + s[3]));
                *t = if rows > 0 { vec![[r.start as u64, r.end as u64, rows, batches]] } else { Vec::new() };
            }
        }
        self.kv.push((schema::KEY_ORDER.into(), serde_json::json!({"hits": h, "queries": q}).to_string()));
        self.kv.push((schema::KEY_RUNS.into(), serde_json::Value::Array(vec![self.run.clone().into()]).to_string()));
        let kv = std::mem::take(&mut self.kv);
        self.sink.take().unwrap().finish(&kv)
    }
}

/// The residues of records `range`.
fn length(recs: &QueryWindow, range: &Range<usize>) -> u64 {
    recs[range.clone()].iter().map(|r| r.residues.len() as u64).sum()
}

#[allow(clippy::too_many_arguments)]
#[inline]
fn append(b: &mut [ColB], kinds: &[H], rec: &QueryRecord, qi: &QueryIds, si: &SubjectInfo, tx: Option<&TaxCols>,
          oid: u32, lf_cov: usize, srank: u32, hrank: u32, v: &RowV, o: &JobOut) {
    let s = |r: &Range<usize>| std::str::from_utf8(&o.text[r.clone()]).expect("ASCII");
    let opt = |x: &str| if x.is_empty() { None } else { Some(x.to_string()) };
    let pct = |n: i32| if v.length > 0 { n as f64 / v.length as f64 * 100.0 } else { 0.0 };
    let na = |x: i32| if x < 0 { None } else { Some(x as i64) };
    let st = || v.stats.expect("RMBlast statistics");
    for (c, k) in b.iter_mut().zip(kinds) {
        match k {
            H::Run => c.int(Some(0)),
            H::QueryIndex => c.int(Some(rec.n as i64 - 1)),
            H::Qseqid => c.str(Some(&qi.seqid)),
            H::Qlen => c.int(Some(lf_cov as i64)),
            H::SubjectOid => c.int(Some(oid as i64)),
            H::Sseqid => c.str(Some(&si.seqid)),
            H::Slen => c.int(Some(si.len as i64)),
            H::SubjectRank => c.int(Some(srank as i64)),
            H::HspRank => c.int(Some(hrank as i64)),
            H::Qstart => c.int(Some(v.qs as i64)),
            H::Qend => c.int(Some(v.qe as i64)),
            H::Sstart => c.int(Some(v.ss as i64)),
            H::Send => c.int(Some(v.se as i64)),
            H::Sstrand => c.str(Some(if v.minus { "minus" } else { "plus" })),
            H::Length => c.int(Some(v.length as i64)),
            H::Nident | H::Positive => c.int(Some(v.nident as i64)),
            H::Mismatch => c.int(Some((v.length - v.nident - v.gaps) as i64)),
            H::Gapopen => c.int(Some(v.gapopen as i64)),
            H::Gaps => c.int(Some(v.gaps as i64)),
            H::Pident => c.f64(Some(pct(v.nident))),
            H::Ppos => c.f64(Some(pct(v.nident))),
            H::Score => c.int(Some(v.score as i64)),
            H::Bitscore => c.f64(Some(v.bitscore)),
            H::Evalue => c.f64(Some(v.evalue)),
            H::Btop => c.str(Some(s(&v.btop))),
            H::Qseq => c.str(Some(s(&v.qseq))),
            H::Sseq => c.str(Some(s(&v.sseq))),
            H::Cigar => c.str(Some(s(&v.cigar))),
            H::CigarEqx => c.str(Some(s(&v.cigar_eqx))),
            H::Qgi => c.str(Some(&qi.gi)),
            H::Qacc => c.str(Some(&qi.acc)),
            H::Qaccver => c.str(Some(&qi.accver)),
            H::Sallseqid => c.str(Some(&si.allseqid)),
            H::Sgi => c.str(Some(&si.gi)),
            H::Sallgi => c.str(Some(&si.allgi)),
            H::Sacc => c.str(Some(&si.acc)),
            H::Saccver => c.str(Some(&si.accver)),
            H::Sallacc => c.str(Some(&si.allacc)),
            H::Stitle => c.str(Some(&si.title)),
            H::Salltitles => c.str(Some(&si.alltitles)),
            H::Frames => c.str(Some(if v.ss > v.se { "1/-1" } else { "1/1" })),
            H::Qframe => c.int(Some(1)),
            H::Sframe => c.int(Some(if v.ss > v.se { -1 } else { 1 })),
            H::Staxid => c.int(si.taxid),
            H::Staxids => {
                if si.taxids.is_empty() {
                    c.null()
                } else {
                    c.str(Some(&si.taxids.iter().map(|t| t.to_string()).collect::<Vec<_>>().join(";")))
                }
            }
            H::Ssciname => c.str(tx.and_then(|t| opt(&t.sci)).as_deref()),
            H::Scomname => c.str(tx.and_then(|t| opt(&t.com)).as_deref()),
            H::Sblastname => c.str(tx.and_then(|t| opt(&t.blast)).as_deref()),
            H::Sskingdom => c.str(tx.and_then(|t| opt(&t.king)).as_deref()),
            H::Sscinames => c.str(tx.map(|t| t.scis.as_str())),
            H::Scomnames => c.str(tx.map(|t| t.coms.as_str())),
            H::Sblastnames => c.str(tx.map(|t| t.blasts.as_str())),
            H::Sskingdoms => c.str(tx.map(|t| t.kings.as_str())),
            H::Qcovs => c.int(na(o.qcovs)),
            H::Qcovhsp => c.int(na(v.qcovhsp)),
            H::Qcovus => c.int(na(o.qcovus)),
            H::Kdiv => c.f64(Some(st().0)),
            H::CpgKdiv => c.f64(Some(st().1)),
            H::Transitions => c.int(Some(st().2 as i64)),
            H::Transversions => c.int(Some(st().3 as i64)),
            H::CpgSites => c.int(Some(st().4 as i64)),
            H::PercSub => c.f64(Some(st().5 as f64)),
            H::PercQueryGap => c.f64(Some(st().6 as f64)),
            H::PercDbGap => c.f64(Some(st().7 as f64)),
        }
    }
}
