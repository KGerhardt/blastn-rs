//! The result file's tables (schema version 1; docs/plans/output_db.md §3).
//!
//! Two tables, the same in every format:
//! - `hits`: one row per HSP, in BLAST's order (query record order, then
//!   subject rank, then HSP rank). Core columns are always present; any
//!   other BLAST column is stored under its BLAST name when the `-outfmt`
//!   column list asks for it.
//! - `queries`: one row per searched query record (with or without hits):
//!   what `-outfmt 7`'s comment lines and "which queries had no hits" need.
//!
//! Every column is nullable: an imported text file holds only the columns
//! it had (the rest are null, never invented).

use arrow_schema::{DataType, Field, Schema, SchemaRef};
use std::collections::HashMap;
use std::sync::Arc;

pub const SCHEMA_VERSION: &str = "1";

/// File-level metadata keys (Parquet footer key/value, Arrow schema
/// metadata, SQLite `meta` table).
pub const KEY_SCHEMA: &str = "blast_rs.schema_version";
/// `hits` or `queries`
pub const KEY_TABLE: &str = "blast_rs.table";
/// A JSON array of run objects, indexed by the `run` column.
pub const KEY_RUNS: &str = "blast_rs.runs";
/// A search file's order index (docs/plans/output_spill.md): rows are
/// written in the order the search's parts finish, each part's rows
/// together and in BLAST's order. A JSON object, per table (`hits`,
/// `queries`), of segments in file order, `[first record, end record,
/// rows, batches]`: the rows of query records `first..end`, closed as
/// whole Parquet row groups (Arrow: whole record batches), so reading the
/// segments sorted by first record gives BLAST's order without a sort.
/// Valid only for the file the search wrote: conversions drop it.
pub const KEY_ORDER: &str = "blast_rs.order";
/// A library session's file (docs/plans/output_spill.md, "Library session
/// store"): a JSON object, `sorted` (the columns the rows are sorted by,
/// by construction: each call appended whole, `run` numbered at append)
/// and `argsets` (the calls' distinct argument sets, each with the
/// resolved options; the `calls` companion table refers to them).
pub const KEY_SESSION: &str = "blast_rs.session";

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Ty {
    U32,
    I32,
    I64,
    F64,
    Str,
}

impl Ty {
    pub fn arrow(self) -> DataType {
        match self {
            Ty::U32 => DataType::UInt32,
            Ty::I32 => DataType::Int32,
            Ty::I64 => DataType::Int64,
            Ty::F64 => DataType::Float64,
            Ty::Str => DataType::Utf8,
        }
    }

    pub fn sql(self) -> &'static str {
        match self {
            Ty::U32 | Ty::I32 | Ty::I64 => "INTEGER",
            Ty::F64 => "REAL",
            Ty::Str => "TEXT",
        }
    }
}

use Ty::*;

/// The `hits` columns every blast-rs search file has, in order. `run`:
/// 0 unless files were merged. `query_index`: the 0-based record number in
/// the query input (for an imported text file, the order queries first
/// appear). `subject_rank` / `hsp_rank`: 1-based, BLAST's order.
/// Coordinates follow BLAST (1-based, `sstart > send` on the minus
/// strand). `pident`, `bitscore`, `evalue`: unrounded.
pub const CORE: &[(&str, Ty)] = &[
    ("run", U32),
    ("query_index", U32),
    ("qseqid", Str),
    ("qlen", U32),
    ("subject_oid", U32),
    ("sseqid", Str),
    ("slen", U32),
    ("subject_rank", U32),
    ("hsp_rank", U32),
    ("qstart", U32),
    ("qend", U32),
    ("sstart", U32),
    ("send", U32),
    ("sstrand", Str),
    ("length", U32),
    ("nident", U32),
    ("mismatch", U32),
    ("gapopen", U32),
    ("gaps", U32),
    ("pident", F64),
    ("score", I32),
    ("bitscore", F64),
    ("evalue", F64),
    ("btop", Str),
];

/// Columns stored on request, under their BLAST names. RMBlast's `transi`,
/// `transv` and `cpg_sites` are stored as `transitions`, `transversions`
/// and `cpg_sites` with their true meanings (RMBlast prints them swapped:
/// its `transi` is the transversions, `transv` the CpG sites, `cpg_sites`
/// the transitions). RMBlast's percentages and divergences: unrounded.
pub const OPTIONAL: &[(&str, Ty)] = &[
    ("qgi", Str),
    ("qacc", Str),
    ("qaccver", Str),
    ("sallseqid", Str),
    ("sgi", Str),
    ("sallgi", Str),
    ("sacc", Str),
    ("saccver", Str),
    ("sallacc", Str),
    ("stitle", Str),
    ("salltitles", Str),
    ("qseq", Str),
    ("sseq", Str),
    ("positive", U32),
    ("ppos", F64),
    ("frames", Str),
    ("qframe", I32),
    ("sframe", I32),
    ("staxid", I64),
    ("ssciname", Str),
    ("scomname", Str),
    ("sblastname", Str),
    ("sskingdom", Str),
    ("staxids", Str),
    ("sscinames", Str),
    ("scomnames", Str),
    ("sblastnames", Str),
    ("sskingdoms", Str),
    ("qcovs", U32),
    ("qcovhsp", U32),
    ("qcovus", U32),
    ("cigar", Str),
    ("cigar_eqx", Str),
    ("kdiv", F64),
    ("cpg_kdiv", F64),
    ("perc_sub", F64),
    ("perc_query_gap", F64),
    ("perc_db_gap", F64),
    ("transitions", U32),
    ("transversions", U32),
    ("cpg_sites", U32),
];

/// The `queries` table. `query_title`: the text `-outfmt 7` prints after
/// `# Query: ` (id and defline title). `qlen`: as the `qlen` column.
/// `subjects` / `hsps`: the query's subjects and rows.
pub const QUERIES: &[(&str, Ty)] = &[
    ("run", U32),
    ("query_index", U32),
    ("qseqid", Str),
    ("query_title", Str),
    ("qlen", U32),
    ("subjects", U32),
    ("hsps", U32),
];

/// A library session's `calls` table (docs/plans/output_spill.md,
/// "Library session store"): one row per call, calls without hits
/// included, in append order (= `run`). `call_key`: the caller's name for
/// the call; `argset`: index into the footer's argument sets
/// ([`KEY_SESSION`]); `db`: the call's `-db`; `hits`: its rows.
pub const CALLS: &[(&str, Ty)] = &[
    ("run", U32),
    ("call_key", Str),
    ("argset", U32),
    ("db", Str),
    ("query_records", U32),
    ("query_length", I64),
    ("hits", I64),
];

/// Columns an imported text file shadows with the printed text, for the
/// rows where printing the parsed number would not give the text back
/// (`<name>_text`; null elsewhere).
pub const SHADOWED: &[&str] = &["pident", "bitscore", "evalue", "ppos", "kdiv", "cpg_kdiv", "perc_sub", "perc_query_gap",
                                 "perc_db_gap"];

/// A known column's type (core, optional, queries or a `_text` shadow).
pub fn ty_of(name: &str) -> Option<Ty> {
    if let Some(base) = name.strip_suffix("_text") {
        if SHADOWED.contains(&base) {
            return Some(Str);
        }
    }
    CORE.iter().chain(OPTIONAL).chain(QUERIES).chain(CALLS).find(|c| c.0 == name).map(|c| c.1)
}


/// An Arrow schema of these column names (each known; nullable), with
/// `meta` as its metadata.
pub fn schema(names: &[&str], meta: HashMap<String, String>) -> Result<SchemaRef, String> {
    let fields: Vec<Field> = names
        .iter()
        .map(|n| ty_of(n).map(|t| Field::new(*n, t.arrow(), true)).ok_or_else(|| format!("unknown column {n}")))
        .collect::<Result<_, _>>()?;
    Ok(Arc::new(Schema::new_with_metadata(fields, meta)))
}

/// The hits columns in canonical order: core first, then the optional
/// ones in [`OPTIONAL`]'s order, then shadows.
pub fn canonical_order(names: &mut Vec<String>) {
    let rank = |n: &str| -> usize {
        if let Some(i) = CORE.iter().position(|c| c.0 == n) {
            return i;
        }
        if let Some(i) = OPTIONAL.iter().position(|c| c.0 == n) {
            return 100 + i;
        }
        if let Some(b) = n.strip_suffix("_text") {
            if let Some(i) = SHADOWED.iter().position(|c| *c == b) {
                return 200 + i;
            }
        }
        1000
    };
    names.sort_by_key(|n| rank(n));
    names.dedup();
}
