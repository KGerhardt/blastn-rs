//! Result file tables, schema version 1. The same in every format.
//!
//! `hits` has one row per HSP in BLAST's order. Core columns are always
//! present; other BLAST columns are stored under their BLAST names when
//! `-outfmt` asks for them. `queries` has one row per searched query,
//! with or without hits, which is what `-outfmt 7` comment lines need.
//!
//! Every column is nullable, since an imported text file only has the
//! columns it had.

use arrow_schema::{DataType, Field, Schema, SchemaRef};
use std::collections::HashMap;
use std::sync::Arc;

pub const SCHEMA_VERSION: &str = "1";

/// File-level metadata keys. Stored in the Parquet footer, Arrow schema
/// metadata or SQLite `meta` table.
pub const KEY_SCHEMA: &str = "blast_rs.schema_version";
/// `hits` or `queries`.
pub const KEY_TABLE: &str = "blast_rs.table";
/// A JSON array of run objects, indexed by the `run` column.
pub const KEY_RUNS: &str = "blast_rs.runs";
/// Order index of a search file. A search writes each part's rows together
/// as parts finish, so the file is not in query order. This key holds, per
/// table, a list of segments `[first record, end record, rows, batches]`
/// in file order. Each segment is whole row groups (Arrow: record
/// batches), so reading segments sorted by first record gives BLAST's
/// order without sorting. Conversions drop it.
pub const KEY_ORDER: &str = "blast_rs.order";
/// Session file metadata, a JSON object with `sorted` (the columns the
/// rows are sorted by) and `argsets` (the distinct argument sets with
/// their resolved options, referred to by the `calls` table).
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

    #[cfg(feature = "sqlite")]
    pub fn sql(self) -> &'static str {
        match self {
            Ty::U32 | Ty::I32 | Ty::I64 => "INTEGER",
            Ty::F64 => "REAL",
            Ty::Str => "TEXT",
        }
    }
}

use Ty::*;

/// `hits` columns present in every search file, in order. `run` is 0
/// unless files were merged. `query_index` is the 0-based record number
/// in the query input, or for an imported text file the order in which
/// queries first appear. Ranks are 1-based. Coordinates follow BLAST,
/// 1-based with `sstart > send` on the minus strand. `pident`, `bitscore`
/// and `evalue` are not rounded.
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

/// Columns stored on request, under their BLAST names. RMBlast prints
/// `transi`, `transv` and `cpg_sites` mixed up (transversions, CpG sites
/// and transitions respectively). Here they are stored as `transitions`,
/// `transversions` and `cpg_sites` with their real meanings. RMBlast's
/// percentages and divergences are not rounded.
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

/// The `queries` table. `query_title` is what `-outfmt 7` prints after
/// `# Query: `.
pub const QUERIES: &[(&str, Ty)] = &[
    ("run", U32),
    ("query_index", U32),
    ("qseqid", Str),
    ("query_title", Str),
    ("qlen", U32),
    ("subjects", U32),
    ("hsps", U32),
];

/// A session's `calls` table, one row per call in `run` order, including
/// calls without hits. `call_key` is the caller's name for the call and
/// `argset` an index into the footer's argument sets ([`KEY_SESSION`]).
pub const CALLS: &[(&str, Ty)] = &[
    ("run", U32),
    ("call_key", Str),
    ("argset", U32),
    ("db", Str),
    ("query_records", U32),
    ("query_length", I64),
    ("hits", I64),
];

/// Columns that an imported text file can shadow with a `<name>_text`
/// column. It holds the original text in rows where printing the parsed
/// number would not reproduce it, and is null elsewhere.
pub const SHADOWED: &[&str] = &["pident", "bitscore", "evalue", "ppos", "kdiv", "cpg_kdiv", "perc_sub", "perc_query_gap",
                                 "perc_db_gap"];

/// Type of a known column, including `_text` shadows.
pub fn ty_of(name: &str) -> Option<Ty> {
    if let Some(base) = name.strip_suffix("_text") {
        if SHADOWED.contains(&base) {
            return Some(Str);
        }
    }
    CORE.iter().chain(OPTIONAL).chain(QUERIES).chain(CALLS).find(|c| c.0 == name).map(|c| c.1)
}

/// Arrow schema for the given known column names, all nullable.
pub fn schema(names: &[&str], meta: HashMap<String, String>) -> Result<SchemaRef, String> {
    let fields: Vec<Field> = names
        .iter()
        .map(|n| ty_of(n).map(|t| Field::new(*n, t.arrow(), true)).ok_or_else(|| format!("unknown column {n}")))
        .collect::<Result<_, _>>()?;
    Ok(Arc::new(Schema::new_with_metadata(fields, meta)))
}

/// Sorts hits columns into canonical order: core, optional, then shadows.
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
