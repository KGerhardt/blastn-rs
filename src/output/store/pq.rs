//! Parquet row groups encoded away from the file's writer
//! (docs/decisions.md, "Parquet encoded on the search threads"): the
//! thread that builds a batch's rows also encodes and compresses them into
//! whole row groups ([`Encoder::encode`]); the writer thread only appends
//! the encoded bytes ([`Encoded::append`]). A `-procs` worker sends its row
//! groups as a small Parquet file's bytes ([`Encoded::to_file`]), which the
//! parent appends without decoding a value ([`Encoded::from_file`]).
//!
//! Row groups are those the batch would have had in one `ArrowWriter`: the
//! batch's rows, split at the properties' row group limit (1 Mi). The
//! writer properties are the file's own (one [`parquet_props`] for both).

use std::io::Write;
use std::sync::Arc;

use arrow_array::RecordBatch;
use arrow_schema::SchemaRef;
use parquet::arrow::arrow_writer::{ArrowColumnChunk, ArrowColumnWriter, ArrowRowGroupWriterFactory, compute_leaves};
use parquet::column::writer::ColumnCloseResult;
use parquet::file::properties::WriterPropertiesPtr;
use parquet::file::writer::SerializedFileWriter;
use parquet::schema::types::TypePtr;

use super::schema;

fn err(e: impl std::fmt::Display) -> String {
    e.to_string()
}

/// The writer properties of a result table: zstd, page statistics, the
/// table's name in the footer. No `sorting_columns`: a search writes the
/// queries in the order their parts finish (each query's rows together,
/// in BLAST's order), so the rows are not sorted by `query_index`; readers
/// sort (`results::view`).
pub(crate) fn parquet_props(table: &str) -> parquet::file::properties::WriterProperties {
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

/// Encodes one table's rows into row groups, on any thread (shared).
pub struct Encoder {
    factory: ArrowRowGroupWriterFactory,
    /// the Arrow schema (without metadata: the footer holds it)
    schema: SchemaRef,
    /// the Parquet schema and properties, for a worker's file
    root: TypePtr,
    props: WriterPropertiesPtr,
    max_rows: usize,
}

/// A row group being encoded: its column writers and rows so far.
pub(crate) struct Group {
    writers: Vec<ArrowColumnWriter>,
    pub(crate) rows: usize,
}

/// Row groups encoded and compressed, ready to append.
pub enum Encoded {
    /// this process's: each row group's column chunks
    Chunks(Vec<Vec<ArrowColumnChunk>>),
    /// a worker process's: a Parquet file's bytes and its row groups'
    /// columns, located in them
    File(bytes::Bytes, Vec<Vec<ColumnCloseResult>>),
}

impl Encoder {
    /// The encoder of table `table` (`schema`'s columns) and the file
    /// writer over `w` it belongs to.
    pub(crate) fn open<W: Write + Send>(w: W, schema: &SchemaRef, table: &str)
                                         -> Result<(Encoder, SerializedFileWriter<W>), String> {
        let props = parquet_props(table);
        let max_rows = props.max_row_group_row_count().unwrap_or(usize::MAX).max(1);
        // the footer's key/value map holds the metadata (at finish)
        let s = Arc::new(schema.as_ref().clone().with_metadata(std::collections::HashMap::<String, String>::new()));
        // ArrowWriter adds the Arrow schema to the footer's metadata
        let aw = parquet::arrow::ArrowWriter::try_new(w, s.clone(), Some(props)).map_err(err)?;
        let (fw, factory) = aw.into_serialized_writer().map_err(err)?;
        let root = fw.schema_descr().root_schema_ptr();
        let props = fw.properties().clone();
        Ok((Encoder { factory, schema: s, root, props, max_rows }, fw))
    }

    /// An encoder without a file (a `-procs` worker's).
    pub fn detached(schema: &SchemaRef, table: &str) -> Result<Encoder, String> {
        Ok(Self::open(std::io::sink(), schema, table)?.0)
    }

    pub(crate) fn group(&self) -> Result<Group, String> {
        // the row group index only matters to encryption (not built)
        Ok(Group { writers: self.factory.create_column_writers(0).map_err(err)?, rows: 0 })
    }

    pub(crate) fn max_rows(&self) -> usize {
        self.max_rows
    }

    /// `b`'s rows as whole row groups of at most the row group limit.
    pub fn encode(&self, b: &RecordBatch) -> Result<Encoded, String> {
        let mut out = Vec::new();
        let mut at = 0;
        while at < b.num_rows() {
            let n = (b.num_rows() - at).min(self.max_rows);
            let mut g = self.group()?;
            g.write(self, &b.slice(at, n))?;
            out.push(g.close()?);
            at += n;
        }
        Ok(Encoded::Chunks(out))
    }
}

impl Group {
    pub(crate) fn write(&mut self, enc: &Encoder, b: &RecordBatch) -> Result<(), String> {
        let mut w = self.writers.iter_mut();
        for (field, column) in enc.schema.fields().iter().zip(b.columns()) {
            for leaf in compute_leaves(field.as_ref(), column).map_err(err)? {
                w.next().ok_or("a batch with more columns than its table")?.write(&leaf).map_err(err)?;
            }
        }
        self.rows += b.num_rows();
        Ok(())
    }

    pub(crate) fn close(self) -> Result<Vec<ArrowColumnChunk>, String> {
        self.writers.into_iter().map(|w| w.close().map_err(err)).collect()
    }
}

impl Encoded {
    /// Appends the row groups to `fw` (bytes copied, nothing re-encoded).
    pub(crate) fn append<W: Write + Send>(self, fw: &mut SerializedFileWriter<W>) -> Result<(), String> {
        match self {
            Encoded::Chunks(groups) => {
                for g in groups {
                    let mut rg = fw.next_row_group().map_err(err)?;
                    for c in g {
                        c.append_to_row_group(&mut rg).map_err(err)?;
                    }
                    rg.close().map_err(err)?;
                }
            }
            Encoded::File(bytes, groups) => {
                for g in groups {
                    let mut rg = fw.next_row_group().map_err(err)?;
                    for c in g {
                        rg.append_column(&bytes, c).map_err(err)?;
                    }
                    rg.close().map_err(err)?;
                }
            }
        }
        Ok(())
    }

    /// The row groups as a Parquet file's bytes (a worker's batch on its
    /// way to the parent; [`Self::from_file`]).
    pub fn to_file(self, enc: &Encoder, out: &mut Vec<u8>) -> Result<(), String> {
        let mut fw = SerializedFileWriter::new(out, enc.root.clone(), enc.props.clone()).map_err(err)?;
        self.append(&mut fw)?;
        fw.close().map_err(err)?;
        Ok(())
    }

    /// The row groups of a file [`Self::to_file`] made (the footer and
    /// page indexes read; the pages are appended as they are).
    pub fn from_file(b: Vec<u8>) -> Result<Encoded, String> {
        use parquet::file::metadata::{PageIndexPolicy, ParquetMetaDataReader};
        let bytes = bytes::Bytes::from(b);
        let md = ParquetMetaDataReader::new()
            .with_page_index_policy(PageIndexPolicy::Optional)
            .parse_and_finish(&bytes)
            .map_err(err)?;
        let pi = md.page_index();
        let groups = md
            .row_groups()
            .iter()
            .enumerate()
            .map(|(g, rg)| {
                rg.columns()
                    .iter()
                    .enumerate()
                    .map(|(c, m)| ColumnCloseResult {
                        bytes_written: m.compressed_size() as u64,
                        rows_written: rg.num_rows() as u64,
                        metadata: m.clone(),
                        bloom_filter: None,
                        column_index: pi.and_then(|p| p.column_index(g, c).cloned()),
                        offset_index: pi.and_then(|p| p.offset_index(g, c).cloned()),
                    })
                    .collect()
            })
            .collect();
        Ok(Encoded::File(bytes, groups))
    }
}
