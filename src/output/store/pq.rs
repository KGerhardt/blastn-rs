//! Parquet encoding off the writer thread. The thread that builds a
//! batch's rows also encodes and compresses them into whole row groups, so
//! the writer thread only appends bytes. A `-procs` worker sends its row
//! groups as a small Parquet file, which the parent appends without
//! decoding.
//!
//! Row groups are split the same way a single `ArrowWriter` would split
//! them, using the same `parquet_props`.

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

/// Writer properties for a result table. No `sorting_columns` is set
/// because a search writes queries in the order their parts finish, so
/// rows are not sorted by `query_index`. Readers sort (`results::view`).
pub(crate) fn parquet_props(table: &str) -> parquet::file::properties::WriterProperties {
    use parquet::basic::{Compression, ZstdLevel};
    use parquet::file::metadata::KeyValue;
    use parquet::file::properties::{EnabledStatistics, WriterProperties};
    let mut p = WriterProperties::builder()
        .set_compression(Compression::ZSTD(ZstdLevel::try_new(3).unwrap()))
        .set_max_row_group_row_count(Some(1 << 20))
        .set_statistics_enabled(EnabledStatistics::Page)
        .set_key_value_metadata(Some(vec![KeyValue::new(schema::KEY_TABLE.into(), table.to_string())]));
    // Per-row strings, where dictionaries only cost time.
    for c in ["btop", "qseq", "sseq", "cigar", "cigar_eqx"] {
        p = p.set_column_dictionary_enabled(c.into(), false);
    }
    p.build()
}

/// Encodes one table's rows into row groups. Shared across threads.
pub struct Encoder {
    factory: ArrowRowGroupWriterFactory,
    /// Arrow schema without metadata, which goes in the footer instead.
    schema: SchemaRef,
    /// Parquet schema and properties, for a worker's file.
    root: TypePtr,
    props: WriterPropertiesPtr,
    max_rows: usize,
}

/// A row group being encoded.
pub(crate) struct Group {
    writers: Vec<ArrowColumnWriter>,
    pub(crate) rows: usize,
}

/// Row groups encoded and compressed, ready to append.
pub enum Encoded {
    /// Column chunks per row group, encoded in this process.
    Chunks(Vec<Vec<ArrowColumnChunk>>),
    /// A worker's Parquet file bytes, with the location of each row
    /// group's columns.
    File(bytes::Bytes, Vec<Vec<ColumnCloseResult>>),
}

impl Encoder {
    /// Creates an encoder for `table` and the file writer over `w` it
    /// belongs to.
    pub(crate) fn open<W: Write + Send>(w: W, schema: &SchemaRef, table: &str)
                                         -> Result<(Encoder, SerializedFileWriter<W>), String> {
        let props = parquet_props(table);
        let max_rows = props.max_row_group_row_count().unwrap_or(usize::MAX).max(1);
        // Metadata is written to the footer's key/value map at finish.
        let s = Arc::new(schema.as_ref().clone().with_metadata(std::collections::HashMap::<String, String>::new()));
        // ArrowWriter adds the Arrow schema to the footer.
        let aw = parquet::arrow::ArrowWriter::try_new(w, s.clone(), Some(props)).map_err(err)?;
        let (fw, factory) = aw.into_serialized_writer().map_err(err)?;
        let root = fw.schema_descr().root_schema_ptr();
        let props = fw.properties().clone();
        Ok((Encoder { factory, schema: s, root, props, max_rows }, fw))
    }

    /// An encoder without a file, for a `-procs` worker.
    pub fn detached(schema: &SchemaRef, table: &str) -> Result<Encoder, String> {
        Ok(Self::open(std::io::sink(), schema, table)?.0)
    }

    pub(crate) fn group(&self) -> Result<Group, String> {
        // The row group index only matters for encryption, which is not used.
        Ok(Group { writers: self.factory.create_column_writers(0).map_err(err)?, rows: 0 })
    }

    pub(crate) fn max_rows(&self) -> usize {
        self.max_rows
    }

    /// Encodes `b` into row groups of at most the row group limit.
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
    /// Appends the row groups to `fw` without re-encoding.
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

    /// Writes the row groups as a Parquet file, for sending a worker's
    /// batch to the parent.
    pub fn to_file(self, enc: &Encoder, out: &mut Vec<u8>) -> Result<(), String> {
        let mut fw = SerializedFileWriter::new(out, enc.root.clone(), enc.props.clone()).map_err(err)?;
        self.append(&mut fw)?;
        fw.close().map_err(err)?;
        Ok(())
    }

    /// Reads back a file made by [`Self::to_file`]. Only the footer and page
    /// indexes are parsed; pages are later appended as they are.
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
