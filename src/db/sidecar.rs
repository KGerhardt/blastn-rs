//! A BLAST database volume's sidecar: `<volume>.blastrs.arrow`, an Arrow
//! IPC (Feather v2) file with one row per definition line holding what
//! blastdbcmd prints for it, so that statistics and id/length tables need
//! no pass over the `.nhr` and `.nsq` files.
//!
//! blast-rs makeblastdb writes it beside the volume; blastdbcmd builds it
//! for other volumes the first time it needs every sequence. It is an
//! accelerator only: NCBI tools ignore it, and a sidecar that does not
//! match its volume (checked by CRC-32 of `.nin` and `.nhr` and the file
//! sizes, kept in the schema metadata) is ignored and rebuilt.
//!
//! Columns: `oid` (volume-local), `length`, `taxid`, `gi` (null: `N/A`),
//! `seqid` (`%i`), `accession` (`%a`), `bl_ord` (the id is
//! `gnl|BL_ORD_ID`, numbered database-wide when read), `title` (`%t`, null:
//! not set), `first` (the OID's first defline), and on first rows the FASTA
//! header pieces `fasta_id` and `fasta_title` ([`crate::db::extract::Header`];
//! `fasta_title` null when blast-rs cannot format that header).

use std::collections::HashMap;
use std::path::{Path, PathBuf};
use std::sync::Arc;

use arrow_array::builder::{BinaryBuilder, BooleanBuilder, Int64Builder, StringBuilder, UInt32Builder};
use arrow_array::{Array, BinaryArray, BooleanArray, Int64Array, RecordBatch, StringArray, UInt32Array};
use arrow_schema::{DataType, Field, Schema};

use crate::db::extract::{self, Header};
use crate::db::seqdb::Volume;

/// Appended to the volume's base path.
pub const EXT: &str = ".blastrs.arrow";
/// Bumped when the columns or their meaning change.
const FORMAT: &str = "1";

pub fn path(volume_base: &Path) -> PathBuf {
    let mut s = volume_base.as_os_str().to_owned();
    s.push(EXT);
    s.into()
}

/// What ties a sidecar to its volume.
fn fingerprint(v: &Volume) -> HashMap<String, String> {
    let (nin, nhr) = v.index_bytes();
    HashMap::from([
        ("blast_rs.sidecar".to_string(), FORMAT.to_string()),
        ("blast_rs.nin_len".to_string(), nin.len().to_string()),
        ("blast_rs.nin_crc32".to_string(), crc32fast::hash(nin).to_string()),
        ("blast_rs.nhr_len".to_string(), nhr.len().to_string()),
        ("blast_rs.nhr_crc32".to_string(), crc32fast::hash(nhr).to_string()),
        ("blast_rs.nsq_len".to_string(), v.nsq_len().to_string()),
    ])
}

fn schema(meta: HashMap<String, String>) -> Schema {
    Schema::new(vec![
        Field::new("oid", DataType::UInt32, false),
        Field::new("length", DataType::UInt32, false),
        Field::new("taxid", DataType::Int64, false),
        Field::new("gi", DataType::Int64, true),
        Field::new("seqid", DataType::Utf8, false),
        Field::new("accession", DataType::Utf8, false),
        Field::new("bl_ord", DataType::Boolean, false),
        Field::new("title", DataType::Binary, true),
        Field::new("first", DataType::Boolean, false),
        Field::new("fasta_id", DataType::Utf8, true),
        Field::new("fasta_title", DataType::Binary, true),
    ])
    .with_metadata(meta)
}

/// The sidecar's rows for every OID of `v`.
pub fn build(v: &Volume) -> Result<RecordBatch, String> {
    let n = v.num_oids as usize;
    let (mut oid, mut length, mut taxid, mut gi) =
        (UInt32Builder::with_capacity(n), UInt32Builder::with_capacity(n), Int64Builder::with_capacity(n), Int64Builder::with_capacity(n));
    let (mut seqid, mut acc) = (StringBuilder::new(), StringBuilder::new());
    let (mut bl_ord, mut first) = (BooleanBuilder::with_capacity(n), BooleanBuilder::with_capacity(n));
    let (mut title, mut fasta_title) = (BinaryBuilder::new(), BinaryBuilder::new());
    let mut fasta_id = StringBuilder::new();
    for i in 0..n {
        let set = crate::db::defline::decode(v.header(i)).map_err(|e| format!("{}: OID {i}: {e}", v.path.display()))?;
        let len = v.seq_len(i) as u32;
        let head = extract::header(&set).ok();
        for (k, d) in set.iter().enumerate() {
            let f = extract::fields(d);
            oid.append_value(i as u32);
            length.append_value(len);
            taxid.append_value(f.taxid);
            gi.append_option(f.gi);
            seqid.append_value(&f.seqid);
            acc.append_value(&f.accession);
            bl_ord.append_value(f.bl_ord);
            title.append_option(f.title.as_deref());
            first.append_value(k == 0);
            match (&head, k) {
                (Some(h), 0) => {
                    fasta_id.append_option(h.id.as_deref());
                    fasta_title.append_value(&h.title);
                }
                _ => {
                    fasta_id.append_null();
                    fasta_title.append_null();
                }
            }
        }
    }
    RecordBatch::try_new(Arc::new(schema(fingerprint(v))), vec![
        Arc::new(oid.finish()),
        Arc::new(length.finish()),
        Arc::new(taxid.finish()),
        Arc::new(gi.finish()),
        Arc::new(seqid.finish()),
        Arc::new(acc.finish()),
        Arc::new(bl_ord.finish()),
        Arc::new(title.finish()),
        Arc::new(first.finish()),
        Arc::new(fasta_id.finish()),
        Arc::new(fasta_title.finish()),
    ])
    .map_err(|e| e.to_string())
}

/// Builds and writes `v`'s sidecar, through a temporary file renamed into
/// place, so concurrent writers and readers never see a partial file.
pub fn write(v: &Volume) -> Result<(), String> {
    let batch = build(v)?;
    let dest = path(&v.path);
    let mut tmp = dest.clone().into_os_string();
    tmp.push(format!(".tmp.{}", std::process::id()));
    let tmp = PathBuf::from(tmp);
    let res = (|| {
        let f = std::fs::File::create(&tmp).map_err(|e| e.to_string())?;
        let mut w = arrow_ipc::writer::FileWriter::try_new(std::io::BufWriter::new(f), &batch.schema())
            .map_err(|e| e.to_string())?;
        w.write(&batch).map_err(|e| e.to_string())?;
        w.finish().map_err(|e| e.to_string())?;
        drop(w);
        std::fs::rename(&tmp, &dest).map_err(|e| e.to_string())
    })();
    if res.is_err() {
        let _ = std::fs::remove_file(&tmp);
    }
    res.map_err(|e| format!("cannot write {}: {e}", dest.display()))
}

/// A volume's sidecar, memory-mapped; columns are read in place.
pub struct Sidecar {
    oid: UInt32Array,
    length: UInt32Array,
    taxid: Int64Array,
    gi: Int64Array,
    seqid: StringArray,
    accession: StringArray,
    bl_ord: BooleanArray,
    title: BinaryArray,
    first: BooleanArray,
    fasta_id: StringArray,
    fasta_title: BinaryArray,
}

/// The single record batch of an Arrow IPC file, decoded without copying
/// the column data out of the mapping.
fn read_mapped(file: &Path) -> Result<RecordBatch, String> {
    let f = std::fs::File::open(file).map_err(|e| e.to_string())?;
    // SAFETY: the sidecar is replaced by rename, never written in place.
    let map = unsafe { memmap2::Mmap::map(&f) }.map_err(|e| e.to_string())?;
    let len = map.len();
    if len < 10 {
        return Err("truncated".into());
    }
    let ptr = std::ptr::NonNull::new(map.as_ptr() as *mut u8).ok_or("empty mapping")?;
    // SAFETY: the buffer keeps the mapping alive and is read only.
    let buf = unsafe { arrow_buffer::Buffer::from_custom_allocation(ptr, len, Arc::new(map)) };
    let trailer: [u8; 10] = buf[len - 10..].try_into().unwrap();
    let footer_len = arrow_ipc::reader::read_footer_length(trailer).map_err(|e| e.to_string())?;
    let footer_at = len.checked_sub(10 + footer_len).ok_or("bad footer")?;
    let footer = arrow_ipc::root_as_footer(&buf[footer_at..len - 10]).map_err(|e| e.to_string())?;
    let schema = arrow_ipc::convert::try_fb_to_schema(footer.schema().ok_or("no schema")?).map_err(|e| e.to_string())?;
    let decoder = arrow_ipc::reader::FileDecoder::new(Arc::new(schema), footer.version());
    let blocks = footer.recordBatches().ok_or("no record batches")?;
    if blocks.len() != 1 {
        return Err(format!("{} record batches", blocks.len()));
    }
    let block = blocks.get(0);
    let at = block.offset() as usize;
    let n = block.metaDataLength() as usize + block.bodyLength() as usize;
    if at + n > len {
        return Err("bad block".into());
    }
    decoder.read_record_batch(block, &buf.slice_with_length(at, n)).map_err(|e| e.to_string())?.ok_or("no batch".into())
}

impl Sidecar {
    /// The sidecar of `v` if there is one and it matches the volume.
    pub fn open(v: &Volume) -> Option<Sidecar> {
        let p = path(&v.path);
        if !p.exists() {
            return None;
        }
        let batch = read_mapped(&p).ok()?;
        if batch.schema().metadata() != &fingerprint(v) {
            return None;
        }
        Self::from_batch(&batch, v)
    }

    /// `v`'s sidecar: the file if it is current, else rebuilt and written
    /// beside the volume, else (an unwritable directory) built in memory.
    pub fn open_or_build(v: &Volume) -> Result<Sidecar, String> {
        if let Some(s) = Self::open(v) {
            return Ok(s);
        }
        if write(v).is_ok()
            && let Some(s) = Self::open(v)
        {
            return Ok(s);
        }
        Self::from_batch(&build(v)?, v).ok_or_else(|| format!("{}: bad sidecar", v.path.display()))
    }

    fn from_batch(batch: &RecordBatch, v: &Volume) -> Option<Sidecar> {
        if batch.schema().fields() != schema(HashMap::new()).fields() {
            return None;
        }
        let col = |name: &str| batch.column_by_name(name).cloned();
        macro_rules! get {
            ($name:literal, $t:ty) => {
                col($name)?.as_any().downcast_ref::<$t>()?.clone()
            };
        }
        let s = Sidecar {
            oid: get!("oid", UInt32Array),
            length: get!("length", UInt32Array),
            taxid: get!("taxid", Int64Array),
            gi: get!("gi", Int64Array),
            seqid: get!("seqid", StringArray),
            accession: get!("accession", StringArray),
            bl_ord: get!("bl_ord", BooleanArray),
            title: get!("title", BinaryArray),
            first: get!("first", BooleanArray),
            fasta_id: get!("fasta_id", StringArray),
            fasta_title: get!("fasta_title", BinaryArray),
        };
        // every OID has its rows, in order
        let ok = s.oid.values().windows(2).all(|w| w[0] <= w[1])
            && s.oid.values().last().is_none_or(|&o| (o as usize) < v.num_oids as usize);
        ok.then_some(s)
    }

    pub fn rows(&self) -> usize {
        self.oid.len()
    }

    /// The rows of volume-local OID `oid` (one per defline).
    pub fn rows_of(&self, oid: usize) -> std::ops::Range<usize> {
        let v = self.oid.values();
        let a = v.partition_point(|&o| (o as usize) < oid);
        let b = a + v[a..].partition_point(|&o| (o as usize) == oid);
        a..b
    }

    pub fn oid(&self, row: usize) -> usize {
        self.oid.value(row) as usize
    }

    pub fn length(&self, row: usize) -> usize {
        self.length.value(row) as usize
    }

    pub fn first(&self, row: usize) -> bool {
        self.first.value(row)
    }

    /// The row's `-outfmt` fields, with `gnl|BL_ORD_ID` numbered from the
    /// volume's first database-wide OID `base`.
    pub fn fields(&self, row: usize, base: usize) -> extract::Fields {
        let bl_ord = self.bl_ord.value(row);
        let (seqid, accession) = if bl_ord {
            extract::bl_ord_fields(base + self.oid(row))
        } else {
            (self.seqid.value(row).to_string(), self.accession.value(row).to_string())
        };
        extract::Fields {
            gi: self.gi.is_valid(row).then(|| self.gi.value(row)),
            seqid,
            accession,
            title: self.title.is_valid(row).then(|| self.title.value(row).to_vec()),
            taxid: self.taxid.value(row),
            bl_ord,
        }
    }

    /// The FASTA header stored on an OID's first row, or None when blast-rs
    /// cannot format it.
    pub fn header(&self, row: usize) -> Option<Header> {
        if !self.first(row) || !self.fasta_title.is_valid(row) {
            return None;
        }
        Some(Header {
            id: self.fasta_id.is_valid(row).then(|| self.fasta_id.value(row).to_string()),
            title: self.fasta_title.value(row).to_vec(),
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db::makeblastdb::{self, BuildTime};

    fn db(name: &str, fasta: &str, extra: &[&str]) -> PathBuf {
        let dir = std::env::temp_dir().join(format!("sidecar_{}_{name}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("in.fa");
        std::fs::write(&fa, fasta).unwrap();
        let out = dir.join("d");
        let mut args: Vec<String> = ["-dbtype", "nucl", "-in", fa.to_str().unwrap(), "-out", out.to_str().unwrap()]
            .iter()
            .map(|s| s.to_string())
            .collect();
        args.extend(extra.iter().map(|s| s.to_string()));
        makeblastdb::run(&args, BuildTime::parse("2026-12-12T10:00").unwrap()).unwrap();
        out
    }

    #[test]
    fn parsed_ids() {
        let out = db("parsed", ">gi|7 chr1:1-40\nACGTNACGT\n>gi|9\nAC\n>lcl|x1 a b\nACGTA\n", &["-blastdb_version", "4", "-parse_seqids"]);
        let v = Volume::open(&out).unwrap();
        let s = Sidecar::open(&v).expect("makeblastdb writes a matching sidecar");
        assert_eq!(s.rows(), 3);
        let f = s.fields(0, 0);
        assert_eq!((f.gi, f.seqid.as_str(), f.accession.as_str(), f.title.as_deref()), (Some(7), "gi|7", "gi|7", Some(&b"chr1:1-40"[..])));
        assert_eq!(s.length(0), 9);
        assert_eq!(s.header(1).unwrap().line(None), b">gi|9 ");
        assert_eq!(s.header(2).unwrap().line(Some(":2-3")), b">x1:2-3 a b");
        assert_eq!(s.fields(2, 0).seqid, "lcl|x1");
        assert_eq!(s.rows_of(1), 1..2);
        assert_eq!(build(&v).unwrap().num_rows(), 3);
        // a changed volume makes the sidecar stale
        let nhr = { let mut p = out.clone().into_os_string(); p.push(".nhr"); PathBuf::from(p) };
        let mut h = std::fs::read(&nhr).unwrap();
        let at = h.windows(4).position(|w| w == b"chr1").unwrap();
        h[at] = b'C';
        std::fs::write(&nhr, h).unwrap();
        assert!(Sidecar::open(&Volume::open(&out).unwrap()).is_none());
    }

    #[test]
    fn ordinal_ids() {
        let out = db("ord", ">one desc\nACGT\n>two\nAAAAAA\n", &[]);
        let s = Sidecar::open(&Volume::open(&out).unwrap()).unwrap();
        let f = s.fields(1, 10);
        assert_eq!((f.seqid.as_str(), f.accession.as_str(), f.gi), ("gnl|BL_ORD_ID|11", "BL_ORD_ID:11", None));
        assert_eq!(s.header(0).unwrap().line(None), b">one desc");
        assert_eq!(s.header(1).unwrap().line(Some(":1-2")), b">:1-2 two");
        assert_eq!(s.length(1), 6);
    }
}
