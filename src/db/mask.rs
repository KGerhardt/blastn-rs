//! Database mask data: `-db_soft_mask` / `-db_hard_mask` (completion
//! audit item 11), as BLAST 2.17's SeqDB stores and blastn applies it.
//!
//! **Storage** (`CWriteDB_Impl::SetMaskData`, `seqdbcol.cpp`,
//! `seqdbimpl.cpp`): a per-volume column titled `BlastDb/MaskData`, an
//! index file `.n?a` (`?` the first letter `a`..`z` whose files exist) and
//! a data file, `.n?c` (little-endian ranges, read on a little-endian
//! host) or else `.n?b`. The index holds a big-endian header, the title
//! and date, key/value metadata (`"<local id>" -> "<program>:<options>"`
//! or `"100:<options>:<name>:<description>"`), and `num_oids + 1`
//! big-endian data offsets. A sequence's blob: a big-endian count, then
//! per algorithm its local id, the number of ranges and the half-open
//! `[from, to)` pairs. SeqDB copies the pairs raw (`SReadInt4`), so they
//! are read as native (little-endian) words whichever file is used.
//!
//! **Algorithm ids** (`CSeqDB_IdRemapper::AddMapping`): volumes' local ids
//! are mapped to global ids; a description seen before keeps its first
//! id, a new description whose local id is taken gets a synthetic id from
//! 100 up. The option is a number (`s_IsNumericId`) or a name, looked up
//! by the description's name field (the whole value for program masks).
//!
//! **Use** (`seqsrc_seqdb.cpp` `s_SeqDbGetSequence`, `blast_engine.c`
//! `s_BackupSubject` / `s_GetNextSubjectChunk`):
//! - every fetched subject gets `mask_type` and the scan ranges between
//!   its masks, `(0, m0.from), (m0.to, m1.from), …, (mk.to, len)`
//!   (`BlastSeqBlkSetSeqRanges`; `[(0, len)]` without masks), so the scan
//!   always takes the masked (generic) path;
//! - soft: the ranges are the soft ranges (`seqdb::chunks`); the bases
//!   stay as they are everywhere else;
//! - hard: the ranges are hard ranges: each is chunked on its own
//!   (`hard_chunks`), so seeds, ungapped and preliminary gapped
//!   extensions stay inside one unmasked stretch (from its 4-aligned
//!   start); every full-sequence fetch (ungapped re-evaluation,
//!   traceback) gets the masked bases replaced by ncbi4na 14, blastna 10
//!   (`B`; `s_SeqDBMaskSequence`). The formatter reads the database
//!   itself, so `sseq`, `btop` and identities computed from the letters
//!   show the real bases, while scores and the traceback's identity count
//!   (`nident`/`pident` without sequence columns) see `B`.

use crate::db::seqdb::{Chunk, DBSEQ_CHUNK_OVERLAP, MAX_DBSEQ_LEN, SeqDb, chunks};
use std::collections::{BTreeMap, HashMap};
use std::fs;
use std::path::{Path, PathBuf};

/// The prefix of an options error (BLAST's `BLAST options error: `, exit
/// status 1).
pub const OPTIONS_ERROR: &str = "BLAST options error: ";
const DB_ERROR: &str = "BLAST Database error: ";

/// `-db_soft_mask` / `-db_hard_mask` as given.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct DbMaskArg {
    /// the filtering algorithm: an id or a name
    pub algo: String,
    pub hard: bool,
}

/// One volume's mask column.
struct Column {
    index: Vec<u8>,
    data: Vec<u8>,
    offsets_at: usize,
    meta: BTreeMap<String, String>,
}

fn be32(b: &[u8], at: usize) -> Result<i32, String> {
    b.get(at..at + 4).map(|x| i32::from_be_bytes(x.try_into().unwrap())).ok_or_else(|| "mask column truncated".into())
}

/// `CBlastDbBlob::ReadVarInt`.
fn varint(b: &[u8], at: &mut usize) -> Result<i64, String> {
    let mut rv: i64 = 0;
    while let Some(&ch) = b.get(*at) {
        *at += 1;
        if ch & 0x80 != 0 {
            rv = (rv << 7) | (ch & 0x7f) as i64;
        } else {
            rv = (rv << 6) | (ch & 0x3f) as i64;
            return Ok(if ch & 0x40 != 0 { -rv } else { rv });
        }
    }
    Err("CBlastDbBlob::ReadVarInt: eof while reading integer.".into())
}

fn var_string(b: &[u8], at: &mut usize) -> Result<String, String> {
    let n = varint(b, at)? as usize;
    let s = b.get(*at..*at + n).ok_or("mask column truncated")?;
    *at += n;
    Ok(String::from_utf8_lossy(s).into_owned())
}

fn with_ext(base: &Path, ext: &str) -> PathBuf {
    let mut s = base.as_os_str().to_os_string();
    s.push(ext);
    PathBuf::from(s)
}

impl Column {
    /// `CSeqDBColumn::x_ReadFields` / `x_ReadMetaData`; `Ok(None)` when
    /// the column has another title.
    fn open(index_path: &Path, data_path: &Path, num_oids: u32) -> Result<Option<Column>, String> {
        let index = fs::read(index_path).map_err(|e| format!("{}: {e}", index_path.display()))?;
        if be32(&index, 0)? != 1 {
            return Err("Column file uses unknown format_version.".into());
        }
        if be32(&index, 4)? != 1 {
            return Err("Column file uses unknown data type.".into());
        }
        if be32(&index, 8)? != 4 {
            return Err("Column file uses unsupported offset size.".into());
        }
        let n = be32(&index, 12)?;
        let meta_at = be32(&index, 24)? as usize;
        let offsets_at = be32(&index, 28)? as usize;
        let mut at = 32;
        let title = var_string(&index, &mut at)?;
        if title != "BlastDb/MaskData" {
            return Ok(None);
        }
        if n as u32 != num_oids {
            return Err(format!("Error: column has wrong #oids [{n} vs {num_oids}]."));
        }
        let mut at = meta_at;
        let count = varint(&index, &mut at)?;
        let mut meta = BTreeMap::new();
        for _ in 0..count {
            let k = var_string(&index, &mut at)?;
            let v = var_string(&index, &mut at)?;
            if meta.insert(k, v).is_some() {
                return Err("CSeqDBColumn: Error; duplicate metadata key.".into());
            }
        }
        if index.len() < offsets_at + 4 * (n as usize + 1) {
            return Err("mask column truncated".into());
        }
        let data = fs::read(data_path).map_err(|e| format!("{}: {e}", data_path.display()))?;
        Ok(Some(Column { index, data, offsets_at, meta }))
    }

    /// A volume's mask column (`CSeqDBVol::x_OpenAllColumns`): the first
    /// `.n?a` with a data file whose title is `BlastDb/MaskData`.
    fn find(vol: &Path, num_oids: u32) -> Result<Option<Column>, String> {
        for c in 'a'..='z' {
            let ia = with_ext(vol, &format!(".n{c}a"));
            if !ia.exists() {
                continue;
            }
            let (big, small) = (with_ext(vol, &format!(".n{c}b")), with_ext(vol, &format!(".n{c}c")));
            let d = if small.exists() {
                small
            } else if big.exists() {
                big
            } else {
                continue;
            };
            if let Some(col) = Column::open(&ia, &d, num_oids)? {
                return Ok(Some(col));
            }
        }
        Ok(None)
    }

    /// The ranges of local algorithm `algo` for local OID `i`
    /// (`s_ReadRanges`); `None`: the sequence has no mask data at all.
    fn blob(&self, i: usize) -> Option<&[u8]> {
        let s = be32(&self.index, self.offsets_at + 4 * i).ok()? as usize;
        let e = be32(&self.index, self.offsets_at + 4 * i + 4).ok()? as usize;
        (e > s).then(|| self.data.get(s..e)).flatten()
    }
}

fn read_ranges(blob: &[u8], algo: i32) -> Vec<(u32, u32)> {
    let mut out = Vec::new();
    let Ok(n) = be32(blob, 0) else { return out };
    let mut at = 4;
    for _ in 0..n {
        let (Ok(a), Ok(k)) = (be32(blob, at), be32(blob, at + 4)) else { break };
        at += 8;
        let k = k.max(0) as usize;
        if a == algo {
            for j in 0..k {
                let p = at + 8 * j;
                let Some(w) = blob.get(p..p + 8) else { break };
                out.push((u32::from_le_bytes(w[..4].try_into().unwrap()), u32::from_le_bytes(w[4..].try_into().unwrap())));
            }
            break;
        }
        at += 8 * k;
    }
    out
}

/// `CSeqDB_IdRemapper`.
#[derive(Default)]
struct Remap {
    id_to_desc: BTreeMap<i32, String>,
    desc_to_id: HashMap<String, i32>,
    /// per volume: global id -> local id
    vol: HashMap<usize, HashMap<i32, i32>>,
    next_id: i32,
}

/// The name part of a description (`items[2]` of a 4-field value).
fn real_desc(desc: &str) -> &str {
    let items: Vec<&str> = desc.split(':').collect();
    if items.len() == 4 { items[2] } else { desc }
}

impl Remap {
    fn add(&mut self, vol: usize, id: i32, desc: &str) {
        let rd = real_desc(desc).to_string();
        let found_desc = self.desc_to_id.contains_key(&rd);
        let found_id = self.id_to_desc.contains_key(&id);
        let mut real = id;
        if found_desc {
            if !found_id || self.desc_to_id[&rd] != id {
                real = self.desc_to_id[&rd];
            }
        } else {
            if found_id {
                while self.id_to_desc.contains_key(&self.next_id) {
                    self.next_id += 1;
                }
                real = self.next_id;
            }
            self.id_to_desc.insert(real, desc.to_string());
            self.desc_to_id.insert(rd, real);
        }
        self.vol.entry(vol).or_default().insert(real, id);
    }
}

/// `NStr::StringToNumeric<int>` (base 10, no surrounding spaces).
fn numeric_id(s: &str) -> Option<i32> {
    let d = s.strip_prefix(['+', '-']).unwrap_or(s);
    if d.is_empty() || !d.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    s.parse().ok()
}

/// The database masks one search applies.
pub struct DbMasks {
    pub hard: bool,
    /// the global algorithm id
    pub algo: i32,
    /// per volume: its mask column and the algorithm's local id there
    vols: Vec<(Option<Column>, Option<i32>)>,
    oid_start: Vec<usize>,
}

impl DbMasks {
    /// Resolves the option against the database (`CSearchDatabase`,
    /// `SeqDbBlastSeqSrcInit`, `CBlastFormat`): `Ok(None)` when BLAST
    /// proceeds without masking (with its warning; an id of -1 or a name
    /// no algorithm has); an id above 0 the database lacks is an options
    /// error (exit 1), any other unknown id a database error (exit 2).
    pub fn open(db: &SeqDb, arg: &DbMaskArg) -> Result<Option<DbMasks>, String> {
        let mut remap = Remap { next_id: 100, ..Default::default() };
        let mut vols = Vec::with_capacity(db.volumes.len());
        let mut oid_start = vec![0usize];
        for (vi, v) in db.volumes.iter().enumerate() {
            let col = Column::find(&v.path, v.num_oids).map_err(|e| format!("{DB_ERROR}{e}"))?;
            if let Some(c) = &col {
                // s_CheckUniqueValues
                let mut seen = std::collections::HashSet::new();
                for val in c.meta.values() {
                    if !seen.insert(real_desc(val)) {
                        return Err(format!("{DB_ERROR}Error: volume ({}) mask data has duplicates value ({val})",
                                           v.path.display()));
                    }
                }
                for (k, val) in &c.meta {
                    let id: i32 = k.trim().parse().map_err(|_| format!("{DB_ERROR}bad mask algorithm id {k}"))?;
                    remap.add(vi, id, val);
                }
            }
            vols.push((col, None));
            oid_start.push(oid_start.last().unwrap() + v.num_oids as usize);
        }
        let id = match numeric_id(&arg.algo) {
            Some(n) => n,
            None => remap.desc_to_id.get(&arg.algo).copied().unwrap_or(-1),
        };
        if id == -1 {
            eprintln!("Warning: [blastn] Subject mask not found in {}, proceeding without subject masking.", db.name);
            return Ok(None);
        }
        if !remap.id_to_desc.contains_key(&id) {
            return Err(if id > 0 {
                format!("{OPTIONS_ERROR}Masking algorithm ID {id} is not supported in nucleotide '{}' BLAST database",
                        db.name)
            } else {
                format!("{DB_ERROR}Filtering algorithm ID {id} is not supported.")
            });
        }
        // a volume without the algorithm is an error in both modes: stock
        // masks its sequences with a stale cached id (another algorithm's
        // masks, or uninitialised memory; blast_bugs.md 1.14), which has no
        // stable behaviour to reproduce, and searching it unmasked would
        // silently ignore the option for part of the database
        for (vi, v) in vols.iter_mut().enumerate() {
            v.1 = remap.vol.get(&vi).and_then(|m| m.get(&id)).copied();
            if v.1.is_none() {
                return Err(format!(
                    "{OPTIONS_ERROR}Masking algorithm ID {id} is missing from volume '{}' of nucleotide '{}' \
                     BLAST database: rebuild the volume's masks, or search without -db_soft_mask/-db_hard_mask",
                    db.volumes[vi].path.display(), db.name));
            }
        }
        Ok(Some(DbMasks { hard: arg.hard, algo: id, vols, oid_start }))
    }

    /// The algorithm's masks of `oid`, half-open, as stored
    /// (`CSeqDBImpl::GetMaskData`).
    pub fn masks(&self, oid: usize) -> Vec<(u32, u32)> {
        let v = self.oid_start.partition_point(|&s| s <= oid) - 1;
        let (Some(col), Some(algo)) = &self.vols[v] else { return Vec::new() };
        match col.blob(oid - self.oid_start[v]) {
            Some(b) => read_ranges(b, *algo),
            None => Vec::new(),
        }
    }

    /// The subject's chunks with each one's merge overlap, for a subject
    /// of `len` bases.
    pub fn chunks(&self, oid: usize, len: i32) -> Vec<(Chunk, i32)> {
        let r = seq_ranges(&self.masks(oid), len);
        if self.hard { hard_chunks(len, &r) } else { with_overlaps(chunks(len, &r)) }
    }

    /// The traceback's subject (blastna between sentinels): hard-masked
    /// bases replaced by `B` (`s_SeqDBMaskSequence` with ncbi4na 14).
    pub fn apply_hard(&self, oid: usize, blastna: &mut [u8]) {
        if !self.hard {
            return;
        }
        let m = self.masks(oid);
        let end = blastna.len().saturating_sub(2) as u32;
        let mut i = 0;
        while i < m.len() && m[i].1 == 0 {
            i += 1;
        }
        while i < m.len() && m[i].0 < end {
            for j in m[i].0..m[i].1.min(end) {
                blastna[j as usize + 1] = 10;
            }
            i += 1;
        }
    }
}

/// The scan ranges `BlastSeqBlkSetSeqRanges` makes of a database
/// sequence's masks: the gaps between them, the first from 0 and the last
/// to the end.
pub fn seq_ranges(masks: &[(u32, u32)], len: i32) -> Vec<(i32, i32)> {
    let mut r = Vec::with_capacity(masks.len() + 1);
    let mut left = 0;
    for &(a, b) in masks {
        r.push((left, a as i32));
        left = b as i32;
    }
    r.push((left, len));
    r
}

/// The merge overlap of each chunk without hard masking: none for the
/// first chunk, `DBSEQ_CHUNK_OVERLAP` after it (`s_BlastSearchEngineOneContext`).
pub fn with_overlaps(cks: Vec<Chunk>) -> Vec<(Chunk, i32)> {
    cks.into_iter()
        .map(|c| {
            let o = if c.offset == 0 { 0 } else { DBSEQ_CHUNK_OVERLAP };
            (c, o)
        })
        .collect()
}

/// `s_GetNextSubjectChunk` with hard masking: each hard range is chunked
/// on its own from its 4-aligned start, scanned from its true start
/// (`residual`); the merge overlap is 0 only where the chunk's offset is
/// the left end of the range the chunker is now on (BLAST reads one range
/// past the list after the last one; taken as unequal).
pub fn hard_chunks(len: i32, hard: &[(i32, i32)]) -> Vec<(Chunk, i32)> {
    let n = hard.len();
    let mut out = Vec::new();
    let (mut next, mut hm, mut index) = (hard[0].0, 0usize, -1i32);
    while next < len {
        let residual = next.rem_euclid(4);
        let offset = next - residual;
        let length;
        if offset + MAX_DBSEQ_LEN < hard[hm].1 {
            length = MAX_DBSEQ_LEN;
            next = offset + MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP;
        } else {
            length = hard[hm].1 - offset;
            hm += 1;
            next = if hm < n { hard[hm].0 } else { len };
        }
        index += 1;
        let ranges = if offset == 0 && residual == 0 && next == len { vec![(0, len)] } else { vec![(residual, length)] };
        let overlap = if hm < n && offset == hard[hm].0 { 0 } else { DBSEQ_CHUNK_OVERLAP };
        out.push((Chunk { index, offset, length, ranges }, overlap));
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn varints() {
        let mut at = 0;
        assert_eq!(varint(&[0x10], &mut at), Ok(16));
        let mut at = 0;
        assert_eq!(varint(&[0x81, 0x11], &mut at), Ok(81));
        let mut at = 0;
        assert_eq!(varint(&[0x41], &mut at), Ok(-1));
    }

    #[test]
    fn ranges_between_masks() {
        assert_eq!(seq_ranges(&[], 100), vec![(0, 100)]);
        assert_eq!(seq_ranges(&[(0, 10), (20, 20), (90, 100)], 100), vec![(0, 0), (10, 20), (20, 90), (100, 100)]);
    }

    #[test]
    fn hard_chunking() {
        // unmasked: one chunk
        let c = hard_chunks(1000, &[(0, 1000)]);
        assert_eq!(c.len(), 1);
        assert_eq!(c[0].0.ranges, vec![(0, 1000)]);
        // a mask at 102..203: the second range starts at 200, scanned from 3
        let c = hard_chunks(1000, &seq_ranges(&[(102, 203)], 1000));
        assert_eq!(c.len(), 2);
        assert_eq!((c[0].0.offset, c[0].0.length, c[0].0.ranges.clone()), (0, 102, vec![(0, 102)]));
        assert_eq!((c[1].0.offset, c[1].0.length, c[1].0.ranges.clone()), (200, 800, vec![(3, 800)]));
        // a long range is split with the usual overlap
        let c = hard_chunks(12_000_000, &seq_ranges(&[(10, 20)], 12_000_000));
        let offs: Vec<i32> = c.iter().map(|x| x.0.offset).collect();
        assert_eq!(offs, vec![0, 20, 4_999_920, 9_999_820]);
        assert_eq!(c[1].1, 0);
        assert_eq!(c[2].1, 100);
    }

    #[test]
    fn numeric() {
        assert_eq!(numeric_id("011"), Some(11));
        assert_eq!(numeric_id("+11"), Some(11));
        assert_eq!(numeric_id("-1"), Some(-1));
        assert_eq!(numeric_id(" 11"), None);
        assert_eq!(numeric_id("11.0"), None);
        assert_eq!(numeric_id("99999999999"), None);
    }
}
