//! BLAST nucleotide databases, opened as BLAST 2.17's SeqDB opens them (see
//! docs/spec/seqdb_semantics.md). A -db string names volumes (format 4 or 5)
//! or alias files, which are resolved into SeqDB's OID order together with
//! the alias-file overrides of totals, titles and OID ranges.
//!
//! Volumes are memory-mapped, so a database far larger than memory opens
//! without reading it.
//!
//! Refused with an error: alias keys TILIST, TAXIDLIST, OIDLIST and
//! MIN_SEQ_LENGTH, and group alias files (index.alx). GILIST and SEQIDLIST
//! are accepted only through [`SeqDb::open_filtered`].

use memmap2::Mmap;
use std::{
    collections::{BTreeMap, HashMap},
    fs, io,
    ops::Deref,
    path::{Path, PathBuf},
};

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// `BLAST_SEQSRC_MINLENGTH`, used when no alias file sets a minimum length.
pub const SEQSRC_MINLENGTH: i32 = 10;

/// Memory-mapped file contents. Empty files cannot be mapped.
enum Bytes {
    Map(Mmap),
    Empty,
}

impl Deref for Bytes {
    type Target = [u8];
    fn deref(&self) -> &[u8] {
        match self {
            Bytes::Map(m) => m,
            Bytes::Empty => &[],
        }
    }
}

fn map(path: &Path) -> io::Result<Bytes> {
    let f = fs::File::open(path).map_err(|e| io::Error::new(e.kind(), format!("{}: {e}", path.display())))?;
    if f.metadata()?.len() == 0 {
        return Ok(Bytes::Empty);
    }
    // SAFETY: database files are read-only inputs. BLAST maps them under the
    // same assumption.
    Ok(Bytes::Map(unsafe { Mmap::map(&f)? }))
}

fn with_ext(base: &Path, ext: &str) -> PathBuf {
    let mut s = base.as_os_str().to_owned();
    s.push(ext);
    PathBuf::from(s)
}

/// Page advice for [`Volume::advise_nsq`].
#[derive(Clone, Copy, Debug)]
pub enum NsqAdvice {
    /// `MADV_WILLNEED`.
    WillNeed,
    /// Drop from the mapping (`MADV_DONTNEED`) and the page cache
    /// (`POSIX_FADV_DONTNEED`).
    DontNeed,
    /// `MADV_POPULATE_READ` on Linux 5.14+, otherwise read the bytes through
    /// the page cache.
    PopulateRead,
}

/// One volume: `<path>.nin`, `.nsq`, `.nhr`.
pub struct Volume {
    /// Base path without extension.
    pub path: PathBuf,
    pub version: u32,
    pub title: Vec<u8>,
    pub date: Vec<u8>,
    pub num_oids: u32,
    pub total_len: u64,
    pub max_len: u32,
    nin: Bytes,
    /// Positions in .nin of the header, sequence and ambiguity offset
    /// arrays, each num_oids + 1 big-endian words.
    hdr_at: usize,
    seq_at: usize,
    amb_at: usize,
    nsq: Bytes,
    nhr: Bytes,
}

struct Cursor<'a> {
    b: &'a [u8],
    at: usize,
}

impl Cursor<'_> {
    fn take(&mut self, n: usize) -> io::Result<&[u8]> {
        let s = self.b.get(self.at..self.at + n).ok_or_else(|| bad(".nin truncated"))?;
        self.at += n;
        Ok(s)
    }
    fn be32(&mut self) -> io::Result<u32> {
        Ok(u32::from_be_bytes(self.take(4)?.try_into().unwrap()))
    }
    fn le64(&mut self) -> io::Result<u64> {
        Ok(u64::from_le_bytes(self.take(8)?.try_into().unwrap()))
    }
    fn string(&mut self) -> io::Result<Vec<u8>> {
        let n = self.be32()? as usize;
        Ok(self.take(n)?.to_vec())
    }
}

impl Volume {
    pub fn open(path: &Path) -> io::Result<Self> {
        let nin = map(&with_ext(path, ".nin"))?;
        let mut c = Cursor { b: &nin, at: 0 };
        let version = c.be32()?;
        if version != 4 && version != 5 {
            return Err(bad(format!("{}: unsupported BLAST database version {version}", path.display())));
        }
        if c.be32()? != 0 {
            return Err(bad(format!("{}: not a nucleotide database", path.display())));
        }
        if version == 5 {
            c.be32()?; // volume number
        }
        let title = c.string()?;
        let lmdb = if version == 5 { Some(c.string()?) } else { None };
        let date = c.string()?;
        let num_oids = c.be32()?;
        let total_len = c.le64()?;
        let max_len = c.be32()?;
        let hdr_at = c.at;
        let n = num_oids as usize + 1;
        let (seq_at, amb_at) = (hdr_at + 4 * n, hdr_at + 8 * n);
        if nin.len() < amb_at + 4 * n {
            return Err(bad(format!("{}.nin truncated", path.display())));
        }
        if let Some(l) = lmdb {
            // SeqDB refuses a version 5 volume without its LMDB (.ndb) file
            let ndb = path.parent().unwrap_or(Path::new(".")).join(String::from_utf8_lossy(&l).as_ref());
            if !ndb.exists() {
                return Err(bad(format!("File {} not found", ndb.display())));
            }
        }
        let nsq = map(&with_ext(path, ".nsq"))?;
        let nhr = map(&with_ext(path, ".nhr"))?;
        Ok(Volume { path: path.to_path_buf(), version, title, date, num_oids, total_len, max_len, nin, hdr_at,
                    seq_at, amb_at, nsq, nhr })
    }

    #[inline]
    fn word(&self, at: usize, i: usize) -> usize {
        u32::from_be_bytes(self.nin[at + 4 * i..at + 4 * i + 4].try_into().unwrap()) as usize
    }

    pub fn seq_len(&self, i: usize) -> usize {
        let (a, b) = (self.word(self.seq_at, i), self.word(self.amb_at, i));
        (b - a - 1) * 4 + (self.nsq[b - 1] & 3) as usize
    }

    /// Upper bound on the length, at most 4 bases over, from the .nin offsets
    /// alone. For work planning only, never for the search.
    #[inline]
    pub fn span_len(&self, i: usize) -> usize {
        (self.word(self.amb_at, i) - self.word(self.seq_at, i)) * 4
    }

    /// The .nin and .nhr contents, as mapped.
    pub fn index_bytes(&self) -> (&[u8], &[u8]) {
        (&self.nin, &self.nhr)
    }

    pub fn nsq_len(&self) -> usize {
        self.nsq.len()
    }

    pub fn nsq_path(&self) -> PathBuf {
        with_ext(&self.path, ".nsq")
    }

    /// Byte range of local OID `i` in .nsq, including ambiguity data.
    pub fn nsq_range(&self, i: usize) -> std::ops::Range<usize> {
        self.word(self.seq_at, i)..self.word(self.seq_at, i + 1)
    }

    /// Best-effort page advice on .nsq bytes `r`. Errors are ignored.
    pub fn advise_nsq(&self, r: std::ops::Range<usize>, advice: NsqAdvice) {
        let Bytes::Map(m) = &self.nsq else { return };
        let r = r.start.min(m.len())..r.end.min(m.len());
        if r.is_empty() {
            return;
        }
        match advice {
            NsqAdvice::WillNeed => {
                let _ = m.advise_range(memmap2::Advice::WillNeed, r.start, r.len());
            }
            NsqAdvice::PopulateRead => {
                #[cfg(target_os = "linux")]
                if m.advise_range(memmap2::Advice::PopulateRead, r.start, r.len()).is_ok() {
                    return;
                }
                self.pread_nsq(r);
            }
            NsqAdvice::DontNeed => {
                // SAFETY: the mapping is read-only and shared, so dropped
                // pages are read from the file again on the next access.
                let _ = unsafe { m.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, r.start, r.len()) };
                #[cfg(target_os = "linux")]
                if let Ok(f) = fs::File::open(self.nsq_path()) {
                    use std::os::fd::AsRawFd;
                    // SAFETY: the descriptor is open and fadvise only advises.
                    unsafe {
                        libc::posix_fadvise(f.as_raw_fd(), r.start as libc::off_t, r.len() as libc::off_t,
                                            libc::POSIX_FADV_DONTNEED);
                    }
                }
            }
        }
    }

    /// Faults .nsq bytes `r` into the mapping with one load per 4 kB page.
    pub fn touch_nsq(&self, r: std::ops::Range<usize>) {
        let b: &[u8] = &self.nsq;
        let r = r.start.min(b.len())..r.end.min(b.len());
        let mut s = 0u8;
        let mut i = r.start;
        while i < r.end {
            s = s.wrapping_add(b[i]);
            i += 4096;
        }
        std::hint::black_box(s);
    }

    /// Best-effort read of .nsq bytes `r` into the page cache with large preads.
    pub fn pread_nsq(&self, r: std::ops::Range<usize>) {
        use std::os::unix::fs::FileExt;
        let Ok(f) = fs::File::open(self.nsq_path()) else { return };
        let mut buf = vec![0u8; (r.end - r.start).clamp(1, 1 << 20)];
        let mut at = r.start;
        while at < r.end {
            let n = (r.end - at).min(buf.len());
            match f.read_at(&mut buf[..n], at as u64) {
                Ok(0) | Err(_) => break,
                Ok(k) => at += k,
            }
        }
    }

    /// The 2-bit packed sequence. The low two bits of the final byte hold the
    /// number of bases in it.
    pub fn packed(&self, i: usize) -> &[u8] {
        &self.nsq[self.word(self.seq_at, i)..self.word(self.amb_at, i)]
    }

    /// Ambiguity runs as (position, length, ncbi4na code).
    pub fn ambiguities(&self, i: usize) -> Vec<(u32, u32, u8)> {
        decode_ambiguities(&self.nsq[self.word(self.amb_at, i)..self.word(self.seq_at, i + 1)])
    }

    /// The BER-encoded `Blast-def-line-set`.
    pub fn header(&self, i: usize) -> &[u8] {
        &self.nhr[self.word(self.hdr_at, i)..self.word(self.hdr_at, i + 1)]
    }
}

/// Decodes ambiguity runs like `s_SeqDBRebuildDNA_NA8`. The first big-endian
/// word is the count, and its top bit selects the long format with two words
/// per run.
pub fn decode_ambiguities(raw: &[u8]) -> Vec<(u32, u32, u8)> {
    let w: Vec<u32> = raw.chunks_exact(4).map(|c| u32::from_be_bytes(c.try_into().unwrap())).collect();
    let mut out = Vec::new();
    let Some(&first) = w.first() else { return out };
    let long = first & 0x8000_0000 != 0;
    let num = (first & 0x7FFF_FFFF) as usize;
    let mut i = 1;
    while i < num + 1 && i < w.len() {
        let code = ((w[i] >> 28) & 0xF) as u8;
        let (len, pos) = if long {
            (((w[i] >> 16) & 0xFFF) + 1, *w.get(i + 1).unwrap_or(&0))
        } else {
            (((w[i] >> 24) & 0xF) + 1, w[i] & 0xFF_FFFF)
        };
        out.push((pos, len, code));
        i += if long { 2 } else { 1 };
    }
    out
}

use crate::seq::alphabet::{NCBI4NA_IUPAC, NCBI4NA_TO_BLASTNA};

// ---------------------------------------------------------------- names

/// `SeqDB_SplitQuoted`. Names are separated by spaces, double quotes group
/// text with spaces, and tabs stay inside names.
pub fn split_names(s: &str) -> Vec<String> {
    let mut out = Vec::new();
    let mut cur = String::new();
    let mut quoted = false;
    for c in s.chars() {
        match c {
            '"' => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
                quoted = !quoted;
            }
            ' ' if !quoted => {
                if !cur.is_empty() {
                    out.push(std::mem::take(&mut cur));
                }
            }
            _ => cur.push(c),
        }
    }
    if !cur.is_empty() {
        out.push(cur);
    }
    // as SeqDB_ConvertOSPath
    out.into_iter().map(|n| n.replace('\\', "/")).collect()
}

/// Follows links as SeqDB does, falling back to the path as given.
fn normalize(p: &Path) -> PathBuf {
    fs::canonicalize(p).unwrap_or_else(|_| p.to_path_buf())
}

/// Normalises the directory part so two names for the same volume compare equal.
fn normalize_base(p: &Path) -> PathBuf {
    match (p.parent(), p.file_name()) {
        (Some(d), Some(f)) if !d.as_os_str().is_empty() => normalize(d).join(f),
        (_, Some(f)) => normalize(Path::new(".")).join(f),
        _ => p.to_path_buf(),
    }
}

/// The search path as BLAST prints it in errors (`CSeqDB::GenerateSearchPath`):
/// the working directory, $BLASTDB and .ncbirc's BLASTDB, unsplit and joined
/// by `:` even when empty.
pub fn search_path_text() -> String {
    format!("{}:{}:{}", normalize(Path::new(".")).display(), std::env::var("BLASTDB").unwrap_or_default(),
            ncbirc_blastdb().unwrap_or_default())
}

/// The database search path: the current directory, $BLASTDB, then BLASTDB
/// from .ncbirc (`CSeqDBAtlas::GenerateSearchPath`).
pub fn search_path() -> Vec<PathBuf> {
    let mut v = vec![normalize(Path::new("."))];
    let mut add = |s: &str| {
        for part in s.split(':').filter(|p| !p.is_empty()) {
            v.push(normalize(Path::new(part)));
        }
    };
    if let Ok(b) = std::env::var("BLASTDB") {
        add(&b);
    }
    if let Some(b) = ncbirc_blastdb() {
        add(&b);
    }
    v
}

/// The taxonomy name database (taxdb.bti and .btd), found on the search path
/// like `SeqDB_ResolveDbPath`. The database's own directory is not searched.
pub struct TaxDb {
    /// (taxid, offset into the data file)
    index: Vec<(i64, u32)>,
    data: Vec<u8>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TaxNames {
    pub sci: String,
    pub common: String,
    pub blast: String,
    pub kingdom: String,
}

impl TaxDb {
    /// `CTaxDBFileInfo`. `None` when missing or invalid.
    pub fn open() -> Option<TaxDb> {
        let bti = search_path().into_iter().map(|d| d.join("taxdb.bti")).find(|p| p.is_file())?;
        let btd = bti.with_extension("btd");
        let idx = std::fs::read(&bti).ok()?;
        let data = std::fs::read(&btd).ok()?;
        let be = |o: usize| u32::from_be_bytes(idx[o..o + 4].try_into().unwrap());
        if idx.len() < 24 + 8 || be(0) != 0x8739 {
            return None;
        }
        let count = be(4) as usize;
        if (idx.len() - 24) / 8 != count {
            return None;
        }
        let index = (0..count).map(|k| (be(24 + 8 * k) as i64, be(28 + 8 * k))).collect();
        Some(TaxDb { index, data })
    }

    /// `CSeqDBTaxInfo::GetTaxNames`, including its binary search.
    pub fn names(&self, taxid: i64) -> Option<TaxNames> {
        let n = self.index.len();
        if n == 0 {
            return None;
        }
        let (mut lo, mut hi) = (0usize, n - 1);
        if taxid < self.index[lo].0 || taxid > self.index[hi].0 {
            return None;
        }
        let mut new = (lo + hi) / 2;
        let mut old = new;
        loop {
            let cur = self.index[new].0;
            if taxid < cur {
                hi = new;
            } else if taxid > cur {
                lo = new;
            } else {
                break;
            }
            new = (lo + hi) / 2;
            if new == old {
                if taxid > cur {
                    new += 1;
                }
                break;
            }
            old = new;
        }
        if self.index[new].0 != taxid {
            return None;
        }
        let begin = self.index[new].1 as usize;
        let end = if new + 1 == n { self.data.len() } else { self.index[new + 1].1 as usize };
        if end < begin || end > self.data.len() {
            return None;
        }
        let rec = &self.data[begin..end];
        let mut parts = rec.splitn(4, |&c| c == b'\t');
        let (sci, com, blast, king) = (parts.next()?, parts.next()?, parts.next()?, parts.next()?);
        if king.is_empty() {
            return None;
        }
        let s = |b: &[u8]| String::from_utf8_lossy(b).into_owned();
        Some(TaxNames { sci: s(sci), common: s(com), blast: s(blast), kingdom: s(king) })
    }
}

/// BLASTDB from the `[BLAST]` section of the first .ncbirc found in the
/// current directory, $NCBI or the home directory.
fn ncbirc_blastdb() -> Option<String> {
    let mut dirs = vec![PathBuf::from(".")];
    if let Ok(n) = std::env::var("NCBI") {
        dirs.push(PathBuf::from(n));
    }
    if let Ok(h) = std::env::var("HOME") {
        dirs.push(PathBuf::from(h));
    }
    for d in dirs {
        let Ok(text) = fs::read_to_string(d.join(".ncbirc")) else { continue };
        let mut in_blast = false;
        for line in text.lines() {
            let l = line.trim();
            if l.starts_with('[') {
                in_blast = l.eq_ignore_ascii_case("[blast]");
            } else if in_blast {
                if let Some((k, v)) = l.split_once('=') {
                    if k.trim().eq_ignore_ascii_case("BLASTDB") {
                        return Some(v.trim().to_string());
                    }
                }
            }
        }
        return None;
    }
    None
}

/// The first search-path entry holding `name.nal` or `name.nin`. Absolute
/// names are only checked as given.
fn find_on_path(name: &str, roads: &[PathBuf]) -> Option<PathBuf> {
    let p = Path::new(name);
    let exists = |b: &Path| with_ext(b, ".nal").exists() || with_ext(b, ".nin").exists();
    if p.is_absolute() {
        return exists(p).then(|| p.to_path_buf());
    }
    roads.iter().map(|r| r.join(p)).find(|b| exists(b))
}

// ---------------------------------------------------------------- aliases

/// One alias file, or the synthetic top node for the -db string.
struct AliasNode {
    /// None for the top node.
    file: Option<PathBuf>,
    values: BTreeMap<String, String>,
    subs: Vec<AliasNode>,
    /// Direct volumes, deduplicated within the node.
    vols: Vec<PathBuf>,
}

/// `CSeqDBAliasNode::x_ReadValues`
fn read_alias(path: &Path) -> io::Result<BTreeMap<String, String>> {
    let text = fs::read(path)?;
    let mut values = BTreeMap::new();
    for line in text.split(|&b| b == b'\n' || b == b'\r') {
        let line = String::from_utf8_lossy(line);
        let l = line.trim_start_matches(' ');
        if l.is_empty() || l.starts_with('#') {
            continue;
        }
        let (k, v) = match l.find([' ', '\t']) {
            Some(i) => (&l[..i], &l[i..]),
            None => (l, ""),
        };
        let v = v.trim_matches([' ', '\t']).replace('\t', " ");
        values.insert(k.to_string(), v);
    }
    Ok(values)
}

const LIST_FILTERS: &[&str] = &["GILIST", "TILIST", "SEQIDLIST", "TAXIDLIST", "OIDLIST"];

struct Resolver {
    roads: Vec<PathBuf>,
    cwd: PathBuf,
    /// Accept GILIST and SEQIDLIST keys, to be applied later by
    /// [`SeqDb::apply_filters`].
    allow_lists: bool,
}

impl Resolver {
    fn alias(&self, base: &Path, ancestors: &mut Vec<PathBuf>) -> io::Result<AliasNode> {
        let key = normalize_base(base);
        if ancestors.contains(&key) {
            return Err(bad(format!("Alias files are mutually recursive ({})", base.display())));
        }
        let values = read_alias(&with_ext(base, ".nal"))?;
        for k in LIST_FILTERS.iter().chain(&["MIN_SEQ_LENGTH"]) {
            if self.allow_lists && matches!(*k, "GILIST" | "SEQIDLIST") {
                continue;
            }
            if values.contains_key(*k) {
                return Err(bad(format!(
                    "{}.nal: {k} is not supported by blast-rs (sequence lists filter the database)",
                    base.display()
                )));
            }
        }
        let list = values.get("DBLIST").map(String::as_str).unwrap_or("");
        let names = split_names(list);
        if names.is_empty() {
            return Err(bad(format!("No database names were found in alias file [{}.nal].", base.display())));
        }
        ancestors.push(key);
        let dir = base.parent().map(Path::to_path_buf).unwrap_or_default();
        let own = base.file_name().unwrap().to_owned();
        let mut node = AliasNode { file: Some(with_ext(&normalize_base(base), ".nal")), values, subs: Vec::new(), vols: Vec::new() };
        for x in names {
            let xp = Path::new(&x);
            let has_dir = xp.parent().is_some_and(|d| !d.as_os_str().is_empty());
            // SeqDB's lookup order. An alias naming itself means the volume beside it.
            if !has_dir && xp.file_name() == Some(own.as_os_str()) {
                push_vol(&mut node.vols, dir.join(xp));
                continue;
            }
            // an alias beside this one, or at an absolute path
            let q = if xp.is_absolute() { xp.to_path_buf() } else { dir.join(xp) };
            if with_ext(&q, ".nal").exists() {
                node.subs.push(self.alias(&q, ancestors)?);
                continue;
            }
            // a volume of that base name in the working directory
            let local = self.cwd.join(xp.file_name().unwrap_or_default());
            if with_ext(&local, ".nin").exists() {
                push_vol(&mut node.vols, local);
                continue;
            }
            // a volume beside this alias
            if with_ext(&q, ".nin").exists() {
                push_vol(&mut node.vols, q);
                continue;
            }
            // anywhere on the search path
            if let Some(b) = find_on_path(&x, &self.roads) {
                if with_ext(&b, ".nal").exists() {
                    node.subs.push(self.alias(&b, ancestors)?);
                } else {
                    push_vol(&mut node.vols, b);
                }
                continue;
            }
            ancestors.pop();
            return Err(bad(format!(
                "Could not find volume or alias file ({x}) referenced in alias file ({}).",
                with_ext(base, ".nal").display()
            )));
        }
        ancestors.pop();
        Ok(node)
    }
}

fn push_vol(vols: &mut Vec<PathBuf>, p: PathBuf) {
    let p = normalize_base(&p);
    if !vols.contains(&p) {
        vols.push(p);
    }
}

// ---------------------------------------------------------------- database

pub struct SeqDb {
    /// The -db string, trimmed. Printed in outfmt 7's `# Database:` line.
    pub name: String,
    /// Volumes in OID order.
    pub volumes: Vec<Volume>,
    /// Global OID of each volume's first sequence, plus the total.
    oid_start: Vec<usize>,
    /// Half-open OID ranges when an alias sets FIRST_OID/LAST_OID.
    pub oid_ranges: Option<Vec<(usize, usize)>>,
    top: AliasNode,
    filter: Option<FilterState>,
    pub masks: Option<crate::db::mask::DbMasks>,
    /// Built once, after filters are applied.
    oids: std::sync::OnceLock<Vec<usize>>,
    /// Keyed by (oid, with hard masks). See `Target::runs_shared`.
    pub(crate) run_cache: RunCache,
}

/// Subjects' ambiguity and hard-mask runs, built on first use. Its size is
/// that of the ambiguity tables, never of the sequences.
pub(crate) type RunCache = std::sync::RwLock<std::collections::HashMap<(u32, bool), std::sync::Arc<[(u32, u32, u8)]>>>;

/// Which definition lines an id list keeps.
struct FilterState {
    /// Per OID, true if at least one defline is left.
    included: Vec<bool>,
    /// Keep masks for OIDs with some deflines dropped.
    partial: HashMap<usize, Vec<bool>>,
    total_length: i64,
    num_seqs: i32,
    max_len: i32,
    min_len: i32,
}

pub use crate::db::filter::{DeflineFilter, IdFilter, IdListKind};

/// Totals the search reads from its sequence source (seqsrc_seqdb.cpp),
/// plus the two used for statistics (`BLAST_GapAlignSetUp`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Totals {
    pub total_length: i64,
    pub total_length_stats: i64,
    pub num_seqs: i32,
    pub num_seqs_stats: i32,
    pub max_len: i32,
    pub min_len: i32,
    pub avg_len: i32,
    /// STATS_TOTLEN if positive, else the total length.
    pub used_total_length: i64,
    /// STATS_NSEQ if positive, else the number of sequences.
    pub used_num_seqs: i32,
}


impl SeqDb {
    /// The OIDs a search visits, in order. Built on first use, so apply
    /// filters before calling it.
    pub fn searched_oids(&self) -> &[usize] {
        self.oids.get_or_init(|| (0..self.num_oids()).filter(|&o| self.included(o)).collect())
    }

    /// Opens a -db string using BLAST's search path. Alias files with
    /// sequence lists are refused (see [`SeqDb::open_filtered`]).
    pub fn open(db: &str) -> io::Result<Self> {
        Self::open_with(db, false)
    }

    /// Like [`SeqDb::open`] but accepts GILIST and SEQIDLIST in alias files.
    /// The caller then applies them with [`SeqDb::apply_filters`].
    pub fn open_filtered(db: &str) -> io::Result<Self> {
        Self::open_with(db, true)
    }

    fn open_with(db: &str, allow_lists: bool) -> io::Result<Self> {
        let name = db.trim_matches(' ').to_string();
        let names = split_names(&name);
        if names.is_empty() {
            return Err(bad("No database names given"));
        }
        let r = Resolver { roads: search_path(), cwd: normalize(Path::new(".")), allow_lists };
        let mut top = AliasNode { file: None, values: BTreeMap::new(), subs: Vec::new(), vols: Vec::new() };
        for x in &names {
            let Some(base) = find_on_path(x, &r.roads) else {
                return Err(bad(format!("No alias or index file found for nucleotide database [{x}] in search path [{}]. \
                                        Please verify the spelling of the BLAST database and its molecule type.",
                                       search_path_text())));
            };
            if with_ext(&base, ".nal").exists() {
                top.subs.push(r.alias(&base, &mut Vec::new())?);
                continue;
            }
            // a top-level name with a directory skips the working-directory
            // lookup, as SeqDB's "skip local" does
            let local = r.cwd.join(Path::new(x).file_name().unwrap_or_default());
            if !x.contains('/') && with_ext(&local, ".nin").exists() {
                push_vol(&mut top.vols, local);
            } else {
                push_vol(&mut top.vols, base);
            }
        }
        // each leaf volume once, sorted by base name, then full path
        let mut all = Vec::new();
        collect_vols(&top, &mut all);
        all.sort_by(|a, b| (volume_sort_name(a), a).cmp(&(volume_sort_name(b), b)));
        all.dedup();
        let volumes = all.iter().map(|p| Volume::open(p)).collect::<io::Result<Vec<_>>>()?;
        if volumes.iter().any(|v| v.version == 4) && volumes.iter().any(|v| v.version == 5) {
            return Err(bad("DB list contains both Version 4 and Version 5 dbs"));
        }
        let mut oid_start = vec![0usize];
        for v in &volumes {
            oid_start.push(oid_start.last().unwrap() + v.num_oids as usize);
        }
        let mut db = SeqDb { name, volumes, oid_start, oid_ranges: None, top, filter: None, masks: None,
                             oids: std::sync::OnceLock::new(), run_cache: Default::default() };
        if has_key(&db.top, &["FIRST_OID", "LAST_OID"]) {
            let ranges = db.node_ranges(&db.top);
            db.oid_ranges = Some(ranges);
        }
        Ok(db)
    }

    /// Number of OIDs in all volumes, ignoring alias ranges.
    pub fn num_oids(&self) -> usize {
        *self.oid_start.last().unwrap()
    }

    /// (volume index, local OID) for global OID `oid`.
    pub fn locate_index(&self, oid: usize) -> (usize, usize) {
        let v = self.oid_start.partition_point(|&s| s <= oid) - 1;
        (v, oid - self.oid_start[v])
    }

    /// (volume, local OID) for global OID `oid`.
    pub fn locate(&self, oid: usize) -> (&Volume, usize) {
        let v = self.oid_start.partition_point(|&s| s <= oid) - 1;
        (&self.volumes[v], oid - self.oid_start[v])
    }

    /// Whether `oid` passes the alias OID ranges and any id list.
    pub fn included(&self, oid: usize) -> bool {
        let in_range = match &self.oid_ranges {
            None => oid < self.num_oids(),
            Some(r) => r.iter().any(|&(a, b)| oid >= a && oid < b),
        };
        in_range && self.filter.as_ref().is_none_or(|f| f.included[oid])
    }

    /// For each alias node with GILIST or SEQIDLIST, the OID ranges below
    /// it, the list kind and the list file resolved from the alias's directory.
    fn alias_lists(&self) -> Vec<(Vec<(usize, usize)>, IdListKind, PathBuf)> {
        fn walk(db: &SeqDb, n: &AliasNode, out: &mut Vec<(Vec<(usize, usize)>, IdListKind, PathBuf)>) {
            for (key, kind) in [("GILIST", IdListKind::Gi), ("SEQIDLIST", IdListKind::Seqid)] {
                if let Some(v) = n.values.get(key) {
                    let p = PathBuf::from(v.trim());
                    let p = match (&n.file, p.is_absolute()) {
                        (Some(f), false) => f.parent().map(|d| d.join(&p)).unwrap_or(p),
                        _ => p,
                    };
                    out.push((db.node_ranges(n), kind, p));
                }
            }
            for c in &n.subs {
                walk(db, c, out);
            }
        }
        let mut out = Vec::new();
        walk(self, &self.top, &mut out);
        out
    }

    /// Applies the alias files' id lists, each to the sequences below its
    /// alias, and the command-line `user` lists. A definition line stays when
    /// every applicable list keeps it, and a sequence is searched while it
    /// has one left. Totals are then recomputed over the remaining sequences
    /// (`CSeqDBImpl::x_ScanTotals`).
    ///
    /// With `warts`, totals use BLAST's approximate lengths
    /// (`GetSeqLengthApprox`), which shift the statistics, and v5 seqidlists
    /// drop `gi|` entries. By default lengths are exact and gi entries match gis.
    pub fn apply_filters(&mut self, user: &[&dyn DeflineFilter], warts: bool) -> Result<(), String> {
        self.oids = std::sync::OnceLock::new();
        let mut alias: Vec<(Vec<(usize, usize)>, IdFilter)> = Vec::new();
        for (ranges, kind, path) in self.alias_lists() {
            let f = IdFilter::read(&path.to_string_lossy(), kind, false, warts)?;
            if !f.is_empty() {
                alias.push((ranges, f));
            }
        }
        let mut scoped: Vec<(Option<&[(usize, usize)]>, &dyn DeflineFilter)> =
            alias.iter().map(|(r, f)| (Some(&r[..]), f as &dyn DeflineFilter)).collect();
        scoped.extend(user.iter().filter(|f| !f.is_empty()).map(|f| (None, *f)));
        if scoped.is_empty() {
            return Ok(());
        }
        let n = self.num_oids();
        let mut st = FilterState { included: vec![false; n], partial: HashMap::new(), total_length: 0, num_seqs: 0,
                                   max_len: 0, min_len: i32::MAX };
        for oid in 0..n {
            if !self.included(oid) {
                continue;
            }
            let applies: Vec<&dyn DeflineFilter> = scoped
                .iter()
                .filter(|(r, _)| r.is_none_or(|r| r.iter().any(|&(a, b)| oid >= a && oid < b)))
                .map(|(_, f)| *f)
                .collect();
            if applies.is_empty() {
                // no list covers this sequence, so keep it whole
                st.included[oid] = true;
            } else {
                let dls = self.deflines(oid)?;
                let keep: Vec<bool> = dls.iter().map(|d| applies.iter().all(|f| f.keeps(d))).collect();
                if !keep.iter().any(|&k| k) {
                    continue;
                }
                st.included[oid] = true;
                if keep.iter().any(|&k| !k) {
                    st.partial.insert(oid, keep);
                }
            }
            let len = if warts {
                let (v, i) = self.locate(oid);
                ((v.packed(i).len() - 1) * 4 + (i & 3)) as i32
            } else {
                self.seq_len(oid) as i32
            };
            st.total_length += len as i64;
            st.max_len = st.max_len.max(len);
            st.min_len = st.min_len.min(len);
            st.num_seqs += 1;
        }
        self.filter = Some(st);
        Ok(())
    }

    pub fn seq_len(&self, oid: usize) -> usize {
        let (v, i) = self.locate(oid);
        v.seq_len(i)
    }

    /// [`Volume::span_len`] for a global OID. For planning only.
    pub fn span_len(&self, oid: usize) -> usize {
        let (v, i) = self.locate(oid);
        v.span_len(i)
    }

    /// The sequence in IUPAC letters with ambiguity codes, as blastdbcmd's `%s`.
    pub fn iupac(&self, oid: usize) -> Vec<u8> {
        let (v, i) = self.locate(oid);
        let n = v.seq_len(i);
        let p = v.packed(i);
        let mut s: Vec<u8> = (0..n).map(|k| b"ACGT"[((p[k / 4] >> (6 - 2 * (k % 4))) & 3) as usize]).collect();
        for (pos, len, code) in v.ambiguities(i) {
            let (a, b) = ((pos as usize).min(n), (pos as usize + len as usize).min(n));
            s[a..b].fill(NCBI4NA_IUPAC[code as usize]);
        }
        s
    }

    /// Positions `from..to` of [`Self::iupac`], clamped to the sequence,
    /// decoding only the bytes and ambiguity runs that cover them.
    pub fn iupac_window(&self, oid: usize, from: usize, to: usize) -> Vec<u8> {
        let (v, i) = self.locate(oid);
        let n = v.seq_len(i);
        let (from, to) = (from.min(n), to.min(n).max(from.min(n)));
        let p = v.packed(i);
        let mut s: Vec<u8> = (from..to).map(|k| b"ACGT"[((p[k / 4] >> (6 - 2 * (k % 4))) & 3) as usize]).collect();
        for (pos, len, code) in v.ambiguities(i) {
            let (a, b) = ((pos as usize).max(from), (pos as usize + len as usize).min(to));
            if a < b {
                s[a - from..b - from].fill(NCBI4NA_IUPAC[code as usize]);
            }
        }
        s
    }

    /// The sequence in blastna with true ambiguity codes, between two
    /// sentinels (15). This is what the traceback reads (`sequence_start`).
    pub fn blastna(&self, oid: usize) -> Vec<u8> {
        let (v, i) = self.locate(oid);
        let n = v.seq_len(i);
        let p = v.packed(i);
        let mut s = Vec::with_capacity(n + 2);
        s.push(15);
        s.extend((0..n).map(|k| (p[k / 4] >> (6 - 2 * (k % 4))) & 3));
        s.push(15);
        for (pos, len, code) in v.ambiguities(i) {
            let (a, b) = ((pos as usize).min(n), (pos as usize + len as usize).min(n));
            s[a + 1..b + 1].fill(NCBI4NA_TO_BLASTNA[code as usize]);
        }
        s
    }

    /// [`Self::blastna`] for positions `from..to` only, clamped to the
    /// sequence. Position k is `window[k - from + 1]`.
    pub fn blastna_window(&self, oid: usize, from: usize, to: usize) -> Vec<u8> {
        let (v, i) = self.locate(oid);
        let n = v.seq_len(i);
        let (from, to) = (from.min(n), to.min(n).max(from.min(n)));
        let p = v.packed(i);
        let mut s = Vec::with_capacity(to - from + 2);
        s.push(15);
        s.extend((from..to).map(|k| (p[k / 4] >> (6 - 2 * (k % 4))) & 3));
        s.push(15);
        for (pos, len, code) in v.ambiguities(i) {
            let (a, b) = ((pos as usize).max(from), (pos as usize + len as usize).min(to));
            if a < b {
                s[a - from + 1..b - from + 1].fill(NCBI4NA_TO_BLASTNA[code as usize]);
            }
        }
        s
    }

    pub fn header(&self, oid: usize) -> &[u8] {
        let (v, i) = self.locate(oid);
        v.header(i)
    }

    /// The definition lines of `oid` that the id lists keep, with
    /// `gnl|BL_ORD_ID|n` rewritten to the global OID as SeqDB does.
    pub fn deflines(&self, oid: usize) -> Result<Vec<crate::db::defline::Defline>, String> {
        use crate::db::defline::{ObjectId, SeqId};
        let mut set = crate::db::defline::decode(self.header(oid))?;
        if let Some(keep) = self.filter.as_ref().and_then(|f| f.partial.get(&oid)) {
            let mut k = keep.iter();
            set.retain(|_| *k.next().unwrap_or(&true));
        }
        for d in &mut set {
            for id in &mut d.seqids {
                if let SeqId::General { db, tag } = id {
                    if db == "BL_ORD_ID" {
                        *tag = ObjectId::Id(oid as i64);
                    }
                }
            }
        }
        Ok(set)
    }

    /// `CSeqDB::GetTitle`.
    pub fn title(&self) -> Vec<u8> {
        let mut parts = Vec::new();
        self.walk_titles(&self.top, &mut parts);
        let mut t = parts.into_iter().filter(|p| !p.is_empty()).collect::<Vec<_>>().join(&b"; "[..]);
        if let Some(z) = t.iter().position(|&b| b == 0) {
            t.truncate(z);
        }
        t
    }

    /// `CSeqDB::GetNumSeqs`.
    pub fn num_seqs(&self) -> i64 {
        self.walk_sum(&self.top, "NSEQ", &|v| v.num_oids as i64)
    }

    /// `CSeqDB::GetTotalLength`.
    pub fn total_length(&self) -> i64 {
        self.walk_sum(&self.top, "LENGTH", &|v| v.total_len as i64)
    }

    /// The "Volumes" list of `blastdbcmd -info` (non-recursive
    /// `FindVolumePaths`). For display only; the search uses [`SeqDb::volumes`].
    pub fn info_volumes(&self) -> Vec<PathBuf> {
        let mut v: Vec<PathBuf> = self.top.vols.clone();
        for n in &self.top.subs {
            v.extend(n.vols.iter().cloned());
            v.extend(n.subs.iter().filter_map(|s| s.file.clone()));
        }
        v.sort_by(|a, b| (volume_sort_name(a), a).cmp(&(volume_sort_name(b), b)));
        v.dedup();
        v
    }

    /// `CSeqDB::GetMaxLength`.
    pub fn max_len(&self) -> u32 {
        self.volumes.iter().map(|v| v.max_len).max().unwrap_or(0)
    }

    pub fn totals(&self) -> Totals {
        if let Some(f) = &self.filter {
            // totals over the sequences an id list left
            let (total_length, num_seqs) = (f.total_length, f.num_seqs);
            return Totals {
                total_length,
                total_length_stats: 0,
                num_seqs,
                num_seqs_stats: 0,
                max_len: f.max_len,
                min_len: if f.num_seqs > 0 { f.min_len } else { SEQSRC_MINLENGTH },
                avg_len: (total_length / (num_seqs.max(1) as i64)) as i32,
                used_total_length: total_length,
                used_num_seqs: num_seqs,
            };
        }
        let total_length = self.total_length();
        let num_seqs = self.num_seqs() as i32;
        let total_length_stats = self.walk_sum(&self.top, "STATS_TOTLEN", &|_| 0);
        let num_seqs_stats = self.walk_sum(&self.top, "STATS_NSEQ", &|_| 0) as i32;
        let used_total_length = if total_length_stats > 0 { total_length_stats } else { total_length };
        let used_num_seqs = if num_seqs_stats > 0 { num_seqs_stats } else { num_seqs };
        Totals {
            total_length,
            total_length_stats,
            num_seqs,
            num_seqs_stats,
            max_len: self.max_len() as i32,
            min_len: SEQSRC_MINLENGTH,
            avg_len: (total_length / (num_seqs.max(1) as i64)) as i32,
            used_total_length,
            used_num_seqs,
        }
    }

    /// `CSeqDBAliasNode::WalkNodes` for a summed key. A node that sets the
    /// key overrides everything below it.
    fn walk_sum(&self, node: &AliasNode, key: &str, vol: &dyn Fn(&Volume) -> i64) -> i64 {
        if let Some(v) = node.values.get(key) {
            return v.trim().parse::<i64>().unwrap_or(0);
        }
        let mut s: i64 = node.subs.iter().map(|n| self.walk_sum(n, key, vol)).sum();
        for p in &node.vols {
            s += self.volumes.iter().find(|v| &v.path == p).map(vol).unwrap_or(0);
        }
        s
    }

    fn walk_titles(&self, node: &AliasNode, out: &mut Vec<Vec<u8>>) {
        if let Some(t) = node.values.get("TITLE") {
            out.push(t.as_bytes().to_vec());
            return;
        }
        for n in &node.subs {
            self.walk_titles(n, out);
        }
        for p in &node.vols {
            if let Some(v) = self.volumes.iter().find(|v| &v.path == p) {
                out.push(v.title.clone());
            }
        }
    }

    /// The OIDs below a node, restricted by its FIRST_OID/LAST_OID, which
    /// are 1-based and inclusive.
    fn node_ranges(&self, node: &AliasNode) -> Vec<(usize, usize)> {
        let mut r: Vec<(usize, usize)> = node.subs.iter().flat_map(|n| self.node_ranges(n)).collect();
        for p in &node.vols {
            if let Some(k) = self.volumes.iter().position(|v| &v.path == p) {
                r.push((self.oid_start[k], self.oid_start[k + 1]));
            }
        }
        let first = node.values.get("FIRST_OID").and_then(|v| v.trim().parse::<usize>().ok());
        let last = node.values.get("LAST_OID").and_then(|v| v.trim().parse::<usize>().ok());
        if first.is_some() || last.is_some() {
            let lo = first.map_or(0, |f| f.saturating_sub(1));
            let hi = last.unwrap_or(usize::MAX);
            r = r.into_iter().map(|(a, b)| (a.max(lo), b.min(hi))).filter(|(a, b)| a < b).collect();
        }
        r.sort();
        let mut merged: Vec<(usize, usize)> = Vec::new();
        for (a, b) in r {
            match merged.last_mut() {
                Some(m) if a <= m.1 => m.1 = m.1.max(b),
                _ => merged.push((a, b)),
            }
        }
        merged
    }
}

/// First sort key of `SeqDB_CompareVolume`, the file name without directory
/// or database extension.
fn volume_sort_name(p: &Path) -> String {
    let f = p.file_name().map(|f| f.to_string_lossy().into_owned()).unwrap_or_default();
    for ext in [".nal", ".nin", ".ndb", ".pal", ".pin", ".pdb"] {
        if let Some(b) = f.strip_suffix(ext) {
            return b.to_string();
        }
    }
    f
}

fn collect_vols(node: &AliasNode, out: &mut Vec<PathBuf>) {
    out.extend(node.vols.iter().cloned());
    for n in &node.subs {
        collect_vols(n, out);
    }
}

fn has_key(node: &AliasNode, keys: &[&str]) -> bool {
    keys.iter().any(|k| node.values.contains_key(*k)) || node.subs.iter().any(|n| has_key(n, keys))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn names() {
        assert_eq!(split_names("a  b"), vec!["a", "b"]);
        assert_eq!(split_names("\"x y\" z"), vec!["x y", "z"]);
        assert_eq!(split_names("a\"b c\""), vec!["a", "b c"]);
        assert_eq!(split_names("a\tb"), vec!["a\tb"]);
        assert_eq!(split_names("d\\v"), vec!["d/v"]);
    }
}

// ---------------------------------------------------------------- chunks

/// Subjects longer than this are searched in chunks.
pub const MAX_DBSEQ_LEN: i32 = 5_000_000;
pub const DBSEQ_CHUNK_OVERLAP: i32 = 100;

/// One chunk of a subject, as the preliminary search scans it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chunk {
    /// BLAST's `subject->chunk`. Wholly masked chunks are skipped but
    /// still counted.
    pub index: i32,
    pub offset: i32,
    pub length: i32,
    /// Scan ranges in chunk coordinates.
    pub ranges: Vec<(i32, i32)>,
}

/// A subject's chunks as `s_GetNextSubjectChunk` (blast_engine.c) produces
/// them for a nucleotide search. `soft` holds the soft-masking scan ranges,
/// empty when unmasked.
pub fn chunks(len: i32, soft: &[(i32, i32)]) -> Vec<Chunk> {
    let masked = !soft.is_empty();
    let full = [(0, len)];
    let soft_ranges: &[(i32, i32)] = if masked { soft } else { &full };
    let mut out = Vec::new();
    let (mut next, mut index, mut sm) = (0i32, -1i32, 0usize);
    while next < len {
        let residual = next % 4;
        let offset = next - residual;
        let length;
        if offset + MAX_DBSEQ_LEN < len {
            length = MAX_DBSEQ_LEN;
            next = offset + MAX_DBSEQ_LEN - DBSEQ_CHUNK_OVERLAP;
        } else {
            length = len - offset;
            next = len;
        }
        index += 1;
        if offset == 0 && residual == 0 && next == len {
            out.push(Chunk { index, offset, length, ranges: soft_ranges.to_vec() });
            continue;
        }
        if !masked {
            out.push(Chunk { index, offset, length, ranges: vec![(residual, length)] });
            continue;
        }
        // ranges overlapping the chunk, continuing from where the previous
        // chunk stopped
        let end = offset + length;
        let mut i = sm;
        while soft[i].1 < offset {
            i += 1;
        }
        let start = i;
        while i < soft.len() && soft[i].0 < end {
            i += 1;
        }
        sm = i.saturating_sub(1);
        if i == start {
            continue; // wholly masked, skipped but its index is used
        }
        let mut ranges: Vec<(i32, i32)> = soft[start..i].iter().map(|&(l, r)| (l - offset, r - offset)).collect();
        if ranges[0].0 < 0 {
            ranges[0].0 = 0;
        }
        let last = ranges.len() - 1;
        if ranges[last].1 > length {
            ranges[last].1 = length;
        }
        out.push(Chunk { index, offset, length, ranges });
    }
    out
}

#[cfg(test)]
mod chunk_tests {
    use super::*;

    #[test]
    fn plain() {
        assert_eq!(chunks(4_641_652, &[]), vec![Chunk { index: 0, offset: 0, length: 4_641_652, ranges: vec![(0, 4_641_652)] }]);
        let c = chunks(6_264_404, &[]);
        assert_eq!(c[1], Chunk { index: 1, offset: 4_999_900, length: 1_264_504, ranges: vec![(0, 1_264_504)] });
        assert_eq!(chunks(5_000_000, &[]).len(), 1);
        assert_eq!(chunks(5_000_001, &[])[1].length, 101);
        assert!(chunks(0, &[]).is_empty());
    }
}
