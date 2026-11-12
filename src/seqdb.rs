//! BLAST nucleotide databases as BLAST 2.17's SeqDB opens them for a search
//! (M1 of docs/blastn_plan.md; the rules are in docs/seqdb_semantics.md):
//! a `-db` string of one or more names, each a volume (`.nin` / `.nsq` /
//! `.nhr`, format 4 or 5) or an alias file (`.nal`) listing others; the
//! volumes in SeqDB's OID order; the alias-file overrides of the totals
//! (`NSEQ`, `LENGTH`, `STATS_NSEQ`, `STATS_TOTLEN`, `TITLE`) and OID ranges
//! (`FIRST_OID` / `LAST_OID`); and the totals BLAST's search reads.
//!
//! Volumes are memory-mapped, so a database far larger than memory opens
//! without reading it.
//!
//! Not supported (refused with an error): the alias keys that filter
//! sequences by list (`GILIST`, `TILIST`, `SEQIDLIST`, `TAXIDLIST`,
//! `OIDLIST`), `MIN_SEQ_LENGTH`, and group alias files (`index.alx`).

use memmap2::Mmap;
use std::{
    collections::{BTreeMap, HashMap, HashSet},
    fs, io,
    ops::Deref,
    path::{Path, PathBuf},
};

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

/// `BLAST_SEQSRC_MINLENGTH`: the minimum subject length the search uses
/// when no alias file sets one.
pub const SEQSRC_MINLENGTH: i32 = 10;

/// File contents, memory-mapped (an empty file is not mappable).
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
    // SAFETY: the database files are read-only inputs; BLAST makes the same
    // assumption (it maps them too)
    Ok(Bytes::Map(unsafe { Mmap::map(&f)? }))
}

fn with_ext(base: &Path, ext: &str) -> PathBuf {
    let mut s = base.as_os_str().to_owned();
    s.push(ext);
    PathBuf::from(s)
}

/// One volume: `<path>.nin`, `.nsq`, `.nhr`.
pub struct Volume {
    /// base path (no extension), as resolved
    pub path: PathBuf,
    pub version: u32,
    pub title: Vec<u8>,
    pub date: Vec<u8>,
    pub num_oids: u32,
    pub total_len: u64,
    pub max_len: u32,
    nin: Bytes,
    /// byte offsets in `.nin` of the header, sequence and ambiguity offset
    /// arrays (num_oids + 1 big-endian words each)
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
            // version 5 needs its LMDB (.ndb) to open, as SeqDB does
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

    /// Length in bases of local OID `i`.
    pub fn seq_len(&self, i: usize) -> usize {
        let (a, b) = (self.word(self.seq_at, i), self.word(self.amb_at, i));
        (b - a - 1) * 4 + (self.nsq[b - 1] & 3) as usize
    }

    /// The 2-bit packed sequence through its final byte (whose low two bits
    /// hold the number of bases in it).
    pub fn packed(&self, i: usize) -> &[u8] {
        &self.nsq[self.word(self.seq_at, i)..self.word(self.amb_at, i)]
    }

    /// The ambiguity runs: (position, length, ncbi4na code).
    pub fn ambiguities(&self, i: usize) -> Vec<(u32, u32, u8)> {
        decode_ambiguities(&self.nsq[self.word(self.amb_at, i)..self.word(self.seq_at, i + 1)])
    }

    /// The header record (`Blast-def-line-set`, BER).
    pub fn header(&self, i: usize) -> &[u8] {
        &self.nhr[self.word(self.hdr_at, i)..self.word(self.hdr_at, i + 1)]
    }
}

/// Ambiguity runs as SeqDB decodes them (`s_SeqDBRebuildDNA_NA8`):
/// big-endian words, the first a count whose top bit marks the long format
/// (two words per run).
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

/// ncbi4na code to IUPAC letter
const NCBI4NA_IUPAC: &[u8; 16] = b"-ACMGRSVTWYHKDBN";

// ---------------------------------------------------------------- names

/// `SeqDB_SplitQuoted`: names separated by spaces; `"..."` groups text with
/// spaces (an opening quote also ends the current name); tabs stay inside
/// names; empty names are dropped.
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
    // SeqDB_ConvertOSPath: both separators become the OS one
    out.into_iter().map(|n| n.replace('\\', "/")).collect()
}

/// A directory as SeqDB normalises it (links followed), or as given.
fn normalize(p: &Path) -> PathBuf {
    fs::canonicalize(p).unwrap_or_else(|_| p.to_path_buf())
}

/// A base path with its directory normalised, so that two names for the
/// same volume compare equal.
fn normalize_base(p: &Path) -> PathBuf {
    match (p.parent(), p.file_name()) {
        (Some(d), Some(f)) if !d.as_os_str().is_empty() => normalize(d).join(f),
        (_, Some(f)) => normalize(Path::new(".")).join(f),
        _ => p.to_path_buf(),
    }
}

/// The BLAST database search path: cwd, `$BLASTDB`, then `.ncbirc`'s
/// `[BLAST] BLASTDB` (`CSeqDBAtlas::GenerateSearchPath`), each split on
/// `:` with empty parts dropped.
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

/// The taxonomy name database (`taxdb.bti` / `.btd`), found on the search
/// path (`SeqDB_ResolveDbPath`; the database's own directory is not
/// searched).
pub struct TaxDb {
    /// (taxid, offset into the data file)
    index: Vec<(i64, u32)>,
    data: Vec<u8>,
}

/// One taxid's names: scientific, common, BLAST name, super kingdom.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TaxNames {
    pub sci: String,
    pub common: String,
    pub blast: String,
    pub kingdom: String,
}

impl TaxDb {
    /// `CTaxDBFileInfo`: `None` when missing or invalid.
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

    /// `CSeqDBTaxInfo::GetTaxNames` (its search; a record ends where the
    /// next begins, the last at the data file's end).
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

/// `BLASTDB` from the `[BLAST]` section of `.ncbirc` (current directory,
/// then `$NCBI`, then the home directory).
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

/// The first search-path entry holding `name.nal` or `name.nin` (absolute
/// names: themselves only).
fn find_on_path(name: &str, roads: &[PathBuf]) -> Option<PathBuf> {
    let p = Path::new(name);
    let exists = |b: &Path| with_ext(b, ".nal").exists() || with_ext(b, ".nin").exists();
    if p.is_absolute() {
        return exists(p).then(|| p.to_path_buf());
    }
    roads.iter().map(|r| r.join(p)).find(|b| exists(b))
}

// ---------------------------------------------------------------- aliases

/// One alias file (or the synthetic top node for the `-db` string).
struct AliasNode {
    /// the `.nal` file (the top node: none)
    file: Option<PathBuf>,
    values: BTreeMap<String, String>,
    subs: Vec<AliasNode>,
    /// direct volumes, deduplicated within the node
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
    /// `GILIST` / `SEQIDLIST` keys accepted (the search applies them,
    /// [`SeqDb::apply_filters`]); otherwise refused like the other lists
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
            // (0) the alias names itself: the volume beside it
            if !has_dir && xp.file_name() == Some(own.as_os_str()) {
                push_vol(&mut node.vols, dir.join(xp));
                continue;
            }
            // (1) an alias beside this one (or at an absolute path)
            let q = if xp.is_absolute() { xp.to_path_buf() } else { dir.join(xp) };
            if with_ext(&q, ".nal").exists() {
                node.subs.push(self.alias(&q, ancestors)?);
                continue;
            }
            // (2) a volume of that base name in the working directory
            let local = self.cwd.join(xp.file_name().unwrap_or_default());
            if with_ext(&local, ".nin").exists() {
                push_vol(&mut node.vols, local);
                continue;
            }
            // (3) a volume beside this alias
            if with_ext(&q, ".nin").exists() {
                push_vol(&mut node.vols, q);
                continue;
            }
            // (4) anywhere on the search path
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

/// A database as one search sees it.
pub struct SeqDb {
    /// the `-db` string, trimmed (outfmt 7's `# Database:` line)
    pub name: String,
    /// volumes in OID order
    pub volumes: Vec<Volume>,
    /// global OID of each volume's first sequence, plus the total
    oid_start: Vec<usize>,
    /// included OID ranges `[start, end)` when an alias restricts them
    /// (`FIRST_OID` / `LAST_OID`); `None`: every OID
    pub oid_ranges: Option<Vec<(usize, usize)>>,
    top: AliasNode,
    /// a `-gilist` / `-seqidlist` (or negative) filter: per OID, the kept
    /// definition lines
    filter: Option<FilterState>,
    /// `-db_soft_mask` / `-db_hard_mask` (`crate::dbmask`)
    pub masks: Option<crate::dbmask::DbMasks>,
}

/// Which definition lines an id list keeps.
struct FilterState {
    /// per OID: kept (at least one defline left)
    included: Vec<bool>,
    /// OIDs with some deflines dropped: the keep mask
    partial: HashMap<usize, Vec<bool>>,
    total_length: i64,
    num_seqs: i32,
    max_len: i32,
    min_len: i32,
}

/// The kind of id list (`-gilist`, `-seqidlist`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IdListKind {
    Gi,
    Seqid,
}

/// A `-gilist` / `-seqidlist` / `-negative_*` list as SeqDB applies it:
/// a positive list keeps the definition lines carrying a listed id, a
/// negative one drops them; a sequence is searched while it has a
/// definition line left (docs/db_filters_plan.md).
#[derive(Clone, Debug, Default)]
pub struct IdFilter {
    pub negative: bool,
    gis: HashSet<i64>,
    /// accessions with their version (`NR_043861.1`), upper case
    versioned: HashSet<String>,
    /// accessions without one (`NR_043861`), matching any version
    bare: HashSet<String>,
}

impl IdFilter {
    /// Reads a list file. `warts`: BLAST's v5 handling of a seqidlist,
    /// which drops `gi|` entries silently (and filters nothing when only
    /// gis were listed); by default they match gis.
    pub fn read(path: &str, kind: IdListKind, negative: bool, warts: bool) -> Result<IdFilter, String> {
        let b = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
        if b.is_empty() {
            return Err(match kind {
                IdListKind::Gi => "Specified file is empty.".into(),
                IdListKind::Seqid => "Failed to map seqidlist file ".into(),
            });
        }
        let mut f = IdFilter { negative, ..Default::default() };
        match kind {
            IdListKind::Gi => {
                if b.len() >= 8 && b[..4] == [0xff; 4] {
                    // binary: ff ff ff ff, count, sorted gis (big-endian u32)
                    let n = u32::from_be_bytes(b[4..8].try_into().unwrap()) as usize;
                    for k in 0..n {
                        let o = 8 + 4 * k;
                        let x = b.get(o..o + 4).ok_or("Invalid binary gi list")?;
                        f.gis.insert(u32::from_be_bytes(x.try_into().unwrap()) as i64);
                    }
                } else {
                    for t in list_tokens(&b) {
                        let t = t.strip_prefix("gi|").unwrap_or(&t);
                        f.gis.insert(t.parse().map_err(|_| format!("Invalid gi in {path}: {t}"))?);
                    }
                }
            }
            IdListKind::Seqid => {
                let ids = if b[0] == 0 { binary_seqids(&b)? } else { list_tokens(&b) };
                for id in ids {
                    f.add_seqid(&id, warts)?;
                }
            }
        }
        Ok(f)
    }

    /// No ids at all. BLAST then filters nothing ("Empty seqid list"):
    /// with `warts`, a seqidlist of only `gi|` entries ends up so.
    pub fn is_empty(&self) -> bool {
        self.gis.is_empty() && self.versioned.is_empty() && self.bare.is_empty()
    }

    fn add_seqid(&mut self, id: &str, warts: bool) -> Result<(), String> {
        let up = id.to_ascii_uppercase();
        if let Some(g) = up.strip_prefix("GI|") {
            if !warts {
                self.gis.insert(g.trim_end_matches('|').parse().map_err(|_| format!("Invalid seq id: {id}"))?);
            }
            return Ok(());
        }
        // a typed FASTA id: its accession(s); else the string itself
        let keys: Vec<String> = if up.contains('|') {
            match crate::defline::parse_fasta_ids(id) {
                Ok(v) => v.iter().map(id_key).collect(),
                Err(_) => vec![up.clone()],
            }
        } else {
            vec![up]
        };
        for k in keys {
            match k.rsplit_once('.') {
                Some((_, v)) if !v.is_empty() && v.bytes().all(|c| c.is_ascii_digit()) => self.versioned.insert(k),
                _ => self.bare.insert(k),
            };
        }
        Ok(())
    }

    fn matches(&self, id: &crate::defline::SeqId) -> bool {
        if let crate::defline::SeqId::Gi(n) = id {
            return self.gis.contains(n);
        }
        let with = id_key(id);
        if self.versioned.contains(&with) {
            return true;
        }
        let without = with.rsplit_once('.').map_or(with.as_str(), |(a, _)| a);
        self.bare.contains(without) || self.bare.contains(&with)
    }

    /// Whether a definition line stays.
    fn keeps(&self, d: &crate::defline::Defline) -> bool {
        let hit = d.seqids.iter().any(|i| self.matches(i));
        hit != self.negative
    }
}

/// The lookup key of a Seq-id: the accession with its version, upper case
/// (`GetSeqIdString(true)`); pir and prf by their FASTA form.
fn id_key(id: &crate::defline::SeqId) -> String {
    use crate::defline::SeqId;
    match id {
        SeqId::Pir(_) | SeqId::Prf(_) => id.fasta().to_ascii_uppercase(),
        _ => id.label_content(true).to_ascii_uppercase(),
    }
}

/// `SeqDB_ReadMemorySiList`: tokens separated by white space, leading `>`
/// skipped, `#` comments to the end of the line.
fn list_tokens(b: &[u8]) -> Vec<String> {
    let mut out = Vec::new();
    let mut p = 0;
    while p < b.len() {
        while p < b.len() && matches!(b[p], b'>' | b' ' | b'\t' | b'\n' | b'\r') {
            p += 1;
        }
        if p < b.len() && b[p] == b'#' {
            while p < b.len() && b[p] != b'\n' {
                p += 1;
            }
            continue;
        }
        let h = p;
        while p < b.len() && !matches!(b[p], b' ' | b'\t' | b'\n' | b'\r') {
            p += 1;
        }
        if p > h {
            out.push(String::from_utf8_lossy(&b[h..p]).into_owned());
        }
    }
    out
}

/// A v5 binary seqidlist (`blastdb_aliastool -seqid_file_out`;
/// seqidlist_reader.cpp): 0, file size, count, title, date, database info,
/// then length-prefixed ids (little-endian).
fn binary_seqids(b: &[u8]) -> Result<Vec<String>, String> {
    let bad = || "Invalid seqidlist file".to_string();
    let mut p = 1usize;
    let u64_at = |p: &mut usize| -> Result<u64, String> {
        let x = b.get(*p..*p + 8).ok_or_else(bad)?;
        *p += 8;
        Ok(u64::from_le_bytes(x.try_into().unwrap()))
    };
    let u32_at = |p: &mut usize| -> Result<u32, String> {
        let x = b.get(*p..*p + 4).ok_or_else(bad)?;
        *p += 4;
        Ok(u32::from_le_bytes(x.try_into().unwrap()))
    };
    if u64_at(&mut p)? != b.len() as u64 {
        return Err(bad());
    }
    let n = u64_at(&mut p)? as usize;
    let tl = u32_at(&mut p)? as usize;
    p += tl;
    let dl = *b.get(p).ok_or_else(bad)? as usize;
    p += 1 + dl;
    if u64_at(&mut p)? != 0 {
        let l = *b.get(p).ok_or_else(bad)? as usize;
        p += 1 + l;
        let vl = u32_at(&mut p)? as usize;
        p += vl;
    }
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let mut l = *b.get(p).ok_or_else(bad)? as usize;
        p += 1;
        if l == 0xff {
            l = u32_at(&mut p)? as usize;
        }
        let s = b.get(p..p + l).ok_or_else(bad)?;
        p += l;
        out.push(String::from_utf8_lossy(s).into_owned());
    }
    Ok(out)
}

/// The totals BLAST's search reads from its sequence source
/// (`seqsrc_seqdb.cpp`), and the two its statistics use
/// (`BLAST_GapAlignSetUp`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Totals {
    pub total_length: i64,
    pub total_length_stats: i64,
    pub num_seqs: i32,
    pub num_seqs_stats: i32,
    pub max_len: i32,
    pub min_len: i32,
    pub avg_len: i32,
    /// statistics: STATS_TOTLEN if positive, else the total length
    pub used_total_length: i64,
    /// statistics: STATS_NSEQ if positive, else the number of sequences
    pub used_num_seqs: i32,
}

impl SeqDb {
    /// Open a `-db` string with the search path BLAST would use. Alias
    /// files with sequence lists are refused (see [`SeqDb::open_filtered`]).
    pub fn open(db: &str) -> io::Result<Self> {
        Self::open_with(db, false)
    }

    /// [`SeqDb::open`] accepting alias files' `GILIST` / `SEQIDLIST`; the
    /// caller then applies them with [`SeqDb::apply_filters`].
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
                return Err(bad(format!("No alias or index file found for nucleotide database [{x}] in search path [{}]",
                                       r.roads.iter().map(|p| p.display().to_string()).collect::<Vec<_>>().join(":"))));
            };
            if with_ext(&base, ".nal").exists() {
                top.subs.push(r.alias(&base, &mut Vec::new())?);
                continue;
            }
            // a top-level name with a directory skips the working-directory
            // lookup ("skip local")
            let local = r.cwd.join(Path::new(x).file_name().unwrap_or_default());
            if !x.contains('/') && with_ext(&local, ".nin").exists() {
                push_vol(&mut top.vols, local);
            } else {
                push_vol(&mut top.vols, base);
            }
        }
        // every leaf volume once, sorted by base name, then full path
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
        let mut db = SeqDb { name, volumes, oid_start, oid_ranges: None, top, filter: None, masks: None };
        if has_key(&db.top, &["FIRST_OID", "LAST_OID"]) {
            let ranges = db.node_ranges(&db.top);
            db.oid_ranges = Some(ranges);
        }
        Ok(db)
    }

    /// Number of OIDs (all volumes, before any alias range).
    pub fn num_oids(&self) -> usize {
        *self.oid_start.last().unwrap()
    }

    /// The volume holding global OID `oid`, and its index there.
    pub fn locate(&self, oid: usize) -> (&Volume, usize) {
        let v = self.oid_start.partition_point(|&s| s <= oid) - 1;
        (&self.volumes[v], oid - self.oid_start[v])
    }

    /// Whether `oid` is searched (alias OID ranges, an id list).
    pub fn included(&self, oid: usize) -> bool {
        let in_range = match &self.oid_ranges {
            None => oid < self.num_oids(),
            Some(r) => r.iter().any(|&(a, b)| oid >= a && oid < b),
        };
        in_range && self.filter.as_ref().is_none_or(|f| f.included[oid])
    }

    /// The alias files' sequence lists: per alias node with `GILIST` or
    /// `SEQIDLIST`, the OID ranges below it, the kind and the file (relative
    /// paths from the alias file's directory).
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

    /// Applies the id lists: the alias files' (each on the sequences below
    /// its alias) and the command line's `user` list. A definition line
    /// stays when every list that applies keeps it; a sequence is searched
    /// while it has one left; the totals then cover the sequences left
    /// (`CSeqDBImpl::x_ScanTotals`). `warts`: BLAST scans them with
    /// approximate lengths (`GetSeqLengthApprox`: the packed bytes × 4 plus
    /// `oid & 3` for the last byte, a speed shortcut that shifts the
    /// statistics), and drops `gi|` entries from v5 seqidlists; by default
    /// the exact lengths, and gi entries match gis.
    pub fn apply_filters(&mut self, user: Option<&IdFilter>, warts: bool) -> Result<(), String> {
        let mut scoped: Vec<(Option<Vec<(usize, usize)>>, IdFilter)> = Vec::new();
        for (ranges, kind, path) in self.alias_lists() {
            let f = IdFilter::read(&path.to_string_lossy(), kind, false, warts)?;
            if !f.is_empty() {
                scoped.push((Some(ranges), f));
            }
        }
        if let Some(f) = user.filter(|f| !f.is_empty()) {
            scoped.push((None, f.clone()));
        }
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
            let applies: Vec<&IdFilter> = scoped
                .iter()
                .filter(|(r, _)| r.as_ref().is_none_or(|r| r.iter().any(|&(a, b)| oid >= a && oid < b)))
                .map(|(_, f)| f)
                .collect();
            if applies.is_empty() {
                // no list covers this sequence: kept whole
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

    /// The sequence in IUPAC letters, ambiguity codes restored (blastdbcmd's
    /// `%s`).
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

    /// The sequence in blastna with its true ambiguity codes, between two
    /// sentinels (15): what the traceback reads (`sequence_start`).
    pub fn blastna(&self, oid: usize) -> Vec<u8> {
        const NCBI4NA_TO_BLASTNA: [u8; 16] = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];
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

    pub fn header(&self, oid: usize) -> &[u8] {
        let (v, i) = self.locate(oid);
        v.header(i)
    }

    /// The decoded definition lines of `oid`, with `gnl|BL_ORD_ID|n`
    /// rewritten to the global OID, as SeqDB returns them (only those an id
    /// list keeps).
    pub fn deflines(&self, oid: usize) -> Result<Vec<crate::defline::Defline>, String> {
        use crate::defline::{ObjectId, SeqId};
        let mut set = crate::defline::decode(self.header(oid))?;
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

    /// The database title (`CSeqDB::GetTitle`): alias TITLEs or volume
    /// titles, joined with "; " (empty ones skipped), cut at a NUL.
    pub fn title(&self) -> Vec<u8> {
        let mut parts = Vec::new();
        self.walk_titles(&self.top, &mut parts);
        let mut t = parts.into_iter().filter(|p| !p.is_empty()).collect::<Vec<_>>().join(&b"; "[..]);
        if let Some(z) = t.iter().position(|&b| b == 0) {
            t.truncate(z);
        }
        t
    }

    /// `CSeqDB::GetNumSeqs` (alias NSEQ, else the volumes' counts).
    pub fn num_seqs(&self) -> i64 {
        self.walk_sum(&self.top, "NSEQ", &|v| v.num_oids as i64)
    }

    /// `CSeqDB::GetTotalLength` (alias LENGTH, else the volumes' lengths).
    pub fn total_length(&self) -> i64 {
        self.walk_sum(&self.top, "LENGTH", &|v| v.total_len as i64)
    }

    /// The "Volumes" `blastdbcmd -info` lists (`FindVolumePaths`,
    /// non-recursive): the top level's volumes, each top-level alias's
    /// volumes and its sub-aliases' `.nal` files, in volume order. Display
    /// only; the search uses [`SeqDb::volumes`].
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

    /// `CSeqDB::GetMaxLength`: the longest volume maximum.
    pub fn max_len(&self) -> u32 {
        self.volumes.iter().map(|v| v.max_len).max().unwrap_or(0)
    }

    pub fn totals(&self) -> Totals {
        if let Some(f) = &self.filter {
            // an id list: the sequences left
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

    /// `CSeqDBAliasNode::WalkNodes` for a summed key: a node with the key
    /// contributes its value (and hides what is below it); otherwise its
    /// sub-aliases, then its volumes.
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

    /// The OIDs a node includes: the union of its sub-aliases' and its own
    /// volumes' OIDs, restricted by its FIRST_OID / LAST_OID (1-based,
    /// inclusive, global OID space).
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

/// `SeqDB_CompareVolume`'s first key: the file name without its directory
/// and without a `.nal` / `.nin` / `.ndb`-style extension.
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

/// `MAX_DBSEQ_LEN`: subjects longer than this are searched in chunks.
pub const MAX_DBSEQ_LEN: i32 = 5_000_000;
/// `DBSEQ_CHUNK_OVERLAP`: consecutive chunks overlap by this much.
pub const DBSEQ_CHUNK_OVERLAP: i32 = 100;

/// One chunk of a subject, as the preliminary search scans it.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Chunk {
    /// BLAST's `subject->chunk` (counts chunks skipped as wholly masked)
    pub index: i32,
    /// start in the subject
    pub offset: i32,
    pub length: i32,
    /// scan ranges in chunk coordinates
    pub ranges: Vec<(i32, i32)>,
}

/// A subject's chunks as `s_GetNextSubjectChunk` (`blast_engine.c`)
/// produces them for a nucleotide search with the default overlap.
/// `soft`: the subject's soft-masking scan ranges (`-subject
/// -lcase_masking`; empty when unmasked).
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
        // soft masking: the ranges overlapping the chunk, walking on from
        // where the previous chunk stopped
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
            continue; // wholly masked: skipped, its index used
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
