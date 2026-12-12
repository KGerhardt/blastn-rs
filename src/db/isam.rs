//! BLAST database version 4 id indexes ("ISAM" files), as BLAST 2.17's
//! `CWriteDB_Isam` writes them and SeqDB reads them.
//!
//! * Numeric (`.nni` index, `.nnd` data): GI → OID. `.nnd` holds sorted
//!   (gi, oid) pairs of big-endian 32-bit words. `.nni` is a 36-byte header,
//!   every 256th pair, then the terminator pair (-1, 0).
//! * String (`.nsi` index, `.nsd` data): lowercased id → OID. `.nsd` holds
//!   the sorted, deduplicated records `key 0x02 decimal-oid 0x0A`. `.nsi` is
//!   the header, the `.nsd` offsets of every 64th record and the end, the
//!   offsets of their keys in `.nsi` and the end, then those records
//!   without the newline, each NUL-terminated.
//! * `.nog`: per OID its first GI, or -1, after a 32-byte header.
//!
//! The writers are byte-exact. The readers give the answers SeqDB's ISAM
//! lookups give.

use std::io;
use std::path::Path;

/// `.nni` / `.nsi` header words: version, type, data size, terms, samples,
/// page size, longest line, index option, 0.
const ISAM_VERSION: i32 = 1;
const TYPE_NUMERIC: i32 = 0;
const TYPE_STRING: i32 = 2;
const TYPE_NUMERIC_LONG: i32 = 5;
const NUMERIC_PAGE: usize = 256;
const STRING_PAGE: usize = 64;
/// `eMaxStringLine`.
const MAX_STRING_LINE: i32 = 4096;
const HEADER_LEN: usize = 36;
/// Separates a string key from its OID in `.nsd`.
pub const DATA_CHAR: u8 = 0x02;

fn header(kind: i32, data_len: usize, terms: usize, page: usize, max_line: i32) -> Vec<u8> {
    let mut h = Vec::with_capacity(HEADER_LEN);
    for w in [ISAM_VERSION, kind, data_len as i32, terms as i32, terms.div_ceil(page) as i32, page as i32, max_line, 0, 0] {
        h.extend_from_slice(&w.to_be_bytes());
    }
    h
}

/// The `.nni` and `.nnd` files for (gi, oid) pairs. The pairs are sorted
/// here. GIs must be below 2^31 (makeblastdb writes them as 32-bit words).
pub fn write_numeric(pairs: &mut [(u32, u32)]) -> (Vec<u8>, Vec<u8>) {
    pairs.sort_unstable();
    let mut nnd = Vec::with_capacity(8 * pairs.len());
    let mut samples = Vec::new();
    for (k, &(gi, oid)) in pairs.iter().enumerate() {
        let w = [gi.to_be_bytes(), oid.to_be_bytes()].concat();
        if k % NUMERIC_PAGE == 0 {
            samples.extend_from_slice(&w);
        }
        nnd.extend_from_slice(&w);
    }
    let mut nni = header(TYPE_NUMERIC, nnd.len(), pairs.len(), NUMERIC_PAGE, 0);
    nni.extend_from_slice(&samples);
    nni.extend_from_slice(&(-1i32).to_be_bytes());
    nni.extend_from_slice(&0i32.to_be_bytes());
    (nni, nnd)
}

/// The `.nsi` and `.nsd` files for (key, oid) pairs. Keys are lowercased
/// (ASCII) here; exact duplicate records are dropped.
pub fn write_string(keys: &[(Vec<u8>, u32)]) -> (Vec<u8>, Vec<u8>) {
    let mut recs: Vec<Vec<u8>> = keys
        .iter()
        .map(|(k, oid)| {
            let mut r = k.to_ascii_lowercase();
            r.push(DATA_CHAR);
            r.extend_from_slice(oid.to_string().as_bytes());
            r.push(b'\n');
            r
        })
        .collect();
    recs.sort_unstable();
    recs.dedup();
    let mut nsd = Vec::new();
    let (mut data_off, mut key_off, mut keybuf) = (Vec::new(), Vec::new(), Vec::new());
    for (k, r) in recs.iter().enumerate() {
        if k % STRING_PAGE == 0 {
            data_off.push(nsd.len() as u32);
            key_off.push(keybuf.len() as u32);
            keybuf.extend_from_slice(&r[..r.len() - 1]);
            keybuf.push(0);
        }
        nsd.extend_from_slice(r);
    }
    data_off.push(nsd.len() as u32);
    key_off.push(keybuf.len() as u32);
    let base = (HEADER_LEN + 8 * data_off.len()) as u32;
    let mut nsi = header(TYPE_STRING, nsd.len(), recs.len(), STRING_PAGE, MAX_STRING_LINE);
    for o in &data_off {
        nsi.extend_from_slice(&o.to_be_bytes());
    }
    for o in &key_off {
        nsi.extend_from_slice(&(o + base).to_be_bytes());
    }
    nsi.extend_from_slice(&keybuf);
    (nsi, nsd)
}

/// The `.nog` file: per OID its first GI, or -1 without one.
pub fn write_nog(gis: &[Option<u32>]) -> Vec<u8> {
    let mut v = Vec::with_capacity(32 + 4 * gis.len());
    for w in [1i32, 0, 4, gis.len() as i32, 0, 0, 0, 0] {
        v.extend_from_slice(&w.to_be_bytes());
    }
    for g in gis {
        v.extend_from_slice(&g.map_or(-1, |g| g as i32).to_be_bytes());
    }
    v
}

fn bad(msg: String) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg)
}

fn be32(b: &[u8], at: usize) -> u32 {
    u32::from_be_bytes(b[at..at + 4].try_into().unwrap())
}

fn with_ext(base: &Path, ext: &str) -> std::path::PathBuf {
    let mut s = base.as_os_str().to_owned();
    s.push(ext);
    s.into()
}

fn map(path: &Path) -> io::Result<Option<memmap2::Mmap>> {
    let f = std::fs::File::open(path)?;
    if f.metadata()?.len() == 0 {
        return Ok(None);
    }
    // SAFETY: database files are read-only inputs, as elsewhere in SeqDb.
    Ok(Some(unsafe { memmap2::Mmap::map(&f)? }))
}

fn check_header(idx: &[u8], path: &Path, kinds: &[i32], data_len: usize) -> io::Result<i32> {
    if idx.len() < HEADER_LEN {
        return Err(bad(format!("{}: truncated ISAM index", path.display())));
    }
    let (version, kind, len) = (be32(idx, 0) as i32, be32(idx, 4) as i32, be32(idx, 8) as usize);
    if version != ISAM_VERSION || !kinds.contains(&kind) {
        return Err(bad(format!("{}: unsupported ISAM version {version} type {kind}", path.display())));
    }
    if len != data_len {
        return Err(bad(format!("{}: ISAM data file size {data_len}, index says {len}", path.display())));
    }
    Ok(kind)
}

/// A volume's GI index (`.nni` + `.nnd`).
pub struct NumericIsam {
    data: Option<memmap2::Mmap>,
    /// 8 for 32-bit GIs, 12 for the long-GI type (u64 GI, i32 OID).
    width: usize,
}

impl NumericIsam {
    /// Opens `<base>.nni` and `<base>.nnd`, or returns None when the volume
    /// has no GI index.
    pub fn open(base: &Path) -> io::Result<Option<Self>> {
        let (ni, nd) = (with_ext(base, ".nni"), with_ext(base, ".nnd"));
        if !ni.exists() || !nd.exists() {
            return Ok(None);
        }
        let idx = map(&ni)?.ok_or_else(|| bad(format!("{}: empty ISAM index", ni.display())))?;
        let data = map(&nd)?;
        let len = data.as_ref().map_or(0, |d| d.len());
        let kind = check_header(&idx, &ni, &[TYPE_NUMERIC, TYPE_NUMERIC_LONG], len)?;
        let width = if kind == TYPE_NUMERIC_LONG { 12 } else { 8 };
        if len % width != 0 {
            return Err(bad(format!("{}: size is not a multiple of {width}", nd.display())));
        }
        Ok(Some(NumericIsam { data, width }))
    }

    fn data(&self) -> &[u8] {
        self.data.as_deref().unwrap_or(&[])
    }

    fn key(&self, k: usize) -> u64 {
        let d = self.data();
        let at = k * self.width;
        if self.width == 8 { be32(d, at) as u64 } else { u64::from_be_bytes(d[at..at + 8].try_into().unwrap()) }
    }

    fn oid(&self, k: usize) -> u32 {
        be32(self.data(), k * self.width + self.width - 4)
    }

    pub fn len(&self) -> usize {
        self.data().len() / self.width
    }

    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    /// The volume-local OID of `gi`.
    pub fn lookup(&self, gi: u64) -> Option<u32> {
        let (mut lo, mut hi) = (0, self.len());
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.key(mid) < gi { lo = mid + 1 } else { hi = mid }
        }
        (lo < self.len() && self.key(lo) == gi).then(|| self.oid(lo))
    }

    /// Every (gi, local oid) pair, in GI order.
    pub fn pairs(&self) -> impl Iterator<Item = (u64, u32)> + '_ {
        (0..self.len()).map(|k| (self.key(k), self.oid(k)))
    }
}

/// A volume's string id index (`.nsi` + `.nsd`). A lookup binary-searches
/// the `.nsi` samples (each 64th record) and scans one page of `.nsd`, as
/// SeqDB does, so opening and lookups never read the whole data file.
pub struct StringIsam {
    idx: memmap2::Mmap,
    data: Option<memmap2::Mmap>,
    /// Sampled pages.
    pages: usize,
}

impl StringIsam {
    /// Opens `<base>.nsi` and `<base>.nsd`, or returns None when the volume
    /// has no string index.
    pub fn open(base: &Path) -> io::Result<Option<Self>> {
        let (si, sd) = (with_ext(base, ".nsi"), with_ext(base, ".nsd"));
        if !si.exists() || !sd.exists() {
            return Ok(None);
        }
        let idx = map(&si)?.ok_or_else(|| bad(format!("{}: empty ISAM index", si.display())))?;
        let data = map(&sd)?;
        let len = data.as_ref().map_or(0, |d| d.len());
        check_header(&idx, &si, &[TYPE_STRING], len)?;
        let pages = be32(&idx, 16) as usize;
        let ok = idx.len() >= HEADER_LEN + 4 * (pages + 1)
            && (0..=pages).all(|p| (be32(&idx, HEADER_LEN + 4 * p) as usize) <= len)
            && be32(&idx, HEADER_LEN + 4 * pages) as usize == len
            && (len == 0) == (pages == 0);
        if !ok {
            return Err(bad(format!("{}: bad ISAM sample offsets", si.display())));
        }
        Ok(Some(StringIsam { idx, data, pages }))
    }

    fn data(&self) -> &[u8] {
        self.data.as_deref().unwrap_or(&[])
    }

    /// `.nsd` offset of the first record of page `p`.
    fn page_start(&self, p: usize) -> usize {
        be32(&self.idx, HEADER_LEN + 4 * p) as usize
    }

    /// The record at `at` as (key, oid text, offset of the next record).
    fn record_at(&self, at: usize) -> (&[u8], &[u8], usize) {
        let d = self.data();
        let end = memchr::memchr(b'\n', &d[at..]).map_or(d.len(), |p| at + p);
        let r = &d[at..end];
        let (k, o) = match memchr::memchr(DATA_CHAR, r) {
            Some(p) => (&r[..p], &r[p + 1..]),
            None => (r, &[][..]),
        };
        (k, o, (end + 1).min(d.len()))
    }

    /// The number of records (a scan of the data file).
    pub fn len(&self) -> usize {
        self.records().count()
    }

    pub fn is_empty(&self) -> bool {
        self.pages == 0
    }

    /// The volume-local OIDs stored for `key`, compared without regard to
    /// ASCII case, in index order.
    pub fn lookup(&self, key: &[u8]) -> Vec<u32> {
        let key = key.to_ascii_lowercase();
        let key = key.as_slice();
        // the first page whose first key is not below `key`; matches start
        // in the page before it at the earliest
        let (mut lo, mut hi) = (0, self.pages);
        while lo < hi {
            let mid = (lo + hi) / 2;
            if self.record_at(self.page_start(mid)).0 < key { lo = mid + 1 } else { hi = mid }
        }
        let mut out = Vec::new();
        let mut at = if self.pages == 0 { 0 } else { self.page_start(lo.saturating_sub(1)) };
        while at < self.data().len() {
            let (k, oid, next) = self.record_at(at);
            if k > key {
                break;
            }
            if k == key
                && let Some(o) = std::str::from_utf8(oid).ok().and_then(|s| s.parse().ok())
            {
                out.push(o);
            }
            at = next;
        }
        out
    }

    /// Every (key, local oid) record, in index order.
    pub fn records(&self) -> impl Iterator<Item = (&[u8], u32)> + '_ {
        let mut at = 0;
        std::iter::from_fn(move || {
            while at < self.data().len() {
                let (k, oid, next) = self.record_at(at);
                at = next;
                if let Some(o) = std::str::from_utf8(oid).ok().and_then(|s| s.parse().ok()) {
                    return Some((k, o));
                }
            }
            None
        })
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn tmp(name: &str) -> std::path::PathBuf {
        let d = std::env::temp_dir().join(format!("isam_{}_{name}", std::process::id()));
        std::fs::create_dir_all(&d).unwrap();
        d.join("db")
    }

    fn put(base: &Path, ext: &str, b: &[u8]) {
        std::fs::write(with_ext(base, ext), b).unwrap();
    }

    #[test]
    fn numeric_matches_makeblastdb_layout() {
        // makeblastdb 2.17 -parse_seqids on gi|1..gi|12 at OIDs 0..10 (gi|11 empty)
        let mut pairs: Vec<(u32, u32)> = (1..=12).filter(|&g| g != 11).enumerate().map(|(o, g)| (g, o as u32)).collect();
        let (nni, nnd) = write_numeric(&mut pairs);
        let w: Vec<u32> = nni.chunks(4).map(|c| u32::from_be_bytes(c.try_into().unwrap())).collect();
        assert_eq!(w, [1, 0, 0x58, 11, 1, 256, 0, 0, 0, 1, 0, 0xffff_ffff, 0]);
        assert_eq!(nnd.len(), 88);
    }

    #[test]
    fn numeric_round_trip_across_pages() {
        for n in [1usize, 255, 256, 257, 1000] {
            let mut pairs: Vec<(u32, u32)> = (0..n as u32).map(|k| (3 * k + 7, n as u32 - 1 - k)).collect();
            let (nni, nnd) = write_numeric(&mut pairs);
            let w = |k: usize| u32::from_be_bytes(nni[4 * k..4 * k + 4].try_into().unwrap());
            assert_eq!(w(4) as usize, n.div_ceil(256));
            assert_eq!(nni.len(), 36 + 8 * n.div_ceil(256) + 8);
            let base = tmp(&format!("num{n}"));
            put(&base, ".nni", &nni);
            put(&base, ".nnd", &nnd);
            let r = NumericIsam::open(&base).unwrap().unwrap();
            for &(g, o) in &pairs {
                assert_eq!(r.lookup(g as u64), Some(o));
            }
            assert_eq!(r.lookup(0), None);
            assert_eq!(r.lookup(8), None);
            assert_eq!(r.lookup(u64::MAX), None);
        }
    }

    #[test]
    fn string_layout_and_round_trip() {
        // records sort bytewise, oids as text, duplicates drop
        let keys: Vec<(Vec<u8>, u32)> = vec![(b"CHR1".to_vec(), 0), (b"lcl|chr1".to_vec(), 0), (b"chr1".to_vec(), 0),
                                             (b"x".to_vec(), 10), (b"x".to_vec(), 9)];
        let (nsi, nsd) = write_string(&keys);
        assert_eq!(nsd, b"chr1\x020\nlcl|chr1\x020\nx\x0210\nx\x029\n");
        let w = |k: usize| u32::from_be_bytes(nsi[4 * k..4 * k + 4].try_into().unwrap());
        assert_eq!((w(0), w(1), w(2), w(3), w(4), w(5), w(6)), (1, 2, nsd.len() as u32, 4, 1, 64, 4096));
        assert_eq!((w(9), w(10)), (0, nsd.len() as u32));
        assert_eq!((w(11), w(12)), (36 + 16, 36 + 16 + 7));
        assert_eq!(&nsi[52..], b"chr1\x020\0");
        for n in [1usize, 63, 64, 65, 300] {
            let keys: Vec<(Vec<u8>, u32)> =
                (0..n).flat_map(|k| [(format!("Seq{k}").into_bytes(), k as u32), (format!("lcl|seq{k}").into_bytes(), k as u32)]).collect();
            let (nsi, nsd) = write_string(&keys);
            let base = tmp(&format!("str{n}"));
            put(&base, ".nsi", &nsi);
            put(&base, ".nsd", &nsd);
            let r = StringIsam::open(&base).unwrap().unwrap();
            assert_eq!(r.len(), 2 * n);
            for k in 0..n {
                assert_eq!(r.lookup(format!("SEQ{k}").as_bytes()), [k as u32]);
                assert_eq!(r.lookup(format!("lcl|Seq{k}").as_bytes()), [k as u32]);
            }
            assert!(r.lookup(b"seq").is_empty());
            assert!(r.lookup(b"zzz").is_empty());
        }
        let base = tmp("dups");
        put(&base, ".nsi", &nsi);
        put(&base, ".nsd", &nsd);
        assert_eq!(StringIsam::open(&base).unwrap().unwrap().lookup(b"X"), [10, 9]);
    }

    #[test]
    fn nog_layout() {
        let v = write_nog(&[Some(5), None]);
        let w: Vec<i32> = v.chunks(4).map(|c| i32::from_be_bytes(c.try_into().unwrap())).collect();
        assert_eq!(w, [1, 0, 4, 2, 0, 0, 0, 0, 5, -1]);
    }

    /// Reads NCBI-written indexes from `BLAST_RS_ISAM_FIXTURES` (a directory
    /// of makeblastdb 2.17 -blastdb_version 4 -parse_seqids databases) and
    /// checks that writing their records back gives the same bytes.
    #[test]
    fn rewrites_ncbi_indexes() {
        let Ok(dir) = std::env::var("BLAST_RS_ISAM_FIXTURES") else { return };
        let mut seen = 0;
        for e in std::fs::read_dir(&dir).unwrap() {
            let p = e.unwrap().path();
            let base = p.with_extension("");
            match p.extension().and_then(|x| x.to_str()) {
                Some("nsi") => {
                    let r = StringIsam::open(&base).unwrap().unwrap();
                    let keys: Vec<(Vec<u8>, u32)> = r.records().map(|(k, o)| (k.to_vec(), o)).collect();
                    let (nsi, nsd) = write_string(&keys);
                    assert!(nsi == std::fs::read(&p).unwrap(), "{}", p.display());
                    assert!(nsd == std::fs::read(with_ext(&base, ".nsd")).unwrap(), "{}", p.display());
                    seen += 1;
                }
                Some("nni") => {
                    let r = NumericIsam::open(&base).unwrap().unwrap();
                    let mut pairs: Vec<(u32, u32)> = r.pairs().map(|(g, o)| (g as u32, o)).collect();
                    let (nni, nnd) = write_numeric(&mut pairs);
                    assert!(nni == std::fs::read(&p).unwrap(), "{}", p.display());
                    assert!(nnd == std::fs::read(with_ext(&base, ".nnd")).unwrap(), "{}", p.display());
                    seen += 1;
                }
                _ => {}
            }
        }
        assert!(seen > 0, "no ISAM files in {dir}");
    }
}
