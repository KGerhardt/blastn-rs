//! WindowMasker as blastn runs it (`-window_masker_db`, `-window_masker_taxid`),
//! ported from BLAST 2.17's `algo/winmask` (public domain), see
//! docs/spec/mask_ultra_windowmasker.md §2.
//!
//! - [`WmStats`]: a unit-counts file in any of the four formats
//!   (`seq_masker_istat_{obinary,bin,ascii,oascii}.cpp`, format discovery as
//!   `seq_masker_istat_factory.cpp`). blastn itself accepts only `obinary`
//!   and `binary` ([`StatFormat::blastn_accepts`]); the text formats are the
//!   superset extra (the `windowmasker` application reads them).
//! - [`WindowMasker::mask`]: `CSeqMasker::DoMask` with blastn's parameters
//!   (`winmask_filter.cpp` `s_BuildSeqMasker`): window = unit + 4, window and
//!   unit step 1, thresholds from the file, mean trigger, no merge pass, no
//!   discontiguous units. The cache-boost bit array is a pure speed-up and is
//!   not used (the skipped windows all score below `t_extend`, so the
//!   interval logic gives the same result).
//! - [`WindowMasker::mask_query`]: the masks of a query: the plus strand of
//!   the `-query_loc` range, offset back (blastn for `-strand plus/both`).
//!   [`WindowMasker::mask_query_blast`] adds blastn's `-strand minus`
//!   behaviour: reverse complement, coordinates not flipped back (a wart
//!   candidate, docs/spec/mask_ultra_windowmasker.md §2.6).
//!
//! The masks blastn derives from these replace DUST and lower-case masks
//! (`CBlastSearchQuery::SetMaskedRegions`); blast-rs unions them by default
//! and replaces only under `-warts-and-all` (docs/decisions.md). That rule
//! lives with the masker composition, not here.

use std::ops::Range;
use std::path::{Path, PathBuf};

/// The counts file formats (`CSeqMaskerIstatFactory::EStatType`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum StatFormat {
    Ascii,
    Binary,
    OAscii,
    OBinary,
}

impl StatFormat {
    /// blast_args.cpp:449-455: blastn refuses everything else with
    /// "Only optimized binary windowmasker stat files are supported".
    pub fn blastn_accepts(self) -> bool {
        matches!(self, StatFormat::Binary | StatFormat::OBinary)
    }
}

/// The message blastn gives for a `-window_masker_db` it doesn't accept.
pub const BLASTN_FORMAT_REFUSAL: &str = "Only optimized binary windowmasker stat files are supported";

/// Unit -> count lookup.
#[derive(Clone, Debug)]
enum Table {
    /// `CSeqMaskerUsetHash` (obinary, oascii)
    Hash { k: u32, roff: u32, bc: u32, ht: Vec<u32>, vt: Vec<u16> },
    /// `CSeqMaskerUsetArray` / `CSeqMaskerUsetSimple` (binary, ascii):
    /// units ascending, with their counts
    Sorted { units: Vec<u32>, counts: Vec<u32> },
}

/// A loaded unit-counts file with the thresholds blastn uses.
#[derive(Clone, Debug)]
pub struct WmStats {
    format: StatFormat,
    unit_size: u32,
    /// `t_low`
    min_count: u32,
    t_extend: u32,
    t_threshold: u32,
    /// `t_high`
    max_count: u32,
    use_min_count: u32,
    use_max_count: u32,
    table: Table,
    metadata: Vec<String>,
}

fn le_word(d: &[u8], off: usize) -> Result<u32, String> {
    d.get(off..off + 4)
        .map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]]))
        .ok_or_else(|| "file too short".to_string())
}

/// `CSeqMaskerUtil::reverse_complement` over 2-bit units (A0 C1 G2 T3).
pub fn reverse_complement(unit: u32, size: u32) -> u32 {
    let mut r = 0u32;
    for i in 0..size {
        r = (r << 2) | (3 - ((unit >> (2 * i)) & 3));
    }
    r
}

/// `CSeqMaskerUtil::hash_code`: (key, check byte). The shifts follow x86
/// semantics where C++ shifts by 32 (count taken mod 32).
fn hash_code(unit: u32, k: u32, roff: u32) -> (u32, u8) {
    let key = unit.wrapping_shr(roff) & (1u32.wrapping_shl(k).wrapping_sub(1));
    let check = (unit.wrapping_shr(roff + k).wrapping_shl(roff))
        .wrapping_add(unit & 1u32.wrapping_shl(roff).wrapping_sub(1));
    (key, check as u8)
}

/// `atoi` as glibc does it (`(int)strtol`): leading blanks, a sign, digits;
/// returned as the bits a `Uint4` assignment keeps.
fn atoi(s: &str) -> u32 {
    let t = s.trim_start();
    let (neg, t) = match t.as_bytes().first() {
        Some(b'-') => (true, &t[1..]),
        Some(b'+') => (false, &t[1..]),
        _ => (false, t),
    };
    let mut v: i64 = 0;
    for c in t.bytes().take_while(|c| c.is_ascii_digit()) {
        v = v.saturating_mul(10).saturating_add((c - b'0') as i64);
    }
    (if neg { -v } else { v }) as i32 as u32
}

/// `NStr::StringToUInt` (strict: the whole string is the number).
fn str_to_uint(s: &str, radix: u32) -> Result<u32, String> {
    u32::from_str_radix(s, radix).map_err(|_| format!("cannot convert '{s}' to an unsigned integer"))
}

/// Leading metadata and the byte count to skip (`GetMetaDataLines`,
/// `CheckBin`): a binary v3 header (`3`, length, NUL-separated strings), an
/// old binary file (first word < 3, nothing to skip) or `##` text lines.
fn metadata(d: &[u8]) -> (Vec<String>, usize, bool) {
    if d.len() >= 4 {
        let w = le_word(d, 0).unwrap();
        if w == 3 {
            let len = le_word(d, 4).unwrap_or(0) as usize;
            let body = &d[8.min(d.len())..(8 + len).min(d.len())];
            let mut md = Vec::new();
            for s in body.split(|&b| b == 0) {
                if s.is_empty() {
                    break;
                }
                md.push(String::from_utf8_lossy(s).into_owned());
            }
            return (md, 8 + len, true);
        } else if w < 3 {
            return (Vec::new(), 0, true);
        }
    }
    let mut md = Vec::new();
    for line in d.split(|&b| b == b'\n') {
        if line.len() >= 2 && line[0] == b'#' && line[1] == b'#' {
            md.push(String::from_utf8_lossy(line).trim_end_matches('\r').to_string());
        } else {
            break;
        }
    }
    (md, 0, false)
}

/// Byte offset just after the first `n` lines of `d`.
fn skip_lines(d: &[u8], n: usize) -> usize {
    let mut off = 0;
    for _ in 0..n {
        match d[off..].iter().position(|&b| b == b'\n') {
            Some(p) => off += p + 1,
            None => return d.len(),
        }
    }
    off
}

impl WmStats {
    /// Read a counts file (`CSeqMaskerIstatFactory::create` with blastn's
    /// all-zero overrides and no percentages).
    pub fn open(path: &Path) -> Result<Self, String> {
        let d = std::fs::read(path).map_err(|_| format!("could not open {}", path.display()))?;
        Self::from_bytes(&d)
    }

    pub fn from_bytes(d: &[u8]) -> Result<Self, String> {
        let (md, skip, _bin) = metadata(d);
        let data_off = if skip > 0 { skip } else if !md.is_empty() { skip_lines(d, md.len()) } else { 0 };
        let first = le_word(d, data_off).map_err(|_| "unrecognized unit counts format".to_string())?;
        let format = match first {
            0 => StatFormat::Binary,
            0x4141_4141 => StatFormat::OAscii,
            1 | 2 => StatFormat::OBinary,
            _ => StatFormat::Ascii,
        };
        let mut s = match format {
            StatFormat::OBinary => Self::obinary(d, skip)?,
            StatFormat::Binary => Self::binary(d, skip)?,
            StatFormat::Ascii => Self::ascii(d, md.len())?,
            StatFormat::OAscii => Self::oascii(d, md.len())?,
        };
        s.metadata = md;
        Ok(s)
    }

    fn finish(format: StatFormat, unit_size: u32, t: [u32; 4], table: Table) -> Self {
        let [t_low, t_extend, t_threshold, t_high] = t;
        WmStats {
            format,
            unit_size,
            min_count: t_low,
            t_extend,
            t_threshold,
            max_count: t_high,
            use_min_count: t_low.div_ceil(2),
            use_max_count: t_high,
            table,
            metadata: Vec::new(),
        }
    }

    fn check_hash_params(unit_size: u32, k: u32, roff: u32, bc: u32) -> Result<(), String> {
        if k == 0 || k > 2 * unit_size - 1 {
            return Err("hash key size must be in [1,2*unit_size - 1]".into());
        }
        if roff > 32 - k {
            return Err("offset must by in [0,32 - hash_key_size]".into());
        }
        if bc == 0 || bc > 32 - k {
            return Err("shift must be in [1, 32 - hash_key_size]".into());
        }
        Ok(())
    }

    /// `CSeqMaskerIstatOBinary`
    fn obinary(d: &[u8], skip: usize) -> Result<Self, String> {
        let mut o = skip;
        let mut word = || -> Result<u32, String> {
            let w = le_word(d, o)?;
            o += 4;
            Ok(w)
        };
        let use_opt = word()? != 1;
        let unit_size = word()? & 0xff;
        if unit_size == 0 || unit_size > 16 {
            return Err("unit size must be in [1,16]".into());
        }
        let m = word()?;
        let (k, roff, bc) = (word()?, word()?, word()?);
        Self::check_hash_params(unit_size, k, roff, bc)?;
        let t = [word()?, word()?, word()?, word()?];
        if use_opt {
            let divisor = word()?;
            if divisor > 0 {
                // the cache-boost bit array; a short read only disables it
                let cba_words = ((1u64 << (2 * unit_size)) / 32) as usize;
                if o + 4 * cba_words <= d.len() {
                    o += 4 * cba_words;
                } else {
                    o = d.len();
                }
            }
        }
        let ht_size = 1usize << k;
        let ht_bytes = d.get(o..o + 4 * ht_size).ok_or("not enough data to fill the hash table")?;
        let ht: Vec<u32> = ht_bytes.chunks_exact(4).map(|b| u32::from_le_bytes([b[0], b[1], b[2], b[3]])).collect();
        o += 4 * ht_size;
        let vt_bytes = d.get(o..o + 2 * m as usize).ok_or("not enough data to fill the values table")?;
        let vt: Vec<u16> = vt_bytes.chunks_exact(2).map(|b| u16::from_le_bytes([b[0], b[1]])).collect();
        Ok(Self::finish(StatFormat::OBinary, unit_size, t, Table::Hash { k, roff, bc, ht, vt }))
    }

    /// `CSeqMaskerIstatBin`: header (0, unit size), sorted (unit, count)
    /// pairs, then t_low t_extend t_threshold t_high.
    fn binary(d: &[u8], skip: usize) -> Result<Self, String> {
        const HEADER: usize = 8;
        const TRAILER: usize = 16;
        if d.len() < HEADER + TRAILER {
            return Err("wrong file size".into());
        }
        let unit_size = le_word(d, skip + 4)? & 0xff;
        if unit_size == 0 || unit_size > 16 {
            return Err("illegal unit size".into());
        }
        let datalen = d.len() as i64 - (HEADER + TRAILER) as i64 - skip as i64;
        if datalen < 0 || datalen % 8 != 0 {
            return Err("wrong length".into());
        }
        let o = skip + HEADER;
        let n = datalen as usize / 8;
        let (mut units, mut counts) = (Vec::with_capacity(n), Vec::with_capacity(n));
        for i in 0..n {
            units.push(le_word(d, o + 8 * i)?);
            counts.push(le_word(d, o + 8 * i + 4)?);
        }
        let tr = o + datalen as usize;
        let t = [le_word(d, tr)?, le_word(d, tr + 4)?, le_word(d, tr + 8)?, le_word(d, tr + 12)?];
        Ok(Self::finish(StatFormat::Binary, unit_size, t, Table::Sorted { units, counts }))
    }

    /// `CSeqMaskerIstatAscii`: the unit size line, `unit(hex) count` lines,
    /// `>t_low N` style parameters; `#` lines are comments.
    fn ascii(d: &[u8], start_line: usize) -> Result<Self, String> {
        let text = String::from_utf8_lossy(&d[skip_lines(d, start_line)..]);
        let mut unit_size: Option<u32> = None;
        let (mut thr, mut ext, mut low, mut high) = (0u32, 0u32, 0u32, 0u32);
        let (mut units, mut counts): (Vec<u32>, Vec<u32>) = (Vec::new(), Vec::new());
        for (i, line) in text.split('\n').enumerate() {
            let linenum = start_line + i + 1;
            let line = line.strip_suffix('\r').unwrap_or(line);
            if line.is_empty() || line.starts_with('#') {
                continue;
            }
            if let Some(rest) = line.strip_prefix('>') {
                let syntax = || format!("at line {linenum}");
                let name_end = rest.find([' ', '\t']).ok_or_else(syntax)?;
                let val = rest[name_end..].trim_start_matches([' ', '\t']);
                if val.is_empty() {
                    return Err(syntax());
                }
                let v = || str_to_uint(val, 10);
                match &rest[..name_end] {
                    "t_threshold" if thr == 0 => thr = v()?,
                    "t_extend" if ext == 0 => ext = v()?,
                    // set_min_count keeps the larger value once set
                    "t_low" => low = if low == 0 { v()? } else { low.max(v()?) },
                    "t_high" if high == 0 => high = v()?,
                    _ => {}
                }
                continue;
            }
            if unit_size.is_none() {
                unit_size = Some(str_to_uint(line, 10)? & 0xff);
                continue;
            }
            let syntax = || format!("at line {linenum}");
            let t = line.trim_start_matches([' ', '\t']);
            let ue = t.find([' ', '\t']).ok_or_else(syntax)?;
            let c = t[ue..].trim_start_matches([' ', '\t']);
            if c.is_empty() {
                return Err(syntax());
            }
            let unit = str_to_uint(&t[..ue], 16)?;
            let cnt = str_to_uint(c, 10)?;
            if cnt >= low {
                if units.last().is_some_and(|&l| unit <= l) {
                    return Err(format!("bad unit order: adding {unit:x}"));
                }
                units.push(unit);
                counts.push(cnt);
            }
        }
        let mut bad = String::new();
        for (v, n) in [(thr, "t_threhold "), (ext, "t_extend "), (high, "t_high "), (low, "t_low ")] {
            if v == 0 {
                bad += n;
            }
        }
        if !bad.is_empty() {
            return Err(bad);
        }
        let unit_size = unit_size.unwrap_or(0);
        if unit_size == 0 || unit_size > 16 {
            return Err("unit size must be in [1,16]".into());
        }
        Ok(Self::finish(StatFormat::Ascii, unit_size, [low, ext, thr, high], Table::Sorted { units, counts }))
    }

    /// `CSeqMaskerIstatOAscii`: 7 header lines (format id, unit size,
    /// `M k roff bc`, four thresholds), then the hash and values tables.
    fn oascii(d: &[u8], start_line: usize) -> Result<Self, String> {
        let text = String::from_utf8_lossy(&d[skip_lines(d, start_line)..]);
        let mut lines = text.split('\n').map(|l| l.strip_suffix('\r').unwrap_or(l));
        let mut hdr = Vec::new();
        for _ in 0..7 {
            match lines.next() {
                Some(l) => hdr.push(l),
                None => return Err("file too short".into()),
            }
        }
        let unit_size = atoi(hdr[1]) & 0xff;
        if unit_size == 0 || unit_size > 16 {
            return Err("unit size must be in [1,16]".into());
        }
        let mut f = hdr[2].split_whitespace().map(|x| x.parse::<u32>().unwrap_or(0));
        let (m, k, roff, bc) = (f.next().unwrap_or(0), f.next().unwrap_or(0), f.next().unwrap_or(0), f.next().unwrap_or(0));
        Self::check_hash_params(unit_size, k, roff, bc)?;
        let t = [atoi(hdr[3]), atoi(hdr[4]), atoi(hdr[5]), atoi(hdr[6])];
        let ht_size = 1usize << k;
        let ht: Vec<u32> = lines.by_ref().take(ht_size).map(atoi).collect();
        if ht.len() < ht_size {
            return Err("not enough lines to fill the hash table".into());
        }
        let vt: Vec<u16> = lines.take(m as usize).map(|l| atoi(l) as u16).collect();
        if vt.len() < m as usize {
            return Err("not enough lines to fill the values table".into());
        }
        Ok(Self::finish(StatFormat::OAscii, unit_size, t, Table::Hash { k, roff, bc, ht, vt }))
    }

    pub fn format(&self) -> StatFormat {
        self.format
    }

    pub fn unit_size(&self) -> u32 {
        self.unit_size
    }

    /// `(t_low, t_extend, t_threshold, t_high)`
    pub fn thresholds(&self) -> (u32, u32, u32, u32) {
        (self.min_count, self.t_extend, self.t_threshold, self.max_count)
    }

    /// The file's metadata lines (binary v3 header strings or `##` lines).
    pub fn metadata(&self) -> &[String] {
        &self.metadata
    }

    /// `trueat`: the stored count of the canonical unit (0 if absent).
    pub fn count(&self, unit: u32) -> u32 {
        let rc = reverse_complement(unit, self.unit_size);
        let unit = unit.min(rc);
        match &self.table {
            Table::Sorted { units, counts } => match units.binary_search(&unit) {
                Ok(i) => counts[i],
                Err(_) => 0,
            },
            Table::Hash { k, roff, bc, ht, vt } => {
                let (key, check) = hash_code(unit, *k, *roff);
                let hval = ht[key as usize];
                let coll = hval & 1u32.wrapping_shl(*bc).wrapping_sub(1);
                if coll == 0 {
                    0
                } else if coll == 1 {
                    if check as u32 != hval >> 24 { 0 } else { (hval >> bc) & 0xfff }
                } else {
                    // BLAST throws "bad index" past the values table; a
                    // well-formed file never gets there
                    let s = (hval >> bc) as usize;
                    vt.get(s..s + coll as usize)
                        .and_then(|vs| vs.iter().find(|&&v| (v >> 9) as u8 == check))
                        .map_or(0, |&v| (v & 0x1ff) as u32)
                }
            }
        }
    }

    /// `at`: the unit's score.
    pub fn score(&self, unit: u32) -> u32 {
        let c = self.count(unit);
        if c == 0 || c < self.min_count {
            self.use_min_count
        } else if c > self.max_count {
            self.use_max_count
        } else {
            c
        }
    }
}

/// `CSeqMasker` with blastn's settings.
#[derive(Clone, Debug)]
pub struct WindowMasker {
    stats: WmStats,
    window: usize,
}

const NUM_UNITS: usize = 5;

impl WindowMasker {
    pub fn new(stats: WmStats) -> Self {
        let window = stats.unit_size as usize + 4;
        WindowMasker { stats, window }
    }

    /// Load any counts format.
    pub fn load(path: &Path) -> Result<Self, String> {
        Ok(Self::new(WmStats::open(path)?))
    }

    pub fn stats(&self) -> &WmStats {
        &self.stats
    }

    /// `CSeqMasker::DoMask` over `seq` (upper-case IUPAC as `CSeqVector`
    /// yields it; U reads as T). Windows are all-ACGT runs of `unit + 4`
    /// bases at step 1; anything else restarts the window after it.
    /// Sorted, disjoint, half-open ranges.
    pub fn mask(&self, seq: &[u8]) -> Vec<Range<u32>> {
        let us = self.stats.unit_size as usize;
        let w = self.window;
        let umask: u32 = if us == 16 { u32::MAX } else { (1u32 << (2 * us)) - 1 };
        let (limit, cutoff) = (self.stats.t_extend, self.stats.t_threshold);
        let mut out: Vec<Range<u32>> = Vec::new();
        let (mut start, mut end, mut cend) = (0u32, 0u32, 0u32);
        // unit scores along the current ACGT run, indexed by unit start
        let mut scores: Vec<u32> = Vec::new();
        let n = seq.len();
        let mut i = 0usize;
        while i < n {
            // the next run of A/C/G/T
            let run_start = i;
            while i < n && code(seq[i]).is_some() {
                i += 1;
            }
            let run_end = i; // exclusive
            i += 1;
            if run_end - run_start < w {
                continue;
            }
            scores.clear();
            let mut unit = 0u32;
            for (j, &b) in seq[run_start..run_end].iter().enumerate() {
                unit = ((unit << 2) & umask) | code(b).unwrap();
                if j + 1 >= us {
                    scores.push(self.stats.score(unit));
                }
            }
            // scores[p] is the unit starting at run_start + p
            let mut sum: u32 = scores[..NUM_UNITS].iter().sum();
            let nwin = run_end - run_start - w + 1;
            for p in 0..nwin {
                if p > 0 {
                    sum = sum - scores[p - 1] + scores[p + NUM_UNITS - 1];
                }
                let s = sum / NUM_UNITS as u32;
                let ws = (run_start + p) as u32;
                let we = ws + w as u32 - 1;
                if s < limit {
                    if end > start && ws > cend {
                        out.push(start..end + 1);
                        start = 0;
                        end = 0;
                        cend = 0;
                    }
                } else if s < cutoff {
                    if end > start {
                        if ws > cend + 1 {
                            out.push(start..end + 1);
                            start = 0;
                            end = 0;
                            cend = 0;
                        } else {
                            cend = we;
                        }
                    }
                } else {
                    if end > start {
                        if ws > cend + 1 {
                            out.push(start..end + 1);
                            start = ws;
                        }
                    } else {
                        start = ws;
                    }
                    cend = we;
                    end = we;
                }
            }
        }
        if end > start {
            out.push(start..end + 1);
        }
        out
    }

    /// The masks of a query: the masker on the plus strand of `seq[loc]`,
    /// offset by `loc.start` (full-query coordinates). This is what blastn
    /// does for `-strand plus` and `both`, and blast-rs's default for every
    /// strand (the masks are strand-independent).
    pub fn mask_query(&self, seq: &[u8], loc: Range<usize>) -> Vec<Range<u32>> {
        let off = loc.start as u32;
        self.mask(&seq[loc]).into_iter().map(|r| r.start + off..r.end + off).collect()
    }

    /// blastn's per-query call exactly (`Blast_FindWindowMaskerLoc`), wart
    /// included: with `-strand minus` the query Seq-loc is on the minus
    /// strand, so the `CSeqVector` yields the reverse complement of the range,
    /// but `s_BuildMaskedRanges` adds the positions to `loc.start` unflipped:
    /// the masks land mirrored within the range (verified against blastn
    /// 2.17, winmask_gate.py). For other strands this equals [`mask_query`].
    ///
    /// [`mask_query`]: WindowMasker::mask_query
    pub fn mask_query_blast(&self, seq: &[u8], loc: Range<usize>, minus_only: bool) -> Vec<Range<u32>> {
        if !minus_only {
            return self.mask_query(seq, loc);
        }
        let off = loc.start as u32;
        let rc: Vec<u8> = seq[loc].iter().rev().map(|&c| complement(c)).collect();
        self.mask(&rc).into_iter().map(|r| r.start + off..r.end + off).collect()
    }
}

/// IUPAC complement (anything that isn't A/C/G/T/U stays non-ACGT, which is
/// all the window cares about).
fn complement(c: u8) -> u8 {
    match c {
        b'A' => b'T',
        b'C' => b'G',
        b'G' => b'C',
        b'T' | b'U' => b'A',
        x => x,
    }
}

/// `CSeqMaskerWindow::LOOKUP`: upper-case A/C/G/T only (U as T, as the
/// object manager's IUPAC view shows it).
#[inline]
fn code(b: u8) -> Option<u32> {
    match b {
        b'A' => Some(0),
        b'C' => Some(1),
        b'G' => Some(2),
        b'T' | b'U' => Some(3),
        _ => None,
    }
}

/// `-window_masker_taxid N`: `<path>/<N>/wmasker.obinary`
/// (`WindowMaskerTaxidToDb`), with `<path>` from `s_FindPathToWM`: the
/// `WINDOW_MASKER_PATH` environment variable, else `[WINDOW_MASKER]
/// WINDOW_MASKER_PATH` in the NCBI configuration file, else the current
/// directory. `None` when the file doesn't exist (blastn then fails opening
/// the empty name: "could not open ").
pub fn taxid_to_db(taxid: i64) -> Option<PathBuf> {
    let base = wm_path();
    let p = base.join(taxid.to_string()).join("wmasker.obinary");
    p.exists().then_some(p)
}

fn wm_path() -> PathBuf {
    if let Ok(v) = std::env::var("WINDOW_MASKER_PATH")
        && !v.is_empty()
    {
        return PathBuf::from(v);
    }
    if let Some(v) = ncbirc_value("WINDOW_MASKER", "WINDOW_MASKER_PATH") {
        return PathBuf::from(v);
    }
    std::env::current_dir().unwrap_or_else(|_| PathBuf::from("."))
}

/// A value from the first NCBI configuration file found (`.ncbirc` in the
/// current directory, then `$NCBI`, then `$HOME`; `ncbi.ini` on Windows),
/// the toolkit's search order for `fWithNcbirc`.
fn ncbirc_value(section: &str, key: &str) -> Option<String> {
    let mut dirs: Vec<PathBuf> = vec![PathBuf::from(".")];
    for var in ["NCBI", "HOME"] {
        if let Ok(v) = std::env::var(var) {
            dirs.push(PathBuf::from(v));
        }
    }
    let name = if cfg!(windows) { "ncbi.ini" } else { ".ncbirc" };
    for d in dirs {
        let Ok(text) = std::fs::read_to_string(d.join(name)) else { continue };
        let mut cur = String::new();
        for line in text.lines() {
            let l = line.trim();
            if let Some(s) = l.strip_prefix('[').and_then(|s| s.strip_suffix(']')) {
                cur = s.trim().to_ascii_uppercase();
            } else if cur.eq_ignore_ascii_case(section)
                && let Some((k, v)) = l.split_once('=')
                && k.trim().eq_ignore_ascii_case(key)
            {
                return Some(v.trim().to_string());
            }
        }
        return None;
    }
    None
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn revcomp_and_hash() {
        // ACG (0,1,2) -> CGT (1,2,3)
        assert_eq!(reverse_complement(0b00_01_10, 3), 0b01_10_11);
        assert_eq!(reverse_complement(0, 16), u32::MAX);
        // roff + k == 32 shifts by 32: x86 takes the count mod 32
        let (key, chk) = hash_code(0xdead_beef, 20, 12);
        assert_eq!(key, (0xdead_beef >> 12) & 0xfffff);
        assert_eq!(chk, ((0xdead_beefu32 << 12).wrapping_add(0xeef)) as u8);
    }

    #[test]
    fn atoi_like_glibc() {
        assert_eq!(atoi("4294967295"), u32::MAX);
        assert_eq!(atoi("  12abc"), 12);
        assert_eq!(atoi("-1"), u32::MAX);
        assert_eq!(atoi(""), 0);
    }

    fn ascii_stats() -> WmStats {
        // unit 1: A/T count 50, C/G count 5; t_low 10 t_extend 20 t_thr 40 t_high 60
        let text = "##note:test\n1\n0 50\n1 5\n>t_low 10\n>t_extend 20\n>t_threshold 40\n>t_high 60\n";
        WmStats::from_bytes(text.as_bytes()).unwrap()
    }

    #[test]
    fn ascii_and_scores() {
        let s = ascii_stats();
        assert_eq!(s.format(), StatFormat::Ascii);
        assert_eq!(s.thresholds(), (10, 20, 40, 60));
        assert_eq!(s.score(0), 50); // A
        assert_eq!(s.score(3), 50); // T -> canonical A
        assert_eq!(s.score(1), 5); // C: count 5 < t_low -> (10+1)/2
        assert_eq!(s.metadata(), &["##note:test".to_string()]);
    }

    #[test]
    fn mask_windows() {
        let m = WindowMasker::new(ascii_stats());
        // window 5, mean of 5 unit scores: CAAAA = (5+4*50)/5 = 41 >= 40
        // opens; TTTCC/TTCCC (32, 23) extend; N restarts the window
        assert_eq!(m.mask(b"CCCCCAAAAATTTTTCCCCC"), vec![4..16]);
        assert_eq!(m.mask(b"AAAANAAAA"), vec![]);
        assert_eq!(m.mask_query(b"CCAAAAACC", 1..8), vec![1..8]);
        // minus as BLAST: revcomp of [1,9) = GGTTTTTG; TTTTT block at rc 2..7
        // then CAAAA-style edges -> rc 1..8, added to 1 without flipping
        assert_eq!(m.mask_query_blast(b"CCAAAAACCA", 1..9, true), vec![2..9]);
    }
}
