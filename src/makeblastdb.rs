//! `makeblastdb -dbtype nucl` (BLAST 2.17, database version 5), ported so
//! that the database it writes is byte-identical to makeblastdb's: the same
//! eight files with the same bytes, except the build time (`.nin`'s date,
//! `.njs`'s "last-updated"), which makeblastdb itself never repeats.
//!
//! What the port follows (NCBI C++ 2.17 sources):
//! - FASTA reading as `CFastaReader` does with makeblastdb's flags
//!   (`fForceType | fAssumeNuc | fParseGaps | fNoParseID | fQuickIDCheck |
//!   fDisableNoResidues`): comment and blank lines, the "plausible data"
//!   check on a record's first data lines, residues (lower case read as
//!   upper, U kept as U, invalid characters dropped), `;` comments within a
//!   line, hyphens as gaps (Ns), empty records skipped.
//! - Titles: the defline after `>` verbatim, a tab as three spaces, ^A as a
//!   space, any other byte below 0x20 or from 0x7F up as `#` (what the
//!   escape round trip and the ASN.1 VisibleString writer do to them).
//! - Sequence data (`WriteDB_Ncbi4naToBinary`): 2 bits per base, each
//!   ambiguous base replaced by a base it stands for, drawn from NCBI's
//!   `CRandom` seeded with the sequence length; ambiguity runs recorded in
//!   the old or new encoding.
//! - The index (`.nin`), headers (`.nhr`, `Blast-def-line-set` in BER with
//!   the ID `gnl|BL_ORD_ID|<oid>` and taxid 0), the taxonomy files (`.not`,
//!   `.nto`, `.ntf`), the LMDB volume file (`.ndb`) and the JSON metadata
//!   (`.njs`).
//!
//! Not ported (refused with an error rather than written differently):
//! `-parse_seqids`, protein, gap lines (`>?`), masking data, taxids, more
//! than one volume.

use std::{io, path::Path};

/// A database's files, by extension.
pub struct DbFiles {
    pub ndb: Vec<u8>,
    pub nhr: Vec<u8>,
    pub nin: Vec<u8>,
    pub njs: Vec<u8>,
    pub not: Vec<u8>,
    pub nsq: Vec<u8>,
    pub ntf: Vec<u8>,
    pub nto: Vec<u8>,
}

impl DbFiles {
    /// (extension, bytes) of every file.
    pub fn files(&self) -> [(&'static str, &[u8]); 8] {
        [("ndb", &self.ndb), ("nhr", &self.nhr), ("nin", &self.nin), ("njs", &self.njs), ("not", &self.not),
         ("nsq", &self.nsq), ("ntf", &self.ntf), ("nto", &self.nto)]
    }

    /// Write `<prefix>.<ext>` for every file.
    pub fn write(&self, prefix: &Path) -> io::Result<()> {
        for (ext, bytes) in self.files() {
            let mut p = prefix.as_os_str().to_owned();
            p.push(".");
            p.push(ext);
            std::fs::write(p, bytes)?;
        }
        Ok(())
    }
}

/// The build time as makeblastdb records it (local time, to the minute).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BuildTime {
    pub year: i32,
    pub month: u32,
    pub day: u32,
    pub hour: u32,
    pub minute: u32,
}

impl BuildTime {
    /// Now, in local time.
    pub fn now() -> Self {
        use chrono::{Datelike, Timelike};
        let t = chrono::Local::now();
        BuildTime { year: t.year(), month: t.month(), day: t.day(), hour: t.hour(), minute: t.minute() }
    }

    /// From "YYYY-MM-DDTHH:MM" (as `.njs` writes it, seconds optional).
    pub fn parse(s: &str) -> Option<Self> {
        let n = |a: usize, b: usize| s.get(a..b)?.parse::<u32>().ok();
        let t = BuildTime { year: n(0, 4)? as i32, month: n(5, 7)?, day: n(8, 10)?, hour: n(11, 13)?, minute: n(14, 16)? };
        ((1..=12).contains(&t.month) && t.hour < 24 && t.minute < 60).then_some(t)
    }

    /// `.nin`'s date: CTime "b d, Y  " then "H:m P" with a leading 0 removed
    /// ("Oct 1, 2026  3:36 PM").
    fn nin_date(&self) -> String {
        const MON: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
        let h12 = if self.hour % 12 == 0 { 12 } else { self.hour % 12 };
        let t = format!("{h12:02}:{:02} {}", self.minute, if self.hour < 12 { "AM" } else { "PM" });
        let t = t.strip_prefix('0').unwrap_or(&t);
        format!("{} {}, {}  {t}", MON[(self.month - 1) as usize], self.day, self.year)
    }

    /// `.njs`'s "last-updated" (the date above, read back: seconds 0).
    fn njs_date(&self) -> String {
        format!("{:04}-{:02}-{:02}T{:02}:{:02}:00", self.year, self.month, self.day, self.hour, self.minute)
    }
}

/// NCBI's `CRandom` (lagged Fibonacci, `util/random_gen`), seeded.
pub(crate) struct CRandom {
    state: [u32; 33],
    rj: usize,
    rk: usize,
}

impl CRandom {
    pub(crate) fn new(seed: u32) -> Self {
        let mut state = [0u32; 33];
        state[0] = seed;
        for i in 1..33 {
            state[i] = 1103515245u32.wrapping_mul(state[i - 1]).wrapping_add(12345);
        }
        let mut r = CRandom { state, rj: 12, rk: 32 };
        for _ in 0..10 * 33 {
            r.get();
        }
        r
    }

    pub(crate) fn get(&mut self) -> u32 {
        let r = self.state[self.rk].wrapping_add(self.state[self.rj]);
        self.state[self.rk] = r;
        if self.rk == 0 {
            self.rk = 32;
            self.rj = self.rj.wrapping_sub(1);
            if self.rj == usize::MAX {
                self.rj = 32;
            }
        } else {
            self.rk -= 1;
            if self.rj == 0 {
                self.rj = 32;
            } else {
                self.rj -= 1;
            }
        }
        r >> 1
    }
}

/// NCBI4na code (A 1, C 2, G 4, T 8, others the bit sets) of an upper-case
/// IUPAC letter; `None` for anything else.
fn ncbi4na(c: u8) -> Option<u8> {
    Some(match c {
        b'A' => 1,
        b'C' => 2,
        b'M' => 3,
        b'G' => 4,
        b'R' => 5,
        b'S' => 6,
        b'V' => 7,
        b'T' | b'U' => 8,
        b'W' => 9,
        b'Y' => 10,
        b'H' => 11,
        b'K' => 12,
        b'D' => 13,
        b'B' => 14,
        b'N' => 15,
        _ => return None,
    })
}

/// One record as `CFastaReader` reads it.
struct Record {
    /// the defline as `ParseDefLine` sees it (starting with `>`)
    defline: Vec<u8>,
    /// residues (upper case IUPAC) with gaps filled in as `N`
    seq: Vec<u8>,
}

/// What reading a record gives makeblastdb.
enum Read {
    Record(Record),
    /// no sequence data: skipped, as makeblastdb skips it
    Empty,
    /// gaps and no residues: makeblastdb fails on it
    GapsOnly,
}

/// `CFastaReader::CheckDataLine`: a record's data lines before its first
/// residue must look like sequence.
fn plausible(s: &[u8]) -> bool {
    let (mut good, mut bad) = (0usize, 0usize);
    let n = s.len().min(70);
    for &c in &s[..n] {
        if c.is_ascii_alphabetic() || c == b'*' || c == b'-' {
            good += 1;
        } else if c.is_ascii_whitespace() || c == 0x0b || c.is_ascii_digit() {
        } else if c == b';' {
            break;
        } else {
            bad += 1;
        }
    }
    !(bad >= good / 3 && (n > 3 || good == 0 || bad > good))
}

/// `isspace` in the C locale.
fn is_space(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// The FASTA reader: records one at a time.
struct Reader<'a> {
    lines: Vec<&'a [u8]>,
    at: usize,
}

impl<'a> Reader<'a> {
    fn new(text: &'a [u8]) -> Self {
        // CBufferedLineReader: a line ends at \n, \r\n or a lone \r
        let mut lines = Vec::new();
        let (mut start, mut i) = (0, 0);
        while i < text.len() {
            match text[i] {
                b'\n' => {
                    lines.push(&text[start..i]);
                    start = i + 1;
                }
                b'\r' => {
                    lines.push(&text[start..i]);
                    if text.get(i + 1) == Some(&b'\n') {
                        i += 1;
                    }
                    start = i + 1;
                }
                _ => {}
            }
            i += 1;
        }
        if start < text.len() {
            lines.push(&text[start..]);
        }
        Reader { lines, at: 0 }
    }

    /// The next record (`ReadOneSeq` + `AssembleSeq`), or `None` at the end.
    fn next(&mut self) -> Result<Option<Read>, String> {
        if self.at >= self.lines.len() {
            return Ok(None);
        }
        let mut defline: Option<Vec<u8>> = None;
        let mut seq: Vec<u8> = Vec::new();
        // gaps: (position in residues, length, unknown size)
        let mut gaps: Vec<(usize, usize, bool)> = Vec::new();
        let mut gap_len = 0usize;
        // m_SeqData.length() as x_CloseGap sees it, and the current raw line's length
        let mut seqdata_len = 0usize;
        let mut raw_len = 0usize;
        let close_gap = |gap_len: &mut usize, gaps: &mut Vec<(usize, usize, bool)>, pos: usize, seqdata_len: usize,
                         raw_len: usize, at_start: bool| {
            if *gap_len > 0 {
                let mut unknown = false;
                if *gap_len == 1 && (seqdata_len == pos || (seqdata_len == pos + raw_len && at_start)) {
                    unknown = true;
                }
                gaps.push((pos, *gap_len, unknown));
                *gap_len = 0;
            }
        };
        while self.at < self.lines.len() {
            let raw = self.lines[self.at];
            if raw.first() == Some(&b'>') {
                let mut line = raw.to_vec();
                if line.starts_with(b">?_") {
                    line = [b">".as_slice(), &raw[3..]].concat();
                }
                if line.starts_with(b">?") {
                    return Err(format!("gap lines ('>?' at line {}) are not supported", self.at + 1));
                }
                if defline.is_none() {
                    defline = Some(line);
                    self.at += 1;
                    continue;
                }
                break;
            }
            self.at += 1;
            // TruncateSpaces
            let mut a = 0;
            let mut b = raw.len();
            while a < b && is_space(raw[a]) {
                a += 1;
            }
            while b > a && is_space(raw[b - 1]) {
                b -= 1;
            }
            let mut s: Vec<u8> = raw[a..b].to_vec();
            if s.is_empty() || matches!(s[0], b'!' | b'#' | b';') {
                continue;
            }
            if defline.is_none() {
                return Err(format!("Input doesn't start with a defline or comment around line {}", self.at));
            }
            if s.starts_with(b">?_") {
                s = [b">".as_slice(), &s[3..]].concat();
            }
            if s.starts_with(b">?") {
                return Err(format!("gap lines ('>?' at line {}) are not supported", self.at));
            }
            if seq.is_empty() && !plausible(&s) {
                return Err(format!("Near line {}, there's a line that doesn't look like plausible data, but it's \
                                    not marked as defline or comment.", self.at));
            }
            // ParseDataLine
            seqdata_len = seq.len() + s.len();
            raw_len = raw.len();
            let mut pos = 0;
            while pos < s.len() {
                let c = s[pos];
                let up = c.to_ascii_uppercase();
                let residue = matches!(up, b'A' | b'B' | b'C' | b'D' | b'G' | b'H' | b'K' | b'M' | b'N' | b'R' | b'S'
                                       | b'T' | b'U' | b'V' | b'W' | b'Y');
                if residue {
                    let p = seq.len();
                    close_gap(&mut gap_len, &mut gaps, p, seqdata_len, raw_len, pos == 0);
                    seq.push(up);
                } else if c == b'-' {
                    let mut e = pos + 1;
                    while e < s.len() && s[e] == b'-' {
                        e += 1;
                    }
                    gap_len += e - pos;
                    pos = e - 1;
                } else if c == b';' {
                    break;
                }
                // whitespace: skipped; anything else: an invalid residue,
                // ignored (with a warning)
                pos += 1;
            }
            seqdata_len = seq.len();
        }
        let Some(defline) = defline else {
            return Err(format!("Expected defline around line {}", self.at));
        };
        // AssembleSeq: a gap still open ends the sequence
        let p = seq.len();
        close_gap(&mut gap_len, &mut gaps, p, seqdata_len, raw_len, false);
        if gaps.is_empty() {
            return Ok(Some(if seq.is_empty() { Read::Empty } else { Read::Record(Record { defline, seq }) }));
        }
        // an unknown-size gap at the start leaves makeblastdb no sequence
        // data for the record (it is skipped); a sequence of gaps alone
        // makes makeblastdb fail
        if gaps[0].0 == 0 && gaps[0].2 {
            return Ok(Some(Read::Empty));
        }
        if seq.is_empty() {
            return Ok(Some(Read::GapsOnly));
        }
        let total: usize = gaps.iter().map(|g| g.1).sum();
        let mut out = Vec::with_capacity(seq.len() + total);
        let mut at = 0;
        for &(p, len, _) in &gaps {
            out.extend_from_slice(&seq[at..p]);
            out.extend(std::iter::repeat_n(b'N', len));
            at = p;
        }
        out.extend_from_slice(&seq[at..]);
        Ok(Some(Read::Record(Record { defline, seq: out })))
    }
}

/// `NStr::PrintableString` (C language, default mode).
fn printable_string(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len() + 8);
    for i in 0..s.len() {
        let mut c = s[i];
        let mut octal = false;
        match c {
            0x07 => c = b'a',
            0x08 => c = b'b',
            0x0c => c = b'f',
            b'\r' => c = b'r',
            b'\t' => c = b't',
            0x0b => c = b'v',
            b'\n' => c = b'n',
            b'\\' | b'\'' | b'"' => {}
            b'&' => {
                out.push(c);
                continue;
            }
            b'?' => {
                let trigraph = (i > 0 && s[i - 1] == b'?') || (i + 1 < s.len() && s[i + 1] == b'?');
                if !trigraph {
                    out.push(c);
                    continue;
                }
            }
            _ => {
                if (0x20..0x7f).contains(&c) {
                    out.push(c);
                    continue;
                }
                octal = true;
            }
        }
        out.push(b'\\');
        if octal {
            let mut reduce = i == s.len() - 1 || !(b'0'..=b'7').contains(&s[i + 1]);
            let v = c >> 6;
            if v != 0 || !reduce {
                out.push(b'0' + v);
                reduce = false;
            }
            let v = (c >> 3) & 7;
            if v != 0 || !reduce {
                out.push(b'0' + v);
            }
            out.push(b'0' + (c & 7));
        } else {
            out.push(c);
        }
    }
    out
}

/// `NStr::ParseEscapes` (standard range).
fn parse_escapes(s: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    let mut pos = 0;
    while pos < s.len() {
        let c = s[pos];
        if c != b'\\' {
            out.push(c);
            pos += 1;
            continue;
        }
        pos += 1;
        let Some(&e) = s.get(pos) else { break };
        match e {
            b'a' => out.push(0x07),
            b'b' => out.push(0x08),
            b'f' => out.push(0x0c),
            b'n' => out.push(b'\n'),
            b'r' => out.push(b'\r'),
            b't' => out.push(b'\t'),
            b'v' => out.push(0x0b),
            b'x' => {
                let start = pos + 1;
                let mut end = start;
                while end < s.len() && s[end].is_ascii_hexdigit() {
                    end += 1;
                }
                let v = s[start..end].iter().fold(0u32, |v, &d| v.wrapping_mul(16).wrapping_add((d as char).to_digit(16).unwrap()));
                out.push(v as u8);
                pos = end;
                continue;
            }
            b'0'..=b'7' => {
                let mut v = e - b'0';
                let mut p = pos + 1;
                while p < pos + 3 && p < s.len() && (b'0'..=b'7').contains(&s[p]) {
                    v = (v << 3) | (s[p] - b'0');
                    p += 1;
                }
                out.push(v);
                pos = p;
                continue;
            }
            b'\n' => {}
            e => out.push(e),
        }
        pos += 1;
    }
    out
}

/// Replace every occurrence of `from` (left to right, non-overlapping).
fn replace(s: &[u8], from: &[u8], to: &[u8]) -> Vec<u8> {
    let mut out = Vec::with_capacity(s.len());
    let mut i = 0;
    while i < s.len() {
        if s[i..].starts_with(from) {
            out.extend_from_slice(to);
            i += from.len();
        } else {
            out.push(s[i]);
            i += 1;
        }
    }
    out
}

/// A record's title (`x_GetFastaReaderDeflines`): the defline through
/// `PrintableString`, "\\t" replaced by three spaces, `ParseEscapes`, the
/// `>` dropped, ^A as a space and a tab as three spaces; then, as the
/// ASN.1 VisibleString writer does, any byte outside 0x20..0x7E as `#`.
fn title_of(defline: &[u8]) -> Vec<u8> {
    let fasta = parse_escapes(&replace(&printable_string(defline), b"\\t", b"   "));
    let t = replace(&replace(&fasta[1.min(fasta.len())..], b"\x01", b" "), b"\t", b"   ");
    t.into_iter().map(|c| if (0x20..0x7f).contains(&c) { c } else { b'#' }).collect()
}

/// `.nsq` data of one sequence: (packed bases, ambiguity block).
fn pack(seq: &[u8]) -> (Vec<u8>, Vec<u8>) {
    let n = seq.len();
    let mut out = vec![0u8; n / 4 + 1];
    let mut rng: Option<CRandom> = None;
    // ambiguity runs: (code, start, end)
    let mut runs: Vec<(u8, usize, usize)> = Vec::new();
    for (i, &c) in seq.iter().enumerate() {
        let code = ncbi4na(c).expect("residues are IUPAC");
        let b = match code {
            1 => 0,
            2 => 1,
            4 => 2,
            8 => 3,
            amb => {
                match runs.last_mut() {
                    Some(r) if r.0 == amb && r.2 == i && r.2 - r.1 < 0xFFF => r.2 += 1,
                    _ => runs.push((amb, i, i + 1)),
                }
                let r = rng.get_or_insert_with(|| CRandom::new(n as u32));
                if amb == 15 {
                    (r.get() & 3) as u8
                } else {
                    let bits = amb.count_ones();
                    let mut pick = r.get() % bits;
                    let mut v = 0u8;
                    for k in 0..4 {
                        if amb & (1 << k) == 0 {
                            continue;
                        }
                        if pick == 0 {
                            v = k;
                            break;
                        }
                        pick -= 1;
                    }
                    v
                }
            }
        };
        out[i / 4] |= b << (6 - 2 * (i % 4));
    }
    let last = out.len() - 1;
    out[last] = (out[last] & !3) | (n & 3) as u8;
    let mut amb = Vec::new();
    if runs.is_empty() && n <= 2 {
        // CFastaReader packs a clean sequence of 1 or 2 bases as NCBI4na
        // (no smaller than NCBI2na), and makeblastdb writes the ambiguity
        // count of every NCBI4na sequence, here 0
        amb.extend_from_slice(&0u32.to_be_bytes());
    } else if !runs.is_empty() {
        let new_format = n > 0xFFFFFF || runs.iter().any(|r| r.2 - r.1 > 0xF);
        let words = if new_format { 0x8000_0000 | (runs.len() as u32 * 2) } else { runs.len() as u32 };
        amb.extend_from_slice(&words.to_be_bytes());
        for &(v, s, e) in &runs {
            let lm1 = (e - s - 1) as u32;
            if new_format {
                amb.extend_from_slice(&[(v << 4) | (lm1 >> 8) as u8, (lm1 & 0xFF) as u8, 0, 0]);
                amb.extend_from_slice(&(s as u32).to_be_bytes());
            } else {
                amb.push((v << 4) | lm1 as u8);
                amb.extend_from_slice(&(s as u32).to_be_bytes()[1..]);
            }
        }
    }
    (out, amb)
}

/// BER INTEGER contents (minimal two's complement).
fn ber_int(out: &mut Vec<u8>, v: i64) {
    let b = v.to_be_bytes();
    let mut i = 0;
    while i < 7 && ((b[i] == 0 && b[i + 1] & 0x80 == 0) || (b[i] == 0xFF && b[i + 1] & 0x80 != 0)) {
        i += 1;
    }
    out.push(0x02);
    out.push((8 - i) as u8);
    out.extend_from_slice(&b[i..]);
}

/// BER VisibleString (definite length).
fn ber_string(out: &mut Vec<u8>, s: &[u8]) {
    out.push(0x1a);
    let n = s.len();
    if n < 0x80 {
        out.push(n as u8);
    } else {
        let lb = n.to_be_bytes();
        let skip = lb.iter().take_while(|&&b| b == 0).count();
        out.push(0x80 | (8 - skip) as u8);
        out.extend_from_slice(&lb[skip..]);
    }
    out.extend_from_slice(s);
}

/// One `.nhr` entry: Blast-def-line-set { { title, seqid { general {
/// db "BL_ORD_ID", tag id <oid> } }, taxid 0 } }.
fn header(title: &[u8], oid: usize) -> Vec<u8> {
    let mut h = vec![0x30, 0x80, 0x30, 0x80, 0xa0, 0x80];
    ber_string(&mut h, title);
    h.extend_from_slice(&[0x00, 0x00, 0xa1, 0x80, 0x30, 0x80, 0xaa, 0x80, 0x30, 0x80, 0xa0, 0x80]);
    ber_string(&mut h, b"BL_ORD_ID");
    h.extend_from_slice(&[0x00, 0x00, 0xa1, 0x80, 0xa0, 0x80]);
    ber_int(&mut h, oid as i64);
    h.extend_from_slice(&[0; 12]);
    h.extend_from_slice(&[0xa2, 0x80]);
    ber_int(&mut h, 0);
    h.extend_from_slice(&[0; 6]);
    h
}

include!("makeblastdb_consts.rs");

/// An LMDB leaf page holding one node: key = u32 0, `data`.
fn lmdb_leaf(pgno: u64, data: &[u8]) -> Vec<u8> {
    let mut p = vec![0u8; 4096];
    let size = (8 + 4 + data.len() + 1) & !1;
    let upper = 4096 - size;
    p[..8].copy_from_slice(&pgno.to_le_bytes());
    p[10..12].copy_from_slice(&2u16.to_le_bytes());
    p[12..14].copy_from_slice(&18u16.to_le_bytes());
    p[14..16].copy_from_slice(&(upper as u16).to_le_bytes());
    p[16..18].copy_from_slice(&(upper as u16).to_le_bytes());
    p[upper..upper + 2].copy_from_slice(&(data.len() as u16).to_le_bytes());
    p[upper + 6..upper + 8].copy_from_slice(&4u16.to_le_bytes());
    p[upper + 12..upper + 12 + data.len()].copy_from_slice(data);
    p
}

fn sparse(len: usize, runs: &[(usize, &[u8])]) -> Vec<u8> {
    let mut v = vec![0u8; len];
    for &(off, b) in runs {
        v[off..off + b.len()].copy_from_slice(b);
    }
    v
}

/// JSON string contents.
fn json_str(s: &str) -> String {
    let mut o = String::new();
    for c in s.chars() {
        match c {
            '"' => o.push_str("\\\""),
            '\\' => o.push_str("\\\\"),
            '\n' => o.push_str("\\n"),
            '\t' => o.push_str("\\t"),
            '\r' => o.push_str("\\r"),
            c if (c as u32) < 0x20 => o.push_str(&format!("\\u{:04x}", c as u32)),
            c => o.push(c),
        }
    }
    o
}

/// What a build reports (makeblastdb's log lines).
pub struct BuildLog {
    pub added: usize,
    /// records skipped for having no sequence data (1-based record numbers)
    pub skipped: Vec<usize>,
}

/// Build the database for `fasta`: `title` is makeblastdb's `-title` (by
/// default the `-in` argument as given), `dbname` the base name of `-out`
/// (by default of `-in`).
pub fn build(fasta: &[u8], title: &str, dbname: &str, time: BuildTime) -> Result<(DbFiles, BuildLog), String> {
    let mut reader = Reader::new(fasta);
    let mut nhr = Vec::new();
    let mut nsq = vec![0u8];
    let (mut hdr_off, mut seq_off, mut amb_off) = (vec![0u32], vec![1u32], Vec::new());
    let (mut letters, mut max_len) = (0u64, 0u32);
    let mut log = BuildLog { added: 0, skipped: Vec::new() };
    let mut rec = 0;
    while let Some(r) = reader.next()? {
        rec += 1;
        let r = match r {
            Read::Record(r) => r,
            Read::Empty => {
                log.skipped.push(rec);
                continue;
            }
            Read::GapsOnly => return Err(format!("Unable to process sequence for entry [{rec}].")),
        };
        if r.seq.len() > 0x7fff_ffff {
            return Err("Sequences longer than 2,147,483,647 bases are not supported".into());
        }
        let oid = log.added;
        nhr.extend_from_slice(&header(&title_of(&r.defline), oid));
        let (packed, amb) = pack(&r.seq);
        nsq.extend_from_slice(&packed);
        amb_off.push(nsq.len() as u32);
        nsq.extend_from_slice(&amb);
        seq_off.push(nsq.len() as u32);
        hdr_off.push(nhr.len() as u32);
        letters += r.seq.len() as u64;
        max_len = max_len.max(r.seq.len() as u32);
        log.added += 1;
        if nsq.len() > 3_000_000_000 || nhr.len() > 3_000_000_000 {
            return Err("databases of more than one volume are not supported".into());
        }
    }
    let n = log.added;
    if n == 0 {
        return Err("No sequences added".into());
    }

    // .nin
    let lmdb = format!("{dbname}.ndb");
    let mut date = time.nin_date();
    while (40 + title.len() + lmdb.len() + date.len()) & 7 != 0 {
        date.push('\0');
    }
    let mut nin = Vec::new();
    let s = |v: &mut Vec<u8>, x: &[u8]| {
        v.extend_from_slice(&(x.len() as u32).to_be_bytes());
        v.extend_from_slice(x);
    };
    nin.extend_from_slice(&5u32.to_be_bytes());
    nin.extend_from_slice(&0u32.to_be_bytes());
    nin.extend_from_slice(&0u32.to_be_bytes());
    s(&mut nin, title.as_bytes());
    s(&mut nin, lmdb.as_bytes());
    s(&mut nin, date.as_bytes());
    nin.extend_from_slice(&(n as u32).to_be_bytes());
    nin.extend_from_slice(&letters.to_le_bytes());
    nin.extend_from_slice(&max_len.to_be_bytes());
    for v in hdr_off.iter().chain(&seq_off).chain(&amb_off) {
        nin.extend_from_slice(&v.to_be_bytes());
    }
    nin.extend_from_slice(&seq_off.last().unwrap().to_be_bytes());

    // taxonomy: every sequence has taxid 0
    let mut not = Vec::with_capacity(8 + 12 * n);
    not.extend_from_slice(&(n as u64).to_le_bytes());
    for k in 1..=n {
        not.extend_from_slice(&(k as u64).to_le_bytes());
    }
    not.resize(not.len() + 4 * n, 0);
    let mut nto = Vec::with_capacity(4 + 4 * n);
    nto.extend_from_slice(&(n as u32).to_le_bytes());
    for k in 0..n {
        nto.extend_from_slice(&(k as u32).to_le_bytes());
    }
    let ntf = sparse(NTF_LEN, NTF);

    // .ndb: the constant pages, then volname and volinfo
    let mut ndb = sparse(3 * 4096, NDB_HEAD);
    ndb.extend_from_slice(&lmdb_leaf(3, dbname.as_bytes()));
    ndb.extend_from_slice(&lmdb_leaf(4, &(n as u32).to_le_bytes()));

    let total = ndb.len() + nhr.len() + nin.len() + not.len() + nsq.len() + ntf.len() + nto.len();
    let njs = format!(
        "{{\n  \"version\": \"1.2\",\n  \"dbname\": \"{name}\",\n  \"dbtype\": \"Nucleotide\",\n  \"db-version\": 5,\n  \
         \"description\": \"{desc}\",\n  \"number-of-letters\": {letters},\n  \"number-of-sequences\": {n},\n  \
         \"last-updated\": \"{date}\",\n  \"number-of-volumes\": 1,\n  \"bytes-total\": {total},\n  \
         \"bytes-to-cache\": {cache},\n  \"files\": [\n    \"{d}.ndb\",\n    \"{d}.nhr\",\n    \"{d}.nin\",\n    \
         \"{d}.not\",\n    \"{d}.nsq\",\n    \"{d}.ntf\",\n    \"{d}.nto\"\n  ]\n}}\n",
        name = json_str(dbname), desc = json_str(title), date = time.njs_date(), cache = nin.len() + nsq.len(),
        d = json_str(dbname));
    Ok((DbFiles { ndb, nhr, nin, njs: njs.into_bytes(), not, nsq, ntf, nto }, log))
}

/// makeblastdb's command line, as RepeatMasker uses it: `-dbtype nucl -in
/// <fasta> [-out <prefix>] [-title <title>] [-blastdb_version 5]`. Builds
/// and writes the database; returns makeblastdb's log text.
pub fn run(args: &[String], time: BuildTime) -> Result<String, String> {
    let mut opt: std::collections::BTreeMap<&str, &str> = Default::default();
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-dbtype" | "-in" | "-out" | "-title" | "-blastdb_version" | "-max_file_sz" => {
                let v = args.get(i + 1).ok_or_else(|| format!("{a} needs a value"))?;
                opt.insert(a, v);
                i += 2;
            }
            _ => return Err(format!("makeblastdb option {a} is not supported")),
        }
    }
    match opt.get("-dbtype") {
        Some(&"nucl") => {}
        Some(t) => return Err(format!("-dbtype {t} is not supported (only nucl)")),
        None => return Err("-dbtype nucl is required".into()),
    }
    if let Some(v) = opt.get("-blastdb_version").filter(|&&v| v != "5") {
        return Err(format!("-blastdb_version {v} is not supported (only 5)"));
    }
    let input = *opt.get("-in").ok_or("-in is required")?;
    let out = opt.get("-out").copied().unwrap_or(input);
    let title = opt.get("-title").copied().unwrap_or(input);
    let fasta = std::fs::read(input).map_err(|e| format!("cannot read {input}: {e}"))?;
    let dbname = Path::new(out).file_name().and_then(|f| f.to_str()).ok_or("bad -out")?;
    let (files, log) = build(&fasta, title, dbname, time)?;
    if let Some(v) = opt.get("-max_file_sz") {
        let _ = v; // one volume always; larger inputs are refused in build
    }
    files.write(Path::new(out)).map_err(|e| format!("cannot write {out}: {e}"))?;
    let mut text = format!("\n\nBuilding a new DB\nNew DB name:   {out}\nNew DB title:  {title}\nSequence type: Nucleotide\n");
    for k in &log.skipped {
        text.push_str(&format!("Ignoring sequence 'lcl|{k}' as it has no sequence data\n"));
    }
    text.push_str(&format!("Adding sequences from FASTA; added {} sequences\n", log.added));
    Ok(text)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn dates() {
        let t = BuildTime { year: 2026, month: 10, day: 1, hour: 15, minute: 36 };
        assert_eq!(t.nin_date(), "Oct 1, 2026  3:36 PM");
        assert_eq!(t.njs_date(), "2026-10-01T15:36:00");
        let m = BuildTime { hour: 0, minute: 5, ..t };
        assert_eq!(m.nin_date(), "Oct 1, 2026  12:05 AM");
        let noon = BuildTime { hour: 12, ..t };
        assert_eq!(noon.nin_date(), "Oct 1, 2026  12:36 PM");
    }

    #[test]
    fn one_sequence_matches_makeblastdb() {
        // makeblastdb -dbtype nucl -in ../one.fa -out x on ">one\nACGTNACGT\n"
        let t = BuildTime { year: 2026, month: 10, day: 1, hour: 15, minute: 36 };
        let (f, _) = build(b">one\nACGTNACGT\n", "../one.fa", "x", t).unwrap();
        assert_eq!(f.nsq, [0x00, 0x1b, 0x86, 0xc1, 0x00, 0x00, 0x00, 0x01, 0xf0, 0x00, 0x00, 0x04]);
        assert_eq!(f.not, [1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(f.nto, [1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(f.nhr.len(), 0x42);
        assert_eq!(f.nin.len(), 0x68);
    }
}
