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

use crate::seq::crandom::CRandom;

mod fast;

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
    /// lines before `text` in the file (for the line numbers in errors)
    base: usize,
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
        Reader { lines, at: 0, base: 0 }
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
                    return Err(format!("gap lines ('>?' at line {}) are not supported", self.base + self.at + 1));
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
                return Err(format!("Input doesn't start with a defline or comment around line {}", self.base + self.at));
            }
            if s.starts_with(b">?_") {
                s = [b">".as_slice(), &s[3..]].concat();
            }
            if s.starts_with(b">?") {
                return Err(format!("gap lines ('>?' at line {}) are not supported", self.base + self.at));
            }
            if seq.is_empty() && !plausible(&s) {
                return Err(format!("Near line {}, there's a line that doesn't look like plausible data, but it's \
                                    not marked as defline or comment.", self.base + self.at));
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
            return Err(format!("Expected defline around line {}", self.base + self.at));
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
                resolve(amb, rng.get_or_insert_with(|| CRandom::new(n as u32)))
            }
        };
        out[i / 4] |= b << (6 - 2 * (i % 4));
    }
    let last = out.len() - 1;
    out[last] = (out[last] & !3) | (n & 3) as u8;
    (out, amb_block(n, &runs))
}

/// The base an ambiguous NCBI4na code is stored as: one draw from the
/// sequence's generator.
fn resolve(amb: u8, r: &mut CRandom) -> u8 {
    if amb == 15 {
        return (r.get() & 3) as u8;
    }
    let bits = amb.count_ones();
    let mut pick = r.get() % bits;
    for k in 0..4 {
        if amb & (1 << k) == 0 {
            continue;
        }
        if pick == 0 {
            return k;
        }
        pick -= 1;
    }
    0
}

/// The `.nsq` ambiguity block of a sequence of `n` bases with ambiguity
/// runs `(code, start, end)` (each at most 0xFFF long).
fn amb_block(n: usize, runs: &[(u8, usize, usize)]) -> Vec<u8> {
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
        for &(v, s, e) in runs {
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
    amb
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

include!("consts.rs");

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
/// (by default of `-in`). One thread; [`run`] streams to files.
pub fn build(fasta: &[u8], title: &str, dbname: &str, time: BuildTime) -> Result<(DbFiles, BuildLog), String> {
    let (mut nsq, mut nhr) = (Vec::new(), Vec::new());
    let body = build_into(fasta, 1, &mut nsq, &mut nhr, &|_, _| {})?;
    let rest = finish(&body, title, dbname, time);
    let Body { log, .. } = body;
    Ok((DbFiles { ndb: rest.ndb, nhr, nin: rest.nin, njs: rest.njs, not: rest.not, nsq, ntf: rest.ntf, nto: rest.nto },
        log))
}

/// What the sequence pass leaves for the index files.
struct Body {
    hdr_off: Vec<u32>,
    seq_off: Vec<u32>,
    amb_off: Vec<u32>,
    letters: u64,
    max_len: u32,
    nsq_len: u64,
    nhr_len: u64,
    log: BuildLog,
}

/// The input read per step of the streaming build (the records that end
/// in it are built and written; by default 16 MB per thread, at least
/// 64 MB), and the size of a fast-path piece; `BLAST_RS_MKDB_WINDOW` / `BLAST_RS_MKDB_PIECE`
/// override them (tests).
fn window_piece() -> (usize, usize) {
    let env = |k: &str, d: usize| std::env::var(k).ok().and_then(|v| v.parse().ok()).filter(|&v| v > 0).unwrap_or(d);
    (env("BLAST_RS_MKDB_WINDOW", 0), env("BLAST_RS_MKDB_PIECE", fast::PIECE))
}

/// One record's text (`[start, end)`, from a line starting with `>`, or
/// for the first record from the start of the input) and its plan.
struct Slice {
    start: usize,
    end: usize,
    plan: Plan,
}

enum Plan {
    /// the full reader
    Slow,
    /// the fast path: the defline (as the reader sees it) and the data's
    /// pieces `(from, to)` with their counts
    Fast { defline: Vec<u8>, pieces: Vec<(usize, usize, fast::Count)> },
}

/// A record's results from the parallel pass.
enum Done {
    Skip,
    GapsOnly,
    TooLong,
    Seq { title: Vec<u8>, len: usize, packed: Vec<u8>, amb: Vec<u8> },
    /// the full reader failed (the message is rebuilt with the right line
    /// numbers when it is reported)
    Failed,
}

/// The record starts (`>` at the start of a line, not at 0) in `[a, b)`.
fn starts_in(text: &[u8], a: usize, b: usize, release: &(dyn Fn(usize, usize) + Sync)) -> Vec<usize> {
    use rayon::prelude::*;
    let step = 4 << 20;
    let chunks: Vec<(usize, usize)> = (a..b).step_by(step).map(|s| (s, (s + step).min(b))).collect();
    chunks
        .par_iter()
        .map(|&(s, e)| {
            let v = memchr::memchr_iter(b'>', &text[s..e])
                .map(|i| s + i)
                .filter(|&p| p > 0 && matches!(text[p - 1], b'\n' | b'\r'))
                .collect::<Vec<_>>();
            release(s, e);
            v
        })
        .collect::<Vec<_>>()
        .concat()
}

/// The end of the line starting at `p` and the start of the next.
fn line_at(text: &[u8], p: usize) -> (usize, usize) {
    match text[p..].iter().position(|&c| c == b'\n' || c == b'\r') {
        None => (text.len(), text.len()),
        Some(k) => {
            let e = p + k;
            (e, if text[e] == b'\r' && text.get(e + 1) == Some(&b'\n') { e + 2 } else { e + 1 })
        }
    }
}

/// The fast path's plan for a record's text, or `Slow`.
fn plan(text: &[u8], start: usize, end: usize, piece: usize) -> Plan {
    let s = &text[..end];
    // blank lines before the first defline
    let mut p = start;
    loop {
        if p >= end {
            return Plan::Slow;
        }
        let (e, next) = line_at(s, p);
        if s[p..e].iter().all(|&c| is_space(c)) {
            p = next;
            continue;
        }
        break;
    }
    if s[p] != b'>' || (p > 0 && !matches!(s[p - 1], b'\n' | b'\r')) {
        return Plan::Slow;
    }
    let (e, data) = line_at(s, p);
    let raw = &s[p..e];
    let defline = if raw.starts_with(b">?_") {
        [b">".as_slice(), &raw[3..]].concat()
    } else if raw.starts_with(b">?") {
        return Plan::Slow;
    } else {
        raw.to_vec()
    };
    let pieces = (data..end).step_by(piece).map(|a| (a, (a + piece).min(end), Default::default())).collect();
    Plan::Fast { defline, pieces }
}

/// `CFastaReader::CheckDataLine` on the record's data lines up to the
/// first one with a residue (the fast path has no comment lines).
fn plausible_start(text: &[u8], mut p: usize, end: usize) -> bool {
    let s = &text[..end];
    while p < end {
        let (e, next) = line_at(s, p);
        let (mut a, mut b) = (p, e);
        while a < b && is_space(s[a]) {
            a += 1;
        }
        while b > a && is_space(s[b - 1]) {
            b -= 1;
        }
        if a < b {
            if !plausible(&s[a..b]) {
                return false;
            }
            if s[a..b].iter().any(|&c| fast::TAB[c as usize] != 0) {
                return true;
            }
        }
        p = next;
    }
    true
}

/// The lines before `p` as `CBufferedLineReader` counts them.
fn lines_before(text: &[u8], p: usize) -> usize {
    let t = &text[..p];
    t.iter().enumerate().filter(|&(i, &c)| c == b'\n' || (c == b'\r' && t.get(i + 1) != Some(&b'\n'))).count()
}

/// The sequence pass: reads `text`, writes `.nsq` and `.nhr` as they
/// grow, and calls `release(a, b)` for input it is done with (for now:
/// the build reads a piece once to count it and once to pack it, and the
/// pages read back from the page cache).
fn build_into(text: &[u8], threads: usize, nsq: &mut dyn io::Write, nhr: &mut dyn io::Write,
              release: &(dyn Fn(usize, usize) + Sync)) -> Result<Body, String> {
    use rayon::prelude::*;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build().map_err(|e| e.to_string())?;
    let werr = |e: io::Error| format!("cannot write the database: {e}");
    let mut b = Body { hdr_off: vec![0], seq_off: vec![1], amb_off: Vec::new(), letters: 0, max_len: 0, nsq_len: 1,
                       nhr_len: 0, log: BuildLog { added: 0, skipped: Vec::new() } };
    nsq.write_all(&[0]).map_err(werr)?;
    let mut rec = 0;
    let (window, piece) = window_piece();
    // enough pieces for every thread, little held: 16 MB per thread, at least 64 MB
    let window = if window > 0 { window } else { (16usize << 20) * threads.max(4) };
    let (mut first, mut scanned) = (0usize, 0usize);
    let mut prefix = text.first().is_some_and(|&c| c != b'>');
    while scanned < text.len() {
        let to = (scanned + window).min(text.len());
        let mut bounds = vec![first];
        let mut found = pool.install(|| starts_in(text, scanned, to, release));
        if prefix && !found.is_empty() {
            // lines before the first defline belong to the first record
            // (the reader skips blank and comment lines there, or fails)
            found.remove(0);
            prefix = false;
        }
        bounds.extend(found);
        if to == text.len() {
            bounds.push(to);
        }
        scanned = to;
        first = *bounds.last().unwrap();
        if bounds.len() < 2 {
            continue;
        }
        let mut slices: Vec<Slice> =
            bounds.windows(2).map(|w| Slice { start: w[0], end: w[1], plan: plan(text, w[0], w[1], piece) }).collect();
        // counting pass
        pool.install(|| {
            slices.par_iter_mut().for_each(|s| {
                if let Plan::Fast { pieces, .. } = &mut s.plan {
                    pieces.par_iter_mut().for_each(|(a, e, c)| {
                        *c = fast::count(&text[*a..*e]);
                        release(*a, *e);
                    });
                }
            })
        });
        // each piece's first base and generator
        struct Job {
            slice: usize,
            from: usize,
            to: usize,
            start: usize,
            rng: Option<CRandom>,
        }
        let mut jobs: Vec<Job> = Vec::new();
        let mut lens = vec![0usize; slices.len()];
        for (k, s) in slices.iter_mut().enumerate() {
            let Plan::Fast { pieces, .. } = &s.plan else { continue };
            let data = pieces.first().map_or(s.end, |p| p.0);
            if pieces.iter().any(|p| p.2.special) || !plausible_start(text, data, s.end) {
                s.plan = Plan::Slow;
                continue;
            }
            let n: usize = pieces.iter().map(|p| p.2.res).sum();
            lens[k] = n;
            if n == 0 || n > 0x7fff_ffff {
                continue;
            }
            let any_amb = pieces.iter().any(|p| p.2.amb > 0);
            let mut g = any_amb.then(|| CRandom::new(n as u32));
            let mut start = 0;
            for &(a, e, c) in pieces.iter() {
                let rng = if c.amb > 0 { g.clone() } else { None };
                if let Some(g) = g.as_mut() {
                    for _ in 0..c.amb {
                        g.get();
                    }
                }
                jobs.push(Job { slice: k, from: a, to: e, start, rng });
                start += c.res;
            }
        }
        // packing pass: the fast path's pieces, the full reader's records
        let packed: Vec<fast::Packed> =
            pool.install(|| {
                jobs.par_iter()
                    .map(|j| {
                        let p = fast::pack(&text[j.from..j.to], j.start, j.rng.clone());
                        release(j.from, j.to);
                        p
                    })
                    .collect()
            });
        let mut done: Vec<Done> = pool.install(|| {
            slices
                .par_iter()
                .enumerate()
                .map(|(k, s)| match &s.plan {
                    Plan::Fast { defline, .. } => match lens[k] {
                        0 => Done::Skip,
                        n if n > 0x7fff_ffff => Done::TooLong,
                        n => Done::Seq { title: title_of(defline), len: n, packed: Vec::new(), amb: Vec::new() },
                    },
                    Plan::Slow => match Reader::new(&text[s.start..s.end]).next() {
                        Ok(None) | Ok(Some(Read::Empty)) => Done::Skip,
                        Ok(Some(Read::GapsOnly)) => Done::GapsOnly,
                        Ok(Some(Read::Record(r))) if r.seq.len() > 0x7fff_ffff => Done::TooLong,
                        Ok(Some(Read::Record(r))) => {
                            let (p, a) = pack(&r.seq);
                            Done::Seq { title: title_of(&r.defline), len: r.seq.len(), packed: p, amb: a }
                        }
                        Err(_) => Done::Failed,
                    },
                })
                .collect()
        });
        // the fast records' ambiguity blocks, and their pieces
        let mut packed = packed;
        let mut ranges: Vec<Option<(usize, usize)>> = vec![None; slices.len()];
        let mut at = 0;
        for (k, d) in done.iter_mut().enumerate() {
            let Done::Seq { len, amb, .. } = d else { continue };
            if !matches!(slices[k].plan, Plan::Fast { .. }) {
                continue;
            }
            let first_job = at;
            while at < jobs.len() && jobs[at].slice == k {
                at += 1;
            }
            *amb = amb_block(*len, &fast::cap_runs(packed[first_job..at].iter().map(|p| p.runs.as_slice())));
            ranges[k] = Some((first_job, at));
        }
        // written in order
        for (k, d) in done.into_iter().enumerate() {
            rec += 1;
            let (title, len, packed_seq, amb) = match d {
                Done::Skip => {
                    b.log.skipped.push(rec);
                    continue;
                }
                Done::GapsOnly => return Err(format!("Unable to process sequence for entry [{rec}].")),
                Done::TooLong => return Err("Sequences longer than 2,147,483,647 bases are not supported".into()),
                Done::Failed => {
                    let s = &slices[k];
                    let mut r = Reader::new(&text[s.start..s.end]);
                    r.base = lines_before(text, s.start);
                    return Err(match r.next() {
                        Err(e) => e,
                        Ok(_) => "the FASTA reader failed".into(),
                    });
                }
                Done::Seq { title, len, packed, amb } => (title, len, packed, amb),
            };
            let seq_bytes = match ranges[k] {
                // the pieces in order: a piece starting inside a byte shares
                // it with the piece before (the bases of each OR together)
                Some((j0, j1)) => {
                    let mut carry: Option<u8> = None;
                    let mut wrote = 0u64;
                    for j in j0..j1 {
                        let bytes = std::mem::take(&mut packed[j].bytes);
                        let (start, end) = (jobs[j].start, jobs.get(j + 1).filter(|n| n.slice == k).map_or(len, |n| n.start));
                        let mut body: &[u8] = &bytes;
                        if start % 4 != 0
                            && let Some((&first, rest)) = body.split_first()
                        {
                            carry = Some(carry.unwrap_or(0) | first);
                            body = rest;
                        }
                        if body.is_empty() {
                            // the piece ends inside the shared byte, or completes it
                            if end % 4 == 0
                                && let Some(c) = carry.take()
                            {
                                nsq.write_all(&[c]).map_err(werr)?;
                                wrote += 1;
                            }
                            continue;
                        }
                        // the piece goes past the shared byte: it is complete
                        if let Some(c) = carry.take() {
                            nsq.write_all(&[c]).map_err(werr)?;
                            wrote += 1;
                        }
                        let (full, part) = if end % 4 != 0 { body.split_at(body.len() - 1) } else { (body, &[][..]) };
                        nsq.write_all(full).map_err(werr)?;
                        wrote += full.len() as u64;
                        if let Some(&p) = part.first() {
                            carry = Some(p);
                        }
                    }
                    // the last byte: the bases left over, then n mod 4
                    let last = (carry.unwrap_or(0) & !3) | (len & 3) as u8;
                    nsq.write_all(&[last]).map_err(werr)?;
                    wrote += 1;
                    debug_assert_eq!(wrote, len as u64 / 4 + 1);
                    wrote
                }
                None => {
                    nsq.write_all(&packed_seq).map_err(werr)?;
                    packed_seq.len() as u64
                }
            };
            let oid = b.log.added;
            let h = header(&title, oid);
            nhr.write_all(&h).map_err(werr)?;
            b.nhr_len += h.len() as u64;
            b.nsq_len += seq_bytes;
            b.amb_off.push(b.nsq_len as u32);
            nsq.write_all(&amb).map_err(werr)?;
            b.nsq_len += amb.len() as u64;
            b.seq_off.push(b.nsq_len as u32);
            b.hdr_off.push(b.nhr_len as u32);
            b.letters += len as u64;
            b.max_len = b.max_len.max(len as u32);
            b.log.added += 1;
            if b.nsq_len > 3_000_000_000 || b.nhr_len > 3_000_000_000 {
                return Err("databases of more than one volume are not supported".into());
            }
        }
        release(0, first);
    }
    // (an input without a defline failed in the full reader above)
    if b.log.added == 0 {
        return Err("No sequences added".into());
    }
    Ok(b)
}

/// The index, taxonomy, LMDB and metadata files.
struct Rest {
    ndb: Vec<u8>,
    nin: Vec<u8>,
    njs: Vec<u8>,
    not: Vec<u8>,
    ntf: Vec<u8>,
    nto: Vec<u8>,
}

fn finish(b: &Body, title: &str, dbname: &str, time: BuildTime) -> Rest {
    let n = b.log.added;
    let letters = b.letters;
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
    nin.extend_from_slice(&b.max_len.to_be_bytes());
    for v in b.hdr_off.iter().chain(&b.seq_off).chain(&b.amb_off) {
        nin.extend_from_slice(&v.to_be_bytes());
    }
    nin.extend_from_slice(&b.seq_off.last().unwrap().to_be_bytes());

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

    let total = ndb.len() as u64 + b.nhr_len + nin.len() as u64 + not.len() as u64 + b.nsq_len + ntf.len() as u64
        + nto.len() as u64;
    let njs = format!(
        "{{\n  \"version\": \"1.2\",\n  \"dbname\": \"{name}\",\n  \"dbtype\": \"Nucleotide\",\n  \"db-version\": 5,\n  \
         \"description\": \"{desc}\",\n  \"number-of-letters\": {letters},\n  \"number-of-sequences\": {n},\n  \
         \"last-updated\": \"{date}\",\n  \"number-of-volumes\": 1,\n  \"bytes-total\": {total},\n  \
         \"bytes-to-cache\": {cache},\n  \"files\": [\n    \"{d}.ndb\",\n    \"{d}.nhr\",\n    \"{d}.nin\",\n    \
         \"{d}.not\",\n    \"{d}.nsq\",\n    \"{d}.ntf\",\n    \"{d}.nto\"\n  ]\n}}\n",
        name = json_str(dbname), desc = json_str(title), date = time.njs_date(), cache = nin.len() as u64 + b.nsq_len,
        d = json_str(dbname));
    Rest { ndb, nin, njs: njs.into_bytes(), not, ntf, nto }
}

/// makeblastdb's command line, as RepeatMasker uses it: `-dbtype nucl -in
/// <fasta> [-out <prefix>] [-title <title>] [-blastdb_version 5]`, plus
/// blast-rs's `-num_threads N` (default 1; the database is the same at
/// any N). Streams the input (memory-mapped, its pages released as the
/// build passes them) into the database files; returns makeblastdb's log
/// text. On an error no database file is left behind.
pub fn run(args: &[String], time: BuildTime) -> Result<String, String> {
    let mut opt: std::collections::BTreeMap<&str, &str> = Default::default();
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "-dbtype" | "-in" | "-out" | "-title" | "-blastdb_version" | "-max_file_sz" | "-num_threads" => {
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
    let threads = match opt.get("-num_threads") {
        None => 1,
        Some(v) => v.parse::<usize>().ok().filter(|&t| t > 0).ok_or_else(|| format!("bad -num_threads {v}"))?,
    };
    let input = *opt.get("-in").ok_or("-in is required")?;
    let out = opt.get("-out").copied().unwrap_or(input);
    let title = opt.get("-title").copied().unwrap_or(input);
    let log = build_path(Path::new(input), Path::new(out), title, threads, time)?;
    let mut text = format!("\n\nBuilding a new DB\nNew DB name:   {out}\nNew DB title:  {title}\nSequence type: Nucleotide\n");
    for k in &log.skipped {
        text.push_str(&format!("Ignoring sequence 'lcl|{k}' as it has no sequence data\n"));
    }
    text.push_str(&format!("Adding sequences from FASTA; added {} sequences\n", log.added));
    Ok(text)
}

/// The database of the FASTA file `fasta` at `out` (its files `out.nsq`,
/// `out.nhr`, ...), titled `title`, built on `threads` threads (the same
/// files at any count): what [`run`] does for `-dbtype nucl -in fasta -out
/// out -title title -num_threads threads`, for a library caller. Streams
/// the input (memory-mapped, its pages released as the build passes them);
/// on an error no database file is left behind.
pub fn build_path(fasta: &Path, out: &Path, title: &str, threads: usize, time: BuildTime) -> Result<BuildLog, String> {
    let input = fasta.to_str().ok_or("the FASTA path is not UTF-8")?;
    let out = out.to_str().ok_or("the database path is not UTF-8")?;
    let threads = threads.max(1);
    let dbname = Path::new(out).file_name().and_then(|f| f.to_str()).ok_or("bad -out")?;
    let f = std::fs::File::open(input).map_err(|e| format!("cannot read {input}: {e}"))?;
    let len = f.metadata().map_err(|e| format!("cannot read {input}: {e}"))?.len();
    // SAFETY: the input is read only; a file changed during the build
    // gives a wrong database, as it would for makeblastdb
    let map = if len == 0 { None } else { Some(unsafe { memmap2::Mmap::map(&f) }.map_err(|e| format!("cannot read {input}: {e}"))?) };
    let text: &[u8] = map.as_deref().unwrap_or(&[]);
    let path = |ext: &str| {
        let mut p = std::ffi::OsString::from(out);
        p.push(".");
        p.push(ext);
        std::path::PathBuf::from(p)
    };
    // .nsq and .nhr are written as the build goes, under temporary names
    // until it has succeeded
    let tmp = |ext: &str| {
        let mut p = path(ext).into_os_string();
        p.push(format!(".blast-rs-tmp.{}", std::process::id()));
        std::path::PathBuf::from(p)
    };
    let open = |p: &Path| {
        std::fs::File::create(p).map(|f| io::BufWriter::with_capacity(1 << 20, f)).map_err(|e| format!("cannot write {out}: {e}"))
    };
    let (tsq, thr) = (tmp("nsq"), tmp("nhr"));
    let result = (|| {
        let (mut nsq, mut nhr) = (open(&tsq)?, open(&thr)?);
        // whole pages inside [a, b) dropped from this process (a read-only
        // file mapping: they read back from the page cache or the file)
        let release = |a: usize, b: usize| {
            const PAGE: usize = 1 << 16;
            let (a, b) = (a.div_ceil(PAGE) * PAGE, b / PAGE * PAGE);
            #[cfg(unix)]
            if let Some(m) = &map
                && a < b
            {
                // SAFETY: see above; DONTNEED only drops the pages of this mapping
                let _ = unsafe { m.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, a, b - a) };
            }
        };
        let body = build_into(text, threads, &mut nsq, &mut nhr, &release)?;
        use io::Write;
        nsq.flush().map_err(|e| format!("cannot write {out}: {e}"))?;
        nhr.flush().map_err(|e| format!("cannot write {out}: {e}"))?;
        Ok::<_, String>(body)
    })();
    let body = match result {
        Ok(b) => b,
        Err(e) => {
            let _ = std::fs::remove_file(&tsq);
            let _ = std::fs::remove_file(&thr);
            return Err(e);
        }
    };
    let rest = finish(&body, title, dbname, time);
    let w = |ext: &str, bytes: &[u8]| std::fs::write(path(ext), bytes).map_err(|e| format!("cannot write {out}: {e}"));
    let mv = |from: &Path, ext: &str| std::fs::rename(from, path(ext)).map_err(|e| format!("cannot write {out}: {e}"));
    w("ndb", &rest.ndb)?;
    mv(&thr, "nhr")?;
    w("nin", &rest.nin)?;
    w("njs", &rest.njs)?;
    w("not", &rest.not)?;
    mv(&tsq, "nsq")?;
    w("ntf", &rest.ntf)?;
    w("nto", &rest.nto)?;
    Ok(body.log)
}

#[cfg(test)]
mod build_path_tests {
    use super::*;

    /// `build_path` writes the files `run` does, at any thread count.
    #[test]
    fn build_path_matches_run() {
        let dir = std::env::temp_dir().join(format!("mkdb_build_path_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("in.fa");
        let mut text = String::new();
        for i in 0..300 {
            text.push_str(&format!(">seq{i} words\n"));
            for j in 0..(i % 7 + 1) {
                text.push_str(&"ACGTNRYacgt"[(i + j) % 5..]);
                text.push('\n');
            }
        }
        std::fs::write(&fa, text).unwrap();
        let time = || BuildTime::parse("2026-11-25T12:00").expect("a build time");
        // the same base name in separate directories: byte-comparable files
        let db = |d: &str| {
            std::fs::create_dir_all(dir.join(d)).unwrap();
            dir.join(d).join("db")
        };
        let a = db("run");
        let args: Vec<String> = ["-dbtype", "nucl", "-in", fa.to_str().unwrap(), "-out", a.to_str().unwrap(), "-title", "t"]
            .iter()
            .map(|s| s.to_string())
            .collect();
        run(&args, time()).unwrap();
        for threads in [1, 4] {
            let b = db(&format!("t{threads}"));
            let log = build_path(&fa, &b, "t", threads, time()).unwrap();
            assert_eq!(log.added, 300);
            for ext in ["ndb", "nhr", "nin", "njs", "not", "nsq", "ntf", "nto"] {
                let rd = |p: &std::path::Path| std::fs::read(format!("{}.{ext}", p.display())).unwrap();
                assert!(rd(&a) == rd(&b), "{ext} at {threads} threads");
            }
        }
        let _ = std::fs::remove_dir_all(&dir);
    }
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
