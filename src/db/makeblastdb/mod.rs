//! Port of `makeblastdb -dbtype nucl` from BLAST 2.17, database version 5
//! (the default) or 4 (`-blastdb_version 4`). The files it writes match
//! makeblastdb's byte for byte, apart from the build time in .nin and .njs.
//! Version 5 writes .ndb .nhr .nin .njs .not .nsq .ntf .nto, version 4 only
//! .nhr .nin .njs .nsq. An existing database of the same name is deleted
//! first, as makeblastdb does. [`build_path`] (and so [`run`]) also writes
//! the blast-rs sidecar `<out>.blastrs.arrow` (see `crate::db::sidecar`),
//! which NCBI tools ignore.
//!
//! FASTA is read as `CFastaReader` reads it with makeblastdb's flags
//! (`fForceType | fAssumeNuc | fParseGaps | fNoParseID | fQuickIDCheck |
//! fDisableNoResidues`). Sequence data follows `WriteDB_Ncbi4naToBinary`,
//! where each ambiguous base is replaced by a base drawn from NCBI's `CRandom`
//! seeded with the sequence length.
//!
//! `-parse_seqids` (version 4 only) stores each defline's id and writes the
//! id indexes (.nog, .nni/.nnd for GIs, .nsi/.nsd for the others); see
//! `ids.rs` for the ids it accepts.
//!
//! Refused with an error: -parse_seqids with version 5, ids `ids.rs` does
//! not accept, protein, gap lines (`>?`), masking data, taxids and more than
//! one volume.

use std::{io, path::Path};

use crate::seq::crandom::CRandom;

mod fast;
pub(crate) mod ids;

/// A database's files by extension, sorted by extension.
pub struct DbFiles(pub Vec<(&'static str, Vec<u8>)>);

impl DbFiles {
    /// The file with extension `ext` (without the dot).
    pub fn get(&self, ext: &str) -> Option<&[u8]> {
        self.0.iter().find(|(e, _)| *e == ext).map(|(_, b)| b.as_slice())
    }

    /// Writes `<prefix>.<ext>` for every file.
    pub fn write(&self, prefix: &Path) -> io::Result<()> {
        for (ext, bytes) in &self.0 {
            let mut p = prefix.as_os_str().to_owned();
            p.push(".");
            p.push(ext);
            std::fs::write(p, bytes)?;
        }
        Ok(())
    }
}

/// What to build: the database version (4 or 5), and whether to parse
/// sequence ids (`-parse_seqids`, version 4 only).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Opts {
    pub version: u32,
    pub parse_seqids: bool,
}

impl Default for Opts {
    fn default() -> Self {
        Opts { version: 5, parse_seqids: false }
    }
}

/// Extensions `CSeqDB::DeleteBlastDb` removes (seqdbcommon.cpp), as
/// makeblastdb does before writing a database of the same name.
const DB_EXTENSIONS: &[&str] = &["nal", "nin", "nhr", "nsq", "nni", "nnd", "nsi", "nsd", "npi", "npd", "njs", "naa", "nab",
                                 "nac", "nog", "nhi", "nhd", "nti", "ntd", "nxm", "ndb", "nos", "not", "ntf", "nto",
                                 // blast-rs's own sidecar
                                 "blastrs.arrow"];

/// Build time in local time, to the minute, as makeblastdb records it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct BuildTime {
    pub year: i32,
    pub month: u32,
    pub day: u32,
    pub hour: u32,
    pub minute: u32,
}

impl BuildTime {
    pub fn now() -> Self {
        use chrono::{Datelike, Timelike};
        let t = chrono::Local::now();
        BuildTime { year: t.year(), month: t.month(), day: t.day(), hour: t.hour(), minute: t.minute() }
    }

    /// Parses "YYYY-MM-DDTHH:MM" as .njs writes it. Seconds are optional.
    pub fn parse(s: &str) -> Option<Self> {
        let n = |a: usize, b: usize| s.get(a..b)?.parse::<u32>().ok();
        let t = BuildTime { year: n(0, 4)? as i32, month: n(5, 7)?, day: n(8, 10)?, hour: n(11, 13)?, minute: n(14, 16)? };
        ((1..=12).contains(&t.month) && t.hour < 24 && t.minute < 60).then_some(t)
    }

    /// CTime format "b d, Y  H:m P" without the hour's leading 0, e.g.
    /// "Oct 1, 2026  3:36 PM".
    fn nin_date(&self) -> String {
        const MON: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
        let h12 = if self.hour % 12 == 0 { 12 } else { self.hour % 12 };
        let t = format!("{h12:02}:{:02} {}", self.minute, if self.hour < 12 { "AM" } else { "PM" });
        let t = t.strip_prefix('0').unwrap_or(&t);
        format!("{} {}, {}  {t}", MON[(self.month - 1) as usize], self.day, self.year)
    }

    /// The .nin date read back, so seconds are always 0.
    fn njs_date(&self) -> String {
        format!("{:04}-{:02}-{:02}T{:02}:{:02}:00", self.year, self.month, self.day, self.hour, self.minute)
    }
}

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

struct Record {
    /// Starts with `>`, as `ParseDefLine` sees it.
    defline: Vec<u8>,
    /// Upper-case IUPAC with gaps filled in as N.
    seq: Vec<u8>,
}

enum Read {
    Record(Record),
    /// No sequence data, with the record's defline. makeblastdb skips the
    /// record.
    Empty(Vec<u8>),
    /// Gaps but no residues. makeblastdb fails on it.
    GapsOnly,
}

/// `CFastaReader::CheckDataLine`, applied to data lines before the first residue.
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

struct Reader<'a> {
    lines: Vec<&'a [u8]>,
    at: usize,
    /// Lines before `text` in the file, for line numbers in errors.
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

    /// `ReadOneSeq` and `AssembleSeq`. Returns `None` at the end.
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
                // whitespace and invalid residues are skipped
                pos += 1;
            }
            seqdata_len = seq.len();
        }
        let Some(defline) = defline else {
            return Err(format!("Expected defline around line {}", self.base + self.at));
        };
        // AssembleSeq closes a gap still open at the end
        let p = seq.len();
        close_gap(&mut gap_len, &mut gaps, p, seqdata_len, raw_len, false);
        if gaps.is_empty() {
            return Ok(Some(if seq.is_empty() { Read::Empty(defline) } else { Read::Record(Record { defline, seq }) }));
        }
        // An unknown-size gap at the start leaves makeblastdb no sequence
        // data, so the record is skipped. Gaps alone make makeblastdb fail.
        if gaps[0].0 == 0 && gaps[0].2 {
            return Ok(Some(Read::Empty(defline)));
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

/// A record's title as `x_GetFastaReaderDeflines` derives it from the
/// defline. Bytes outside 0x20..0x7E become `#`, as the ASN.1 VisibleString
/// writer writes them.
fn title_of(defline: &[u8]) -> Vec<u8> {
    let fasta = parse_escapes(&replace(&printable_string(defline), b"\\t", b"   "));
    let t = replace(&replace(&fasta[1.min(fasta.len())..], b"\x01", b" "), b"\t", b"   ");
    t.into_iter().map(|c| if (0x20..0x7f).contains(&c) { c } else { b'#' }).collect()
}

/// One sequence's .nsq data as (packed bases, ambiguity block).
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

/// Picks the stored base for an ambiguous NCBI4na code with one draw from
/// the sequence's generator.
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

/// The .nsq ambiguity block for runs `(code, start, end)`, each at most
/// 0xFFF long.
fn amb_block(n: usize, runs: &[(u8, usize, usize)]) -> Vec<u8> {
    let mut amb = Vec::new();
    if runs.is_empty() && n <= 2 {
        // CFastaReader packs a clean sequence of 1 or 2 bases as NCBI4na,
        // since NCBI2na is no smaller, and makeblastdb writes an ambiguity
        // count (0) for every NCBI4na sequence.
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

/// BER INTEGER in minimal two's complement.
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

/// One .nhr entry with the title, id `gnl|BL_ORD_ID|<oid>` and taxid 0.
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

/// An LMDB leaf page holding one node with key u32 0.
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

/// What makeblastdb's log lines report.
pub struct BuildLog {
    pub added: usize,
    /// A database of the same name existed and was deleted first.
    pub deleted_existing: bool,
    /// The ids of records skipped for having no sequence data, as the log
    /// prints them (`lcl|<record number>` without -parse_seqids).
    pub skipped: Vec<String>,
}

/// Builds the database for `fasta` in memory on one thread. `title` is
/// makeblastdb's -title and `dbname` the base name of -out. [`run`] streams
/// to files instead.
pub fn build(fasta: &[u8], title: &str, dbname: &str, time: BuildTime) -> Result<(DbFiles, BuildLog), String> {
    build_with(fasta, title, dbname, time, Opts::default())
}

/// [`build`] with options.
pub fn build_with(fasta: &[u8], title: &str, dbname: &str, time: BuildTime, o: Opts)
                  -> Result<(DbFiles, BuildLog), String> {
    let (mut nsq, mut nhr) = (Vec::new(), Vec::new());
    let mut body = build_into(fasta, 1, &mut nsq, &mut nhr, &|_, _| {}, o.parse_seqids)?;
    let mut files = finish(&mut body, title, dbname, time, o);
    files.push(("nhr", nhr));
    files.push(("nsq", nsq));
    files.sort_by_key(|f| f.0);
    let Body { log, .. } = body;
    Ok((DbFiles(files), log))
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
    /// With -parse_seqids.
    ids: Option<IdData>,
}

/// What -parse_seqids collects for the id indexes.
#[derive(Default)]
struct IdData {
    /// Upper-case ids of the records added, for the duplicate check.
    labels: std::collections::HashSet<String>,
    /// Per OID its GI.
    gis: Vec<Option<u32>>,
    gi_pairs: Vec<(u32, u32)>,
    keys: Vec<(Vec<u8>, u32)>,
    /// Bytes of the string index data so far.
    key_bytes: u64,
}

/// Input window per step of the streaming build and fast-path piece size.
/// BLAST_RS_MKDB_WINDOW and BLAST_RS_MKDB_PIECE override them for tests.
fn window_piece() -> (usize, usize) {
    let env = |k: &str, d: usize| std::env::var(k).ok().and_then(|v| v.parse().ok()).filter(|&v| v > 0).unwrap_or(d);
    (env("BLAST_RS_MKDB_WINDOW", 0), env("BLAST_RS_MKDB_PIECE", fast::PIECE))
}

/// One record's text `[start, end)` and its plan. The first record starts
/// at the start of the input, the others at a line starting with `>`.
struct Slice {
    start: usize,
    end: usize,
    plan: Plan,
}

enum Plan {
    /// Use the full reader.
    Slow,
    /// Pieces are `(from, to)` with their counts.
    Fast { defline: Vec<u8>, pieces: Vec<(usize, usize, fast::Count)> },
}

enum Done {
    /// No sequence data; the id when -parse_seqids is on.
    Skip(Option<ids::WId>),
    /// -parse_seqids refused the record's id.
    BadId(String),
    GapsOnly,
    TooLong,
    Seq { title: Vec<u8>, id: Option<ids::WId>, len: usize, packed: Vec<u8>, amb: Vec<u8> },
    /// The full reader failed. The message is rebuilt with correct line
    /// numbers when reported.
    Failed,
}

/// Record starts in `[a, b)`, i.e. `>` at a line start other than 0.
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

/// (end of the line starting at `p`, start of the next line).
fn line_at(text: &[u8], p: usize) -> (usize, usize) {
    match text[p..].iter().position(|&c| c == b'\n' || c == b'\r') {
        None => (text.len(), text.len()),
        Some(k) => {
            let e = p + k;
            (e, if text[e] == b'\r' && text.get(e + 1) == Some(&b'\n') { e + 2 } else { e + 1 })
        }
    }
}

fn plan(text: &[u8], start: usize, end: usize, piece: usize) -> Plan {
    let s = &text[..end];
    // skip blank lines before the first defline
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

/// `CFastaReader::CheckDataLine` on data lines up to the first with a
/// residue. Fast-path records have no comment lines.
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

/// The sequence pass. Reads `text`, writes .nsq and .nhr as they grow, and
/// calls `release(a, b)` for input it is done with. Each piece is read twice,
/// to count and to pack, so released pages are read back from the page cache.
fn build_into(text: &[u8], threads: usize, nsq: &mut dyn io::Write, nhr: &mut dyn io::Write,
              release: &(dyn Fn(usize, usize) + Sync), parse_seqids: bool) -> Result<Body, String> {
    use rayon::prelude::*;
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads.max(1)).build().map_err(|e| e.to_string())?;
    let werr = |e: io::Error| format!("cannot write the database: {e}");
    let mut b = Body { hdr_off: vec![0], seq_off: vec![1], amb_off: Vec::new(), letters: 0, max_len: 0, nsq_len: 1,
                       nhr_len: 0, log: BuildLog { added: 0, deleted_existing: false, skipped: Vec::new() },
                       ids: parse_seqids.then(IdData::default) };
    // the stored title, and with -parse_seqids the id
    let ided = |defline: &[u8]| -> Result<(Option<ids::WId>, Vec<u8>), String> {
        let t = title_of(defline);
        if !parse_seqids {
            return Ok((None, t));
        }
        let (id, t) = ids::parse_defline(defline, &t)?;
        Ok((Some(id), t))
    };
    nsq.write_all(&[0]).map_err(werr)?;
    let mut rec = 0;
    let (window, piece) = window_piece();
    // 16 MB per thread, at least 64 MB, so every thread has pieces
    let window = if window > 0 { window } else { (16usize << 20) * threads.max(4) };
    let (mut first, mut scanned) = (0usize, 0usize);
    let mut prefix = text.first().is_some_and(|&c| c != b'>');
    while scanned < text.len() {
        let to = (scanned + window).min(text.len());
        let mut bounds = vec![first];
        let mut found = pool.install(|| starts_in(text, scanned, to, release));
        if prefix && !found.is_empty() {
            // Lines before the first defline belong to the first record. The
            // reader skips blank and comment lines there or fails.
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
        // packing pass over fast-path pieces and full-reader records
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
                    Plan::Fast { defline, .. } => match (lens[k], ided(defline)) {
                        (_, Err(e)) => Done::BadId(e),
                        (0, Ok((id, _))) => Done::Skip(id),
                        (n, _) if n > 0x7fff_ffff => Done::TooLong,
                        (n, Ok((id, title))) => Done::Seq { title, id, len: n, packed: Vec::new(), amb: Vec::new() },
                    },
                    Plan::Slow => match Reader::new(&text[s.start..s.end]).next() {
                        Ok(None) => Done::Skip(None),
                        Ok(Some(Read::Empty(d))) => match ided(&d) {
                            Ok((id, _)) => Done::Skip(id),
                            Err(e) => Done::BadId(e),
                        },
                        Ok(Some(Read::GapsOnly)) => Done::GapsOnly,
                        Ok(Some(Read::Record(r))) if r.seq.len() > 0x7fff_ffff => Done::TooLong,
                        Ok(Some(Read::Record(r))) => match ided(&r.defline) {
                            Ok((id, title)) => {
                                let (p, a) = pack(&r.seq);
                                Done::Seq { title, id, len: r.seq.len(), packed: p, amb: a }
                            }
                            Err(e) => Done::BadId(e),
                        },
                        Err(_) => Done::Failed,
                    },
                })
                .collect()
        });
        // ambiguity blocks of the fast-path records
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
            let (title, id, len, packed_seq, amb) = match d {
                Done::Skip(id) => {
                    b.log.skipped.push(id.map_or_else(|| format!("lcl|{rec}"), |i| i.fasta()));
                    continue;
                }
                Done::BadId(e) => return Err(e),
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
                Done::Seq { title, id, len, packed, amb } => (title, id, len, packed, amb),
            };
            let seq_bytes = match ranges[k] {
                // A piece starting inside a byte shares it with the piece
                // before, and their bases are ORed together.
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
                        // the piece goes past the shared byte, so that byte is complete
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
                    // last byte holds the leftover bases and n mod 4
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
            let h = match (&id, b.ids.as_mut()) {
                (Some(id), Some(d)) => {
                    let label = id.label();
                    if d.labels.contains(&label) {
                        return Err(format!("Error: Duplicate seq_ids are found: \n{label}"));
                    }
                    d.labels.insert(label);
                    d.gis.push(id.gi());
                    if let Some(g) = id.gi() {
                        d.gi_pairs.push((g, oid as u32));
                    }
                    for k in id.string_keys() {
                        // key, 0x02, the OID in decimal, newline
                        d.key_bytes += (k.len() + 2 + oid.to_string().len()) as u64;
                        d.keys.push((k.into_bytes(), oid as u32));
                    }
                    // makeblastdb starts a new volume before an id index
                    // outgrows the file size limit (CWriteDB_Isam::CanFit)
                    if d.key_bytes + (d.keys.len() as u64 + 1) * 1024 >= 3_000_000_000
                        || 8 * (d.gi_pairs.len() as u64 + 1) >= 3_000_000_000
                    {
                        return Err("databases of more than one volume are not supported".into());
                    }
                    ids::header(&title, id)
                }
                _ => header(&title, oid),
            };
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
    // input without a defline already failed in the full reader
    if b.log.added == 0 {
        return Err("No sequences added".into());
    }
    Ok(b)
}

/// The .nin header and offset arrays. Version 5 also names the volume's
/// LMDB file. The date is padded with NULs to a multiple of 8 bytes.
fn nin(b: &Body, title: &str, dbname: &str, time: BuildTime, version: u32) -> Vec<u8> {
    let lmdb = format!("{dbname}.ndb");
    let fixed = if version == 5 { 40 + lmdb.len() } else { 32 };
    let mut date = time.nin_date();
    while (fixed + title.len() + date.len()) & 7 != 0 {
        date.push('\0');
    }
    let mut nin = Vec::new();
    let s = |v: &mut Vec<u8>, x: &[u8]| {
        v.extend_from_slice(&(x.len() as u32).to_be_bytes());
        v.extend_from_slice(x);
    };
    nin.extend_from_slice(&version.to_be_bytes());
    nin.extend_from_slice(&0u32.to_be_bytes());
    if version == 5 {
        nin.extend_from_slice(&0u32.to_be_bytes());
    }
    s(&mut nin, title.as_bytes());
    if version == 5 {
        s(&mut nin, lmdb.as_bytes());
    }
    s(&mut nin, date.as_bytes());
    nin.extend_from_slice(&(b.log.added as u32).to_be_bytes());
    nin.extend_from_slice(&b.letters.to_le_bytes());
    nin.extend_from_slice(&b.max_len.to_be_bytes());
    for v in b.hdr_off.iter().chain(&b.seq_off).chain(&b.amb_off) {
        nin.extend_from_slice(&v.to_be_bytes());
    }
    nin.extend_from_slice(&b.seq_off.last().unwrap().to_be_bytes());
    nin
}

/// The files besides .nhr and .nsq: .nin, .njs, and for version 5 the
/// taxonomy and LMDB files.
fn finish(b: &mut Body, title: &str, dbname: &str, time: BuildTime, o: Opts) -> Vec<(&'static str, Vec<u8>)> {
    let n = b.log.added;
    let letters = b.letters;
    let nin = nin(b, title, dbname, time, o.version);
    let cache = nin.len() as u64 + b.nsq_len;
    let mut files = vec![("nin", nin)];
    if let Some(d) = b.ids.as_mut() {
        // the GI file always; each index only when it has entries
        files.push(("nog", crate::db::isam::write_nog(&d.gis)));
        if !d.gi_pairs.is_empty() {
            let (nni, nnd) = crate::db::isam::write_numeric(&mut d.gi_pairs);
            files.extend([("nni", nni), ("nnd", nnd)]);
        }
        if !d.keys.is_empty() {
            let (nsi, nsd) = crate::db::isam::write_string(&d.keys);
            files.extend([("nsi", nsi), ("nsd", nsd)]);
        }
    }
    if o.version == 5 {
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
        // .ndb: the constant pages, then volname and volinfo
        let mut ndb = sparse(3 * 4096, NDB_HEAD);
        ndb.extend_from_slice(&lmdb_leaf(3, dbname.as_bytes()));
        ndb.extend_from_slice(&lmdb_leaf(4, &(n as u32).to_le_bytes()));
        files.extend([("ndb", ndb), ("not", not), ("ntf", sparse(NTF_LEN, NTF)), ("nto", nto)]);
    }
    // .njs lists every other file, sorted, with their total size
    let mut sizes: Vec<(&str, u64)> = files.iter().map(|(e, v)| (*e, v.len() as u64)).collect();
    sizes.extend([("nhr", b.nhr_len), ("nsq", b.nsq_len)]);
    sizes.sort();
    let total: u64 = sizes.iter().map(|s| s.1).sum();
    let d = json_str(dbname);
    let list = sizes.iter().map(|(e, _)| format!("    \"{d}.{e}\"")).collect::<Vec<_>>().join(",\n");
    let njs = format!(
        "{{\n  \"version\": \"1.2\",\n  \"dbname\": \"{d}\",\n  \"dbtype\": \"Nucleotide\",\n  \"db-version\": {v},\n  \
         \"description\": \"{desc}\",\n  \"number-of-letters\": {letters},\n  \"number-of-sequences\": {n},\n  \
         \"last-updated\": \"{date}\",\n  \"number-of-volumes\": 1,\n  \"bytes-total\": {total},\n  \
         \"bytes-to-cache\": {cache},\n  \"files\": [\n{list}\n  ]\n}}\n",
        v = o.version, desc = json_str(title), date = time.njs_date());
    files.push(("njs", njs.into_bytes()));
    files
}

/// Runs makeblastdb with the options RepeatMasker and RepeatModeler use:
/// `-dbtype nucl -in <fasta> [-out <prefix>] [-title <title>]
/// [-blastdb_version 4|5]`, plus `-num_threads N` (default 1). The output
/// does not depend on N. Returns makeblastdb's log text. On error no
/// database file is left behind.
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
            "-parse_seqids" => {
                opt.insert(a, "");
                i += 1;
            }
            _ => return Err(format!("makeblastdb option {a} is not supported")),
        }
    }
    match opt.get("-dbtype") {
        Some(&"nucl") => {}
        Some(t) => return Err(format!("-dbtype {t} is not supported (only nucl)")),
        None => return Err("-dbtype nucl is required".into()),
    }
    let version = match opt.get("-blastdb_version") {
        None | Some(&"5") => 5,
        Some(&"4") => 4,
        Some(v) => return Err(format!("-blastdb_version {v} is not supported (only 4 and 5)")),
    };
    let parse_seqids = opt.contains_key("-parse_seqids");
    if parse_seqids {
        if version != 4 {
            return Err("-parse_seqids is supported only with -blastdb_version 4 (version 5 id lookups use LMDB, \
                        which blast-rs does not write)".into());
        }
        ids::check_ncbirc()?;
    }
    let threads = match opt.get("-num_threads") {
        None => 1,
        Some(v) => v.parse::<usize>().ok().filter(|&t| t > 0).ok_or_else(|| format!("bad -num_threads {v}"))?,
    };
    let input = *opt.get("-in").ok_or("-in is required")?;
    let out = opt.get("-out").copied().unwrap_or(input);
    let title = opt.get("-title").copied().unwrap_or(input);
    let log = build_path(Path::new(input), Path::new(out), title, threads, time, Opts { version, parse_seqids })?;
    let mut text = format!("\n\nBuilding a new DB\nNew DB name:   {out}\nNew DB title:  {title}\nSequence type: Nucleotide\n");
    if log.deleted_existing {
        text.push_str(&format!("Deleted existing Nucleotide BLAST database named {out}\n"));
    }
    for id in &log.skipped {
        text.push_str(&format!("Ignoring sequence '{id}' as it has no sequence data\n"));
    }
    text.push_str(&format!("Adding sequences from FASTA; added {} sequences\n", log.added));
    Ok(text)
}

/// Builds the database for the FASTA file `fasta` as `out.nsq`, `out.nhr`
/// and so on. Same as [`run`] with -in, -out, -title and -num_threads.
/// The input is memory-mapped and its pages released as the build passes
/// them. On error no database file is left behind.
pub fn build_path(fasta: &Path, out: &Path, title: &str, threads: usize, time: BuildTime, o: Opts)
                  -> Result<BuildLog, String> {
    let input = fasta.to_str().ok_or("the FASTA path is not UTF-8")?;
    let out = out.to_str().ok_or("the database path is not UTF-8")?;
    let threads = threads.max(1);
    let dbname = Path::new(out).file_name().and_then(|f| f.to_str()).ok_or("bad -out")?;
    let f = std::fs::File::open(input).map_err(|e| format!("cannot read {input}: {e}"))?;
    let len = f.metadata().map_err(|e| format!("cannot read {input}: {e}"))?.len();
    // SAFETY: the input is only read. A file changed during the build gives
    // a wrong database, as it would for makeblastdb.
    let map = if len == 0 { None } else { Some(unsafe { memmap2::Mmap::map(&f) }.map_err(|e| format!("cannot read {input}: {e}"))?) };
    let text: &[u8] = map.as_deref().unwrap_or(&[]);
    let path = |ext: &str| {
        let mut p = std::ffi::OsString::from(out);
        p.push(".");
        p.push(ext);
        std::path::PathBuf::from(p)
    };
    // .nsq and .nhr are streamed to temporary names until the build succeeds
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
        // Drop whole pages inside [a, b) from this process. The mapping is
        // read-only, so they read back from the page cache or the file.
        let release = |a: usize, b: usize| {
            const PAGE: usize = 1 << 16;
            let (a, b) = (a.div_ceil(PAGE) * PAGE, b / PAGE * PAGE);
            #[cfg(unix)]
            if let Some(m) = &map
                && a < b
            {
                // SAFETY: DONTNEED only drops this read-only mapping's pages.
                let _ = unsafe { m.unchecked_advise_range(memmap2::UncheckedAdvice::DontNeed, a, b - a) };
            }
        };
        let body = build_into(text, threads, &mut nsq, &mut nhr, &release, o.parse_seqids)?;
        use io::Write;
        nsq.flush().map_err(|e| format!("cannot write {out}: {e}"))?;
        nhr.flush().map_err(|e| format!("cannot write {out}: {e}"))?;
        Ok::<_, String>(body)
    })();
    let mut body = match result {
        Ok(b) => b,
        Err(e) => {
            let _ = std::fs::remove_file(&tsq);
            let _ = std::fs::remove_file(&thr);
            return Err(e);
        }
    };
    let files = finish(&mut body, title, dbname, time, o);
    // an existing database of this name goes first, as CSeqDB::DeleteBlastDb
    // removes it (a version 5 database left beside a new version 4 one would
    // otherwise be read instead)
    if path("nin").exists() || path("nal").exists() {
        for ext in DB_EXTENSIONS {
            let _ = std::fs::remove_file(path(ext));
        }
        body.log.deleted_existing = true;
    }
    let w = |ext: &str, bytes: &[u8]| std::fs::write(path(ext), bytes).map_err(|e| format!("cannot write {out}: {e}"));
    let mv = |from: &Path, ext: &str| std::fs::rename(from, path(ext)).map_err(|e| format!("cannot write {out}: {e}"));
    mv(&thr, "nhr")?;
    mv(&tsq, "nsq")?;
    for (ext, bytes) in &files {
        w(ext, bytes)?;
    }
    // the per-sequence sidecar blastdbcmd reads (crate::db::sidecar)
    let vol = crate::db::seqdb::Volume::open(Path::new(out)).map_err(|e| format!("cannot read back {out}: {e}"))?;
    crate::db::sidecar::write(&vol)?;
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
        // same base name in separate directories, so the files are comparable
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
            let log = build_path(&fa, &b, "t", threads, time(), Opts::default()).unwrap();
            assert_eq!(log.added, 300);
            for ext in ["ndb", "nhr", "nin", "njs", "not", "nsq", "ntf", "nto", "blastrs.arrow"] {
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
    fn version_4_matches_makeblastdb() {
        // makeblastdb 2.17 -dbtype nucl -blastdb_version 4 -title tt
        let t = BuildTime { year: 2026, month: 12, day: 12, hour: 10, minute: 24 };
        let fa = b">one desc here\nACGTNACGTRYKM\n>two\nAAAA\n>empty\n>x\tdesc\nACGT\n";
        let (f, log) = build_with(fa, "tt", "a", t, Opts { version: 4, parse_seqids: false }).unwrap();
        assert_eq!(log.skipped, ["lcl|3"]);
        assert_eq!(f.0.iter().map(|x| x.0).collect::<Vec<_>>(), ["nhr", "nin", "njs", "nsq"]);
        let nin: &[u8] = &[
            0, 0, 0, 4, 0, 0, 0, 0, 0, 0, 0, 2, b't', b't', 0, 0, 0, 0x16, b'D', b'e', b'c', b' ', b'1', b'2', b',', b' ',
            b'2', b'0', b'2', b'6', b' ', b' ', b'1', b'0', b':', b'2', b'4', b' ', b'A', b'M', 0, 0, 0, 3, 0x15, 0, 0, 0,
            0, 0, 0, 0, 0, 0, 0, 0x0d, 0, 0, 0, 0, 0, 0, 0, 0x4c, 0, 0, 0, 0x8e, 0, 0, 0, 0xd5, 0, 0, 0, 1, 0, 0, 0, 0x1d,
            0, 0, 0, 0x1f, 0, 0, 0, 0x21, 0, 0, 0, 5, 0, 0, 0, 0x1f, 0, 0, 0, 0x21, 0, 0, 0, 0x21];
        assert_eq!(f.get("nin").unwrap(), nin);
        let njs = String::from_utf8(f.get("njs").unwrap().to_vec()).unwrap();
        assert!(njs.contains("\"db-version\": 4,"));
        assert!(njs.contains("\"bytes-total\": 350,\n  \"bytes-to-cache\": 137,"));
        assert!(njs.ends_with("\"files\": [\n    \"a.nhr\",\n    \"a.nin\",\n    \"a.nsq\"\n  ]\n}\n"));
    }

    #[test]
    fn one_sequence_matches_makeblastdb() {
        // makeblastdb -dbtype nucl -in ../one.fa -out x on ">one\nACGTNACGT\n"
        let t = BuildTime { year: 2026, month: 10, day: 1, hour: 15, minute: 36 };
        let (f, _) = build(b">one\nACGTNACGT\n", "../one.fa", "x", t).unwrap();
        assert_eq!(f.get("nsq").unwrap(), [0x00, 0x1b, 0x86, 0xc1, 0x00, 0x00, 0x00, 0x01, 0xf0, 0x00, 0x00, 0x04]);
        assert_eq!(f.get("not").unwrap(), [1, 0, 0, 0, 0, 0, 0, 0, 1, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(f.get("nto").unwrap(), [1, 0, 0, 0, 0, 0, 0, 0]);
        assert_eq!(f.get("nhr").unwrap().len(), 0x42);
        assert_eq!(f.get("nin").unwrap().len(), 0x68);
    }
}
