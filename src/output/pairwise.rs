//! BLAST's pairwise report (`-outfmt 0`), byte for byte as blastn 2.17
//! writes it for a database search (docs/plans/alignment_output.md §3):
//! the text pieces of NCBI's formatter, ported
//! (`CBlastFormat::PrintProlog` / `PrintOneResultSet` / `PrintEpilog`,
//! `CShowBlastDefline`, `CDisplaySeqalign`, `CAlignFormatUtil`, and the
//! corelib helpers they call: `NStr::Wrap`, `NStr::HtmlDecode`,
//! `CDeflineGenerator`'s title cleanup).
//!
//! This module only formats: [`crate::results::pairwise`] gathers a
//! stored run's facts (rows, query records, masks, statistics, subject
//! definition lines) and calls it.

use crate::db::defline::{Defline, SeqId, worst_rank};
use std::io::Write;

/// `kFormatLineLength` (blast_format.hpp): the header, description and
/// query-title width.
pub const FORMAT_LINE: usize = 68;
/// `kDfltLineLength`: alignment columns per line.
pub const ALIGN_LINE: usize = 60;

// ---------------------------------------------------------------- text helpers

#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord)]
enum Score {
    Forced,
    Punct,
    Comma,
    Space,
    Newline,
}

/// `NStr::Wrap(str, width, lines, NStr::fWrap_FlatFile)` with no prefix
/// (`CAlignFormatUtil::x_WrapOutputLine`).
pub fn wrap_flat(s: &[u8], width: usize) -> Vec<Vec<u8>> {
    let len = s.len();
    let at = |i: usize| if i < len { s[i] } else { 0 };
    let mut out = Vec::new();
    let (mut pos, mut nl_pos) = (0usize, 0usize);
    while pos < len {
        let mut column = 0usize;
        let mut best_pos = usize::MAX;
        let mut best = Score::Forced;
        if nl_pos <= pos {
            nl_pos = s[pos..].iter().position(|&c| c == b'\n').map_or(len, |k| pos + k);
        }
        let pos0 = if column + (nl_pos - pos) <= width { nl_pos } else { pos };
        let mut pos2 = pos0;
        while pos2 < len && column <= width {
            let mut score = Score::Forced;
            let mut score_pos = pos2;
            let c = s[pos2];
            if c == b'\n' {
                best_pos = pos2;
                best = Score::Newline;
                break;
            } else if matches!(c, 0x09..=0x0d | b' ') {
                score = Score::Space;
            } else if c == b',' && column < width && score_pos < len - 1 {
                score = Score::Comma;
                score_pos += 1;
            } else if c == b'-' && score_pos < len - 1 && column < width {
                score = Score::Punct;
                score_pos += 1;
            }
            if score >= best && score_pos > pos0 {
                best_pos = score_pos;
                best = score;
            }
            pos2 += 1;
            column += 1;
        }
        if best != Score::Newline && column <= width {
            best_pos = len;
        }
        let end = best_pos.min(len);
        out.push(s[pos..end].to_vec());
        pos = end;
        if best == Score::Space {
            while at(pos) == b' ' {
                pos += 1;
            }
            if at(pos) == b'\n' {
                pos += 1;
            }
        }
        if best == Score::Newline {
            pos += 1;
        }
    }
    out
}

/// `x_WrapOutputLine` into `out`: each line and a newline.
fn put_wrapped(out: &mut Vec<u8>, s: &[u8], width: usize) {
    for l in wrap_flat(s, width) {
        out.extend_from_slice(&l);
        out.push(b'\n');
    }
}

/// `s_WrapOutputLine` (showalign.cpp): past each 60th character, a newline
/// after the next white space.
fn put_wrap60(out: &mut Vec<u8>, s: &[u8]) {
    const L: usize = 60;
    if s.len() <= L {
        out.extend_from_slice(s);
        return;
    }
    let mut wrap = false;
    for (i, &c) in s.iter().enumerate() {
        if i > 0 && i % L == 0 {
            wrap = true;
        }
        out.push(c);
        if wrap && matches!(c, 0x09..=0x0d | b' ') {
            out.push(b'\n');
            wrap = false;
        }
    }
}

fn spaces(out: &mut Vec<u8>, n: usize) {
    out.resize(out.len() + n, b' ');
}

/// `NStr::Int8ToString(n, fWithCommas)`.
pub fn with_commas(n: i64) -> String {
    let d = n.unsigned_abs().to_string();
    let mut s = String::new();
    for (i, c) in d.chars().enumerate() {
        if i > 0 && (d.len() - i) % 3 == 0 {
            s.push(',');
        }
        s.push(c);
    }
    if n < 0 { format!("-{s}") } else { s }
}

/// C's `%.Ne` (C's signed, at-least-two-digit exponent).
fn c_exp(x: f64, digits: usize) -> String {
    let s = format!("{x:.digits$e}");
    let (m, e) = s.split_once('e').unwrap();
    let e: i32 = e.parse().unwrap();
    format!("{m}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

/// C's `%#8.3g ` (`CAlignFormatUtil::PrintKAParameters`).
pub fn g3(x: f64) -> String {
    let s = if x == 0.0 {
        "0.00".to_string()
    } else {
        // the exponent after rounding to 3 significant digits
        let e: i32 = c_exp(x, 2).split_once('e').unwrap().1.parse().unwrap();
        if !(-4..3).contains(&e) {
            c_exp(x, 2)
        } else {
            format!("{x:.*}", (2 - e) as usize)
        }
    };
    format!("{s:>8} ")
}

/// C++ ostream's default output of a double (`%g`, 6 significant digits)
/// for the gap extension (an integer or a half).
fn ostream_double(x: f64) -> String {
    format!("{x}")
}

/// `CAlignFormatUtil::GetScoreString`: (e-value, bit score, total bit
/// score).
pub fn score_strings(evalue: f64, bits: f64, total: f64) -> (String, String, String) {
    let e = if evalue < 1.0e-180 {
        "0.0".to_string()
    } else if evalue < 1.0e-99 {
        c_exp(evalue, 0)
    } else if evalue < 0.0009 {
        format!("{:>3}", c_exp(evalue, 0))
    } else if evalue < 0.1 {
        format!("{evalue:4.3}")
    } else if evalue < 1.0 {
        format!("{evalue:3.2}")
    } else if evalue < 10.0 {
        format!("{evalue:2.1}")
    } else {
        format!("{evalue:2.0}")
    };
    let b = if bits > 99999.0 {
        c_exp(bits, 3)
    } else if bits > 99.9 {
        format!("{:3}", bits as i64)
    } else {
        format!("{bits:4.1}")
    };
    let t = if total > 99999.0 {
        c_exp(total, 3)
    } else if total > 99.9 {
        format!("{:3}", total as i64)
    } else {
        format!("{total:2.1}")
    };
    (e, b, t)
}

/// `CAlignFormatUtil::GetPercentMatch`.
pub fn percent_match(num: usize, den: usize) -> usize {
    if num == den {
        return 100;
    }
    ((0.5 + 100.0 * num as f64 / den as f64) as usize).min(99)
}

// ---------------------------------------------------------------- titles

/// Windows-1252's 0x80..0x9F (`s_cp1252_table`).
const CP1252: [u32; 32] = [
    0x20AC, 0x003F, 0x201A, 0x0192, 0x201E, 0x2026, 0x2020, 0x2021, 0x02C6, 0x2030, 0x0160, 0x2039, 0x0152, 0x003F,
    0x017D, 0x003F, 0x003F, 0x2018, 0x2019, 0x201C, 0x201D, 0x2022, 0x2013, 0x2014, 0x02DC, 0x2122, 0x0161, 0x203A,
    0x0153, 0x003F, 0x017E, 0x0178,
];

fn push_utf8(out: &mut Vec<u8>, u: u32) {
    let mut b = [0u8; 4];
    match char::from_u32(u) {
        Some(c) => out.extend_from_slice(c.encode_utf8(&mut b).as_bytes()),
        None => out.push(b'?'),
    }
}

/// `NStr::HtmlDecode` (encoding guessed as `CUtf8::GuessEncoding` does).
/// `None`: the encoding cannot be guessed (NCBI throws; the description
/// then reads "Unknown").
pub fn html_decode(s: &[u8]) -> Option<Vec<u8>> {
    // eEncoding_Ascii / UTF8 bytes are kept; ISO 8859-1 and Windows-1252
    // bytes are converted
    let utf8 = std::str::from_utf8(s).is_ok();
    let convert: Option<bool> = if utf8 {
        None
    } else if s.iter().any(|&c| matches!(c, 0x81 | 0x8D | 0x8F | 0x90 | 0x9D)) {
        return None;
    } else {
        Some(s.iter().any(|&c| (0x80..0xA0).contains(&c)))
    };
    let n = s.len();
    let mut out = Vec::with_capacity(n);
    let mut i = 0;
    while i < n {
        let ch = s[i];
        i += 1;
        if i != n && ch == b'&' {
            let mut itmp = i;
            let mut end = i;
            let mut ent = s[itmp].is_ascii_alphabetic();
            let mut dec = false;
            if !ent && s[itmp] == b'#' {
                itmp += 1;
                dec = itmp != n && s[itmp].is_ascii_digit();
            }
            let mut hex = false;
            if !dec && itmp != n && (s[itmp] == b'x' || s[itmp] == b'X') {
                itmp += 1;
                hex = itmp != n && s[itmp].is_ascii_hexdigit();
            }
            let start = itmp;
            if itmp != n && (ent || dec || hex) {
                let mut len = 0;
                while len < 16 && itmp != n {
                    let c = s[itmp];
                    if c == b'&' || c == b'#' {
                        break;
                    }
                    if c == b';' {
                        end = itmp;
                        break;
                    }
                    ent = ent && c.is_ascii_alphanumeric();
                    dec = dec && c.is_ascii_digit();
                    hex = hex && c.is_ascii_hexdigit();
                    len += 1;
                    itmp += 1;
                }
                if end != i && (ent || dec || hex) {
                    let mut uch: u32 = 0;
                    let mut parsed = false;
                    if ent {
                        let name = &s[start..end];
                        if let Some(e) = super::html_entities::HTML_ENTITIES.iter().find(|e| e.1.as_bytes() == name) {
                            uch = e.0;
                            parsed = true;
                        }
                    } else {
                        parsed = true;
                        for &d in &s[start..end] {
                            let d = d as u32;
                            if dec {
                                uch = uch.wrapping_mul(10).wrapping_add(d.wrapping_sub('0' as u32));
                            } else {
                                let v = match d as u8 {
                                    b'0'..=b'9' => d - '0' as u32,
                                    b'a'..=b'f' => d - 'a' as u32 + 10,
                                    b'A'..=b'F' => d - 'A' as u32 + 10,
                                    _ => d,
                                };
                                uch = uch.wrapping_mul(16).wrapping_add(v);
                            }
                        }
                    }
                    if parsed {
                        push_utf8(&mut out, uch);
                        i = end + 1;
                        continue;
                    }
                }
            }
        }
        match convert {
            Some(cp1252) if ch >= 0x80 => {
                let u = if cp1252 && ch < 0xA0 { CP1252[(ch - 0x80) as usize] } else { ch as u32 };
                push_utf8(&mut out, u);
            }
            _ => out.push(ch),
        }
    }
    Some(out)
}

/// `x_CleanAndCompress` (create_defline.cpp), nucleotide.
fn clean_and_compress(s: &[u8]) -> Vec<u8> {
    let mut a = 0;
    let mut b = s.len();
    while a < b && s[a] == b' ' {
        a += 1;
    }
    while b > a && s[b - 1] == b' ' {
        b -= 1;
    }
    let inp = &s[a..b];
    let mut out = Vec::with_capacity(inp.len());
    if inp.is_empty() {
        return out;
    }
    let mut k = 0;
    let mut curr = inp[k];
    k += 1;
    let mut left = inp.len() - 1;
    let mut two: u16 = curr as u16;
    let tw = |x: u8, y: u8| ((x as u16) << 8) | y as u16;
    let mut next: u8;
    while left > 0 {
        next = inp[k];
        k += 1;
        two = (two << 8) | next as u16;
        if two == tw(b',', b',') {
            out.push(curr);
            next = b' ';
        } else if two == tw(b' ', b' ') {
        } else if two == tw(b'(', b' ') {
            next = curr;
            two = curr as u16;
        } else if two == tw(b' ', b')') {
        } else if two == tw(b' ', b',') || two == tw(b' ', b';') {
            out.push(next);
            next = curr;
            two = curr as u16;
        } else if two == tw(b',', b' ') || two == tw(b';', b' ') {
            let sep = curr;
            out.push(curr);
            out.push(b' ');
            while next == b' ' || next == sep {
                next = inp.get(k).copied().unwrap_or(0);
                k += 1;
                left = left.wrapping_sub(1);
            }
            two = next as u16;
        } else {
            out.push(curr);
        }
        curr = next;
        left = left.wrapping_sub(1);
        if left > inp.len() {
            break;
        }
    }
    if curr > 0 && curr != b' ' {
        out.push(curr);
    }
    out
}

/// `CDeflineGenerator::GenerateDefline(handle, fLeavePrefixSuffix)` for a
/// BLAST database sequence: its title cleaned (no source data to build one
/// from: an untitled sequence gives ""). `None`: the title's encoding
/// cannot be guessed.
pub fn generated_defline(title: &[u8]) -> Option<Vec<u8>> {
    let trim_end = |s: &mut Vec<u8>, set: &[u8]| {
        while s.last().is_some_and(|c| set.contains(c)) {
            s.pop();
        }
    };
    let mut t = title.to_vec();
    trim_end(&mut t, b".,;~ ");
    let lead = t.iter().take_while(|&&c| c == b' ').count();
    t.drain(..lead);
    let mut d = html_decode(&t)?;
    trim_end(&mut d, b",;~ ");
    Some(clean_and_compress(&d))
}

// ---------------------------------------------------------------- report pieces

/// The run-level facts of the report.
pub struct RunFacts {
    pub megablast: bool,
    pub db_title: Vec<u8>,
    pub db_seqs: i64,
    pub db_letters: i64,
    pub db_date: String,
    pub reward: i32,
    pub penalty: i32,
    pub gapped: bool,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub window_size: i32,
    pub num_descriptions: usize,
    pub num_alignments: usize,
}

/// `PrintProlog` for blastn on a database.
pub fn prolog(out: &mut Vec<u8>, f: &RunFacts) {
    out.extend_from_slice(b"BLASTN 2.17.0+\n\n\n");
    if f.megablast {
        out.extend_from_slice(
            b"Reference: Zheng Zhang, Scott Schwartz, Lukas Wagner, and Webb\nMiller (2000), \"A greedy algorithm for \
              aligning DNA sequences\", J\nComput Biol 2000; 7(1-2):203-14.\n",
        );
    } else {
        out.extend_from_slice(
            b"Reference: Stephen F. Altschul, Thomas L. Madden, Alejandro A.\nSchaffer, Jinghui Zhang, Zheng Zhang, \
              Webb Miller, and David J.\nLipman (1997), \"Gapped BLAST and PSI-BLAST: a new generation of\nprotein \
              database search programs\", Nucleic Acids Res. 25:3389-3402.\n",
        );
    }
    out.extend_from_slice(b"\n\n\n");
    out.extend_from_slice(b"Database: ");
    put_wrapped(out, &f.db_title, FORMAT_LINE);
    spaces(out, 11);
    let _ = write!(out, "{} sequences; {} total letters\n\n", with_commas(f.db_seqs), with_commas(f.db_letters));
}

/// `PrintEpilog` for blastn on a database.
pub fn epilog(out: &mut Vec<u8>, f: &RunFacts) {
    out.extend_from_slice(b"\n\n  Database: ");
    put_wrapped(out, &f.db_title, FORMAT_LINE);
    let _ = write!(out, "    Posted date:  {}\n", f.db_date);
    let _ = writeln!(out, "  Number of letters in database: {}", with_commas(f.db_letters));
    let _ = writeln!(out, "  Number of sequences in database:  {}", with_commas(f.db_seqs));
    out.push(b'\n');
    let _ = writeln!(out, "\n\nMatrix: blastn matrix {} {}", f.reward, f.penalty);
    if f.gapped {
        let ext = if f.gap_extend == 0 {
            (-2.0 * f.penalty as f64 + f.reward as f64) / 2.0
        } else {
            f.gap_extend as f64
        };
        let _ = writeln!(out, "Gap Penalties: Existence: {}, Extension: {}", f.gap_open, ostream_double(ext));
    }
    if f.window_size != 0 {
        let _ = writeln!(out, "Window for multiple hits: {}", f.window_size);
    }
}

/// A Karlin block as the footer prints it.
#[derive(Clone, Copy, Debug)]
pub struct Ka {
    pub lambda: f64,
    pub k: f64,
    pub h: f64,
}

/// One query's statistics (`CBlastAncillaryData`: its first valid context).
#[derive(Clone, Copy, Debug, Default)]
pub struct QueryStats {
    pub ungapped: Option<Ka>,
    pub gapped: Option<Ka>,
    pub searchsp: i64,
}

/// `AcknowledgeBlastQuery`: "Query= " and the title wrapped, the length.
pub fn query_head(out: &mut Vec<u8>, title: &[u8], len: usize) {
    out.extend_from_slice(b"\n\nQuery= ");
    put_wrapped(out, title, FORMAT_LINE);
    let _ = write!(out, "\nLength={len}\n");
}

/// `x_PrintOneQueryFooter`.
pub fn query_foot(out: &mut Vec<u8>, s: &QueryStats) {
    let ka = |out: &mut Vec<u8>, k: &Ka| {
        out.extend_from_slice(b"Lambda      K        H\n");
        out.extend_from_slice(g3(k.lambda).as_bytes());
        out.extend_from_slice(g3(k.k).as_bytes());
        out.extend_from_slice(g3(k.h).as_bytes());
        out.push(b'\n');
    };
    out.push(b'\n');
    if let Some(k) = &s.ungapped {
        ka(out, k);
    }
    out.push(b'\n');
    if let Some(k) = &s.gapped {
        out.extend_from_slice(b"Gapped\n");
        ka(out, k);
    }
    let _ = write!(out, "\nEffective search space used: {}\n", s.searchsp);
}

/// The no-hits block.
pub fn no_hits(out: &mut Vec<u8>) {
    out.extend_from_slice(b"\n\n***** No hits found *****\n\n\n");
}

/// One HSP as the report reads it: coordinates (BLAST's, 1-based; the
/// subject's reversed on the minus strand), scores, and the aligned
/// strings (query on its plus strand, gaps `-`).
pub struct Hsp {
    pub qstart: u32,
    pub qend: u32,
    pub sstart: u32,
    pub send: u32,
    pub minus: bool,
    pub score: i32,
    pub bits: f64,
    pub evalue: f64,
    pub qa: Vec<u8>,
    pub sa: Vec<u8>,
}

/// One subject: its definition lines, length and HSPs in rank order.
pub struct Subject {
    pub deflines: Vec<Defline>,
    pub len: usize,
    pub hsps: Vec<Hsp>,
}

fn is_ord_id(id: &SeqId) -> bool {
    let f = id.fasta();
    f.contains("gnl|BL_ORD_ID") || f.contains("lcl|Subject_")
}

/// The definition line holding the Seq-align's id (the first with a gi,
/// else the first) and its display id (`GetDisplayIds`).
fn display(dls: &[Defline]) -> Option<(&Defline, &SeqId)> {
    let k = dls.iter().position(|d| d.seqids.iter().any(|s| matches!(s, SeqId::Gi(_)))).unwrap_or(0);
    let d = dls.get(k)?;
    Some((d, worst_rank(&d.seqids)?))
}

/// `CShowBlastDefline::DisplayBlastDefline` (text, `x_InitDeflineTable` +
/// `x_DisplayDefline`) over the first `nd` subjects, and the blank line
/// `x_DisplayDeflines` adds.
pub fn descriptions(out: &mut Vec<u8>, subjects: &[Subject], nd: usize) {
    const LINE: usize = FORMAT_LINE;
    struct Info {
        bits: String,
        evalue: String,
        text: Vec<u8>,
    }
    let shown = &subjects[..subjects.len().min(nd)];
    let mut max_score = 6usize; // "(Bits)"
    let mut max_eval = 5usize; // "Value"
    let mut max_total = 5usize; // "Total"
    let mut infos = Vec::with_capacity(shown.len());
    for (i, s) in shown.iter().enumerate() {
        // GetSeqAlignSetCalcParams: the best-scoring HSP's bits and
        // e-value (the first strictly higher), the bits' sum
        let (mut hb, mut he, mut total) = (0.0f64, 0.0f64, 0.0f64);
        for h in &s.hsps {
            total += h.bits;
            if h.bits > hb {
                hb = h.bits;
                he = h.evalue;
            }
        }
        let (e, b, t) = score_strings(he, hb, total);
        max_score = max_score.max(b.len());
        max_eval = max_eval.max(e.len());
        // x_InitDeflineTable's last hit (every subject shown) sets the
        // score width from its total's when that is the widest total
        if i + 1 == shown.len() && subjects.len() <= nd {
            if t.len() > max_total {
                max_score = t.len();
            }
        } else {
            max_total = max_total.max(t.len());
        }
        // the line text: the id (unless an ordinal one) and the title
        let mut text = Vec::new();
        if let Some((d, id)) = display(&s.deflines) {
            if !is_ord_id(id) {
                text.extend_from_slice(id.bare_id().as_bytes());
                text.push(b' ');
            }
            let title = d.title.as_deref().unwrap_or(b"");
            let line = generated_defline(title).unwrap_or_else(|| b"Unknown".to_vec());
            let used = text.len();
            if line.len() + used > LINE {
                let keep = LINE.saturating_sub(used + 3).min(line.len());
                text.extend_from_slice(&line[..keep]);
                text.extend_from_slice(b"...");
            } else {
                text.extend_from_slice(&line[..line.len().min(LINE.saturating_sub(used))]);
            }
        }
        infos.push(Info { bits: b, evalue: e, text });
    }
    if nd > 0 {
        spaces(out, LINE + 2);
        out.extend_from_slice(b"Score");
        spaces(out, max_score - 5 + 2 + 2);
        out.extend_from_slice(b"E\nSequences producing significant alignments:");
        spaces(out, LINE - 43 + 1);
        out.extend_from_slice(b"(Bits)");
        spaces(out, max_score - 6 + 2);
        out.extend_from_slice(b"Value\n\n");
    }
    for x in &infos {
        out.extend_from_slice(&x.text);
        spaces(out, LINE.saturating_sub(x.text.len()));
        out.extend_from_slice(b"  ");
        out.extend_from_slice(x.bits.as_bytes());
        spaces(out, max_score.saturating_sub(x.bits.len()));
        out.extend_from_slice(b"  ");
        out.extend_from_slice(x.evalue.as_bytes());
        spaces(out, max_eval.saturating_sub(x.evalue.len()));
        out.push(b'\n');
    }
    out.push(b'\n');
}

/// `x_PrintDefLine`: each definition line (`>` for the first), the length.
fn subject_head(out: &mut Vec<u8>, s: &Subject) {
    let start = out.len();
    for (k, d) in s.deflines.iter().enumerate() {
        out.push(if k == 0 { b'>' } else { b' ' });
        if let Some(id) = worst_rank(&d.seqids) {
            if !(id.fasta().contains("gnl|BL_ORD_ID")) || id.fasta().contains("lcl|Subject_") {
                if id.fasta().starts_with("lcl|") {
                    out.extend_from_slice(id.label_content(false).as_bytes());
                } else {
                    out.extend_from_slice(id.bare_id().as_bytes());
                }
            }
        }
        if out.len() - start > 1 {
            out.push(b' ');
        }
        if let Some(t) = d.title.as_deref().filter(|t| !t.is_empty()) {
            put_wrap60(out, t);
        }
        out.push(b'\n');
    }
    let _ = writeln!(out, "Length={}", s.len);
}

/// An alignment as a Dense-seg: segment lengths and each row's starts
/// (lowest coordinate, 0-based; -1 in a gap).
struct DenseSeg {
    lens: Vec<usize>,
    starts: [Vec<i64>; 2],
    plus: [bool; 2],
}

impl DenseSeg {
    fn new(h: &Hsp) -> Self {
        let mut ds = DenseSeg { lens: Vec::new(), starts: [Vec::new(), Vec::new()], plus: [true, !h.minus] };
        let (mut q, mut s) = (h.qstart as i64 - 1, h.sstart as i64 - 1);
        let step = if h.minus { -1 } else { 1 };
        let mut kind = 255u8;
        for (&a, &b) in h.qa.iter().zip(&h.sa) {
            let k = (a == b'-') as u8 | (((b == b'-') as u8) << 1);
            if k != kind {
                kind = k;
                ds.lens.push(0);
                ds.starts[0].push(if a == b'-' { -1 } else { q });
                ds.starts[1].push(if b == b'-' { -1 } else { s });
            }
            *ds.lens.last_mut().unwrap() += 1;
            if a != b'-' {
                q += 1;
            }
            if b != b'-' {
                // a minus-strand segment starts at its lowest coordinate
                if h.minus {
                    *ds.starts[1].last_mut().unwrap() = s;
                }
                s += step;
            }
        }
        ds
    }

    /// `CAlnVec::GetWholeAlnSeqString`'s screen coordinates (`scrn_lefts`,
    /// `scrn_rights`) for `row`, `w` columns per line.
    fn screens(&self, row: usize, w: i64) -> Vec<(i64, i64)> {
        let plus = self.plus[row];
        let starts = &self.starts[row];
        let left_seg = starts.iter().position(|&x| x >= 0).unwrap_or(0);
        let mut v = Vec::new();
        let (mut aln_pos, mut scrn_pos) = (0i64, 0i64);
        let (mut lft, mut rgt) = (-1i64, -1i64);
        for (seg, (&len, &start)) in self.lens.iter().zip(starts).enumerate() {
            let len = len as i64;
            if start >= 0 {
                let stop = start + len - 1;
                if lft < 0 {
                    lft = if plus { start } else { stop };
                    if rgt < 0 {
                        rgt = lft;
                    }
                }
                let n = (aln_pos - scrn_pos) / w;
                for i in 0..n {
                    v.push((lft, rgt));
                    if i == 0 {
                        lft = if plus { start } else { stop };
                    }
                    scrn_pos += w;
                }
                if n > 0 {
                    lft = if plus { start } else { stop };
                }
                let n = (aln_pos + len - scrn_pos) / w;
                let mut curr = aln_pos;
                for _ in 0..n {
                    let delta = if plus { w - (curr - scrn_pos) } else { curr - scrn_pos - w };
                    let l = lft;
                    if if plus { lft < start } else { lft > stop } {
                        lft = (if plus { start } else { stop }) + delta;
                        rgt = lft + if plus { -1 } else { 1 };
                    } else {
                        rgt = lft + (if plus { -1 } else { 1 }) + delta;
                        lft += delta;
                    }
                    if seg == left_seg && lft == rgt {
                        rgt += if plus { -1 } else { 1 };
                    }
                    v.push((l, rgt));
                    scrn_pos += w;
                    curr = scrn_pos;
                }
                if aln_pos + len <= scrn_pos {
                    lft = -1;
                }
                rgt = if plus { stop } else { start };
            }
            aln_pos += len;
        }
        let diff = aln_pos - scrn_pos;
        if diff > 0 {
            let n = (diff + w - 1) / w;
            for i in 0..n {
                v.push((lft, rgt));
                if i == 0 {
                    lft = rgt;
                }
            }
        }
        v
    }
}

/// One HSP's block (`x_DisplayAlnvecInfo` without the definition lines):
/// score, identities and strand lines, the alignment rows, and the blank
/// line after. `masks`: the query's masked intervals (0-based, inclusive).
fn hsp_block(out: &mut Vec<u8>, h: &Hsp, masks: &[(u32, u32)], line: usize) {
    let n = h.qa.len();
    let (e, b, _) = score_strings(h.evalue, h.bits, 0.0);
    let _ = writeln!(out, " Score = {b} bits ({}),  Expect = {e}", h.score);
    let mut mid = Vec::with_capacity(n);
    let mut matches = 0;
    for (&a, &s) in h.qa.iter().zip(&h.sa) {
        if a == s {
            mid.push(b'|');
            matches += 1;
        } else {
            mid.push(b' ');
        }
    }
    let gaps = h.qa.iter().chain(&h.sa).filter(|&&c| c == b'-').count();
    let _ = writeln!(out, " Identities = {matches}/{n} ({}%), Gaps = {gaps}/{n} ({}%)", percent_match(matches, n),
                     percent_match(gaps, n));
    let _ = writeln!(out, " Strand=Plus/{}\n", if h.minus { "Minus" } else { "Plus" });

    // the query row's masked columns (x_FillLocList, x_OutputSeq: lower case)
    let mut qrow = h.qa.clone();
    if !masks.is_empty() {
        let (q0, q1) = (h.qstart - 1, h.qend - 1);
        let mut col_of = Vec::with_capacity((q1 - q0 + 1) as usize);
        for (c, &a) in h.qa.iter().enumerate() {
            if a != b'-' {
                col_of.push(c);
            }
        }
        for &(f, t) in masks {
            if t < q0 || f > q1 {
                continue;
            }
            let a = if f < q0 { 0 } else { col_of[(f - q0) as usize] };
            let z = if t > q1 { n - 1 } else { col_of[(t - q0) as usize] };
            for c in &mut qrow[a..=z] {
                *c = c.to_ascii_lowercase();
            }
        }
    }
    let ds = DenseSeg::new(h);
    let w = line as i64;
    let scr = [ds.screens(0, w), ds.screens(1, w)];
    let digits = |x: u32| x.to_string().len();
    let max_start = digits(h.qend - 1).max(digits(h.sstart.max(h.send) - 1));
    let rows: [&[u8]; 2] = [&qrow, &h.sa];
    let mut prev_stop = [0i64; 2];
    let mut j = 0usize;
    let mut k = 0usize;
    while j < n {
        let len = (n - j).min(line);
        for row in 0..2 {
            let (s0, e0) = scr[row].get(k).copied().unwrap_or((-1, -1));
            let (start, end) = (s0 + 1, e0 + 1);
            out.extend_from_slice(if row == 0 { b"Query" } else { b"Sbjct" });
            spaces(out, 2);
            let empty = (j > 0 && end == prev_stop[row]) || (j == 0 && start == 1 && end == 1);
            let mut start_len = 0;
            if !empty {
                let t = start.to_string();
                start_len = t.len();
                out.extend_from_slice(t.as_bytes());
            }
            spaces(out, max_start - start_len + 2);
            out.extend_from_slice(&rows[row][j..j + len]);
            spaces(out, 2);
            if !empty {
                let _ = write!(out, "{end}");
            }
            out.push(b'\n');
            if row == 0 {
                spaces(out, 5 + 2 + max_start + 2);
                out.extend_from_slice(&mid[j..j + len]);
                out.push(b'\n');
            }
            prev_stop[row] = end;
        }
        out.push(b'\n');
        j += line;
        k += 1;
    }
    out.push(b'\n');
}

/// `PrintOneResultSet` for a query with hits, from the descriptions to the
/// last alignment (the footer is [`query_foot`]'s).
pub fn query_hits(out: &mut Vec<u8>, subjects: &[Subject], masks: &[(u32, u32)], f: &RunFacts, line: usize) {
    descriptions(out, subjects, f.num_descriptions);
    out.push(b'\n');
    for s in subjects.iter().take(f.num_alignments) {
        for (i, h) in s.hsps.iter().enumerate() {
            if i == 0 {
                subject_head(out, s);
                out.push(b'\n');
            }
            hsp_block(out, h, masks, line);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn numbers() {
        assert_eq!(with_commas(567892), "567,892");
        assert_eq!(with_commas(7), "7");
        assert_eq!(with_commas(119668634), "119,668,634");
        assert_eq!(g3(1.33), "    1.33 ");
        assert_eq!(g3(0.621), "   0.621 ");
        assert_eq!(g3(0.85), "   0.850 ");
        assert_eq!(g3(0.46), "   0.460 ");
        assert_eq!(g3(0.634), "   0.634 ");
        let (e, b, _) = score_strings(2e-143, 501.3, 0.0);
        assert_eq!((e.as_str(), b.as_str()), ("2e-143", "501"));
        let (e, b, _) = score_strings(1e-20, 93.52, 0.0);
        assert_eq!((e.as_str(), b.as_str()), ("1e-20", "93.5"));
        assert_eq!(score_strings(0.0, 739.0, 0.0).0, "0.0");
    }

    #[test]
    fn titles() {
        assert_eq!(generated_defline(b"odd  spacing , , title &amp; entity;. .").unwrap(), b"odd spacing,, title & entity");
        assert_eq!(generated_defline(b"").unwrap(), b"");
        let w = wrap_flat(b"q7 a query definition line long enough to wrap in the Query= line a query definition \
                             line long enough to wrap in the Query= line", 68);
        assert_eq!(w[0], b"q7 a query definition line long enough to wrap in the Query= line a");
        assert_eq!(w[1], b"query definition line long enough to wrap in the Query= line");
    }
}
