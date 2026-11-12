//! SAM/PAF optional fields shared by both formats (docs/spec/alignment_formats.md).
//! Two-letter tags keep their standard meanings only: `NM:i` (mismatches +
//! gap bases), `AS:i`, `cg:Z` (PAF), `cs:Z`, `MD:Z` (SAM), plus `EV:f` and
//! `BS:f` (as in stock BLAST's own SAM). Everything else, percent identity
//! included, goes in `zb:Z` under its explicit column name; unknown tags
//! are kept verbatim.

use super::strings;
use super::tabular::{derive, value};
use super::{err, Alignment, Column, Op, Result};

/// Which tags a format writes.
pub struct Want {
    pub cg: bool,
    pub cs: bool,
    pub md: bool,
}

/// `zb:Z` escaping: `%`, `;`, `=` and bytes outside printable ASCII as
/// `%XX`.
fn esc(s: &str) -> String {
    let mut o = String::new();
    for b in s.bytes() {
        if b == b'%' || b == b';' || b == b'=' || !(0x20..0x7f).contains(&b) {
            o += &format!("%{b:02X}");
        } else {
            o.push(b as char);
        }
    }
    o
}

fn unesc(s: &str) -> Result<String> {
    let b = s.as_bytes();
    let mut o = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i] == b'%' {
            let h = s.get(i + 1..i + 3).and_then(|h| u8::from_str_radix(h, 16).ok());
            o.push(h.ok_or_else(|| super::Error(format!("zb tag: bad escape in '{s}'")))?);
            i += 3;
        } else {
            o.push(b[i]);
            i += 1;
        }
    }
    String::from_utf8(o).map_err(|_| super::Error(format!("zb tag: '{s}' is not UTF-8")))
}

/// Extra fields carried in `zb:Z`: everything but raw tags and mapq.
fn zb_key(k: &str) -> bool {
    !k.starts_with("tag:") && k != "mapq"
}

/// The optional fields for `r`. `consumed`: tabular columns the caller
/// already wrote in a standard field (left out of `zb`).
pub fn write(r: &Alignment, want: &Want, consumed: &[&str]) -> Vec<String> {
    let mut t = Vec::new();
    let mut used: Vec<&str> = consumed.to_vec();
    let num = |c: &str| value(r, c).and_then(|v| v.parse::<u64>().ok());
    if let (Some(m), Some(g)) = (num("mismatch"), num("gaps")) {
        t.push(format!("NM:i:{}", m + g));
        used.push("mismatch");
    }
    if let Some(s) = r.score {
        t.push(format!("AS:i:{s}"));
    }
    if let Some(e) = &r.evalue {
        t.push(format!("EV:f:{e}"));
    }
    if let Some(b) = &r.bitscore {
        t.push(format!("BS:f:{b}"));
    }
    if want.cg && r.edits.is_some() {
        t.push(format!("cg:Z:{}", strings::cigar(r, r.has_eqx()).unwrap()));
    }
    if want.md && let Some(m) = strings::md(r) {
        t.push(format!("MD:Z:{m}"));
    }
    if want.cs && let Some(c) = strings::cs(r) {
        t.push(format!("cs:Z:{c}"));
    }
    // percent identity: always explicit, by its column name
    let mut zb: Vec<String> = Vec::new();
    if r.extra("pident").is_none() && let Some(p) = derive(r, "pident") {
        zb.push(format!("pident={}", esc(&p)));
    }
    zb.extend(
        r.extra
            .iter()
            .filter(|(k, _)| zb_key(k) && !used.contains(&k.as_str()))
            .map(|(k, v)| format!("{}={}", k, esc(v))),
    );
    if !zb.is_empty() {
        t.push(format!("zb:Z:{}", zb.join(";")));
    }
    for (k, v) in &r.extra {
        if let Some(tag) = k.strip_prefix("tag:") {
            t.push(format!("{tag}:{v}"));
        }
    }
    t
}

/// Columns a CIGAR-derived script (`a`, may hold `M`) and a letter-bearing
/// one (`b`) both describe, or an error.
fn merge(a: &[Column], b: &[Column], what: &str) -> Result<Vec<Column>> {
    if a.len() != b.len() {
        return err(format!("{what} and the CIGAR differ in length"));
    }
    for (x, y) in a.iter().zip(b) {
        let ok = x.op == y.op || (x.op == Op::Aligned && matches!(y.op, Op::Match | Op::Mismatch));
        if !ok {
            return err(format!("{what} disagrees with the CIGAR"));
        }
    }
    Ok(b.to_vec())
}

/// Reads optional fields into `r`, whose edit script (from the CIGAR or
/// `cg:Z`) is already set when there is one. Returns the `cg:Z` value for
/// PAF.
pub fn read(r: &mut Alignment, fields: &[&str], sam: bool) -> Result<Option<String>> {
    let mut map: Vec<(&str, &str, &str)> = Vec::new();
    for f in fields {
        let mut p = f.splitn(3, ':');
        match (p.next(), p.next(), p.next()) {
            (Some(t), Some(ty), Some(v)) if t.len() == 2 => map.push((t, ty, v)),
            _ => return err(format!("'{f}' is not a TAG:TYPE:VALUE field")),
        }
    }
    let get = |t: &str| map.iter().find(|m| m.0 == t).map(|m| m.2);
    let known = ["NM", "AS", "EV", "BS", "MD", "cs", "zb", "cg"];
    let cg = if sam { None } else { get("cg").map(str::to_string) };
    if let Some(c) = &cg {
        r.edits = Some(strings::parse_cigar(c)?);
    }
    if let Some(c) = get("cs") {
        let e = strings::parse_cs(c)?;
        let cs_cols = Alignment { edits: Some(e), ..Alignment::new("", "") }.columns();
        let cols = match &r.edits {
            Some(_) => {
                // letters already set (SAM SEQ) are kept when cs agrees
                let mine = r.columns();
                let mut m = merge(&mine, &cs_cols, "the cs tag")?;
                for (x, y) in m.iter_mut().zip(&mine) {
                    if let (Some(a), Some(b)) = (x.q, y.q) {
                        if !super::same_base(a, b) {
                            return err("the cs tag disagrees with SEQ");
                        }
                        x.q = Some(b);
                    }
                }
                m
            }
            None => cs_cols,
        };
        r.edits = Some(super::edits_from_columns(&cols));
    }
    if sam && let (Some(m), Some(e)) = (get("MD"), r.edits.as_ref()) {
        r.edits = Some(strings::apply_md(e, m)?);
    }
    r.resolve()?;
    if let Some(z) = get("zb") {
        for kv in z.split(';').filter(|s| !s.is_empty()) {
            let (k, v) = kv.split_once('=').ok_or_else(|| super::Error(format!("zb tag: '{kv}' is not name=value")))?;
            let v = unesc(v)?;
            // a value the record reproduces is not kept twice
            if derive(r, k).as_deref() != Some(v.as_str()) && r.extra(k).is_none() {
                r.extra.push((k.to_string(), v));
            }
        }
    }
    if let Some(v) = get("AS") {
        r.score = Some(v.parse().map_err(|_| super::Error(format!("AS:i:{v} is not an integer")))?);
    }
    if let Some(v) = get("EV") {
        r.evalue = Some(v.to_string());
    }
    if let Some(v) = get("BS") {
        r.bitscore = Some(v.to_string());
    }
    if let Some(v) = get("NM") {
        let nm: u64 = v.parse().map_err(|_| super::Error(format!("NM:i:{v} is not a number")))?;
        // NM = mismatches + gap columns; kept as the mismatch column
        if let Some(g) = value(r, "gaps").and_then(|g| g.parse::<u64>().ok()) {
            let m = nm.checked_sub(g).ok_or_else(|| super::Error(format!("NM:i:{nm} is less than the gaps ({g})")))?;
            let m = m.to_string();
            if derive(r, "mismatch").as_deref() != Some(m.as_str()) && r.extra("mismatch").is_none() {
                r.extra.push(("mismatch".into(), m));
            }
        } else {
            r.extra.push(("tag:NM".into(), format!("i:{v}")));
        }
    }
    for (t, ty, v) in &map {
        if !known.contains(t) || (sam && *t == "cg") {
            r.extra.push((format!("tag:{t}"), format!("{ty}:{v}")));
        }
    }
    Ok(cg)
}
