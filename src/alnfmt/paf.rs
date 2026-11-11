//! PAF (minimap2): twelve columns (0-based half-open, target coordinates
//! on the forward strand) then SAM-style tags (docs/alignment_formats.md).

use super::tabular::{derive, value};
use super::tags::{self, Want};
use super::{err, Alignment, Result, Strand};

/// PAF column 10 (residue matches): identities, from the edit script, a
/// kept nident, length − mismatches − gaps, or (when exact) pident × length.
fn matches_of(r: &Alignment) -> Option<(String, Option<&'static str>)> {
    if let Some(v) = value(r, "nident") {
        return Some((v, Some("nident")));
    }
    let num = |c: &str| value(r, c).and_then(|v| v.parse::<f64>().ok());
    let (l, m, g) = (num("length"), num("mismatch"), num("gaps"));
    if let (Some(l), Some(m), Some(g)) = (l, m, g) {
        return Some((format!("{}", l - m - g), None));
    }
    // pident is printed to 3 decimals: exact while length < 100000
    if let (Some(l), Some(p)) = (l, num("pident")) {
        if l < 100000.0 {
            return Some((format!("{}", (p * l / 100.0).round()), None));
        }
    }
    None
}

pub fn write(recs: &[Alignment]) -> Result<String> {
    let mut out = String::new();
    for r in recs {
        let who = r.who();
        let ql = r.qlen.ok_or_else(|| {
            super::Error(format!("{who}: PAF needs the query length (give a qlen column or --query-fasta)"))
        })?;
        let sl = r.slen.ok_or_else(|| {
            super::Error(format!("{who}: PAF needs the subject length (give an slen column or --subject-fasta)"))
        })?;
        let (nm, nm_col) = matches_of(r).ok_or_else(|| {
            super::Error(format!(
                "{who}: PAF column 10 (residue matches) needs the identities: give nident, btop, qseq+sseq \
                 or cigar_eqx, or mismatch and gaps, or the sequences (--query-fasta and --subject-fasta)"
            ))
        })?;
        let alen = value(r, "length").ok_or_else(|| {
            super::Error(format!("{who}: PAF column 11 (alignment length) needs a length column or an alignment"))
        })?;
        let mapq = r.extra("mapq").unwrap_or("255");
        let mut consumed = vec!["length", "mapq"];
        consumed.extend(nm_col);
        let t = tags::write(r, &Want { cg: true, cs: true, md: false }, &consumed);
        out += &format!(
            "{}\t{ql}\t{}\t{}\t{}\t{}\t{sl}\t{}\t{}\t{nm}\t{alen}\t{mapq}",
            r.qname,
            r.qstart,
            r.qend,
            if r.minus() { '-' } else { '+' },
            r.sname,
            r.sstart,
            r.send
        );
        for x in t {
            out.push('\t');
            out += &x;
        }
        out.push('\n');
    }
    Ok(out)
}

pub fn read(text: &str) -> Result<Vec<Alignment>> {
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        if line.trim().is_empty() {
            continue;
        }
        out.push(read_line(line).map_err(|e| super::Error(format!("PAF line {}: {e}", n + 1)))?);
    }
    Ok(out)
}

fn read_line(line: &str) -> Result<Alignment> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 12 {
        return err(format!("{} columns; PAF has at least 12", f.len()));
    }
    let num = |i: usize| -> Result<u64> {
        f[i].parse().map_err(|_| super::Error(format!("column {}: '{}' is not a number", i + 1, f[i])))
    };
    let mut r = Alignment::new(f[0], f[5]);
    r.qlen = Some(num(1)?);
    r.qstart = num(2)?;
    r.qend = num(3)?;
    r.strand = match f[4] {
        "+" => Strand::Plus,
        "-" => Strand::Minus,
        s => return err(format!("strand '{s}' is not + or -")),
    };
    r.slen = Some(num(6)?);
    r.sstart = num(7)?;
    r.send = num(8)?;
    let (nmatch, alen) = (num(9)?.to_string(), num(10)?.to_string());
    tags::read(&mut r, &f[12..], false)?;
    r.validate()?;
    if derive(&r, "nident").as_deref() != Some(nmatch.as_str()) && r.extra("nident").is_none() {
        r.extra.push(("nident".into(), nmatch));
    }
    if derive(&r, "length").as_deref() != Some(alen.as_str()) && r.extra("length").is_none() {
        r.extra.push(("length".into(), alen));
    }
    if f[11] != "255" {
        r.extra.push(("mapq".into(), f[11].to_string()));
    }
    Ok(r)
}
