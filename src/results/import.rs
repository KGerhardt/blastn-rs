//! BLAST text read into the result tables: tabular `-outfmt 6`, `7`
//! (columns from its `# Fields:` lines, queries and their titles from its
//! comment blocks, zero-hit queries included), `10` and `20` (CSV, `20`
//! with its header line), from blast-rs or stock BLAST / RMBlast; SAM and
//! PAF through the alignment converter ([`crate::output::alnfmt`]).
//!
//! Text is lossy: numbers are rounded as printed, and only the printed
//! columns exist. The tables hold what the text holds: the core columns the
//! text lacks are null (never computed from others), and each run records
//! its source (`"source": "import"`, the format, the columns). A float
//! whose printed text the formatter would not give back from the parsed
//! number (e.g. a bit score between 99.9 and 100, printed as an integer)
//! keeps that text in a `<column>_text` shadow column (null elsewhere), so
//! [`super::view`] of the same format and columns prints the text again
//! byte for byte. `query_index`, `subject_rank` and `hsp_rank` count the
//! text's own order (a new query where the query id changes; subjects
//! and HSPs in order of appearance within it).

use std::collections::HashMap;
use std::path::Path;

use super::{Results, schema};
use crate::output::store::build::Builders;
use crate::output::tabular::{self, Col};
use crate::output::{tabular_bit_score, tabular_evalue};

/// A text format to read.
#[derive(Clone, Debug, PartialEq, Eq)]
pub enum TextFormat {
    /// `-outfmt` 6, 7, 10 or 20, the delimiter and the column list (as
    /// given to BLAST; empty = `std`; 7 and 20 read theirs from the text)
    Tabular { kind: i32, delim: String, columns: Vec<String> },
    Sam,
    Paf,
}

impl TextFormat {
    /// `"6 std qlen"`, `"7"`, `"10 delim=; qseqid sseqid"`, `"sam"`, `"paf"`.
    pub fn parse(s: &str) -> Result<TextFormat, String> {
        let s = s.trim();
        match s {
            "sam" => return Ok(TextFormat::Sam),
            "paf" => return Ok(TextFormat::Paf),
            _ => {}
        }
        let (choice, spec) = s.split_once(' ').unwrap_or((s, ""));
        let kind: i32 = choice.parse().map_err(|_| format!("'{choice}' is not a text format (6, 7, 10, 20, sam, paf)"))?;
        if !matches!(kind, 6 | 7 | 10 | 20) {
            return Err(format!("cannot read -outfmt {kind} (6, 7, 10, 20, sam, paf)"));
        }
        let mut spec = spec.trim().to_string();
        let mut delim = String::new();
        if spec.starts_with("delim") {
            let first = spec.split(' ').next().unwrap_or("").to_string();
            delim = first.split_once('=').ok_or("delim=<delimiter>")?.1.to_string();
            spec = spec.replace(&first, "").trim().to_string();
        }
        if delim.is_empty() {
            delim = if matches!(kind, 10 | 20) { ",".into() } else { "\t".into() };
        }
        Ok(TextFormat::Tabular { kind, delim, columns: spec.split_whitespace().map(String::from).collect() })
    }

    pub fn name(&self) -> String {
        match self {
            TextFormat::Tabular { kind, .. } => kind.to_string(),
            TextFormat::Sam => "sam".into(),
            TextFormat::Paf => "paf".into(),
        }
    }
}

/// The stored column a printed column goes to (RMBlast's printed swap
/// undone).
fn target(c: Col) -> &'static str {
    match c {
        Col::Transi => "transversions",
        Col::Transv => "cpg_sites",
        Col::CpgSites => "transitions",
        c => tabular::name(c),
    }
}

/// The printed text of a float, as the text writers print it.
fn print_float(c: Col, v: f64) -> String {
    match c {
        Col::Evalue => tabular_evalue(v),
        Col::Bitscore => tabular_bit_score(v),
        Col::Pident => format!("{v:.3}"),
        _ => format!("{v:.2}"),
    }
}

/// Splits a CSV line: fields in `"…"` (with `\"` and `\\` escapes, as
/// BLAST quotes taxonomy names) unquoted; the quoted ones listed in `quoted`.
fn split_csv(line: &str, delim: &str, quoted: &mut Vec<bool>) -> Vec<String> {
    quoted.clear();
    let mut out = Vec::new();
    let mut rest = line;
    loop {
        if let Some(r) = rest.strip_prefix('"') {
            let mut v = String::new();
            let mut it = r.char_indices();
            let mut end = r.len();
            while let Some((i, ch)) = it.next() {
                match ch {
                    '\\' => {
                        if let Some((_, n)) = it.next() {
                            v.push(n);
                        }
                    }
                    '"' => {
                        end = i + 1;
                        break;
                    }
                    _ => v.push(ch),
                }
            }
            out.push(v);
            quoted.push(true);
            rest = &r[end..];
            match rest.strip_prefix(delim) {
                Some(x) => rest = x,
                None => break,
            }
        } else {
            match rest.split_once(delim) {
                Some((a, b)) => {
                    out.push(a.to_string());
                    quoted.push(false);
                    rest = b;
                }
                None => {
                    out.push(rest.to_string());
                    quoted.push(false);
                    break;
                }
            }
        }
    }
    out
}

/// The tables being built.
struct Ingest {
    hb: Builders,
    qb: Builders,
    /// per printed column of the current layout: (column, stored index,
    /// shadow index)
    layout: Vec<(Col, usize, Option<usize>)>,
    run_q: i64,
    /// the current query: id, title, rows, subjects seen
    cur: Option<(String, Option<String>, u32, Vec<String>)>,
    /// rows of the current (query, subject)
    hsp: u32,
    qlen: Option<i64>,
    present: Vec<String>,
}

fn stored_names(cols: &[Col]) -> Vec<String> {
    let mut v: Vec<String> = schema::CORE.iter().map(|c| c.0.to_string()).collect();
    for &c in cols {
        let t = target(c).to_string();
        if schema::SHADOWED.contains(&t.as_str()) {
            v.push(format!("{t}_text"));
        }
        v.push(t);
    }
    schema::canonical_order(&mut v);
    v
}

impl Ingest {
    fn new(all: &[Col]) -> Result<Ingest, String> {
        let names = stored_names(all);
        let refs: Vec<&str> = names.iter().map(|s| s.as_str()).collect();
        let qn: Vec<&str> = schema::QUERIES.iter().map(|c| c.0).collect();
        Ok(Ingest {
            hb: Builders::new(schema::schema(&refs, HashMap::new())?)?,
            qb: Builders::new(schema::schema(&qn, HashMap::new())?)?,
            layout: Vec::new(),
            run_q: -1,
            cur: None,
            hsp: 0,
            qlen: None,
            present: Vec::new(),
        })
    }

    fn set_layout(&mut self, cols: &[Col]) -> Result<(), String> {
        self.layout = cols
            .iter()
            .map(|&c| {
                let t = target(c);
                let i = self.hb.index(t).ok_or_else(|| format!("column {t} not in the table"))?;
                if !self.present.iter().any(|p| p == t) {
                    self.present.push(t.to_string());
                }
                Ok((c, i, self.hb.index(&format!("{t}_text"))))
            })
            .collect::<Result<_, String>>()?;
        Ok(())
    }

    /// Ends the current query block (its queries row).
    fn end_query(&mut self) {
        if let Some((id, title, rows, subjects)) = self.cur.take() {
            let q = &mut self.qb.cols;
            q[0].int(Some(0));
            q[1].int(Some(self.run_q));
            q[2].str((!id.is_empty()).then_some(id.as_str()));
            q[3].str(title.as_deref());
            q[4].int(self.qlen);
            q[5].int(Some(subjects.len() as i64));
            q[6].int(Some(rows as i64));
            self.qb.rows += 1;
            self.qlen = None;
        }
    }

    /// A new query block (outfmt 7's `# Query:`).
    fn start_query(&mut self, title: Option<String>) {
        self.end_query();
        self.run_q += 1;
        self.cur = Some((String::new(), title, 0, Vec::new()));
    }

    /// One row: the values of the layout's columns (`None`: not known;
    /// `quoted`: CSV fields that were in quotes, whose `N/A` is text).
    fn row(&mut self, vals: &[Option<&str>], quoted: &[bool], blocks: bool) -> Result<(), String> {
        if vals.len() != self.layout.len() {
            return Err(format!("{} fields, but {} columns", vals.len(), self.layout.len()));
        }
        let pick = |names: &[Col]| {
            self.layout.iter().zip(vals).find(|((c, _, _), _)| names.contains(c)).and_then(|(_, v)| *v).unwrap_or("")
        };
        let qid = pick(&[Col::Qseqid, Col::Qaccver, Col::Qacc]).to_string();
        let sid = pick(&[Col::Sseqid, Col::Saccver, Col::Sacc]).to_string();
        // a new query where the id changes (outfmt 7: its blocks)
        let new = match &self.cur {
            None => true,
            Some(c) => !blocks && c.0 != qid,
        };
        if new {
            self.start_query(None);
        }
        let cur = self.cur.as_mut().unwrap();
        if cur.0.is_empty() {
            cur.0 = qid;
        }
        cur.2 += 1;
        let srank = match cur.3.iter().position(|s| *s == sid) {
            Some(k) => {
                if k + 1 == cur.3.len() {
                    self.hsp += 1;
                } else {
                    self.hsp = 1;
                }
                k + 1
            }
            None => {
                cur.3.push(sid);
                self.hsp = 1;
                cur.3.len()
            }
        };
        let mut set = vec![false; self.hb.cols.len()];
        let fixed = [("run", 0i64), ("query_index", self.run_q), ("subject_rank", srank as i64), ("hsp_rank", self.hsp as i64)];
        for (n, v) in fixed {
            let i = self.hb.index(n).unwrap();
            self.hb.cols[i].int(Some(v));
            set[i] = true;
        }
        for (k, ((c, i, sh), v)) in self.layout.iter().zip(vals).enumerate() {
            let (c, i) = (*c, *i);
            if set[i] {
                continue; // a column given twice: the first
            }
            set[i] = true;
            let col = &mut self.hb.cols[i];
            let Some(v) = v else {
                col.null();
                if let Some(s) = sh {
                    self.hb.cols[*s].null();
                    set[*s] = true;
                }
                continue;
            };
            match schema::ty_of(target(c)).unwrap() {
                schema::Ty::Str => {
                    let na = *v == "N/A"
                        && !quoted.get(k).copied().unwrap_or(false)
                        && matches!(c, Col::Ssciname | Col::Scomname | Col::Sblastname | Col::Sskingdom | Col::Staxids);
                    col.str((!na).then_some(*v));
                }
                schema::Ty::F64 => {
                    let x = v.trim().parse::<f64>().ok();
                    let exact = x.is_some_and(|x| print_float(c, x) == *v);
                    col.f64(x);
                    if let Some(s) = sh {
                        self.hb.cols[*s].str((!exact).then_some(*v));
                        set[*s] = true;
                    }
                }
                _ => {
                    let x = if *v == "N/A" {
                        None
                    } else {
                        Some(v.trim().parse::<i64>().map_err(|_| format!("column {}: '{v}' is not an integer", tabular::name(c)))?)
                    };
                    col.int(x);
                    if c == Col::Qlen {
                        self.qlen = x;
                    }
                }
            }
        }
        for (k, done) in set.iter().enumerate() {
            if !done {
                self.hb.cols[k].null();
            }
        }
        self.hb.rows += 1;
        Ok(())
    }
}

fn columns_of(list: &[String]) -> Vec<Col> {
    tabular::parse_columns(list)
}

/// Reads BLAST text output (`path`, `-` for standard input) as `fmt` into
/// result tables in memory; [`super::convert`] writes them to a file.
pub fn import(path: &Path, fmt: &TextFormat) -> Result<Results, String> {
    let text = if path.as_os_str() == "-" {
        let mut s = String::new();
        std::io::Read::read_to_string(&mut std::io::stdin(), &mut s).map_err(|e| e.to_string())?;
        s
    } else {
        std::fs::read_to_string(path).map_err(|e| format!("{}: {e}", path.display()))?
    };
    import_text(&text, fmt, &path.display().to_string())
}

/// [`import`] of text in memory (`name`: recorded as the source).
pub fn import_text(text: &str, fmt: &TextFormat, name: &str) -> Result<Results, String> {
    use serde_json::json;
    let mut run = serde_json::Map::new();
    run.insert("source".into(), json!("import"));
    run.insert("format".into(), json!(fmt.name()));
    run.insert("path".into(), json!(name));
    run.insert("imported".into(), json!(crate::output::store::now()));
    run.insert("note".into(),
               json!("imported from text: values as printed (rounded); columns the text lacks are null"));
    // only outfmt 7 lists every searched query (its comment blocks); the
    // other formats know the queries with hits only: no queries table
    let with_queries = matches!(fmt, TextFormat::Tabular { kind: 7, .. });
    let ing = match fmt {
        TextFormat::Tabular { kind, delim, columns } => tabular_text(text, *kind, delim, columns, &mut run)?,
        TextFormat::Sam | TextFormat::Paf => alignments(text, fmt)?,
    };
    let Ingest { mut hb, mut qb, present, .. } = ing;
    run.insert("columns_present".into(), json!(present));
    let mut meta = HashMap::new();
    meta.insert(schema::KEY_SCHEMA.to_string(), schema::SCHEMA_VERSION.to_string());
    meta.insert(schema::KEY_RUNS.to_string(), serde_json::Value::Array(vec![run.into()]).to_string());
    let s = hb.schema.clone();
    let q = if with_queries { Some(vec![qb.take()?]) } else { None };
    Ok(Results::from_batches(s, vec![hb.take()?], q, meta))
}

fn tabular_text(text: &str, kind: i32, delim: &str, columns: &[String], run: &mut serde_json::Map<String, serde_json::Value>)
                -> Result<Ingest, String> {
    use crate::output::alnfmt::tabular::Spec;
    use serde_json::json;
    let csv = delim == ",";
    let mut quoted: Vec<bool> = Vec::new();
    let split = |l: &str, q: &mut Vec<bool>| -> Vec<String> {
        if csv {
            split_csv(l, delim, q)
        } else {
            q.clear();
            l.split(delim).map(String::from).collect()
        }
    };
    let mut lines = text.lines().peekable();
    // the columns: given, a `20` header, or every `# Fields:` line
    let mut cols = columns_of(columns);
    let mut all = cols.clone();
    if kind == 20 {
        let h = lines.next().ok_or("empty input: -outfmt 20 starts with its header line")?;
        let names = split(h, &mut quoted);
        cols = columns_of(&names);
        all = cols.clone();
        run.insert("columns".into(), json!(names));
    } else if kind == 7 {
        all.clear();
        for l in text.lines().filter(|l| l.starts_with("# Fields: ")) {
            for c in Spec::from_fields_line(l).map_err(|e| e.0)? {
                all.extend(columns_of(&[c.to_string()]));
            }
        }
    } else {
        run.insert("columns".into(), json!(cols.iter().map(|&c| tabular::name(c)).collect::<Vec<_>>()));
    }
    let mut ing = Ingest::new(&all)?;
    if kind != 7 {
        ing.set_layout(&cols)?;
    }
    let mut db: Option<String> = None;
    let mut program: Option<String> = None;
    let mut processed: Option<usize> = None;
    for (n, line) in lines.enumerate() {
        let n = n + 1;
        if kind == 7 && line.starts_with('#') {
            if let Some(t) = line.strip_prefix("# Query: ") {
                ing.start_query(Some(t.to_string()));
            } else if let Some(f) = line.strip_prefix("# Fields: ") {
                let names = Spec::from_fields_line(f).map_err(|e| format!("line {n}: {}", e.0))?;
                let c: Vec<Col> = names.iter().flat_map(|x| columns_of(&[x.to_string()])).collect();
                if run.get("columns").is_none() {
                    run.insert("columns".into(), json!(names));
                }
                ing.set_layout(&c)?;
            } else if let Some(d) = line.strip_prefix("# Database: ") {
                db.get_or_insert(d.to_string());
            } else if let Some(p) = line.strip_prefix("# BLAST processed ") {
                processed = p.split_whitespace().next().and_then(|x| x.parse().ok());
            } else if line.ends_with(" hits found") || line == "#" {
            } else if let Some(p) = line.strip_prefix("# ") {
                if program.is_none() && (p.contains("BLAST")) {
                    program = Some(p.to_string());
                }
            }
            continue;
        }
        if line.is_empty() {
            continue;
        }
        let mut f = split(line, &mut quoted);
        if f.len() > ing.layout.len() {
            f = rejoin(f, &mut quoted, &ing.layout.iter().map(|l| l.0).collect::<Vec<_>>(), delim)
                .map_err(|e| format!("line {n}: {e}"))?;
        }
        let vals: Vec<Option<&str>> = f.iter().map(|s| Some(s.as_str())).collect();
        ing.row(&vals, &quoted, kind == 7).map_err(|e| format!("line {n}: {e}"))?;
    }
    ing.end_query();
    if let Some(d) = db {
        run.insert("database".into(), json!({"arg": d}));
    }
    if let Some(p) = program {
        run.insert("program_line".into(), json!(p));
    }
    if let Some(p) = processed {
        run.insert("queries_searched".into(), json!(p));
    }
    Ok(ing)
}

/// A row with more fields than columns: BLAST prints titles unquoted, so a
/// title holding the delimiter (a comma in CSV) splits. The extra fields go
/// back into the title columns: all of them when there is one; with both
/// `stitle` and `salltitles`, the split where `salltitles` (the titles
/// joined by `<>`) starts with `stitle`.
fn rejoin(f: Vec<String>, quoted: &mut Vec<bool>, cols: &[Col], delim: &str) -> Result<Vec<String>, String> {
    let extra = f.len() - cols.len();
    let free: Vec<usize> = cols.iter().enumerate().filter(|(_, c)| matches!(c, Col::Stitle | Col::Salltitles)).map(|x| x.0).collect();
    // field ranges per column for a given number of extra fields per free column
    let q0 = quoted.clone();
    let build = |give: &[usize]| -> Vec<String> {
        let mut out = Vec::with_capacity(cols.len());
        let mut at = 0;
        for k in 0..cols.len() {
            let take = 1 + free.iter().position(|&i| i == k).map_or(0, |j| give[j]);
            out.push(f[at..at + take].join(delim));
            at += take;
        }
        out
    };
    // the quoted flags follow the fields (a rejoined title: not quoted)
    let flags = |give: &[usize]| -> Vec<bool> {
        let mut out = Vec::with_capacity(cols.len());
        let mut at = 0;
        for k in 0..cols.len() {
            let take = 1 + free.iter().position(|&i| i == k).map_or(0, |j| give[j]);
            out.push(take == 1 && q0.get(at).copied().unwrap_or(false));
            at += take;
        }
        out
    };
    match free.len() {
        1 => {
            *quoted = flags(&[extra]);
            Ok(build(&[extra]))
        }
        2 => {
            let (a, b) = (free[0], free[1]);
            let fit = (0..=extra).find(|&k| {
                let v = build(&[k, extra - k]);
                let (t, all) = if cols[a] == Col::Stitle { (&v[a], &v[b]) } else { (&v[b], &v[a]) };
                all == t || all.starts_with(&format!("{t}<>"))
            });
            match fit {
                None => Err("more fields than columns, and the titles cannot be told apart".into()),
                Some(k) => {
                    *quoted = flags(&[k, extra - k]);
                    Ok(build(&[k, extra - k]))
                }
            }
        }
        _ => Err(format!("{} fields, but {} columns (a value holds the delimiter?)", f.len(), cols.len())),
    }
}

/// SAM or PAF: each record's columns as the converter derives them.
fn alignments(text: &str, fmt: &TextFormat) -> Result<Ingest, String> {
    use crate::output::alnfmt::{self, Format, tabular::value};
    let f = if *fmt == TextFormat::Sam { Format::Sam } else { Format::Paf };
    let (recs, _) = alnfmt::read(&f, text).map_err(|e| e.0)?;
    let names = ["qseqid", "qlen", "sseqid", "slen", "qstart", "qend", "sstart", "send", "sstrand", "length", "nident",
                 "mismatch", "gapopen", "gaps", "score", "evalue", "bitscore", "btop", "cigar"];
    let cols: Vec<Col> = names.iter().flat_map(|n| columns_of(&[n.to_string()])).collect();
    let mut ing = Ingest::new(&cols)?;
    ing.set_layout(&cols)?;
    for r in &recs {
        let v: Vec<Option<String>> = names.iter().map(|c| value(r, c)).collect();
        let refs: Vec<Option<&str>> = v.iter().map(|x| x.as_deref()).collect();
        ing.row(&refs, &[], false)?;
    }
    ing.end_query();
    Ok(ing)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn csv_split() {
        let mut q = Vec::new();
        assert_eq!(split_csv(r#"a,"b, c",3,"x\"y""#, ",", &mut q), vec!["a", "b, c", "3", "x\"y"]);
        assert_eq!(q, vec![false, true, false, true]);
        assert_eq!(split_csv("a,,b", ",", &mut q), vec!["a", "", "b"]);
    }

    #[test]
    fn floats_round_trip() {
        // %3d for 99.9 < b <= 99999: the text "99" parses back to a value
        // that prints " 99.0"
        assert_ne!(print_float(Col::Bitscore, 99.0), "99");
        assert_eq!(print_float(Col::Bitscore, 123.0), "123");
        assert_eq!(print_float(Col::Evalue, 1.23e-50), "1.23e-50");
    }
}
