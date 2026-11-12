//! BLAST tabular (`-outfmt 6`, `7` with comment lines, `10` comma
//! separated): 1-based inclusive coordinates, qstart < qend, a minus
//! strand hit has sstart > send; qseq/sseq/btop on the query plus strand.

use super::strings;
use super::{err, Alignment, Result, Strand};

/// Column names and `# Fields:` labels. Copied from blast-rs
/// src/blastn/tabular.rs `SPECS` (itself BLAST's `sc_FieldNames` /
/// descriptions); keep in step.
pub const COLUMNS: [(&str, &str); 63] = [
    ("qseqid", "query id"),
    ("qgi", "query gi"),
    ("qacc", "query acc."),
    ("qaccver", "query acc.ver"),
    ("qlen", "query length"),
    ("sseqid", "subject id"),
    ("sallseqid", "subject ids"),
    ("sgi", "subject gi"),
    ("sallgi", "subject gis"),
    ("sacc", "subject acc."),
    ("saccver", "subject acc.ver"),
    ("sallacc", "subject accs."),
    ("slen", "subject length"),
    ("qstart", "q. start"),
    ("qend", "q. end"),
    ("sstart", "s. start"),
    ("send", "s. end"),
    ("qseq", "query seq"),
    ("sseq", "subject seq"),
    ("evalue", "evalue"),
    ("bitscore", "bit score"),
    ("score", "score"),
    ("length", "alignment length"),
    ("pident", "% identity"),
    ("nident", "identical"),
    ("mismatch", "mismatches"),
    ("kdiv", "kimura divergence"),
    ("cpg_kdiv", "kimura cpg adjusted"),
    ("cpg_sites", "cpg sites"),
    ("transi", "transitions"),
    ("transv", "transversions"),
    ("perc_sub", "perc. substitution"),
    ("perc_query_gap", "perc. query gaps"),
    ("perc_db_gap", "perc. db gaps"),
    ("positive", "positives"),
    ("gapopen", "gap opens"),
    ("gaps", "gaps"),
    ("ppos", "% positives"),
    ("frames", "query/sbjct frames"),
    ("qframe", "query frame"),
    ("sframe", "sbjct frame"),
    ("btop", "BTOP"),
    ("staxid", "subject tax id"),
    ("ssciname", "subject sci name"),
    // BLAST's label (plural) for the singular column
    ("scomname", "subject com names"),
    ("sblastname", "subject blast name"),
    ("sskingdom", "subject super kingdom"),
    ("staxids", "subject tax ids"),
    ("sscinames", "subject sci names"),
    ("scomnames", "subject com names"),
    ("sblastnames", "subject blast names"),
    ("sskingdoms", "subject super kingdoms"),
    ("stitle", "subject title"),
    ("salltitles", "subject titles"),
    ("sstrand", "subject strand"),
    ("qcovs", "% query coverage per subject"),
    ("qcovhsp", "% query coverage per hsp"),
    ("qcovus", "% query coverage per uniq subject"),
    // blast-rs extensions: PAF/SAM-style CIGAR
    ("cigar", "CIGAR"),
    ("cigar_eqx", "CIGAR (=/X)"),
    // converter columns (not blastn's; docs/spec/alignment_formats.md): edit
    // distances and identity under explicit names
    ("NM_S", "NM_S"),
    ("NM_B", "NM_B"),
    ("PI_B", "PI_B"),
];

/// `kDfltArgTabularOutputFmt`
pub const STD: [&str; 12] =
    ["qaccver", "saccver", "pident", "length", "mismatch", "gapopen", "qstart", "qend", "sstart", "send", "evalue", "bitscore"];

const QUERY_IDS: [&str; 3] = ["qseqid", "qaccver", "qacc"];
const SUBJECT_IDS: [&str; 3] = ["sseqid", "saccver", "sacc"];

pub fn is_column(name: &str) -> bool {
    COLUMNS.iter().any(|c| c.0 == name)
}

pub fn label(name: &str) -> &'static str {
    COLUMNS.iter().find(|c| c.0 == name).map(|c| c.1).unwrap_or("?")
}

/// A tabular layout: the columns, `-outfmt 7` comment lines, delimiter.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Spec {
    pub columns: Vec<&'static str>,
    pub comments: bool,
    pub delim: String,
}

impl Spec {
    /// Parses an `-outfmt` value: an optional format number (6, 7 or 10
    /// for comma separated), `delim=X`, then column names; `std` adds the
    /// default twelve, `-name` removes a column, a column is added once.
    /// Unlike BLAST, an unknown name is an error. No names → `std`.
    pub fn parse(s: &str) -> Result<Spec> {
        let mut spec = Spec { columns: Vec::new(), comments: false, delim: "\t".into() };
        let mut toks = s.split_whitespace().peekable();
        match toks.peek().copied() {
            Some("6") => {
                toks.next();
            }
            Some("7") => {
                spec.comments = true;
                toks.next();
            }
            Some("10") => {
                spec.delim = ",".into();
                toks.next();
            }
            _ => {}
        }
        let add = |v: &mut Vec<&'static str>, n: &'static str| {
            if !v.contains(&n) {
                v.push(n)
            }
        };
        let find = |n: &str| COLUMNS.iter().find(|c| c.0 == n).map(|c| c.0);
        let mut any = false;
        for t in toks {
            if let Some(d) = t.strip_prefix("delim=") {
                spec.delim = d.into();
                continue;
            }
            any = true;
            if t == "std" {
                STD.iter().for_each(|&c| add(&mut spec.columns, c));
            } else if let Some(n) = t.strip_prefix('-') {
                let c = find(n).ok_or_else(|| super::Error(format!("unknown tabular column '{n}'")))?;
                spec.columns.retain(|&x| x != c);
            } else {
                let c = find(t).ok_or_else(|| super::Error(format!("unknown tabular column '{t}'")))?;
                add(&mut spec.columns, c);
            }
        }
        if !any || spec.columns.is_empty() {
            STD.iter().for_each(|&c| add(&mut spec.columns, c));
        }
        Ok(spec)
    }

    /// The columns of a `# Fields: ` line (labels joined by ", "). The
    /// label "subject com names" is BLAST's for both scomname and
    /// scomnames: the first is read as scomname, a second as scomnames.
    pub fn from_fields_line(line: &str) -> Result<Vec<&'static str>> {
        let body = line.strip_prefix("# Fields: ").unwrap_or(line);
        let mut v: Vec<&'static str> = Vec::new();
        for l in body.split(", ") {
            let c = COLUMNS
                .iter()
                .find(|c| c.1 == l && !v.contains(&c.0))
                .ok_or_else(|| super::Error(format!("unknown field label '{l}' in '{line}'")))?;
            v.push(c.0);
        }
        Ok(v)
    }

    pub fn fields_line(&self) -> String {
        let l: Vec<&str> = self.columns.iter().map(|&c| label(c)).collect();
        format!("# Fields: {}", l.join(", "))
    }
}

/// `pct_int` of blast-rs tabular.rs (BLAST's coverage rounding).
fn pct_int(covered: f64, len: f64) -> i64 {
    let mut p = 100.0 * covered / len;
    if p < 99.0 {
        p += 0.5;
    }
    p as i64
}

/// A column's value computed from the record's core fields (`None` when
/// they do not determine it). Extra fields are not consulted.
pub fn derive(r: &Alignment, col: &str) -> Option<String> {
    let minus = r.minus();
    let pct = |digits: usize| {
        let (n, l) = (r.identities()?, r.length()?);
        Some(if l > 0 { format!("{:.*}", digits, n as f64 / l as f64 * 100.0) } else { "0".into() })
    };
    Some(match col {
        "qseqid" | "qacc" | "qaccver" => r.qname.clone(),
        "sseqid" | "sacc" | "saccver" => r.sname.clone(),
        "qlen" => r.qlen?.to_string(),
        "slen" => r.slen?.to_string(),
        "qstart" => (r.qstart + 1).to_string(),
        "qend" => r.qend.to_string(),
        "sstart" => if minus { r.send } else { r.sstart + 1 }.to_string(),
        "send" => if minus { r.sstart + 1 } else { r.send }.to_string(),
        "qseq" => strings::aligned_one(r, true).ok()?,
        "sseq" => strings::aligned_one(r, false).ok()?,
        "evalue" => r.evalue.clone()?,
        "bitscore" => r.bitscore.clone()?,
        "score" => r.score?.to_string(),
        "length" => r.length()?.to_string(),
        "pident" => pct(3)?,
        "ppos" => pct(2)?,
        "nident" | "positive" => r.identities()?.to_string(),
        "mismatch" => r.mismatches()?.to_string(),
        "gapopen" => r.gap_opens()?.to_string(),
        "gaps" => r.gaps()?.to_string(),
        "frames" => if minus { "1/-1" } else { "1/1" }.into(),
        "qframe" => "1".into(),
        "sframe" => if minus { "-1" } else { "1" }.into(),
        "sstrand" => if minus { "minus" } else { "plus" }.into(),
        "qcovhsp" => pct_int((r.qend - r.qstart) as f64, r.qlen? as f64).to_string(),
        "btop" => strings::btop(r).ok()?,
        "cigar" => strings::cigar(r, false).ok()?,
        "cigar_eqx" => strings::cigar(r, true).ok()?,
        // SAM's NM: mismatches + gap bases
        "NM_S" => (r.mismatches()? + r.gaps()?).to_string(),
        // stock BLAST -outfmt 17's NM: gap columns only
        "NM_B" => r.gaps()?.to_string(),
        // stock BLAST -outfmt 17's PI: identities over non-gap columns
        "PI_B" => {
            let (n, a) = (r.identities()?, r.length()? - r.gaps()?);
            if a > 0 { format!("{:.2}", n as f64 / a as f64 * 100.0) } else { "0".into() }
        }
        _ => return None,
    })
}

/// A column's value: a kept extra field, else derived.
pub fn value(r: &Alignment, col: &str) -> Option<String> {
    r.extra(col).map(str::to_string).or_else(|| derive(r, col))
}

/// Why a column cannot be written.
fn missing(r: &Alignment, col: &str) -> super::Error {
    let why = match col {
        "qlen" => "the query length is not known (give a qlen column, PAF/SAM input, or --query-fasta)".to_string(),
        "slen" => "the subject length is not known (give an slen column, PAF/SAM input, or --subject-fasta)".to_string(),
        "qseq" | "sseq" => strings::aligned_one(r, col == "qseq").unwrap_err().0,
        "btop" => strings::btop(r).unwrap_err().0,
        "cigar" => strings::cigar(r, false).unwrap_err().0,
        "cigar_eqx" | "nident" | "positive" | "mismatch" | "pident" | "ppos" | "NM_S" | "PI_B" => {
            match strings::cigar(r, true) {
                Err(e) => e.0,
                Ok(_) => "not known".into(),
            }
        }
        "length" | "gapopen" | "gaps" | "NM_B" => strings::cigar(r, false).err().map_or("not known".into(), |e| e.0),
        "evalue" | "bitscore" | "score" => "the input has no such value".into(),
        _ => "the input has no such value (it is not derivable from an alignment)".into(),
    };
    let pre = format!("{}: ", r.who());
    super::Error(format!("tabular column {col}: {}", why.strip_prefix(&pre).unwrap_or(&why)))
}

/// Reads tabular text. Columns come from `# Fields:` lines (they win) or
/// `spec`; a row needs a query id, a subject id and the four coordinates.
pub fn read(spec: &Spec, text: &str) -> Result<Vec<Alignment>> {
    let mut cols: Vec<&'static str> = spec.columns.clone();
    let mut out = Vec::new();
    for (n, line) in text.lines().enumerate() {
        let n = n + 1;
        if line.starts_with('#') {
            if line.starts_with("# Fields: ") {
                cols = Spec::from_fields_line(line).map_err(|e| super::Error(format!("line {n}: {e}")))?;
            }
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        if cols.is_empty() {
            return err(
                "tabular input needs its column list: give it (e.g. --fields '6 std qlen slen btop') \
                 or use -outfmt 7 output, whose '# Fields:' lines name the columns",
            );
        }
        let f: Vec<&str> = line.split(spec.delim.as_str()).collect();
        if f.len() != cols.len() {
            return err(format!(
                "line {n}: {} fields, but the column list has {} ({})",
                f.len(),
                cols.len(),
                cols.join(" ")
            ));
        }
        out.push(read_row(&cols, &f).map_err(|e| super::Error(format!("line {n}: {e}")))?);
    }
    Ok(out)
}

fn read_row(cols: &[&'static str], f: &[&str]) -> Result<Alignment> {
    let get = |c: &str| cols.iter().position(|&x| x == c).map(|i| f[i]);
    let id = |set: &[&str], what: &str| -> Result<String> {
        match set.iter().find_map(|c| get(c)) {
            Some(v) => Ok(v.to_string()),
            None => err(format!("tabular input needs a {what} id column ({})", set.join(", "))),
        }
    };
    let num = |c: &str| -> Result<Option<u64>> {
        match get(c) {
            None => Ok(None),
            Some(v) => v.trim().parse().map(Some).map_err(|_| super::Error(format!("column {c}: '{v}' is not a number"))),
        }
    };
    let mut r = Alignment::new(&id(&QUERY_IDS, "query")?, &id(&SUBJECT_IDS, "subject")?);
    let need = ["qstart", "qend", "sstart", "send"];
    let missing: Vec<&str> = need.iter().copied().filter(|c| get(c).is_none()).collect();
    if !missing.is_empty() {
        return err(format!("tabular input needs the coordinate columns; missing: {}", missing.join(", ")));
    }
    let (qs, qe, ss, se) = (num("qstart")?.unwrap(), num("qend")?.unwrap(), num("sstart")?.unwrap(), num("send")?.unwrap());
    if qs == 0 || qe == 0 || ss == 0 || se == 0 {
        return err("coordinates are 1-based; found 0");
    }
    r.qlen = num("qlen")?;
    r.slen = num("slen")?;
    let srev = if ss == se {
        // one subject base: the strand columns say which way
        match (get("sstrand"), get("sframe"), get("frames")) {
            (Some("minus"), _, _) | (_, Some("-1"), _) => true,
            (_, _, Some(fr)) => fr.ends_with("/-1"),
            _ => false,
        }
    } else {
        ss > se
    };
    let minus = (qs > qe) != srev;
    r.strand = if minus { Strand::Minus } else { Strand::Plus };
    r.qstart = qs.min(qe) - 1;
    r.qend = qs.max(qe);
    r.sstart = ss.min(se) - 1;
    r.send = ss.max(se);
    if let Some(v) = get("score") {
        r.score = Some(v.trim().parse().map_err(|_| super::Error(format!("column score: '{v}' is not an integer")))?);
    }
    for (c, slot) in [("evalue", &mut r.evalue), ("bitscore", &mut r.bitscore)] {
        if let Some(v) = get(c) {
            if v.trim().parse::<f64>().is_err() {
                return err(format!("column {c}: '{v}' is not a number"));
            }
            *slot = Some(v.to_string());
        }
    }
    // the alignment: the richest source, the others checked against it
    let source = if let (Some(q), Some(s)) = (get("qseq"), get("sseq")) {
        Some(("qseq/sseq", strings::parse_aligned(q, s, minus)?))
    } else if let Some(b) = get("btop") {
        Some(("btop", strings::parse_btop(b, minus)?))
    } else if let Some(c) = get("cigar_eqx") {
        Some(("cigar_eqx", strings::parse_cigar(c)?))
    } else if let Some(c) = get("cigar") {
        Some(("cigar", strings::parse_cigar(c)?))
    } else {
        None
    };
    let from = source.as_ref().map(|s| s.0);
    r.edits = source.map(|s| s.1);
    r.validate()?;
    let core = ["qlen", "slen", "qstart", "qend", "sstart", "send", "evalue", "bitscore", "score"];
    for (i, &c) in cols.iter().enumerate() {
        let v = f[i];
        if core.contains(&c) || (QUERY_IDS.contains(&c) && v == r.qname) || (SUBJECT_IDS.contains(&c) && v == r.sname) {
            continue;
        }
        let d = derive(&r, c);
        if d.as_deref() == Some(v) {
            continue;
        }
        if matches!(c, "qseq" | "sseq" | "btop" | "cigar" | "cigar_eqx") && d.is_some() {
            return err(format!("column {c} disagrees with the alignment given by {}", from.unwrap_or("?")));
        }
        r.extra.push((c.to_string(), v.to_string()));
    }
    Ok(r)
}

/// Writes tabular text. With comment lines (`-outfmt 7`), each run of one
/// query's rows gets `# Query:`, `# Fields:` and `# N hits found` lines
/// (BLAST's program, database and summary lines are not reproduced: the
/// record does not carry them).
pub fn write(spec: &Spec, recs: &[Alignment]) -> Result<String> {
    let mut out = String::new();
    let mut i = 0;
    while i < recs.len() {
        let j = if spec.comments {
            (i..recs.len()).find(|&j| recs[j].qname != recs[i].qname).unwrap_or(recs.len())
        } else {
            recs.len()
        };
        if spec.comments {
            out += &format!("# Query: {}\n{}\n# {} hits found\n", recs[i].qname, spec.fields_line(), j - i);
        }
        for r in &recs[i..j] {
            let mut vals = Vec::with_capacity(spec.columns.len());
            for &c in &spec.columns {
                vals.push(value(r, c).ok_or_else(|| super::Error(format!("{}: {}", r.who(), missing(r, c))))?);
            }
            out += &vals.join(&spec.delim);
            out.push('\n');
        }
        i = j;
    }
    Ok(out)
}
