//! Per-alignment strings: CIGAR (`M` or `=`/`X`), BLAST's BTOP and
//! qseq/sseq, minimap2's `cs`, SAM's `MD`. Each is parsed into and written
//! from the record's edit script (docs/spec/alignment_formats.md).

use super::{complement, edits_from_columns, err, Alignment, Column, Edit, Op, Result};

const NEED_ALN: &str = "an alignment (a btop, qseq+sseq, cigar or cigar_eqx column; a PAF cg/cs tag; a SAM CIGAR)";

fn need_edits(r: &Alignment, what: &str) -> Result<()> {
    if r.edits.is_none() {
        return err(format!("{}: {what} needs {NEED_ALN}", r.who()));
    }
    Ok(())
}

fn need_eqx(r: &Alignment, what: &str) -> Result<()> {
    need_edits(r, what)?;
    if !r.has_eqx() {
        return err(format!(
            "{}: {what} needs to know which aligned columns are identical, but only an M CIGAR is known: \
             give btop, qseq+sseq or cigar_eqx, or both sequences (--query-fasta and --subject-fasta)",
            r.who()
        ));
    }
    Ok(())
}

/// Run-length encodes (op, len) pairs, merging equal neighbours.
fn rle(ops: impl Iterator<Item = (u8, u64)>) -> String {
    let mut out = String::new();
    let mut cur: Option<(u8, u64)> = None;
    for (o, n) in ops.filter(|x| x.1 > 0) {
        match cur.as_mut() {
            Some((c, m)) if *c == o => *m += n,
            _ => {
                if let Some((c, m)) = cur {
                    out += &format!("{m}{}", c as char);
                }
                cur = Some((o, n));
            }
        }
    }
    if let Some((c, m)) = cur {
        out += &format!("{m}{}", c as char);
    }
    out
}

/// The CIGAR, subject-forward order, no clipping. `eqx`: `=`/`X` (fails
/// when only `M` is known), else `M`.
pub fn cigar(r: &Alignment, eqx: bool) -> Result<String> {
    if eqx {
        need_eqx(r, "cigar_eqx")?;
    } else {
        need_edits(r, "cigar")?;
    }
    let e = r.edits.as_ref().unwrap();
    Ok(rle(e.iter().map(|e| {
        let o = if !eqx && matches!(e.op, Op::Match | Op::Mismatch) { b'M' } else { e.op.code() };
        (o, e.len)
    })))
}

/// Parses a CIGAR of `M`, `=`, `X`, `I`, `D` (no clipping or skips).
pub fn parse_cigar(s: &str) -> Result<Vec<Edit>> {
    let mut out = Vec::new();
    let mut n: u64 = 0;
    let mut digits = false;
    for c in s.bytes() {
        if c.is_ascii_digit() {
            n = n.checked_mul(10).and_then(|x| x.checked_add((c - b'0') as u64)).ok_or_else(|| bad_cigar(s))?;
            digits = true;
        } else {
            let op = Op::from_code(c).ok_or_else(|| {
                super::Error(format!("CIGAR '{s}': operation '{}' is not one of M = X I D", c as char))
            })?;
            if !digits {
                return Err(bad_cigar(s));
            }
            out.push(Edit::new(op, n));
            n = 0;
            digits = false;
        }
    }
    if digits || s.is_empty() {
        return Err(bad_cigar(s));
    }
    Ok(out)
}

fn bad_cigar(s: &str) -> super::Error {
    super::Error(format!("'{s}' is not a valid CIGAR"))
}

/// The record's columns in BLAST order (query plus strand: reversed and
/// complemented on a minus strand alignment).
fn blast_order(r: &Alignment) -> Vec<Column> {
    let mut c = r.columns();
    if r.minus() {
        c.reverse();
        for x in c.iter_mut() {
            x.q = x.q.map(complement);
            x.s = x.s.map(complement);
        }
    }
    c
}

/// Columns given in BLAST order, as edits in subject-forward order.
fn from_blast_order(mut c: Vec<Column>, minus: bool) -> Vec<Edit> {
    if minus {
        c.reverse();
        for x in c.iter_mut() {
            x.q = x.q.map(complement);
            x.s = x.s.map(complement);
        }
    }
    edits_from_columns(&c)
}

/// BLAST's BTOP: on the query plus strand, identical runs as numbers, else
/// the query letter then the subject letter (`-` for a gap).
pub fn btop(r: &Alignment) -> Result<String> {
    need_eqx(r, "btop")?;
    let mut out = String::new();
    let mut run = 0u64;
    for c in blast_order(r) {
        if c.op == Op::Match {
            run += 1;
            continue;
        }
        if run > 0 {
            out += &run.to_string();
            run = 0;
        }
        let (q, s) = match c.op {
            Op::Mismatch => (c.q, c.s),
            Op::Ins => (c.q, Some(b'-')),
            _ => (Some(b'-'), c.s),
        };
        match (q, s) {
            (Some(q), Some(s)) => {
                out.push(q as char);
                out.push(s as char);
            }
            _ => {
                return err(format!(
                    "{}: btop needs the residues at mismatches and gaps: give btop or qseq+sseq, \
                     a PAF cs tag, a SAM SEQ and MD, or the sequences (--query-fasta and --subject-fasta)",
                    r.who()
                ))
            }
        }
    }
    if run > 0 {
        out += &run.to_string();
    }
    Ok(out)
}

/// Parses a BTOP (`minus`: the alignment is on the minus strand).
pub fn parse_btop(s: &str, minus: bool) -> Result<Vec<Edit>> {
    let b = s.as_bytes();
    let mut cols = Vec::new();
    let mut i = 0;
    while i < b.len() {
        if b[i].is_ascii_digit() {
            let j = (i..b.len()).find(|&j| !b[j].is_ascii_digit()).unwrap_or(b.len());
            let n: u64 = s[i..j].parse().map_err(|_| super::Error(format!("BTOP '{s}': bad number")))?;
            cols.extend(std::iter::repeat_n(Column { op: Op::Match, q: None, s: None }, n as usize));
            i = j;
        } else {
            if i + 1 >= b.len() || b[i + 1].is_ascii_digit() {
                return err(format!("BTOP '{s}': unpaired letter at offset {i}"));
            }
            let (q, t) = (b[i], b[i + 1]);
            cols.push(match (q, t) {
                (b'-', b'-') => return err(format!("BTOP '{s}': a gap against a gap at offset {i}")),
                (b'-', _) => Column { op: Op::Del, q: None, s: Some(t) },
                (_, b'-') => Column { op: Op::Ins, q: Some(q), s: None },
                _ => Column { op: Op::Mismatch, q: Some(q), s: Some(t) },
            });
            i += 2;
        }
    }
    Ok(from_blast_order(cols, minus))
}

/// BLAST's qseq/sseq: the aligned strings in BLAST order.
pub fn aligned_strings(r: &Alignment) -> Result<(String, String)> {
    need_edits(r, "qseq/sseq")?;
    if !r.letters_complete() {
        return err(format!(
            "{}: qseq/sseq need every aligned residue: give qseq+sseq, a PAF long cs tag, a SAM SEQ and MD, \
             or the sequences (--query-fasta and --subject-fasta)",
            r.who()
        ));
    }
    let (mut q, mut s) = (String::new(), String::new());
    for c in blast_order(r) {
        q.push(c.q.map_or('-', |x| x as char));
        s.push(c.s.map_or('-', |x| x as char));
    }
    Ok((q, s))
}

/// One of BLAST's qseq (`query`) or sseq: needs only that side's letters.
pub fn aligned_one(r: &Alignment, query: bool) -> Result<String> {
    need_edits(r, if query { "qseq" } else { "sseq" })?;
    let mut out = String::new();
    for c in blast_order(r) {
        let (used, l) = if query { (c.op.uses_query(), c.q) } else { (c.op.uses_subject(), c.s) };
        match (used, l) {
            (false, _) => out.push('-'),
            (true, Some(x)) => out.push(x as char),
            (true, None) => {
                return err(format!(
                    "{}: {} needs every aligned {} residue: give qseq+sseq, a PAF long cs tag, a SAM SEQ (and MD), \
                     or the sequence (--{}-fasta)",
                    r.who(),
                    if query { "qseq" } else { "sseq" },
                    if query { "query" } else { "subject" },
                    if query { "query" } else { "subject" }
                ));
            }
        }
    }
    Ok(out)
}

/// Parses BLAST's qseq/sseq.
pub fn parse_aligned(qa: &str, sa: &str, minus: bool) -> Result<Vec<Edit>> {
    if qa.len() != sa.len() {
        return err(format!("qseq and sseq differ in length ({} and {})", qa.len(), sa.len()));
    }
    let mut cols = Vec::with_capacity(qa.len());
    for (&q, &s) in qa.as_bytes().iter().zip(sa.as_bytes()) {
        cols.push(match (q, s) {
            (b'-', b'-') => return err("qseq and sseq have a gap against a gap"),
            (b'-', _) => Column { op: Op::Del, q: None, s: Some(s) },
            (_, b'-') => Column { op: Op::Ins, q: Some(q), s: None },
            _ => Column {
                op: if super::same_base(q, s) { Op::Match } else { Op::Mismatch },
                q: Some(q),
                s: Some(s),
            },
        });
    }
    Ok(from_blast_order(cols, minus))
}

/// minimap2's `cs` (subject-forward): `:n` or `=ACGT` for identical
/// runs (the long form when the letters are known), `*rq` per mismatch
/// (subject then query letter), `+seq` insertion, `-seq` deletion;
/// difference letters lower case as minimap2 writes them. `None` when the
/// alignment or the residues at its differences are not all known.
pub fn cs(r: &Alignment) -> Option<String> {
    if !r.has_eqx() {
        return None;
    }
    let mut out = String::new();
    let low = |v: &[u8]| String::from_utf8_lossy(&v.to_ascii_lowercase()).into_owned();
    for e in r.edits.as_ref()? {
        match e.op {
            Op::Match => match e.q.as_ref().or(e.s.as_ref()) {
                Some(l) => {
                    out.push('=');
                    out += &String::from_utf8_lossy(l);
                }
                None => {
                    out += &format!(":{}", e.len);
                }
            },
            Op::Mismatch => {
                let (q, s) = (e.q.as_ref()?, e.s.as_ref()?);
                for k in 0..e.len as usize {
                    out.push('*');
                    out += &low(&[s[k], q[k]]);
                }
            }
            Op::Ins => {
                out.push('+');
                out += &low(e.q.as_ref()?);
            }
            Op::Del => {
                out.push('-');
                out += &low(e.s.as_ref()?);
            }
            Op::Aligned => return None,
        }
    }
    Some(out)
}

/// Parses a `cs` tag (short or long form). Difference letters are read
/// upper case (minimap2 writes them lower case).
pub fn parse_cs(s: &str) -> Result<Vec<Edit>> {
    let b = s.as_bytes();
    let bad = |m: &str| super::Error(format!("cs '{s}': {m}"));
    let mut cols = Vec::new();
    let mut i = 0;
    let word_end = |i: usize| (i..b.len()).find(|&j| b"=:*+-~".contains(&b[j])).unwrap_or(b.len());
    while i < b.len() {
        let c = b[i];
        i += 1;
        match c {
            b':' => {
                let j = (i..b.len()).find(|&j| !b[j].is_ascii_digit()).unwrap_or(b.len());
                let n: u64 = s[i..j].parse().map_err(|_| bad("bad length after ':'"))?;
                cols.extend(std::iter::repeat_n(Column { op: Op::Match, q: None, s: None }, n as usize));
                i = j;
            }
            b'=' => {
                let j = word_end(i);
                for &l in &b[i..j] {
                    cols.push(Column { op: Op::Match, q: Some(l), s: Some(l) });
                }
                i = j;
            }
            b'*' => {
                if i + 2 > b.len() {
                    return Err(bad("truncated '*'"));
                }
                let (r, q) = (b[i].to_ascii_uppercase(), b[i + 1].to_ascii_uppercase());
                cols.push(Column { op: Op::Mismatch, q: Some(q), s: Some(r) });
                i += 2;
            }
            b'+' | b'-' => {
                let j = word_end(i);
                if j == i {
                    return Err(bad("empty indel"));
                }
                for &l in &b[i..j] {
                    let l = l.to_ascii_uppercase();
                    cols.push(if c == b'+' {
                        Column { op: Op::Ins, q: Some(l), s: None }
                    } else {
                        Column { op: Op::Del, q: None, s: Some(l) }
                    });
                }
                i = j;
            }
            b'~' => return Err(bad("introns ('~') are not supported")),
            _ => return Err(bad(&format!("unexpected '{}'", c as char))),
        }
    }
    Ok(edits_from_columns(&cols))
}

/// SAM's `MD` (subject letters at mismatches and deletions). `None` when
/// the =/X split or those letters are not known.
pub fn md(r: &Alignment) -> Option<String> {
    if !r.has_eqx() {
        return None;
    }
    let mut out = String::new();
    let mut n = 0u64;
    for e in r.edits.as_ref()? {
        match e.op {
            Op::Match => n += e.len,
            Op::Mismatch => {
                for &l in e.s.as_ref()? {
                    out += &n.to_string();
                    out.push(l as char);
                    n = 0;
                }
            }
            Op::Del => {
                out += &n.to_string();
                out.push('^');
                out += &String::from_utf8_lossy(e.s.as_ref()?);
                n = 0;
            }
            Op::Ins => {}
            Op::Aligned => return None,
        }
    }
    out += &n.to_string();
    Some(out)
}

/// Applies an `MD` tag: splits `M` into `=`/`X`, adds subject letters at
/// mismatches and deletions, and checks it against `edits`.
pub fn apply_md(edits: &[Edit], md: &str) -> Result<Vec<Edit>> {
    let bad = |m: &str| super::Error(format!("MD '{md}' does not fit the CIGAR: {m}"));
    let mut cols: Vec<Column> = Vec::new();
    for e in edits {
        for k in 0..e.len as usize {
            cols.push(Column { op: e.op, q: e.q.as_ref().map(|x| x[k]), s: e.s.as_ref().map(|x| x[k]) });
        }
    }
    let b = md.as_bytes();
    let mut i = 0;
    let mut c = 0usize; // column cursor
    let next_aligned = |c: &mut usize, cols: &[Column]| -> Option<usize> {
        while *c < cols.len() && cols[*c].op == Op::Ins {
            *c += 1;
        }
        if *c < cols.len() { Some(*c) } else { None }
    };
    while i < b.len() {
        if b[i].is_ascii_digit() {
            let j = (i..b.len()).find(|&j| !b[j].is_ascii_digit()).unwrap_or(b.len());
            let n: usize = md[i..j].parse().map_err(|_| bad("bad number"))?;
            for _ in 0..n {
                let k = next_aligned(&mut c, &cols).ok_or_else(|| bad("too long"))?;
                match cols[k].op {
                    Op::Aligned | Op::Match => cols[k].op = Op::Match,
                    _ => return Err(bad("a match where the CIGAR has no match")),
                }
                c += 1;
            }
            i = j;
        } else if b[i] == b'^' {
            i += 1;
            let j = (i..b.len()).find(|&j| b[j].is_ascii_digit()).unwrap_or(b.len());
            for &l in &b[i..j] {
                let k = next_aligned(&mut c, &cols).ok_or_else(|| bad("too long"))?;
                if cols[k].op != Op::Del {
                    return Err(bad("a deletion where the CIGAR has none"));
                }
                cols[k].s = Some(l);
                c += 1;
            }
            i = j;
        } else {
            let k = next_aligned(&mut c, &cols).ok_or_else(|| bad("too long"))?;
            match cols[k].op {
                Op::Aligned | Op::Mismatch => cols[k].op = Op::Mismatch,
                _ => return Err(bad("a mismatch where the CIGAR has none")),
            }
            cols[k].s = Some(b[i]);
            c += 1;
            i += 1;
        }
    }
    if next_aligned(&mut c, &cols).is_some() {
        return Err(bad("too short"));
    }
    Ok(edits_from_columns(&cols))
}
