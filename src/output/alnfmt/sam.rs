//! SAM: the query is the read (QNAME), the subject the reference (RNAME);
//! POS 1-based on the subject forward strand; FLAG 16 for minus; the
//! CIGAR clipped to the whole query (docs/spec/alignment_formats.md).
//!
//! Stock BLAST's `-outfmt 17` uses the inverse roles (the query is the
//! reference); it is read with `blast = true` and the roles swapped back.

use std::collections::HashMap;
use std::sync::Arc;

use super::tags::{self, Want};
use super::{err, reverse_complement, strings, Alignment, Result, Strand};

pub fn write(recs: &[Alignment]) -> Result<String> {
    let mut out = header(&subjects(recs)?);
    let mut queries: HashMap<&str, ()> = HashMap::new();
    let secondary: Vec<bool> = recs.iter().map(|r| queries.insert(&r.qname, ()).is_some()).collect();
    body(&mut out, recs, &secondary)?;
    Ok(out)
}

/// The subjects of `recs` in first-seen order, with their lengths.
pub fn subjects(recs: &[Alignment]) -> Result<Vec<(String, u64)>> {
    let mut seen: Vec<(String, u64)> = Vec::new();
    let mut at: HashMap<&str, usize> = HashMap::new();
    for r in recs {
        let l = r.slen.ok_or_else(|| {
            super::Error(format!(
                "{}: SAM needs the subject length for its @SQ line (give an slen column or --subject-fasta)",
                r.who()
            ))
        })?;
        match at.get(r.sname.as_str()) {
            Some(&k) if seen[k].1 != l => return err(format!("subject {} has two lengths ({} and {l})", r.sname, seen[k].1)),
            Some(_) => {}
            None => {
                at.insert(&r.sname, seen.len());
                seen.push((r.sname.clone(), l));
            }
        }
    }
    Ok(seen)
}

/// The header: `@HD`, an `@SQ` line per subject, `@PG`.
pub fn header(subjects: &[(String, u64)]) -> String {
    let mut out = String::from("@HD\tVN:1.6\tSO:unsorted\n");
    for (n, l) in subjects {
        out += &format!("@SQ\tSN:{n}\tLN:{l}\n");
    }
    out += &format!("@PG\tID:alnconvert\tPN:alnconvert\tVN:{}\n", env!("CARGO_PKG_VERSION"));
    out
}

/// The alignment lines of `recs` (`secondary[i]`: FLAG 256 on record i).
pub fn body(out: &mut String, recs: &[Alignment], secondary: &[bool]) -> Result<()> {
    for (r, &sec) in recs.iter().zip(secondary) {
        let who = r.who();
        if r.edits.is_none() {
            return err(format!(
                "{who}: SAM needs an alignment for its CIGAR (a btop, qseq+sseq, cigar or cigar_eqx column)"
            ));
        }
        let ql = r.qlen.ok_or_else(|| {
            super::Error(format!("{who}: SAM needs the query length to clip the CIGAR (give a qlen column or --query-fasta)"))
        })?;
        let mut flag = if r.minus() { 16 } else { 0 };
        if sec {
            flag |= 256;
        }
        let (lead, trail) = if r.minus() { (ql - r.qend, r.qstart) } else { (r.qstart, ql - r.qend) };
        let (seq, clip) = match (&r.query, r.query_letters()) {
            (Some(q), _) => (String::from_utf8_lossy(&if r.minus() { reverse_complement(q) } else { q.to_vec() }).into_owned(), 'S'),
            (None, Some(l)) => (String::from_utf8_lossy(&l).into_owned(), 'H'),
            (None, None) => ("*".to_string(), 'H'),
        };
        let mut cigar = String::new();
        if lead > 0 {
            cigar += &format!("{lead}{clip}");
        }
        cigar += &strings::cigar(r, r.has_eqx())?;
        if trail > 0 {
            cigar += &format!("{trail}{clip}");
        }
        let t = tags::write(r, &Want { cg: false, cs: seq == "*", md: true }, &["mapq"]);
        *out += &format!(
            "{}\t{flag}\t{}\t{}\t{}\t{cigar}\t*\t0\t0\t{seq}\t*",
            r.qname,
            r.sname,
            r.sstart + 1,
            r.extra("mapq").unwrap_or("255")
        );
        for x in t {
            out.push('\t');
            *out += &x;
        }
        out.push('\n');
    }
    Ok(())
}

/// Reads SAM. Unmapped records (FLAG 4) are skipped and counted in the
/// notes. `blast`: stock BLAST `-outfmt 17` layout (roles swapped back).
pub fn read(text: &str, blast: bool) -> Result<(Vec<Alignment>, Vec<String>)> {
    let mut lens: HashMap<String, u64> = HashMap::new();
    let mut out = Vec::new();
    let mut unmapped = 0usize;
    let mut is_blast = false;
    for (n, line) in text.lines().enumerate() {
        if line.starts_with('@') {
            if line.starts_with("@SQ\t") {
                let get = |k: &str| line.split('\t').find_map(|f| f.strip_prefix(k));
                if let (Some(sn), Some(ln)) = (get("SN:"), get("LN:")) {
                    let l = ln.parse().map_err(|_| super::Error(format!("SAM line {}: bad LN '{ln}'", n + 1)))?;
                    lens.insert(sn.to_string(), l);
                }
            } else if line.starts_with("@PG\t") && line.split('\t').any(|f| f == "PN:blastn") {
                is_blast = true;
            }
            continue;
        }
        if line.trim().is_empty() {
            continue;
        }
        if is_blast && !blast {
            return err(
                "this SAM was written by stock BLAST (-outfmt 17), which uses the query as the reference: \
                 read it with --from blast-sam",
            );
        }
        match read_line(line, &lens, blast).map_err(|e| super::Error(format!("SAM line {}: {e}", n + 1)))? {
            Some(mut r) => {
                if blast {
                    r.swap_roles();
                }
                out.push(r)
            }
            None => unmapped += 1,
        }
    }
    let notes = if unmapped > 0 { vec![format!("{unmapped} unmapped SAM records skipped")] } else { Vec::new() };
    Ok((out, notes))
}

fn read_line(line: &str, lens: &HashMap<String, u64>, blast: bool) -> Result<Option<Alignment>> {
    let f: Vec<&str> = line.split('\t').collect();
    if f.len() < 11 {
        return err(format!("{} fields; SAM has at least 11", f.len()));
    }
    let flag: u32 = f[1].parse().map_err(|_| super::Error(format!("bad FLAG '{}'", f[1])))?;
    if flag & 4 != 0 {
        return Ok(None);
    }
    let pos: u64 = f[3].parse().map_err(|_| super::Error(format!("bad POS '{}'", f[3])))?;
    if pos == 0 {
        return err("a mapped record with POS 0");
    }
    let cig = f[5];
    if cig == "*" {
        return err("a mapped record without a CIGAR");
    }
    // clips: [H][S] ops [S][H]
    let toks: Vec<(u64, u8)> = {
        let mut v = Vec::new();
        let mut n: u64 = 0;
        for c in cig.bytes() {
            if c.is_ascii_digit() {
                n = n * 10 + (c - b'0') as u64;
            } else {
                v.push((n, c));
                n = 0;
            }
        }
        v
    };
    let mut lo = 0;
    let mut hi = toks.len();
    let (mut lead_h, mut lead_s, mut trail_h, mut trail_s) = (0, 0, 0, 0);
    if lo < hi && toks[lo].1 == b'H' {
        lead_h = toks[lo].0;
        lo += 1;
    }
    if lo < hi && toks[lo].1 == b'S' {
        lead_s = toks[lo].0;
        lo += 1;
    }
    if hi > lo && toks[hi - 1].1 == b'H' {
        trail_h = toks[hi - 1].0;
        hi -= 1;
    }
    if hi > lo && toks[hi - 1].1 == b'S' {
        trail_s = toks[hi - 1].0;
        hi -= 1;
    }
    let mid: String = toks[lo..hi].iter().map(|(n, c)| format!("{n}{}", *c as char)).collect();
    let edits = strings::parse_cigar(&mid)
        .map_err(|e| super::Error(format!("CIGAR {cig}: {e} (clips only at the ends; N and P are not supported)")))?;
    let qcons: u64 = edits.iter().filter(|e| e.op.uses_query()).map(|e| e.len).sum();
    let scons: u64 = edits.iter().filter(|e| e.op.uses_subject()).map(|e| e.len).sum();
    let mut r = Alignment::new(f[0], f[2]);
    r.strand = if flag & 16 != 0 { Strand::Minus } else { Strand::Plus };
    let ql = lead_h + lead_s + qcons + trail_s + trail_h;
    r.qlen = Some(ql);
    let (lead, trail) = (lead_h + lead_s, trail_h + trail_s);
    if r.minus() {
        r.qstart = trail;
        r.qend = ql - lead;
    } else {
        r.qstart = lead;
        r.qend = ql - trail;
    }
    r.sstart = pos - 1;
    r.send = r.sstart + scons;
    r.slen = lens.get(f[2]).copied();
    r.edits = Some(edits);
    if f[9] != "*" {
        let seq = f[9].as_bytes();
        if seq.len() as u64 != lead_s + qcons + trail_s {
            return err(format!("SEQ has {} bases, the CIGAR {}", seq.len(), lead_s + qcons + trail_s));
        }
        r.fill(&seq[lead_s as usize..(lead_s + qcons) as usize], true)?;
        if lead_h == 0 && trail_h == 0 {
            r.query = Some(Arc::new(if r.minus() { reverse_complement(seq) } else { seq.to_vec() }));
        }
    }
    if f[4] != "255" {
        r.extra.push(("mapq".into(), f[4].to_string()));
    }
    // stock BLAST's NM:i counts gap columns only and its PI:f is
    // identities over the non-gap columns: neither is the standard meaning,
    // so they are kept under explicit names, NM_B and PI_B (zb:Z on output)
    let mut kept: Vec<(String, String)> = Vec::new();
    let opt: Vec<&str> = f[11..]
        .iter()
        .copied()
        .filter(|t| {
            if !blast {
                return true;
            }
            for (tag, name) in [("NM:i:", "NM_B"), ("PI:f:", "PI_B")] {
                if let Some(v) = t.strip_prefix(tag) {
                    kept.push((name.into(), v.into()));
                    return false;
                }
            }
            true
        })
        .collect();
    tags::read(&mut r, &opt, true)?;
    r.extra.extend(kept);
    r.validate()?;
    Ok(Some(r))
}
