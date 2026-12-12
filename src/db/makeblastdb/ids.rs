//! Sequence ids for `makeblastdb -parse_seqids`, as BLAST 2.17 parses,
//! stores and indexes them.
//!
//! Accepted: one id per defline, of the form `gi|N`, `lcl|X` or `gnl|DB|T`.
//! Anything whose result is not known to match makeblastdb's exactly is
//! refused with an error: bare ids (`chr1`, whose type NCBI decides with
//! its accession table), other typed ids (`ref|`, `gb|`, ...), several ids
//! or deflines, unusual characters, and ids NCBI rewrites or warns about.

use super::{ber_int, ber_string};

/// A local or general id's value: an integer when it is all digits, starts
/// with 1-9 and fits in an Int4 (`CObject_id::SetStrOrId`), else a string.
#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum Obj {
    Id(u32),
    Str(String),
}

impl Obj {
    fn of(s: &str) -> Obj {
        let b = s.as_bytes();
        if !b.is_empty() && (b'1'..=b'9').contains(&b[0]) && b.iter().all(u8::is_ascii_digit)
            && let Ok(v) = s.parse::<u32>()
            && v <= i32::MAX as u32
        {
            return Obj::Id(v);
        }
        Obj::Str(s.to_string())
    }

    fn text(&self) -> String {
        match self {
            Obj::Id(v) => v.to_string(),
            Obj::Str(s) => s.clone(),
        }
    }

    fn ber(&self, out: &mut Vec<u8>) {
        match self {
            Obj::Id(v) => {
                out.extend_from_slice(&[0xa0, 0x80]);
                ber_int(out, *v as i64);
            }
            Obj::Str(s) => {
                out.extend_from_slice(&[0xa1, 0x80]);
                ber_string(out, s.as_bytes());
            }
        }
        out.extend_from_slice(&[0, 0]);
    }
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub(crate) enum WId {
    Gi(u32),
    Local(Obj),
    General { db: String, tag: Obj },
}

impl WId {
    /// `CSeq_id::AsFastaString`, as makeblastdb's log prints it.
    pub(crate) fn fasta(&self) -> String {
        match self {
            WId::Gi(g) => format!("gi|{g}"),
            WId::Local(o) => format!("lcl|{}", o.text()),
            WId::General { db, tag } => format!("gnl|{db}|{}", tag.text()),
        }
    }

    /// The label makeblastdb's duplicate check compares (upper case).
    pub(super) fn label(&self) -> String {
        self.fasta().to_ascii_uppercase()
    }

    pub(super) fn gi(&self) -> Option<u32> {
        match self {
            WId::Gi(g) => Some(*g),
            _ => None,
        }
    }

    /// The string index keys (`x_AddStringIds`), before lowercasing.
    pub(super) fn string_keys(&self) -> Vec<String> {
        match self {
            WId::Gi(_) => Vec::new(),
            WId::Local(Obj::Id(v)) => vec![format!("lcl|{v}")],
            WId::Local(Obj::Str(s)) => vec![format!("lcl|{s}"), s.clone()],
            WId::General { db, tag: Obj::Id(v) } => vec![format!("gnl|{db}|{v}")],
            WId::General { db, tag: Obj::Str(s) } => vec![format!("gnl|{db}|{s}"), s.clone()],
        }
    }

    /// The Seq-id in BER, as in the Blast-def-line's seqid list.
    fn ber(&self, out: &mut Vec<u8>) {
        match self {
            WId::Gi(g) => {
                out.extend_from_slice(&[0xab, 0x80]);
                ber_int(out, *g as i64);
            }
            WId::Local(o) => {
                out.extend_from_slice(&[0xa0, 0x80]);
                o.ber(out);
            }
            WId::General { db, tag } => {
                out.extend_from_slice(&[0xaa, 0x80, 0x30, 0x80, 0xa0, 0x80]);
                ber_string(out, db.as_bytes());
                out.extend_from_slice(&[0, 0, 0xa1, 0x80]);
                tag.ber(out);
                out.extend_from_slice(&[0, 0, 0, 0]);
            }
        }
        out.extend_from_slice(&[0, 0]);
    }
}

/// One .nhr entry: a Blast-def-line set with the title, the id and taxid 0.
pub(super) fn header(title: &[u8], id: &WId) -> Vec<u8> {
    let mut h = vec![0x30, 0x80, 0x30, 0x80, 0xa0, 0x80];
    ber_string(&mut h, title);
    h.extend_from_slice(&[0x00, 0x00, 0xa1, 0x80, 0x30, 0x80]);
    id.ber(&mut h);
    h.extend_from_slice(&[0x00, 0x00, 0x00, 0x00, 0xa2, 0x80]);
    ber_int(&mut h, 0);
    h.extend_from_slice(&[0; 6]);
    h
}

/// Characters `IsValidLocalID` rejects (besides the space, already split off).
fn bad_local_char(c: u8) -> bool {
    matches!(c, b'>' | b'[' | b']' | b'|' | b'"')
}

/// A local id or general tag makeblastdb stores as given, without a
/// warning or error: 1 to 50 characters, none `IsValidLocalID` rejects, and
/// no more than 20 nucleotide letters at the end (`CFastaReader` warns
/// above 20 that the id may include sequence data).
fn plain_local(s: &str, what: &str, tok: &str) -> Result<(), String> {
    if s.is_empty() || s.len() > 50 {
        return Err(format!("-parse_seqids: the {what} in '{tok}' must be 1 to 50 characters"));
    }
    if let Some(c) = s.bytes().find(|&c| bad_local_char(c)) {
        return Err(format!("-parse_seqids: the {what} in '{tok}' contains '{}'", c as char));
    }
    let tail = s.bytes().rev().take_while(|c| b"ACGTacgt".contains(c)).count();
    if tail > 20 {
        return Err(format!("-parse_seqids: the id '{tok}' ends in {tail} nucleotide letters; makeblastdb would warn \
                            or refuse it, and blast-rs does not support it"));
    }
    Ok(())
}

/// Database tags `CSeq_id` turns a bare `DB:TAG` into `gnl|DB|TAG` for
/// (`kSupportedRawDbtags`, matched against the upper-cased DB; dbGSS and
/// dbSTS are listed but can never match).
const RAW_DBTAGS: &[&str] = &[
    "ATGC", "BCMHGSC", "BERKELEY", "CELERA", "GSDB", "HOOD", "LANLCHGS", "LRG", "MIPS", "NCBI_EXT_ACC", "NCBI_GENOMES",
    "NCBI_MITO", "PGEC", "PID", "SGD", "SHGC", "SRA", "TIGR", "UOKNOR", "UWGC", "WASHU", "WIBR", "WUGSC",
];

/// Parses one id token: `gi|N`, `lcl|X`, `gnl|DB|T`, or a bare id that
/// cannot be an accession.
pub(crate) fn parse_token(tok: &str) -> Result<WId, String> {
    let unsupported = || {
        format!("-parse_seqids: the id '{tok}' is not supported by blast-rs yet (supported: gi|N, lcl|ID, gnl|DB|ID, \
                 and bare ids with a character other than letters, digits, '_' and '.'; one id per defline)")
    };
    // A bare DB:TAG whose DB, upper-cased, is one of CSeq_id's raw database
    // tags is a general id (gnl|DB|TAG, DB as written).
    if !tok.contains('|')
        && let Some((db, tag)) = tok.split_once(':')
        && RAW_DBTAGS.contains(&db.to_ascii_uppercase().as_str())
    {
        if tag.is_empty() || (tag.starts_with('0') && tag.bytes().all(|c| c.is_ascii_digit())) {
            return Err(format!("-parse_seqids: the id '{tok}' has a tag blast-rs does not support"));
        }
        plain_local(db, "database name", tok)?;
        plain_local(tag, "tag", tok)?;
        return Ok(WId::General { db: db.to_string(), tag: Obj::of(tag) });
    }
    // A bare id with a character no accession format has (rnd-1_family-5)
    // is a local id: NCBI 2.17 writes the same database as for lcl|ID.
    // So is one without a digit. Other bare ids of letters, digits, '_' and
    // '.' may be accessions, which need NCBI's accession guide.
    if !tok.contains('|')
        && (tok.bytes().any(|c| !(c.is_ascii_alphanumeric() || c == b'_' || c == b'.'))
            || !tok.bytes().any(|c| c.is_ascii_digit()))
    {
        plain_local(tok, "id", tok)?;
        return Ok(WId::Local(Obj::of(tok)));
    }
    if let Some(n) = tok.strip_prefix("gi|") {
        let ok = !n.is_empty() && n.as_bytes()[0] != b'0' && n.bytes().all(|c| c.is_ascii_digit());
        return match n.parse::<u32>() {
            Ok(g) if ok && g <= i32::MAX as u32 => Ok(WId::Gi(g)),
            _ => Err(format!("-parse_seqids: '{tok}' is not a GI blast-rs supports (1 to 2147483647, no leading 0)")),
        };
    }
    if let Some(x) = tok.strip_prefix("lcl|") {
        plain_local(x, "local id", tok)?;
        return Ok(WId::Local(Obj::of(x)));
    }
    if let Some(rest) = tok.strip_prefix("gnl|") {
        let (db, tag) = rest.split_once('|').ok_or_else(unsupported)?;
        if db.is_empty() || db.len() > 50 || db.bytes().any(bad_local_char) {
            return Err(format!("-parse_seqids: the database name in '{tok}' is not supported"));
        }
        plain_local(tag, "tag", tok)?;
        return Ok(WId::General { db: db.to_string(), tag: Obj::of(tag) });
    }
    Err(unsupported())
}

/// The id and title of one record's defline (which starts with `>`).
/// `title` is the whole defline as stored without -parse_seqids
/// ([`super::title_of`]); the stored title is what follows the id there.
pub(super) fn parse_defline(defline: &[u8], title: &[u8]) -> Result<(WId, Vec<u8>), String> {
    let raw = defline.strip_prefix(b">").unwrap_or(defline);
    let show = || String::from_utf8_lossy(defline).into_owned();
    if raw.contains(&0x01) {
        return Err(format!("-parse_seqids: deflines with several entries (Ctrl-A) are not supported: {}", show()));
    }
    let end = raw.iter().position(|&c| super::is_space(c)).unwrap_or(raw.len());
    let tok = &raw[..end];
    if tok.is_empty() {
        return Err(format!("-parse_seqids: the defline has no id: {}", show()));
    }
    if let Some(&c) = tok.iter().find(|&&c| !(0x21..0x7f).contains(&c) || c == b',' || c == b'\\') {
        return Err(format!("-parse_seqids: the id in this defline has a character blast-rs does not support ({c:#04x}): {}",
                           show()));
    }
    let tok = std::str::from_utf8(tok).expect("ASCII");
    let id = parse_token(tok)?;
    // the stored title is the processed defline after the id and one space
    let rest = title.strip_prefix(tok.as_bytes()).ok_or_else(|| format!("-parse_seqids: cannot split the id from: {}", show()))?;
    let t = match rest.split_first() {
        None => Vec::new(),
        Some((b' ', t)) => t.to_vec(),
        Some(_) => return Err(format!("-parse_seqids: cannot split the id from: {}", show())),
    };
    Ok((id, t))
}

/// Refuses a `.ncbirc` that changes how makeblastdb reads ids
/// (`LONG_SEQID`, `MAX_SEQID_LENGTH`; makeblastdb.cpp).
pub(super) fn check_ncbirc() -> Result<(), String> {
    let mut dirs: Vec<std::path::PathBuf> = vec![".".into()];
    for v in ["HOME", "NCBI"] {
        if let Some(d) = std::env::var_os(v) {
            dirs.push(d.into());
        }
    }
    for d in dirs {
        let p = d.join(".ncbirc");
        if let Ok(text) = std::fs::read_to_string(&p)
            && text.lines().any(|l| {
                let k = l.split('=').next().unwrap_or("").trim().to_ascii_uppercase();
                k == "LONG_SEQID" || k == "MAX_SEQID_LENGTH"
            })
        {
            return Err(format!("-parse_seqids: {} sets LONG_SEQID or MAX_SEQID_LENGTH, which blast-rs does not support",
                               p.display()));
        }
    }
    Ok(())
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn tokens() {
        assert_eq!(parse_token("gi|5"), Ok(WId::Gi(5)));
        assert!(parse_token("gi|0").is_err());
        assert!(parse_token("gi|007").is_err());
        assert!(parse_token("gi|2147483648").is_err());
        assert_eq!(parse_token("lcl|5"), Ok(WId::Local(Obj::Id(5))));
        assert_eq!(parse_token("lcl|007"), Ok(WId::Local(Obj::Str("007".into()))));
        assert_eq!(parse_token("lcl|2147483648"), Ok(WId::Local(Obj::Str("2147483648".into()))));
        assert_eq!(parse_token("gnl|db|t"), Ok(WId::General { db: "db".into(), tag: Obj::Str("t".into()) }));
        assert_eq!(parse_token("gnl|db|12"), Ok(WId::General { db: "db".into(), tag: Obj::Id(12) }));
        for bad in ["chr1", "ref|NC_1.1|", "lcl|a|b", "gnl|db", "gnl||t", "lcl|", "gb|AB1|", "lcl|xACGTACGTACGTACGTACGTA"] {
            assert!(parse_token(bad).is_err(), "{bad}");
        }
        // bare ids that cannot be accessions are local, as lcl|ID
        assert_eq!(parse_token("rnd-1_family-5"), Ok(WId::Local(Obj::Str("rnd-1_family-5".into()))));
        assert_eq!(parse_token("12-34"), parse_token("lcl|12-34"));
        assert_eq!(parse_token("SRA:x1").unwrap(), WId::General { db: "SRA".into(), tag: Obj::Str("x1".into()) });
        assert_eq!(parse_token("sra:y2").unwrap(), WId::General { db: "sra".into(), tag: Obj::Str("y2".into()) });
        assert_eq!(parse_token("LRG:5").unwrap(), WId::General { db: "LRG".into(), tag: Obj::Id(5) });
        assert_eq!(parse_token("WUGSC:a:b").unwrap(), WId::General { db: "WUGSC".into(), tag: Obj::Str("a:b".into()) });
        assert_eq!(parse_token("dbGSS:x1").unwrap(), WId::Local(Obj::Str("dbGSS:x1".into())));
        assert!(parse_token("SRA:").is_err());
        for bad in ["NC_000001.1", "scaffold_12", "a[b-c", "x-ACGTACGTACGTACGTACGTACGT"] {
            assert!(parse_token(bad).is_err(), "{bad}");
        }
        assert_eq!(WId::Local(Obj::Str("Ab".into())).label(), "LCL|AB");
        assert_eq!(WId::General { db: "db".into(), tag: Obj::Str("T".into()) }.string_keys(), ["gnl|db|T", "T"]);
    }

    #[test]
    fn deflines() {
        assert_eq!(parse_defline(b">lcl|x\tdesc", b"lcl|x   desc").unwrap(), (WId::Local(Obj::Str("x".into())), b"  desc".to_vec()));
        // a bare id without a digit cannot be an accession: local
        assert_eq!(parse_defline(b">x\tdesc", b"x   desc").unwrap().0, WId::Local(Obj::Str("x".into())));
        assert!(parse_defline(b">x1\tdesc", b"x1   desc").is_err());
        assert_eq!(parse_defline(b">rnd-1_family-5 ( Recon )", b"rnd-1_family-5 ( Recon )").unwrap().1, b"( Recon )");
        assert_eq!(parse_defline(b">gi|3", b"gi|3").unwrap(), (WId::Gi(3), Vec::new()));
        assert_eq!(parse_defline(b">lcl|y   ", b"lcl|y   ").unwrap().1, b"  ");
        assert!(parse_defline(b"> lcl|y", b" lcl|y").is_err());
        assert!(parse_defline(b">", b"").is_err());
        assert!(parse_defline(b">lcl|a,b", b"lcl|a,b").is_err());
        assert!(parse_defline(b">gi|1 a\x01gi|2 b", b"gi|1 a gi|2 b").is_err());
    }
}
