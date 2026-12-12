//! Sequence ids to OIDs in a version 4 database, as blastdbcmd 2.17 finds
//! them (`x_GetOids`, `CSeqDBImpl::AccessionToOids`/`AccessionsToOids`,
//! `SeqDB_SimplifyAccession`, `CSeqDBVol::x_StringToOids` and
//! `CSeqDBIsam::StringToOids`) through the `.nni`/`.nnd` and `.nsi`/`.nsd`
//! indexes.
//!
//! Ids are handled in the forms blast-rs's makeblastdb writes (`gi|N`,
//! `lcl|X`, `gnl|DB|T`), typed accessions (`ref|NC_000001.1|`, `gb|...`),
//! plain numbers, `gnl|BL_ORD_ID|N` and bare names and accessions, with
//! NCBI's messages for malformed ones. Other forms, whose lookup needs
//! NCBI's full Seq-id parser and accession table, are refused rather than
//! guessed: PDB, patent and other rare typed ids, several ids in one
//! string, bare PDB ids with a chain and the `CDD:`/`SRA:`/`TSA:`/`GNOMON:`
//! shorthands.

use std::cell::OnceCell;

use crate::db::isam::{NumericIsam, StringIsam};
use crate::db::seqdb::SeqDb;

/// The per-volume indexes, opened on first use.
pub struct Index<'a> {
    pub db: &'a SeqDb,
    gis: Vec<OnceCell<Option<NumericIsam>>>,
    strs: Vec<OnceCell<Option<StringIsam>>>,
    starts: Vec<usize>,
}

/// What `SeqDB_SimplifyAccession` makes of an id.
#[derive(Debug, PartialEq, Eq)]
enum Simple {
    Gi(u64),
    /// `gnl|BL_ORD_ID|N`: the OID itself, in every volume.
    Oid(usize),
    /// A string key, and whether it was "simplified" (no `gb|` retries).
    Str { key: String, simpler: bool },
}

/// `CSeq_id`'s integer Object-id rule, as makeblastdb applies it.
fn object_int(s: &str) -> Option<u64> {
    let b = s.as_bytes();
    if b.is_empty() || b.len() > 10 || !b.iter().all(u8::is_ascii_digit) || b[0] == b'0' {
        return None;
    }
    s.parse::<u64>().ok().filter(|&n| n <= i32::MAX as u64)
}

/// Bare PDB id with a chain, such as `12AS_A`.
fn bare_pdb(s: &str) -> bool {
    let b = s.as_bytes();
    b.len() > 5 && b[0].is_ascii_digit() && b[1..4].iter().all(u8::is_ascii_alphanumeric) && b[4] == b'_'
}

fn unsupported(acc: &str) -> String {
    format!("looking up {acc:?} needs NCBI's full Seq-id parser, which blast-rs blastdbcmd does not have; \
             it finds gi|N, lcl|X, gnl|DB|TAG, typed accessions such as ref|NC_000001.1|, plain numbers and bare names")
}

/// Seq-id types other than gi, lcl and gnl (`WhichInverseSeqId`).
const OTHER_TYPES: &[&str] = &[
    "bbs", "bbm", "gim", "gb", "emb", "pir", "sp", "pat", "pgp", "ref", "dbj", "prf", "pdb", "tpg", "tpe", "tpd",
    "gpp", "nat", "tr",
];

/// Seq-id types holding an accession (`CTextseq_id`).
const TEXTSEQ_TYPES: &[&str] = &["gb", "emb", "dbj", "ref", "tpg", "tpe", "tpd", "gpp", "nat", "sp", "tr", "pir", "prf"];

/// The key of a typed accession such as `ref|NC_000001.1|`: the accession
/// (with `.version` when given), else the name, lowercased.
fn textseq_key(acc: &str) -> Result<Simple, String> {
    let ids = crate::db::defline::parse_fasta_ids(acc.trim_matches([' ', '\t', '\r', '\n'])).map_err(|_| unsupported(acc))?;
    let [id] = ids.as_slice() else { return Err(unsupported(acc)) };
    let t = id.textseq().ok_or_else(|| unsupported(acc))?;
    let key = match (&t.accession, t.version, &t.name) {
        (Some(a), Some(v), _) => format!("{a}.{v}"),
        (Some(a), None, _) => a.clone(),
        (None, _, Some(n)) => n.clone(),
        _ => return Err(format!("Malformatted ID {acc}")),
    };
    Ok(Simple::Str { key: key.to_ascii_lowercase(), simpler: true })
}

/// A GI as CSeq_id reads it: optional `+`, digits, trailing white space.
fn gi_text(s: &str) -> Result<u64, String> {
    let t = s.trim_end_matches([' ', '\t', '\r', '\n']);
    let d = t.strip_prefix('+').unwrap_or(t);
    match d.parse::<u64>() {
        Ok(n) if !d.is_empty() && d.bytes().all(|c| c.is_ascii_digit()) && n <= i64::MAX as u64 => {
            if n >> 32 != 0 { Err("ID overflows range of specified type.".into()) } else { Ok(n) }
        }
        _ => Err(format!("Negative, excessively large, or non-numeric gi ID {s}")),
    }
}

/// `CSeq_id(key, fParse_RawText | fParse_AnyLocal).AsFastaString()` for
/// the id forms handled here, white space trimmed. None where the parse
/// would need NCBI's accession table (then nothing more is searched).
fn fasta_string(key: &str) -> Option<String> {
    const WS: [char; 4] = [' ', '\t', '\r', '\n'];
    let t = key.trim_matches(WS);
    if !t.contains('|') {
        return (!t.is_empty() && !looks_like_accession(t)).then(|| format!("lcl|{t}"));
    }
    let parts: Vec<&str> = t.split('|').map(|p| p.trim_matches(WS)).collect();
    match (parts[0].to_ascii_lowercase().as_str(), &parts[1..]) {
        ("gi", [n, ..]) => gi_text(n).ok().map(|n| format!("gi|{n}")),
        ("lcl", [x, ..]) if !x.is_empty() => Some(format!("lcl|{x}")),
        ("gnl", [db, tag, ..]) if !db.is_empty() && !tag.is_empty() => Some(format!("gnl|{db}|{tag}")),
        _ => None,
    }
}

fn simplify(acc: &str) -> Result<Simple, String> {
    if acc.contains('|') {
        // CSeq_id trims the fields after the type (" gi|5" is no gi)
        let mut parts: Vec<&str> = acc.split('|').collect();
        for p in &mut parts[1..] {
            *p = p.trim_matches([' ', '\t', '\r', '\n']);
        }
        let kind = parts[0].to_ascii_lowercase();
        let want = match kind.as_str() {
            "gi" | "lcl" => 2,
            "gnl" => 3,
            k if TEXTSEQ_TYPES.contains(&k) => return textseq_key(acc),
            k if OTHER_TYPES.contains(&k) => return Err(unsupported(acc)),
            // not a Seq-id: searched as it is
            _ => return Ok(Simple::Str { key: acc.to_string(), simpler: false }),
        };
        if parts.len() == 2 && parts[1].is_empty() {
            return Err(format!("Malformatted ID {acc}"));
        }
        if parts.len() < want {
            return Err(format!("Not enough fields for ID of type {kind}"));
        }
        while parts.len() > want && parts.last() == Some(&"") {
            parts.pop();
        }
        if parts.len() > want {
            return Err(format!("FASTA-style ID {acc} has too many parts."));
        }
        if parts[1..].iter().any(|p| p.is_empty()) && kind != "gnl" {
            // "lcl||": no Seq-id parses, so the text is searched as it is
            return Ok(Simple::Str { key: acc.to_string(), simpler: false });
        }
        return match kind.as_str() {
            "gi" => gi_text(parts[1]).map(Simple::Gi),
            "lcl" => Ok(Simple::Str {
                key: match object_int(parts[1]) {
                    Some(n) => format!("lcl|{n}"),
                    None => parts[1].to_ascii_lowercase(),
                },
                simpler: true,
            }),
            _ => {
                let (db, tag) = (parts[1], parts[2]);
                if tag.is_empty() {
                    return Ok(Simple::Str { key: acc.to_string(), simpler: false });
                }
                match (db, object_int(tag)) {
                    ("BL_ORD_ID", Some(n)) => Ok(Simple::Oid(n as usize)),
                    ("BL_ORD_ID", None) => {
                        Err("CObject_id::GetId(): Invalid choice selection: NCBI-General::Object-id.str".into())
                    }
                    ("PIG" | "ti", _) => Err(unsupported(acc)),
                    _ if db.eq_ignore_ascii_case("GNOMON") => Err(unsupported(acc)),
                    // a numeric tag keeps the whole id as the key
                    (_, Some(_)) => Ok(Simple::Str { key: acc.to_ascii_lowercase(), simpler: false }),
                    (_, None) => Ok(Simple::Str { key: tag.to_ascii_lowercase(), simpler: false }),
                }
            }
        };
    }
    if bare_pdb(acc) {
        return Err(unsupported(acc));
    }
    if let Some((db, _)) = acc.split_once(':')
        && ["CDD", "SRA", "TSA", "GNOMON"].iter().any(|g| g.eq_ignore_ascii_case(db))
    {
        return Err(unsupported(acc));
    }
    // a number parses as a local id, which is indexed as `lcl|N`
    if !acc.is_empty() && acc.bytes().all(|c| c.is_ascii_digit()) && acc.parse::<i64>().is_ok() {
        return Ok(Simple::Str { key: format!("lcl|{acc}"), simpler: false });
    }
    Ok(Simple::Str { key: acc.to_string(), simpler: false })
}

/// Letters then digits, as GenBank-style accessions (never local ids).
fn looks_like_accession(s: &str) -> bool {
    let a = s.split('.').next().unwrap_or("");
    let letters = a.bytes().take_while(|c| c.is_ascii_alphabetic()).count();
    let b = a.as_bytes();
    (letters > 0 && b.len() > letters && b[letters..].iter().all(u8::is_ascii_digit))
        || (b.len() > 3 && b[0].is_ascii_alphabetic() && b[1].is_ascii_alphabetic() && b[2] == b'_')
}

impl<'a> Index<'a> {
    pub fn new(db: &'a SeqDb) -> Self {
        let n = db.volumes.len();
        let mut starts = vec![0];
        for v in &db.volumes {
            starts.push(starts.last().unwrap() + v.num_oids as usize);
        }
        Index { db, gis: (0..n).map(|_| OnceCell::new()).collect(), strs: (0..n).map(|_| OnceCell::new()).collect(), starts }
    }

    fn gi_index(&self, v: usize) -> Result<Option<&NumericIsam>, String> {
        if let Some(g) = self.gis[v].get() {
            return Ok(g.as_ref());
        }
        let g = NumericIsam::open(&self.db.volumes[v].path).map_err(|e| e.to_string())?;
        Ok(self.gis[v].get_or_init(|| g).as_ref())
    }

    fn str_index(&self, v: usize) -> Result<Option<&StringIsam>, String> {
        if let Some(s) = self.strs[v].get() {
            return Ok(s.as_ref());
        }
        let s = StringIsam::open(&self.db.volumes[v].path).map_err(|e| e.to_string())?;
        Ok(self.strs[v].get_or_init(|| s).as_ref())
    }

    /// `CheckOrFindOID`: the first included OID at or after `oid`.
    fn check_or_find(&self, oid: usize) -> Option<usize> {
        (oid..self.db.num_oids()).find(|&o| self.db.included(o))
    }

    /// `GiToOidwFilterCheck`, including what it leaves in its out
    /// parameter when the GI's OID is filtered out.
    fn gi_to_oid(&self, gi: u64) -> Result<Option<usize>, String> {
        let mut last = None;
        for v in 0..self.db.volumes.len() {
            last = None;
            if let Some(local) = self.gi_index(v)?.and_then(|g| g.lookup(gi)) {
                let oid = self.starts[v] + local as usize;
                let found = self.check_or_find(oid);
                if found == Some(oid) {
                    return Ok(Some(oid));
                }
                last = found;
            }
        }
        Ok(last)
    }

    /// `CSeqDBIsam::StringToOids` in volume `v`, then `x_CheckVersions`.
    fn string_to_oids(&self, v: usize, acc: &str, key: &str, simpler: bool) -> Result<Vec<usize>, String> {
        let Some(isam) = self.str_index(v)? else { return Ok(Vec::new()) };
        let mut found = Vec::new();
        if !simpler {
            found = isam.lookup(format!("gb|{key}|").as_bytes());
            if found.is_empty() {
                found = isam.lookup(format!("gb||{key}").as_bytes());
            }
        }
        if found.is_empty() {
            found = isam.lookup(key.as_bytes());
        }
        let mut version_check = false;
        if found.is_empty()
            && let Some(pos) = key.find('.')
        {
            let ver = &key[pos + 1..];
            if (1..=3).contains(&ver.len()) && ver.bytes().all(|c| c.is_ascii_digit()) {
                found = isam.lookup(&key.as_bytes()[..pos]);
                version_check = !found.is_empty();
            }
        }
        if found.is_empty()
            && let Some(f) = fasta_string(key).filter(|f| f != key)
        {
            found = isam.lookup(f.as_bytes());
        }
        let mut oids: Vec<usize> = found.into_iter().map(|o| o as usize).collect();
        if version_check {
            oids = self.check_versions(v, acc, oids)?;
        }
        Ok(oids)
    }

    /// Keeps the OIDs with an accession equal to `acc` without its version
    /// and with that version (case-sensitive, as SeqDB compares).
    fn check_versions(&self, v: usize, acc: &str, oids: Vec<usize>) -> Result<Vec<usize>, String> {
        let Some(pos) = acc.find('.') else { return Ok(oids) };
        let digits: String = acc[pos + 1..].chars().take_while(char::is_ascii_digit).collect();
        let vernum: i64 = digits.parse().unwrap_or(0);
        let nover = acc[..pos].rsplit('|').next().unwrap_or("");
        let mut keep = Vec::new();
        for local in oids {
            let set = self.db.deflines(self.starts[v] + local)?;
            let hit = set.iter().flat_map(|d| &d.seqids).filter_map(|id| id.textseq()).any(|t| {
                t.accession.as_deref() == Some(nover) && t.version == Some(vernum)
            });
            if hit {
                keep.push(local);
            }
        }
        Ok(keep)
    }

    /// `CSeqDBImpl::AccessionToOids` for a version 4 database.
    pub fn accession_to_oids(&self, acc: &str) -> Result<Vec<usize>, String> {
        let simple = simplify(acc)?;
        let mut oids = Vec::new();
        for v in 0..self.db.volumes.len() {
            let vol_oids = match &simple {
                Simple::Gi(gi) => self.gi_index(v)?.and_then(|g| g.lookup(*gi)).map(|o| o as usize).into_iter().collect(),
                Simple::Oid(n) => vec![*n],
                Simple::Str { key, simpler } => self.string_to_oids(v, acc, key, *simpler)?,
            };
            for local in vol_oids {
                let oid = local + self.starts[v];
                if !oids.contains(&oid) && self.check_or_find(oid) == Some(oid) {
                    oids.push(oid);
                }
            }
        }
        Ok(oids)
    }

    /// `x_GetOids`: a number is tried as a GI first. `Ok(empty)` is "not found".
    pub fn entry_oids(&self, id: &str) -> Result<Vec<usize>, String> {
        if let Some(gi) = gi_number(id)
            && let Some(oid) = self.gi_to_oid(gi)?
        {
            return Ok(vec![oid]);
        }
        self.accession_to_oids(id)
    }

    /// One `-entry_batch` line's OID (`AccessionsToOids`, then a number
    /// as a GI).
    pub fn batch_oid(&self, id: &str) -> Result<Option<usize>, String> {
        if let Some(&oid) = self.accession_to_oids(id)?.first() {
            return Ok(Some(oid));
        }
        match gi_number(id) {
            Some(gi) => self.gi_to_oid(gi),
            None => Ok(None),
        }
    }
}

/// `NStr::StringToNumeric<TGi>` without errors: decimal digits that fit.
fn gi_number(id: &str) -> Option<u64> {
    let digits = id.strip_prefix('+').unwrap_or(id);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return None;
    }
    digits.parse::<i64>().ok().filter(|&n| n >= 0).map(|n| n as u64)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn simplified() {
        let s = |k: &str, simpler| Ok(Simple::Str { key: k.into(), simpler });
        assert_eq!(simplify("gi|12"), Ok(Simple::Gi(12)));
        assert_eq!(simplify("GI|12"), Ok(Simple::Gi(12)));
        assert_eq!(simplify("lcl|Chr1"), s("chr1", true));
        assert_eq!(simplify("lcl|17"), s("lcl|17", true));
        assert_eq!(simplify("lcl|017"), s("017", true));
        assert_eq!(simplify("gnl|Proj|Ctg5"), s("ctg5", false));
        assert_eq!(simplify("gnl|Proj|5"), s("gnl|proj|5", false));
        assert_eq!(simplify("gnl|BL_ORD_ID|3"), Ok(Simple::Oid(3)));
        assert_eq!(simplify("chr1"), s("chr1", false));
        assert_eq!(simplify("123"), s("lcl|123", false));
        assert_eq!(simplify("gb|AB1.2|"), s("ab1.2", true));
        assert_eq!(simplify("REF|NC_000001|"), s("nc_000001", true));
        assert!(simplify("pdb|1ABC|A").is_err());
        assert_eq!(simplify("gi|5|lcl|x").unwrap_err(), "FASTA-style ID gi|5|lcl|x has too many parts.");
        assert_eq!(simplify("gi|5||"), Ok(Simple::Gi(5)));
        assert_eq!(simplify("gi|+05\r"), Ok(Simple::Gi(5)));
        assert_eq!(simplify("gi|5x").unwrap_err(), "Negative, excessively large, or non-numeric gi ID 5x");
        assert_eq!(simplify("gi|4294967296").unwrap_err(), "ID overflows range of specified type.");
        assert_eq!(simplify("lcl|").unwrap_err(), "Malformatted ID lcl|");
        assert_eq!(simplify("lcl||"), s("lcl||", false));
        assert_eq!(simplify("gnl|X").unwrap_err(), "Not enough fields for ID of type gnl");
        assert!(simplify("gnl|BL_ORD_ID|0").is_err());
        assert_eq!(simplify("foo|bar"), s("foo|bar", false));
        assert!(simplify("12AS_A").is_err());
        assert!(simplify("CDD:123").is_err());
        assert_eq!(gi_number("+12"), Some(12));
        assert_eq!(gi_number("1x"), None);
    }
}
