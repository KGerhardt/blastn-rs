//! Database sequence filters (docs/history/db_filters_plan.md): which definition
//! lines (and so which sequences) a search sees. Kept apart from the
//! search core: these are labelling features.
//!
//! - [`IdFilter`]: `-gilist`, `-seqidlist`, their negatives, and the alias
//!   files' `GILIST` / `SEQIDLIST`;
//! - [`TaxFilter`]: `-taxids`, `-taxidlist`, their negatives, with taxid
//!   expansion through `taxonomy4blast.sqlite3`.
//!
//! [`crate::db::seqdb::SeqDb::apply_filters`] applies any of them.

use std::collections::{BTreeSet, HashSet};

use crate::db::defline::Defline;

/// Decides, per definition line, whether a filtered database keeps it.
pub trait DeflineFilter {
    fn keeps(&self, d: &Defline) -> bool;
    /// No ids: BLAST then filters nothing.
    fn is_empty(&self) -> bool;
}

/// The kind of id list (`-gilist`, `-seqidlist`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum IdListKind {
    Gi,
    Seqid,
}

/// A `-gilist` / `-seqidlist` / `-negative_*` list as SeqDB applies it:
/// a positive list keeps the definition lines carrying a listed id, a
/// negative one drops them; a sequence is searched while it has a
/// definition line left (docs/history/db_filters_plan.md).
#[derive(Clone, Debug, Default)]
pub struct IdFilter {
    pub negative: bool,
    gis: HashSet<i64>,
    /// accessions with their version (`NR_043861.1`), upper case
    versioned: HashSet<String>,
    /// accessions without one (`NR_043861`), matching any version
    bare: HashSet<String>,
}

impl IdFilter {
    /// Reads a list file. `warts`: BLAST's v5 handling of a seqidlist,
    /// which drops `gi|` entries silently (and filters nothing when only
    /// gis were listed); by default they match gis.
    pub fn read(path: &str, kind: IdListKind, negative: bool, warts: bool) -> Result<IdFilter, String> {
        let b = std::fs::read(path).map_err(|e| format!("{path}: {e}"))?;
        if b.is_empty() {
            return Err(match kind {
                IdListKind::Gi => "Specified file is empty.".into(),
                IdListKind::Seqid => "Failed to map seqidlist file ".into(),
            });
        }
        let mut f = IdFilter { negative, ..Default::default() };
        match kind {
            IdListKind::Gi => {
                if b.len() >= 8 && b[..4] == [0xff; 4] {
                    // binary: ff ff ff ff, count, sorted gis (big-endian u32)
                    let n = u32::from_be_bytes(b[4..8].try_into().unwrap()) as usize;
                    for k in 0..n {
                        let o = 8 + 4 * k;
                        let x = b.get(o..o + 4).ok_or("Invalid binary gi list")?;
                        f.gis.insert(u32::from_be_bytes(x.try_into().unwrap()) as i64);
                    }
                } else {
                    for t in list_tokens(&b) {
                        let t = t.strip_prefix("gi|").unwrap_or(&t);
                        f.gis.insert(t.parse().map_err(|_| format!("Invalid gi in {path}: {t}"))?);
                    }
                }
            }
            IdListKind::Seqid => {
                let ids = if b[0] == 0 { binary_seqids(&b)? } else { list_tokens(&b) };
                for id in ids {
                    f.add_seqid(&id, warts)?;
                }
            }
        }
        Ok(f)
    }

    /// No ids at all. BLAST then filters nothing ("Empty seqid list"):
    /// with `warts`, a seqidlist of only `gi|` entries ends up so.
    pub fn is_empty_list(&self) -> bool {
        self.gis.is_empty() && self.versioned.is_empty() && self.bare.is_empty()
    }

    fn add_seqid(&mut self, id: &str, warts: bool) -> Result<(), String> {
        let up = id.to_ascii_uppercase();
        if let Some(g) = up.strip_prefix("GI|") {
            if !warts {
                self.gis.insert(g.trim_end_matches('|').parse().map_err(|_| format!("Invalid seq id: {id}"))?);
            }
            return Ok(());
        }
        // a typed FASTA id: its accession(s); else the string itself
        let keys: Vec<String> = if up.contains('|') {
            match crate::db::defline::parse_fasta_ids(id) {
                Ok(v) => v.iter().map(id_key).collect(),
                Err(_) => vec![up.clone()],
            }
        } else {
            vec![up]
        };
        for k in keys {
            match k.rsplit_once('.') {
                Some((_, v)) if !v.is_empty() && v.bytes().all(|c| c.is_ascii_digit()) => self.versioned.insert(k),
                _ => self.bare.insert(k),
            };
        }
        Ok(())
    }

    fn matches(&self, id: &crate::db::defline::SeqId) -> bool {
        if let crate::db::defline::SeqId::Gi(n) = id {
            return self.gis.contains(n);
        }
        let with = id_key(id);
        if self.versioned.contains(&with) {
            return true;
        }
        let without = with.rsplit_once('.').map_or(with.as_str(), |(a, _)| a);
        self.bare.contains(without) || self.bare.contains(&with)
    }

}

impl DeflineFilter for IdFilter {
    fn keeps(&self, d: &Defline) -> bool {
        let hit = d.seqids.iter().any(|i| self.matches(i));
        hit != self.negative
    }
    fn is_empty(&self) -> bool {
        self.is_empty_list()
    }
}

/// The lookup key of a Seq-id: the accession with its version, upper case
/// (`GetSeqIdString(true)`); pir and prf by their FASTA form.
fn id_key(id: &crate::db::defline::SeqId) -> String {
    use crate::db::defline::SeqId;
    match id {
        SeqId::Pir(_) | SeqId::Prf(_) => id.fasta().to_ascii_uppercase(),
        _ => id.label_content(true).to_ascii_uppercase(),
    }
}

/// `SeqDB_ReadMemorySiList`: tokens separated by white space, leading `>`
/// skipped, `#` comments to the end of the line.
fn list_tokens(b: &[u8]) -> Vec<String> {
    let mut out = Vec::new();
    let mut p = 0;
    while p < b.len() {
        while p < b.len() && matches!(b[p], b'>' | b' ' | b'\t' | b'\n' | b'\r') {
            p += 1;
        }
        if p < b.len() && b[p] == b'#' {
            while p < b.len() && b[p] != b'\n' {
                p += 1;
            }
            continue;
        }
        let h = p;
        while p < b.len() && !matches!(b[p], b' ' | b'\t' | b'\n' | b'\r') {
            p += 1;
        }
        if p > h {
            out.push(String::from_utf8_lossy(&b[h..p]).into_owned());
        }
    }
    out
}

/// A v5 binary seqidlist (`blastdb_aliastool -seqid_file_out`;
/// seqidlist_reader.cpp): 0, file size, count, title, date, database info,
/// then length-prefixed ids (little-endian).
fn binary_seqids(b: &[u8]) -> Result<Vec<String>, String> {
    let bad = || "Invalid seqidlist file".to_string();
    let mut p = 1usize;
    let u64_at = |p: &mut usize| -> Result<u64, String> {
        let x = b.get(*p..*p + 8).ok_or_else(bad)?;
        *p += 8;
        Ok(u64::from_le_bytes(x.try_into().unwrap()))
    };
    let u32_at = |p: &mut usize| -> Result<u32, String> {
        let x = b.get(*p..*p + 4).ok_or_else(bad)?;
        *p += 4;
        Ok(u32::from_le_bytes(x.try_into().unwrap()))
    };
    if u64_at(&mut p)? != b.len() as u64 {
        return Err(bad());
    }
    let n = u64_at(&mut p)? as usize;
    let tl = u32_at(&mut p)? as usize;
    p += tl;
    let dl = *b.get(p).ok_or_else(bad)? as usize;
    p += 1 + dl;
    if u64_at(&mut p)? != 0 {
        let l = *b.get(p).ok_or_else(bad)? as usize;
        p += 1 + l;
        let vl = u32_at(&mut p)? as usize;
        p += vl;
    }
    let mut out = Vec::with_capacity(n);
    for _ in 0..n {
        let mut l = *b.get(p).ok_or_else(bad)? as usize;
        p += 1;
        if l == 0xff {
            l = u32_at(&mut p)? as usize;
        }
        let s = b.get(p..p + l).ok_or_else(bad)?;
        p += l;
        out.push(String::from_utf8_lossy(s).into_owned());
    }
    Ok(out)
}

/// A taxonomy filter (`-taxids`, `-taxidlist`, `-negative_taxids`,
/// `-negative_taxidlist`; blast_args.cpp `s_GetTaxIDList`): a definition
/// line is kept when its taxid is in the set (negative: when it is not).
#[derive(Clone, Debug, Default)]
pub struct TaxFilter {
    pub negative: bool,
    pub taxids: BTreeSet<i64>,
}

impl DeflineFilter for TaxFilter {
    fn keeps(&self, d: &Defline) -> bool {
        // CBlast_def_line::GetTaxIds: the taxid and the links
        let hit = d.taxid.into_iter().chain(d.links.iter().copied()).any(|t| self.taxids.contains(&t));
        hit != self.negative
    }
    fn is_empty(&self) -> bool {
        self.taxids.is_empty()
    }
}

impl TaxFilter {
    /// `ids`: the `-taxids` value (comma separated) or the `-taxidlist`
    /// file's lines. Unless `exact` (`-no_taxid_expansion`), each taxid
    /// brings its descendants, from `taxonomy4blast.sqlite3` on the
    /// database search path (`CTaxonomy4BlastSQLite::GetLeafNodeTaxids`).
    ///
    /// Without the taxonomy database BLAST warns and then drops every
    /// taxid, so the filter keeps everything (a whole-database search for a
    /// one-taxon request); `warts` reproduces that, by default it is an
    /// error naming the missing file.
    pub fn new(ids: &[String], negative: bool, exact: bool, warts: bool) -> Result<TaxFilter, String> {
        let mut set = BTreeSet::new();
        let tax = if exact {
            None
        } else {
            match Taxonomy::open() {
                Ok(t) => Some(t),
                Err(_) if warts => {
                    eprintln!("Warning: [blastn] The -taxids command line option requires additional data files. \
                               Please see the section 'Taxonomic filtering for BLAST databases' in \
                               https://www.ncbi.nlm.nih.gov/books/NBK569839/ for details.");
                    return Ok(TaxFilter { negative, taxids: BTreeSet::new() });
                }
                Err(e) => return Err(e),
            }
        };
        for id in ids {
            let t = id.trim();
            if t.is_empty() {
                continue;
            }
            let taxid: i64 = t.parse().map_err(|_| "Invalid taxidlist file ".to_string())?;
            set.insert(taxid);
            if let Some(tx) = &tax {
                set.extend(tx.descendants(taxid)?);
            }
        }
        Ok(TaxFilter { negative, taxids: set })
    }

    /// The ids of a `-taxidlist` file (found like a database file).
    pub fn read_list(path: &str) -> Result<Vec<String>, String> {
        let p = crate::db::seqdb::search_path().into_iter().map(|d| d.join(path)).find(|p| p.is_file())
            .or_else(|| Some(std::path::PathBuf::from(path)).filter(|p| p.is_file()))
            .ok_or_else(|| format!("File is not acessible: {path}"))?;
        let t = std::fs::read_to_string(&p).map_err(|e| format!("{}: {e}", p.display()))?;
        Ok(t.lines().map(String::from).collect())
    }
}

/// `taxonomy4blast.sqlite3` (`TaxidInfo(taxid, parent)`).
struct Taxonomy {
    conn: rusqlite::Connection,
}

impl Taxonomy {
    const NAME: &'static str = "taxonomy4blast.sqlite3";

    fn open() -> Result<Taxonomy, String> {
        let p = crate::db::seqdb::search_path()
            .into_iter()
            .map(|d| d.join(Self::NAME))
            .find(|p| p.is_file())
            .ok_or_else(|| {
                format!("Database '{}' not found: the -taxids option needs NCBI's taxonomy4blast.sqlite3 on the BLAST \
                         database path (BLASTDB); -no_taxid_expansion matches the taxids as given", Self::NAME)
            })?;
        let conn = rusqlite::Connection::open_with_flags(&p, rusqlite::OpenFlags::SQLITE_OPEN_READ_ONLY)
            .map_err(|e| format!("{}: {e}", p.display()))?;
        Ok(Taxonomy { conn })
    }

    /// Every descendant of `taxid` (BLAST's recursive query).
    fn descendants(&self, taxid: i64) -> Result<Vec<i64>, String> {
        if taxid <= 0 {
            return Ok(Vec::new());
        }
        const Q: &str = "WITH RECURSIVE descendants_from(taxid, parent) AS \
                         (SELECT ?1, NULL UNION ALL SELECT T.taxid, T.parent FROM descendants_from D, TaxidInfo T \
                         WHERE D.taxid = T.parent) SELECT taxid FROM descendants_from";
        let mut st = self.conn.prepare_cached(Q).map_err(|e| e.to_string())?;
        let rows = st.query_map([taxid], |r| r.get::<_, i64>(0)).map_err(|e| e.to_string())?;
        let mut out = Vec::new();
        for r in rows {
            let t = r.map_err(|e| e.to_string())?;
            if t != taxid {
                out.push(t);
            }
        }
        Ok(out)
    }
}
