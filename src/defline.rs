//! BLAST database definition lines: the `Blast-def-line-set` that
//! makeblastdb stores per OID in `.nhr` (NCBI ASN.1, BER with indefinite
//! lengths and explicit context tags), decoded, and Seq-ids written in
//! FASTA form as BLAST writes them (`CSeq_id::AsFastaString`).
//!
//! ```text
//! Blast-def-line-set ::= SEQUENCE OF Blast-def-line
//! Blast-def-line ::= SEQUENCE {
//!     title       [0] VisibleString OPTIONAL,
//!     seqid       [1] SEQUENCE OF Seq-id,
//!     taxid       [2] INTEGER OPTIONAL,
//!     memberships [3] SEQUENCE OF INTEGER OPTIONAL,
//!     links       [4] SEQUENCE OF INTEGER OPTIONAL,
//!     other-info  [5] SEQUENCE OF INTEGER OPTIONAL }
//! ```

use std::fmt::Write;

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum ObjectId {
    Id(i64),
    Str(String),
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct TextseqId {
    pub name: Option<String>,
    pub accession: Option<String>,
    pub release: Option<String>,
    pub version: Option<i64>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub enum SeqId {
    Local(ObjectId),
    Gibbsq(i64),
    Gibbmt(i64),
    Giim { id: i64, db: Option<String>, release: Option<String> },
    Genbank(TextseqId),
    Embl(TextseqId),
    Pir(TextseqId),
    Swissprot(TextseqId),
    /// country, number (or application number), document type, the
    /// patent's sequence number
    Patent { country: String, number: String, application: bool, doc_type: Option<String>, seqid: i64 },
    Other(TextseqId),
    General { db: String, tag: ObjectId },
    Gi(i64),
    Ddbj(TextseqId),
    Prf(TextseqId),
    Pdb { mol: String, chain: Option<i64>, chain_id: Option<String> },
    Tpg(TextseqId),
    Tpe(TextseqId),
    Tpd(TextseqId),
    Gpipe(TextseqId),
    NamedAnnotTrack(TextseqId),
}

#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Defline {
    pub title: Option<Vec<u8>>,
    pub seqids: Vec<SeqId>,
    pub taxid: Option<i64>,
    pub memberships: Vec<i64>,
    pub links: Vec<i64>,
    pub other_info: Vec<i64>,
}

// ---------------------------------------------------------------- BER

/// One BER element: its tag byte and its content (constructed: the
/// children's encodings; primitive: the value bytes).
struct Tlv<'a> {
    tag: u8,
    body: &'a [u8],
}

struct Reader<'a> {
    b: &'a [u8],
    at: usize,
}

type R<T> = Result<T, String>;

impl<'a> Reader<'a> {
    fn new(b: &'a [u8]) -> Self {
        Reader { b, at: 0 }
    }
    fn done(&self) -> bool {
        self.at >= self.b.len() || self.b[self.at..].starts_with(&[0, 0])
    }
    fn byte(&mut self) -> R<u8> {
        let v = *self.b.get(self.at).ok_or("header truncated")?;
        self.at += 1;
        Ok(v)
    }
    /// The next element; for an indefinite length, its content runs to
    /// the matching end-of-contents (00 00), which is consumed.
    fn next(&mut self) -> R<Tlv<'a>> {
        let tag = self.byte()?;
        if tag & 0x1f == 0x1f {
            return Err(format!("multi-byte BER tag {tag:#x} not expected"));
        }
        let l = self.byte()?;
        if l == 0x80 {
            let start = self.at;
            // walk the children to find the end-of-contents
            loop {
                if self.b.get(self.at..self.at + 2) == Some(&[0, 0]) {
                    let body = &self.b[start..self.at];
                    self.at += 2;
                    return Ok(Tlv { tag, body });
                }
                self.next()?;
            }
        }
        let len = if l & 0x80 == 0 {
            l as usize
        } else {
            let mut n = 0usize;
            for _ in 0..(l & 0x7f) {
                n = (n << 8) | self.byte()? as usize;
            }
            n
        };
        let body = self.b.get(self.at..self.at + len).ok_or("header truncated")?;
        self.at += len;
        Ok(Tlv { tag, body })
    }
    fn children(body: &'a [u8]) -> R<Vec<Tlv<'a>>> {
        let mut r = Reader::new(body);
        let mut v = Vec::new();
        while !r.done() {
            v.push(r.next()?);
        }
        Ok(v)
    }
}

/// The single value inside an explicit context tag.
fn inner<'a>(t: &Tlv<'a>) -> R<Tlv<'a>> {
    Reader::new(t.body).next()
}

fn int(t: &Tlv) -> R<i64> {
    if t.tag != 0x02 || t.body.is_empty() || t.body.len() > 8 {
        return Err(format!("expected INTEGER, found tag {:#x}", t.tag));
    }
    let mut v: i64 = if t.body[0] & 0x80 != 0 { -1 } else { 0 };
    for &b in t.body {
        v = (v << 8) | b as i64;
    }
    Ok(v)
}

fn string(t: &Tlv) -> R<String> {
    if t.tag != 0x1a {
        return Err(format!("expected VisibleString, found tag {:#x}", t.tag));
    }
    Ok(String::from_utf8_lossy(t.body).into_owned())
}

fn ctx(t: &Tlv) -> u8 {
    t.tag & 0x1f
}

fn object_id(t: &Tlv) -> R<ObjectId> {
    let v = inner(t)?; // the CHOICE inside its [n] wrapper
    match ctx(&v) {
        0 => Ok(ObjectId::Id(int(&inner(&v)?)?)),
        1 => Ok(ObjectId::Str(string(&inner(&v)?)?)),
        n => Err(format!("Object-id choice {n}")),
    }
}

fn textseq(t: &Tlv) -> R<TextseqId> {
    let seq = inner(t)?;
    let mut x = TextseqId::default();
    for f in Reader::children(seq.body)? {
        let v = inner(&f)?;
        match ctx(&f) {
            0 => x.name = Some(string(&v)?),
            1 => x.accession = Some(string(&v)?),
            2 => x.release = Some(string(&v)?),
            3 => x.version = Some(int(&v)?),
            n => return Err(format!("Textseq-id field {n}")),
        }
    }
    Ok(x)
}

fn seq_id(t: &Tlv) -> R<SeqId> {
    let n = ctx(t);
    Ok(match n {
        0 => SeqId::Local(object_id(t)?),
        1 => SeqId::Gibbsq(int(&inner(t)?)?),
        2 => SeqId::Gibbmt(int(&inner(t)?)?),
        3 => {
            let (mut id, mut db, mut release) = (0, None, None);
            for f in Reader::children(inner(t)?.body)? {
                let v = inner(&f)?;
                match ctx(&f) {
                    0 => id = int(&v)?,
                    1 => db = Some(string(&v)?),
                    2 => release = Some(string(&v)?),
                    k => return Err(format!("Giimport-id field {k}")),
                }
            }
            SeqId::Giim { id, db, release }
        }
        4 => SeqId::Genbank(textseq(t)?),
        5 => SeqId::Embl(textseq(t)?),
        6 => SeqId::Pir(textseq(t)?),
        7 => SeqId::Swissprot(textseq(t)?),
        8 => {
            let (mut seqid, mut country, mut number, mut application) = (0, String::new(), String::new(), false);
            let mut doc_type = None;
            for f in Reader::children(inner(t)?.body)? {
                match ctx(&f) {
                    0 => seqid = int(&inner(&f)?)?,
                    1 => {
                        for g in Reader::children(inner(&f)?.body)? {
                            match ctx(&g) {
                                0 => country = string(&inner(&g)?)?,
                                1 => {
                                    let c = inner(&g)?;
                                    application = ctx(&c) == 1;
                                    number = string(&inner(&c)?)?;
                                }
                                2 => doc_type = Some(string(&inner(&g)?)?),
                                k => return Err(format!("Id-pat field {k}")),
                            }
                        }
                    }
                    k => return Err(format!("Patent-seq-id field {k}")),
                }
            }
            SeqId::Patent { country, number, application, doc_type, seqid }
        }
        9 => SeqId::Other(textseq(t)?),
        10 => {
            let (mut db, mut tag) = (String::new(), ObjectId::Id(0));
            for f in Reader::children(inner(t)?.body)? {
                match ctx(&f) {
                    0 => db = string(&inner(&f)?)?,
                    1 => tag = object_id(&f)?,
                    k => return Err(format!("Dbtag field {k}")),
                }
            }
            SeqId::General { db, tag }
        }
        11 => SeqId::Gi(int(&inner(t)?)?),
        12 => SeqId::Ddbj(textseq(t)?),
        13 => SeqId::Prf(textseq(t)?),
        14 => {
            let (mut mol, mut chain, mut chain_id) = (String::new(), None, None);
            for f in Reader::children(inner(t)?.body)? {
                match ctx(&f) {
                    0 => mol = string(&inner(&f)?)?,
                    1 => chain = Some(int(&inner(&f)?)?),
                    2 => {} // rel (Date)
                    3 => chain_id = Some(string(&inner(&f)?)?),
                    k => return Err(format!("PDB-seq-id field {k}")),
                }
            }
            SeqId::Pdb { mol, chain, chain_id }
        }
        15 => SeqId::Tpg(textseq(t)?),
        16 => SeqId::Tpe(textseq(t)?),
        17 => SeqId::Tpd(textseq(t)?),
        18 => SeqId::Gpipe(textseq(t)?),
        19 => SeqId::NamedAnnotTrack(textseq(t)?),
        _ => return Err(format!("Seq-id choice {n}")),
    })
}

fn ints(t: &Tlv) -> R<Vec<i64>> {
    Reader::children(inner(t)?.body)?.iter().map(int).collect()
}

/// Decode one OID's header record.
pub fn decode(rec: &[u8]) -> R<Vec<Defline>> {
    let set = Reader::new(rec).next()?;
    if set.tag != 0x30 {
        return Err(format!("expected Blast-def-line-set, found tag {:#x}", set.tag));
    }
    let mut out = Vec::new();
    for dl in Reader::children(set.body)? {
        let mut d = Defline::default();
        for f in Reader::children(dl.body)? {
            match ctx(&f) {
                0 => d.title = Some(inner(&f)?.body.to_vec()),
                1 => {
                    for s in Reader::children(inner(&f)?.body)? {
                        d.seqids.push(seq_id(&s)?);
                    }
                }
                2 => d.taxid = Some(int(&inner(&f)?)?),
                3 => d.memberships = ints(&f)?,
                4 => d.links = ints(&f)?,
                5 => d.other_info = ints(&f)?,
                k => return Err(format!("Blast-def-line field {k}")),
            }
        }
        out.push(d);
    }
    Ok(out)
}

// ---------------------------------------------------------------- FASTA

fn obj(o: &ObjectId) -> String {
    match o {
        ObjectId::Id(i) => i.to_string(),
        ObjectId::Str(s) => s.clone(),
    }
}

/// `CTextseq_id::AsFastaString`: accession, `.version` if non-zero, `|`,
/// name.
fn text(prefix: &str, t: &TextseqId, out: &mut String) {
    out.push_str(prefix);
    out.push('|');
    if let Some(a) = &t.accession {
        out.push_str(a);
        if let Some(v) = t.version.filter(|&v| v != 0) {
            write!(out, ".{v}").unwrap();
        }
    }
    out.push('|');
    if let Some(n) = &t.name {
        out.push_str(n);
    }
}

impl SeqId {
    /// The Textseq-id inside, for the kinds that have one.
    pub fn textseq(&self) -> Option<&TextseqId> {
        match self {
            SeqId::Genbank(t) | SeqId::Embl(t) | SeqId::Pir(t) | SeqId::Swissprot(t) | SeqId::Other(t)
            | SeqId::Ddbj(t) | SeqId::Prf(t) | SeqId::Tpg(t) | SeqId::Tpe(t) | SeqId::Tpd(t) | SeqId::Gpipe(t)
            | SeqId::NamedAnnotTrack(t) => Some(t),
            _ => None,
        }
    }

    /// FASTA form (`CSeq_id::AsFastaString`), e.g. `ref|NC_045512.2|`,
    /// `gnl|BL_ORD_ID|0`, `gi|123`.
    pub fn fasta(&self) -> String {
        let mut s = String::new();
        match self {
            SeqId::Local(o) => write!(s, "lcl|{}", obj(o)).unwrap(),
            SeqId::Gibbsq(n) => write!(s, "bbs|{n}").unwrap(),
            SeqId::Gibbmt(n) => write!(s, "bbm|{n}").unwrap(),
            SeqId::Giim { id, .. } => write!(s, "gim|{id}").unwrap(),
            SeqId::Genbank(t) => text("gb", t, &mut s),
            SeqId::Embl(t) => text("emb", t, &mut s),
            SeqId::Pir(t) => text("pir", t, &mut s),
            SeqId::Swissprot(t) => {
                let unreviewed = t.release.as_deref() == Some("unreviewed");
                text(if unreviewed { "tr" } else { "sp" }, t, &mut s)
            }
            SeqId::Patent { country, number, doc_type, seqid, .. } => {
                write!(s, "pat|{country}|{number}{}|{seqid}", doc_type.as_deref().unwrap_or("")).unwrap()
            }
            SeqId::Other(t) => text("ref", t, &mut s),
            SeqId::General { db, tag } => write!(s, "gnl|{db}|{}", obj(tag)).unwrap(),
            SeqId::Gi(n) => write!(s, "gi|{n}").unwrap(),
            SeqId::Ddbj(t) => text("dbj", t, &mut s),
            SeqId::Prf(t) => text("prf", t, &mut s),
            SeqId::Pdb { mol, chain, chain_id } => {
                // CPDB_seq_id::AsFastaString: the chain id, else the chain
                // character (default ' '); '|' and NUL are special
                match (chain_id, chain.unwrap_or(32) as u8) {
                    (Some(c), _) => write!(s, "pdb|{mol}|{c}").unwrap(),
                    (None, b'|') => write!(s, "pdb|{mol}|").unwrap(),
                    (None, 0) => write!(s, "pdb|{mol}| ").unwrap(),
                    (None, c) => write!(s, "pdb|{mol}|{}", c as char).unwrap(),
                }
            }
            SeqId::Tpg(t) => text("tpg", t, &mut s),
            SeqId::Tpe(t) => text("tpe", t, &mut s),
            SeqId::Tpd(t) => text("tpd", t, &mut s),
            SeqId::Gpipe(t) => text("gpp", t, &mut s),
            SeqId::NamedAnnotTrack(t) => text("nat", t, &mut s),
        }
        s
    }

    /// `CSeq_id::BaseTextScore` (with accessions not preferred over gis).
    fn base_text_score(&self) -> i32 {
        match self {
            SeqId::Other(_) | SeqId::Swissprot(_) | SeqId::Pir(_) | SeqId::Pdb { .. } | SeqId::Genbank(_)
            | SeqId::Embl(_) | SeqId::Ddbj(_) | SeqId::Tpg(_) | SeqId::Tpe(_) | SeqId::Tpd(_) => 10,
            SeqId::Gpipe(_) | SeqId::NamedAnnotTrack(_) | SeqId::Prf(_) => 20,
            SeqId::Patent { .. } | SeqId::Local(_) => 50,
            SeqId::General { .. } => 60,
            SeqId::Gi(_) => 70,
            SeqId::Giim { .. } | SeqId::Gibbmt(_) | SeqId::Gibbsq(_) => 1000,
        }
    }

    /// `CSeq_id::TextScore` (= `WorstRank`): lower is preferred.
    pub fn text_score(&self) -> i32 {
        let mut score = self.base_text_score() * 10;
        if let SeqId::General { db, .. } = self {
            if db == "TRACE" {
                score += 5;
            }
        } else if let Some(t) = self.textseq() {
            if t.version.is_none() {
                score += 4;
            }
            if t.accession.is_none() {
                score += 3;
            }
            if t.name.is_none() {
                score += 2;
            }
        }
        score
    }

    /// `CSeq_id::GetLabel(eContent)`, with `.version` when `with_version`
    /// (`GetSeqIdString`).
    pub fn label_content(&self, with_version: bool) -> String {
        if let Some(t) = self.textseq() {
            let mut s = match (&t.accession, &t.name) {
                (Some(a), _) => a.to_ascii_uppercase(),
                (None, Some(n)) => n.clone(),
                _ => String::new(),
            };
            if !s.is_empty() && with_version {
                if let Some(v) = t.version {
                    write!(s, ".{v}").unwrap();
                }
            }
            return s;
        }
        match self {
            SeqId::Local(o) => obj(o),
            SeqId::Gibbsq(n) | SeqId::Gibbmt(n) | SeqId::Gi(n) => n.to_string(),
            SeqId::Giim { id, .. } => id.to_string(),
            SeqId::General { db, tag } => format!("{db}:{}", obj(tag)),
            SeqId::Patent { country, number, seqid, .. } => format!("{country}{number}_{seqid}"),
            SeqId::Pdb { mol, chain, chain_id } => match (chain_id, chain) {
                (Some(c), _) => format!("{mol}_{c}"),
                (None, Some(c)) if (*c as u8) > b' ' => format!("{mol}_{}", *c as u8 as char),
                _ => mol.clone(),
            },
            _ => String::new(),
        }
    }

    /// blastdbcmd's `GetBareId`: the FASTA form for gi, prf and pir, else
    /// the content label with version.
    pub fn bare_id(&self) -> String {
        match self {
            SeqId::Gi(_) | SeqId::Prf(_) | SeqId::Pir(_) => self.fasta(),
            _ => self.label_content(true),
        }
    }
}

/// The Seq-ids of a FASTA id string (`CSeq_id::ParseFastaIds` with
/// `fParseRawID`, as blastn's `-parse_deflines` reads deflines): typed ids
/// (`gi|9|ref|NC_1.1|name`, `lcl|x`, `gnl|db|tag`, `gb|`, `emb|`, `dbj|`,
/// `pir|`, `sp|`, `tr|`, `prf|`, `pdb|mol|chain`, `pat|cc|num|seq`, `tpg|`,
/// `tpe|`, `tpd|`, `gpp|`, `nat|`, `bbs|`, `bbm|`, `gim|`), a bare RefSeq
/// accession (`NC_045512.2`, two letters and `_`), or else a local id.
///
/// Not ported (refused): bare accessions of other kinds (`AB123456`), which
/// BLAST types with NCBI's accession table (`accguide2.inc`), and id ranges
/// (`q1:10-50`).
pub fn parse_fasta_ids(tok: &str) -> Result<Vec<SeqId>, String> {
    let refuse = |why: &str| {
        Err(format!("-parse_deflines: the id {tok:?} {why}; write it as a typed FASTA id (e.g. gb|{tok}|) or leave out -parse_deflines"))
    };
    if let Some((_, r)) = tok.rsplit_once(':') {
        if r.split_once('-').is_some_and(|(a, b)| {
            !a.is_empty() && !b.is_empty() && a.bytes().all(|c| c.is_ascii_digit()) && b.bytes().all(|c| c.is_ascii_digit())
        }) {
            return refuse("carries a range, which is not supported");
        }
    }
    let parts: Vec<&str> = tok.split('|').collect();
    let known = |t: &str| {
        matches!(t, "gi" | "lcl" | "gnl" | "ref" | "gb" | "emb" | "dbj" | "pir" | "sp" | "tr" | "prf" | "pdb" | "pat"
                    | "tpg" | "tpe" | "tpd" | "gpp" | "nat" | "bbs" | "bbm" | "gim")
    };
    if parts.len() > 1 && known(&parts[0].to_ascii_lowercase()) {
        return parse_typed(&parts).ok_or(()).or_else(|_| refuse("is not a valid FASTA id"));
    }
    // a raw id: a RefSeq accession, an other accession (refused), or local
    if let Some(t) = bare_refseq(tok) {
        return Ok(vec![SeqId::Other(t)]);
    }
    if looks_like_accession(tok) {
        return refuse("looks like a bare accession, whose type needs NCBI's accession table (not ported)");
    }
    Ok(vec![local(tok)])
}

fn local(s: &str) -> SeqId {
    match s.parse::<i64>() {
        Ok(n) if n >= 0 && !s.starts_with('0') || s == "0" => SeqId::Local(ObjectId::Id(n)),
        _ => SeqId::Local(ObjectId::Str(s.to_string())),
    }
}

fn acc_ver(s: &str) -> (Option<String>, Option<i64>) {
    if s.is_empty() {
        return (None, None);
    }
    match s.rsplit_once('.') {
        Some((a, v)) if !a.is_empty() && !v.is_empty() && v.bytes().all(|c| c.is_ascii_digit()) => {
            (Some(a.to_string()), v.parse().ok())
        }
        _ => (Some(s.to_string()), None),
    }
}

fn textseq_of(acc: &str, name: Option<&str>) -> TextseqId {
    let (accession, version) = acc_ver(acc);
    TextseqId { accession, version, name: name.filter(|n| !n.is_empty()).map(String::from), release: None }
}

/// `NC_045512.2`: two letters, `_`, alphanumerics, an optional version.
fn bare_refseq(s: &str) -> Option<TextseqId> {
    let b = s.as_bytes();
    if b.len() > 3 && b[0].is_ascii_alphabetic() && b[1].is_ascii_alphabetic() && b[2] == b'_' {
        let (a, _) = acc_ver(s);
        let a = a?;
        if a.len() > 3 && a.bytes().skip(3).all(|c| c.is_ascii_alphanumeric()) && a.bytes().skip(3).any(|c| c.is_ascii_digit()) {
            return Some(textseq_of(s, None));
        }
    }
    None
}

/// Letters then digits (with an optional version): the shapes of GenBank,
/// EMBL, DDBJ, WGS, PDB-less protein accessions.
fn looks_like_accession(s: &str) -> bool {
    let a = acc_ver(s).0.unwrap_or_default();
    let letters = a.bytes().take_while(|c| c.is_ascii_alphabetic()).count();
    let digits = a.len() - letters;
    (1..=6).contains(&letters) && digits >= 5 && a.bytes().skip(letters).all(|c| c.is_ascii_digit())
}

fn parse_typed(parts: &[&str]) -> Option<Vec<SeqId>> {
    let mut out = Vec::new();
    let mut i = 0;
    while i < parts.len() {
        let t = parts[i].to_ascii_lowercase();
        let arg = |k: usize| parts.get(i + k).copied();
        let (id, used) = match t.as_str() {
            "gi" => (SeqId::Gi(arg(1)?.parse().ok()?), 2),
            "bbs" => (SeqId::Gibbsq(arg(1)?.parse().ok()?), 2),
            "bbm" => (SeqId::Gibbmt(arg(1)?.parse().ok()?), 2),
            "gim" => (SeqId::Giim { id: arg(1)?.parse().ok()?, db: None, release: None }, 2),
            "lcl" => (local(arg(1)?), 2),
            "gnl" => {
                let tag = arg(2)?;
                let tag = match tag.parse::<i64>() {
                    Ok(n) if !tag.starts_with('0') || tag == "0" => ObjectId::Id(n),
                    _ => ObjectId::Str(tag.to_string()),
                };
                (SeqId::General { db: arg(1)?.to_string(), tag }, 3)
            }
            "pdb" => {
                let chain = arg(2).unwrap_or("");
                (SeqId::Pdb { mol: arg(1)?.to_string(), chain: None, chain_id: Some(chain.to_string()).filter(|c| !c.is_empty()) },
                 if arg(2).is_some() { 3 } else { 2 })
            }
            "pat" => {
                let seqid = arg(3)?.parse().ok()?;
                (SeqId::Patent { country: arg(1)?.to_string(), number: arg(2)?.to_string(), application: false,
                                 doc_type: None, seqid }, 4)
            }
            _ => {
                let acc = arg(1)?;
                // the name field is optional at the end of the string
                let name = arg(2);
                let ts = textseq_of(acc, name);
                let id = match t.as_str() {
                    "ref" => SeqId::Other(ts),
                    "gb" => SeqId::Genbank(ts),
                    "emb" => SeqId::Embl(ts),
                    "dbj" => SeqId::Ddbj(ts),
                    "pir" => SeqId::Pir(ts),
                    "sp" => SeqId::Swissprot(ts),
                    "tr" => SeqId::Swissprot(TextseqId { release: Some("unreviewed".into()), ..ts }),
                    "prf" => SeqId::Prf(ts),
                    "tpg" => SeqId::Tpg(ts),
                    "tpe" => SeqId::Tpe(ts),
                    "tpd" => SeqId::Tpd(ts),
                    "gpp" => SeqId::Gpipe(ts),
                    "nat" => SeqId::NamedAnnotTrack(ts),
                    _ => return None,
                };
                (id, if name.is_some() { 3 } else { 2 })
            }
        };
        out.push(id);
        i += used;
    }
    Some(out)
}

/// `FindBestChoice(ids, CSeq_id::WorstRank)`: the first id with the lowest
/// text score.
pub fn worst_rank(ids: &[SeqId]) -> Option<&SeqId> {
    let mut best: Option<&SeqId> = None;
    for id in ids {
        if best.is_none_or(|b| id.text_score() < b.text_score()) {
            best = Some(id);
        }
    }
    best
}

/// The FASTA definition line as `blastdbcmd -outfmt %f -long_seqids
/// -ctrl_a` writes it (without the `>`): per definition line its Seq-ids
/// joined by `|`, then a space and the title if there is one; definition
/// lines joined by Ctrl-A.
pub fn fasta_defline(set: &[Defline]) -> Vec<u8> {
    let mut out = Vec::new();
    for (i, d) in set.iter().enumerate() {
        if i > 0 {
            out.push(1);
        }
        let ids: Vec<String> = d.seqids.iter().map(SeqId::fasta).collect();
        out.extend_from_slice(ids.join("|").as_bytes());
        if let Some(t) = d.title.as_ref().filter(|t| !t.is_empty()) {
            out.push(b' ');
            out.extend_from_slice(t);
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn decodes_ref_and_gi() {
        // 16S_ribosomal_RNA OID 0 (title shortened)
        let rec: Vec<u8> = [
            &[0x30, 0x80, 0x30, 0x80, 0xa0, 0x80, 0x1a, 0x03][..], b"abc", &[0x00, 0x00, 0xa1, 0x80, 0x30, 0x80,
            0xab, 0x80, 0x02, 0x04, 0x26, 0x76, 0xd5, 0x48, 0x00, 0x00, 0xa9, 0x80, 0x30, 0x80, 0xa1, 0x80, 0x1a,
            0x09], b"NR_118889", &[0x00, 0x00, 0xa3, 0x80, 0x02, 0x01, 0x01, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00,
            0x00, 0x00, 0x00, 0x00, 0xa2, 0x80, 0x02, 0x03, 0x00, 0x8f, 0xd3, 0x00, 0x00, 0xa3, 0x80, 0x30, 0x80,
            0x02, 0x01, 0x04, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00, 0x00],
        ].concat();
        let d = decode(&rec).unwrap();
        assert_eq!(d.len(), 1);
        assert_eq!(d[0].taxid, Some(36819));
        assert_eq!(d[0].memberships, vec![4]);
        assert_eq!(fasta_defline(&d), b"gi|645322056|ref|NR_118889.1| abc");
    }

    #[test]
    fn fasta_id_strings() {
        let f = |s: &str| parse_fasta_ids(s).unwrap().iter().map(SeqId::fasta).collect::<Vec<_>>().join("|");
        assert_eq!(f("gi|9|ref|NC_000009.1|xname"), "gi|9|ref|NC_000009.1|xname");
        assert_eq!(f("NC_045512.2"), "ref|NC_045512.2|");
        assert_eq!(f("lcl|12"), "lcl|12");
        assert_eq!(f("gnl|mydb|tag42"), "gnl|mydb|tag42");
        assert_eq!(f("myq"), "lcl|myq");
        assert_eq!(f("a|b"), "lcl|a|b");
        assert_eq!(f("emb|X1|NAME"), "emb|X1|NAME");
        assert_eq!(f("sp|P12345.2|PROT_HUMAN"), "sp|P12345.2|PROT_HUMAN");
        assert_eq!(f("pdb|1ABC|A"), "pdb|1ABC|A");
        let ids = parse_fasta_ids("gb|AB123456.1|").unwrap();
        assert_eq!(ids[0].label_content(false), "AB123456");
        assert!(parse_fasta_ids("AB123456").is_err());
        assert!(parse_fasta_ids("q1:10-50").is_err());
        assert!(parse_fasta_ids("gi|abc").is_err());
    }
}
