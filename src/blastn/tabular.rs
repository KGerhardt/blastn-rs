//! Tabular output, `-outfmt 6` and `7` (M7, docs/history/tabular_plan.md): BLAST's
//! `CBlastTabularInfo` for blastn. Every column is a function of the query
//! record, the target, the hit list and the options; nothing here changes
//! the search.
//!
//! - [`Col`], [`parse_columns`]: the 60 specifiers (BLAST's 50, RMBlast's
//!   8, allowed in both programs, and blast-rs's `cigar` / `cigar_eqx`)
//!   with their `# Fields` labels;
//! - [`Row`]: one HSP's aligned strings (query on its plus strand),
//!   counts and BTOP;
//! - [`QueryIds`], [`SubjectInfo`]: ids, titles, lengths, taxonomy;
//! - coverage: qcovhsp, qcovs and qcovus (BLAST's range-collection defect
//!   reproduced under `-warts-and-all`, W1 in docs/decisions.md);
//! - [`write`]: rows, and `-outfmt 7`'s comment blocks.

use std::collections::{BTreeSet, HashMap};
use std::io::Write as _;

use super::engine::{QueryHits, Target};
use super::frontend::Resolved;
use super::query_layer::QueryRecord;
use crate::defline::{Defline, SeqId, worst_rank};
use crate::output::{tabular_bit_score, tabular_evalue};
use crate::traceback::{OP_DEL, OP_INS, OP_SUB, TbHsp};

// ---------------------------------------------------------------------------
// columns

#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Col {
    Qseqid, Qgi, Qacc, Qaccver, Qlen, Sseqid, Sallseqid, Sgi, Sallgi, Sacc, Saccver, Sallacc, Slen, Qstart, Qend,
    Sstart, Send, Qseq, Sseq, Evalue, Bitscore, Score, Length, Pident, Nident, Mismatch, Kdiv, CpgKdiv, CpgSites,
    Transi, Transv, PercSub, PercQueryGap, PercDbGap, Positive, Gapopen, Gaps, Ppos, Frames, Qframe, Sframe, Btop,
    Staxid, Ssciname, Scomname, Sblastname, Sskingdom, Staxids, Sscinames, Scomnames, Sblastnames, Sskingdoms,
    Stitle, Salltitles, Sstrand, Qcovs, Qcovhsp, Qcovus,
    /// blast-rs extensions
    Cigar, CigarEqx,
}

/// `sc_FormatSpecifiers` (RMBlast's format_flags.cpp) with the
/// `PrintFieldNames` labels.
const SPECS: [(&str, &str, Col); 60] = [
    ("qseqid", "query id", Col::Qseqid),
    ("qgi", "query gi", Col::Qgi),
    ("qacc", "query acc.", Col::Qacc),
    ("qaccver", "query acc.ver", Col::Qaccver),
    ("qlen", "query length", Col::Qlen),
    ("sseqid", "subject id", Col::Sseqid),
    ("sallseqid", "subject ids", Col::Sallseqid),
    ("sgi", "subject gi", Col::Sgi),
    ("sallgi", "subject gis", Col::Sallgi),
    ("sacc", "subject acc.", Col::Sacc),
    ("saccver", "subject acc.ver", Col::Saccver),
    ("sallacc", "subject accs.", Col::Sallacc),
    ("slen", "subject length", Col::Slen),
    ("qstart", "q. start", Col::Qstart),
    ("qend", "q. end", Col::Qend),
    ("sstart", "s. start", Col::Sstart),
    ("send", "s. end", Col::Send),
    ("qseq", "query seq", Col::Qseq),
    ("sseq", "subject seq", Col::Sseq),
    ("evalue", "evalue", Col::Evalue),
    ("bitscore", "bit score", Col::Bitscore),
    ("score", "score", Col::Score),
    ("length", "alignment length", Col::Length),
    ("pident", "% identity", Col::Pident),
    ("nident", "identical", Col::Nident),
    ("mismatch", "mismatches", Col::Mismatch),
    ("kdiv", "kimura divergence", Col::Kdiv),
    ("cpg_kdiv", "kimura cpg adjusted", Col::CpgKdiv),
    ("cpg_sites", "cpg sites", Col::CpgSites),
    ("transi", "transitions", Col::Transi),
    ("transv", "transversions", Col::Transv),
    ("perc_sub", "perc. substitution", Col::PercSub),
    ("perc_query_gap", "perc. query gaps", Col::PercQueryGap),
    ("perc_db_gap", "perc. db gaps", Col::PercDbGap),
    ("positive", "positives", Col::Positive),
    ("gapopen", "gap opens", Col::Gapopen),
    ("gaps", "gaps", Col::Gaps),
    ("ppos", "% positives", Col::Ppos),
    ("frames", "query/sbjct frames", Col::Frames),
    ("qframe", "query frame", Col::Qframe),
    ("sframe", "sbjct frame", Col::Sframe),
    ("btop", "BTOP", Col::Btop),
    ("staxid", "subject tax id", Col::Staxid),
    ("ssciname", "subject sci name", Col::Ssciname),
    // BLAST's label (plural) for the singular column
    ("scomname", "subject com names", Col::Scomname),
    ("sblastname", "subject blast name", Col::Sblastname),
    ("sskingdom", "subject super kingdom", Col::Sskingdom),
    ("staxids", "subject tax ids", Col::Staxids),
    ("sscinames", "subject sci names", Col::Sscinames),
    ("scomnames", "subject com names", Col::Scomnames),
    ("sblastnames", "subject blast names", Col::Sblastnames),
    ("sskingdoms", "subject super kingdoms", Col::Sskingdoms),
    ("stitle", "subject title", Col::Stitle),
    ("salltitles", "subject titles", Col::Salltitles),
    ("sstrand", "subject strand", Col::Sstrand),
    ("qcovs", "% query coverage per subject", Col::Qcovs),
    ("qcovhsp", "% query coverage per hsp", Col::Qcovhsp),
    ("qcovus", "% query coverage per uniq subject", Col::Qcovus),
    // blast-rs extensions (docs/decisions.md): PAF/SAM-style CIGAR
    ("cigar", "CIGAR", Col::Cigar),
    ("cigar_eqx", "CIGAR (=/X)", Col::CigarEqx),
];

/// `kDfltArgTabularOutputFmt`
const STD: [Col; 12] = [Col::Qaccver, Col::Saccver, Col::Pident, Col::Length, Col::Mismatch, Col::Gapopen,
                        Col::Qstart, Col::Qend, Col::Sstart, Col::Send, Col::Evalue, Col::Bitscore];

pub fn label(c: Col) -> &'static str {
    SPECS.iter().find(|s| s.2 == c).unwrap().1
}

/// `x_SetFieldsToShow`: `std` adds the defaults, `-name` removes a column,
/// a column is added once, unknown names are ignored; nothing → `std`.
/// `tokens`: the spec split on spaces, empty tokens dropped.
pub fn parse_columns(tokens: &[String]) -> Vec<Col> {
    let find = |n: &str| SPECS.iter().find(|s| s.0 == n).map(|s| s.2);
    let mut v: Vec<Col> = Vec::new();
    let add = |v: &mut Vec<Col>, c: Col| {
        if !v.contains(&c) {
            v.push(c);
        }
    };
    if tokens.is_empty() {
        STD.iter().for_each(|&c| add(&mut v, c));
    }
    for t in tokens {
        if t == "std" {
            STD.iter().for_each(|&c| add(&mut v, c));
        } else if let Some(n) = t.strip_prefix('-') {
            if let Some(c) = find(n) {
                v.retain(|&x| x != c);
            }
        } else if let Some(c) = find(t) {
            add(&mut v, c);
        }
    }
    if v.is_empty() {
        STD.iter().for_each(|&c| add(&mut v, c));
    }
    v
}

// ---------------------------------------------------------------------------
// titles and ids

fn c_isspace(c: u8) -> bool {
    matches!(c, b' ' | b'\t' | b'\n' | 0x0b | 0x0c | b'\r')
}

/// The title the FASTA reader keeps (`CFastaDeflineReader::ParseDefline`,
/// without id parsing): leading white space skipped, cut at the first
/// control byte.
pub fn reader_title(d: &[u8]) -> &[u8] {
    let start = d.iter().position(|&c| !c_isspace(c)).unwrap_or(d.len());
    let r = &d[start..];
    &r[..r.iter().position(|&c| c < 0x20).unwrap_or(r.len())]
}

fn first_token(t: &[u8]) -> &[u8] {
    t.split(|&c| c == b' ').next().unwrap_or(&[])
}

fn unknown(s: String) -> String {
    if s.is_empty() { "Unknown".into() } else { s }
}

/// A query's id columns and its `# Query:` text.
pub struct QueryIds {
    pub seqid: String,
    pub acc: String,
    pub accver: String,
    pub gi: String,
    /// `# Query:` (id and title, trimmed)
    pub header: String,
}

/// `-parse_deflines`'s split of a defline (`CFastaDeflineReader`): the id
/// is the leading run of bytes above the space, the title the rest after
/// white space, cut at the first control byte.
fn split_defline(d: &[u8]) -> (&[u8], &[u8]) {
    let start = d.iter().position(|&c| !c_isspace(c)).unwrap_or(d.len());
    let r = &d[start..];
    let id_end = r.iter().position(|&c| c <= 0x20).unwrap_or(r.len());
    let (id, rest) = r.split_at(id_end);
    (id, reader_title(rest))
}

impl QueryIds {
    /// Every record's ids, in order (dropped records included).
    /// `parse`: `-parse_deflines`, where records without an id are numbered
    /// `Query_1`, `Query_2`, … among themselves and duplicate ids are
    /// refused (BLAST would search the first record's bases for both).
    pub fn all(recs: &[QueryRecord], parse: bool) -> Result<Vec<QueryIds>, String> {
        if !parse {
            return Ok(recs.iter().map(QueryIds::plain).collect());
        }
        let mut out = Vec::with_capacity(recs.len());
        let mut anon = 0;
        let mut seen: HashMap<String, usize> = HashMap::new();
        for rec in recs {
            let (id, title) = split_defline(&rec.title);
            let ids = if id.is_empty() {
                anon += 1;
                vec![SeqId::Local(crate::defline::ObjectId::Str(format!("Query_{anon}")))]
            } else {
                let tok = String::from_utf8_lossy(id).into_owned();
                let ids = crate::defline::parse_fasta_ids(&tok)?;
                if let Some(k) = seen.insert(ids.iter().map(SeqId::fasta).collect::<Vec<_>>().join("|"), rec.n) {
                    return Err(format!(
                        "-parse_deflines: query records {k} and {} have the same id {tok:?}; give them distinct ids",
                        rec.n
                    ));
                }
                ids
            };
            let best = worst_rank(&ids).map(|b| b.bare_id()).unwrap_or_default();
            let header = format!("{best} {}", String::from_utf8_lossy(title));
            out.push(QueryIds {
                seqid: unknown(seqid_list(&ids)),
                acc: unknown(acc(&ids, false)),
                accver: unknown(acc(&ids, true)),
                gi: find_gi(&ids).to_string(),
                header: header.trim_matches(|c: char| c.is_ascii_whitespace()).to_string(),
            });
        }
        Ok(out)
    }

    /// Without `-parse_deflines`: the title's first token (or `Query_<n>`)
    /// as a local id; the reader title.
    fn plain(rec: &QueryRecord) -> Self {
        let t = reader_title(&rec.title);
        let tok = first_token(t);
        let id = if tok.is_empty() { format!("Query_{}", rec.n) } else { String::from_utf8_lossy(tok).into_owned() };
        let title = String::from_utf8_lossy(t).into_owned();
        QueryIds {
            seqid: id.clone(),
            acc: id.clone(),
            accver: id,
            gi: "0".into(),
            header: title.trim_matches(|c: char| c.is_ascii_whitespace()).to_string(),
        }
    }
}

/// One subject's id, title, length and taxonomy columns.
pub struct SubjectInfo {
    pub seqid: String,
    pub gi: String,
    pub acc: String,
    pub accver: String,
    pub allseqid: String,
    pub allgi: String,
    pub allacc: String,
    pub title: String,
    pub alltitles: String,
    pub len: usize,
    pub taxid: Option<i64>,
    pub taxids: BTreeSet<i64>,
}

/// `CShowBlastDefline::GetSeqIdListString(ids, show_gi = true)`.
fn seqid_list(ids: &[SeqId]) -> String {
    let mut s = String::new();
    let gi = ids.iter().find(|i| matches!(i, SeqId::Gi(_)));
    if let Some(g) = gi {
        s += &g.fasta();
    }
    if let Some(best) = worst_rank(ids).filter(|b| !matches!(b, SeqId::Gi(_))) {
        if gi.is_some() {
            s.push('|');
        }
        s += &match best {
            SeqId::Local(_) => best.label_content(false),
            _ => best.fasta(),
        };
    }
    s
}

fn find_gi(ids: &[SeqId]) -> i64 {
    ids.iter().find_map(|i| if let SeqId::Gi(n) = i { Some(*n) } else { None }).unwrap_or(0)
}

fn acc(ids: &[SeqId], ver: bool) -> String {
    worst_rank(ids).map(|b| b.label_content(ver)).unwrap_or_default()
}

/// `CDeflineGenerator`'s cleanup as far as the first token needs it:
/// trailing `.,;~ `, the TPA-style prefixes, leading spaces, HTML entities.
fn clean_title(t: &[u8]) -> Vec<u8> {
    let s = String::from_utf8_lossy(t).into_owned();
    let mut s = s.trim_end_matches(['.', ',', ';', '~', ' ']).to_string();
    let lower = s.to_ascii_lowercase();
    for p in ["mag ", "mag:", "multispecies:", "tls:", "tpa:", "tsa:"] {
        if lower.starts_with(p) {
            s = s[p.len()..].to_string();
            break;
        }
    }
    for p in ["tpa_", "unverified_"] {
        if lower.starts_with(p) {
            if let Some(k) = s.find(':') {
                s = s[k + 1..].to_string();
            }
            break;
        }
    }
    let s = s.trim_start_matches(' ');
    let s = s.replace("&amp;", "&").replace("&lt;", "<").replace("&gt;", ">").replace("&quot;", "\"");
    s.trim_end_matches([',', ';', '~', ' ']).as_bytes().to_vec()
}

fn titles(dls: &[Defline]) -> (String, String) {
    let t = |d: &Defline| match d.title.as_ref().filter(|t| !t.is_empty()) {
        Some(t) => String::from_utf8_lossy(t).into_owned(),
        None => "N/A".into(),
    };
    let first = dls.first().map_or("N/A".into(), t);
    (first, dls.iter().map(t).collect::<Vec<_>>().join("<>"))
}

impl SubjectInfo {
    /// `parse`: `-parse_deflines` (with `-subject`, the subjects' ids are
    /// parsed; `anon`: the record's number among those without an id).
    pub fn new(tgt: &Target, oid: usize, parse: bool, warts: bool) -> Self {
        match tgt {
            Target::Subjects(s) if parse => {
                let (id, title) = split_defline(&s[oid].defline);
                let ids = if id.is_empty() {
                    let anon = s[..=oid].iter().filter(|x| split_defline(&x.defline).0.is_empty()).count();
                    vec![SeqId::Local(crate::defline::ObjectId::Str(format!("Subject_{anon}")))]
                } else {
                    // validated when the subjects were read
                    crate::defline::parse_fasta_ids(&String::from_utf8_lossy(id)).unwrap_or_default()
                };
                let (mut seqid, mut a, mut av, mut gi) =
                    (unknown(seqid_list(&ids)), unknown(acc(&ids, false)), unknown(acc(&ids, true)), find_gi(&ids).to_string());
                // W3: BLAST replaces an `lcl|Subject_` id with the title's first
                // word in these four columns (CShowBlastDefline::GetSeqIdList),
                // not in the sall* ones
                if warts && ids.iter().any(|i| i.fasta().contains("lcl|Subject_")) {
                    let ct = clean_title(title);
                    if let Some(tok) = ct.split(|&c| c == b' ').find(|x| !x.is_empty()) {
                        let t = String::from_utf8_lossy(tok).into_owned();
                        (seqid, a, av, gi) = (t.clone(), t.clone(), t, "0".into());
                    }
                }
                SubjectInfo {
                    seqid, gi, acc: a, accver: av,
                    allseqid: unknown(seqid_list(&ids)), allgi: find_gi(&ids).to_string(), allacc: unknown(acc(&ids, false)),
                    title: "N/A".into(), alltitles: "N/A".into(), len: s[oid].full_len as usize, taxid: None,
                    taxids: BTreeSet::new(),
                }
            }
            Target::Subjects(s) => {
                // the first title token, uncleaned, as a local id
                let tok = first_token(reader_title(&s[oid].defline));
                let id = if tok.is_empty() {
                    format!("Subject_{}", oid + 1)
                } else {
                    String::from_utf8_lossy(tok).into_owned()
                };
                SubjectInfo {
                    seqid: id.clone(), gi: "0".into(), acc: id.clone(), accver: id.clone(), allseqid: id.clone(),
                    allgi: "0".into(), allacc: id, title: "N/A".into(), alltitles: "N/A".into(),
                    len: s[oid].full_len as usize, taxid: None, taxids: BTreeSet::new(),
                }
            }
            Target::Db(db) => {
                let dls = db.deflines(oid).unwrap_or_default();
                let len = db.seq_len(oid);
                let (title, alltitles) = titles(&dls);
                let taxid = dls.iter().filter_map(|d| d.taxid).find(|&t| t != 0);
                // CBlast_def_line::GetTaxIds per defline (taxid if set, and
                // the links; 0 dropped when there are others), united
                let taxids: BTreeSet<i64> = dls
                    .iter()
                    .flat_map(|d| {
                        let mut t: BTreeSet<i64> = d.taxid.into_iter().chain(d.links.iter().copied()).collect();
                        if t.len() > 1 {
                            t.remove(&0);
                        }
                        t
                    })
                    .collect();
                let plain = !dls.is_empty()
                    && dls.iter().all(|d| {
                        d.seqids.iter().all(|s| matches!(s, SeqId::General { db, .. } if db == "BL_ORD_ID"))
                    });
                if plain || dls.is_empty() {
                    // gnl|BL_ORD_ID: replaced by the cleaned title's first token
                    let t = dls.first().and_then(|d| d.title.clone()).unwrap_or_default();
                    let ct = clean_title(&t);
                    let tok = ct.split(|&c| c == b' ').find(|x| !x.is_empty()).unwrap_or(&[]);
                    let (id, a) = if tok.is_empty() {
                        (format!("gnl|BL_ORD_ID|{oid}"), format!("BL_ORD_ID:{oid}"))
                    } else {
                        let t = String::from_utf8_lossy(tok).into_owned();
                        (t.clone(), t)
                    };
                    let n = dls.len().max(1);
                    let rep = |s: &str| vec![s.to_string(); n].join(";");
                    return SubjectInfo {
                        seqid: id.clone(), gi: "0".into(), acc: a.clone(), accver: a.clone(), allseqid: rep(&id),
                        allgi: rep("0"), allacc: rep(&a), title, alltitles, len, taxid, taxids,
                    };
                }
                // the defline holding the Seq-align's id: the first with a
                // gi, else the first
                let k = dls.iter().position(|d| d.seqids.iter().any(|s| matches!(s, SeqId::Gi(_)))).unwrap_or(0);
                let ids = &dls[k].seqids;
                let join = |f: &dyn Fn(&[SeqId]) -> String| {
                    dls.iter().map(|d| unknown(f(&d.seqids))).collect::<Vec<_>>().join(";")
                };
                SubjectInfo {
                    seqid: unknown(seqid_list(ids)),
                    gi: find_gi(ids).to_string(),
                    acc: unknown(acc(ids, false)),
                    accver: unknown(acc(ids, true)),
                    allseqid: join(&|i| seqid_list(i)),
                    allgi: join(&|i| find_gi(i).to_string()),
                    allacc: join(&|i| acc(i, false)),
                    title,
                    alltitles,
                    len,
                    taxid,
                    taxids,
                }
            }
        }
    }
}

// ---------------------------------------------------------------------------
// one row

/// blastna code to IUPAC letter
const LETTER: &[u8; 16] = b"ACGTRYMKWSBDHVN-";

fn complement(c: u8) -> u8 {
    match c {
        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C',
        b'R' => b'Y', b'Y' => b'R', b'M' => b'K', b'K' => b'M',
        b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
        other => other,
    }
}

/// One HSP as printed: the aligned strings with the query on its plus
/// strand (a minus-strand HSP reversed and complemented), and per column
/// the query and subject positions (full-sequence coordinates; `None` at a
/// gap) in the Seq-align's column order (the HSP's own orientation).
pub struct Row {
    pub qa: Vec<u8>,
    pub sa: Vec<u8>,
    pub minus: bool,
    /// per column in context order: (query position on the plus strand,
    /// subject position)
    cols: Vec<(Option<u32>, Option<u32>)>,
}

impl Row {
    /// `res`: the query record's residues; `lf`, `ql`: the searched range's
    /// start and length; `s`: the subject (blastna between sentinels);
    /// `so`: the searched range's offset in the subject.
    pub fn new(h: &TbHsp, res: &[u8], lf: usize, ql: usize, s: &[u8], so: i32) -> Self {
        let minus = h.context % 2 == 1;
        let qletter = |p: i32| -> u8 {
            let p = p as usize;
            if minus {
                complement(LETTER[crate::query::encode(res[lf + ql - 1 - p]) as usize])
            } else {
                LETTER[crate::query::encode(res[lf + p]) as usize]
            }
        };
        let qpos = |p: i32| -> u32 { if minus { (lf + ql - 1 - p as usize) as u32 } else { (lf + p as usize) as u32 } };
        let (mut qa, mut sa, mut cols) = (Vec::new(), Vec::new(), Vec::new());
        let (mut qi, mut si) = (h.q_off, h.s_off);
        for &(op, num) in h.edit.as_deref().unwrap_or(&[]) {
            for _ in 0..num {
                let sl = |si: i32| LETTER[s[(si + 1) as usize] as usize];
                match op {
                    OP_SUB => {
                        qa.push(qletter(qi));
                        sa.push(sl(si));
                        cols.push((Some(qpos(qi)), Some((si + so) as u32)));
                        qi += 1;
                        si += 1;
                    }
                    OP_DEL => {
                        qa.push(b'-');
                        sa.push(sl(si));
                        cols.push((None, Some((si + so) as u32)));
                        si += 1;
                    }
                    OP_INS => {
                        qa.push(qletter(qi));
                        sa.push(b'-');
                        cols.push((Some(qpos(qi)), None));
                        qi += 1;
                    }
                    _ => {}
                }
            }
        }
        if minus {
            qa = qa.iter().rev().map(|&c| complement(c)).collect();
            sa = sa.iter().rev().map(|&c| complement(c)).collect();
        }
        Row { qa, sa, minus, cols }
    }

    pub fn length(&self) -> i32 {
        self.qa.len() as i32
    }

    pub fn gaps(&self) -> i32 {
        self.qa.iter().zip(&self.sa).filter(|(q, s)| **q == b'-' || **s == b'-').count() as i32
    }

    /// gap openings: runs of query-gap and of subject-gap columns, counted
    /// separately even when adjacent
    pub fn gapopen(&self) -> i32 {
        let mut prev = 0u8;
        let mut n = 0;
        for (q, s) in self.qa.iter().zip(&self.sa) {
            let t = if *q == b'-' { 1 } else if *s == b'-' { 2 } else { 0 };
            if t != 0 && t != prev {
                n += 1;
            }
            prev = t;
        }
        n
    }

    pub fn identities(&self) -> i32 {
        self.qa.iter().zip(&self.sa).filter(|(q, s)| q == s && **q != b'-').count() as i32
    }

    pub fn btop(&self) -> String {
        let mut out = String::new();
        let mut run = 0;
        for (q, s) in self.qa.iter().zip(&self.sa) {
            if q == s {
                run += 1;
            } else {
                if run > 0 {
                    out += &run.to_string();
                    run = 0;
                }
                out.push(*q as char);
                out.push(*s as char);
            }
        }
        if run > 0 {
            out += &run.to_string();
        }
        out
    }

    /// The alignment as a CIGAR, PAF/SAM style: the query is the read and
    /// the subject the reference; operations run along the subject's
    /// forward strand (a minus-strand HSP has the query reverse-complemented,
    /// which is the HSP's own column order); `I` = query bases missing from
    /// the subject, `D` = subject bases missing from the query; no clipping
    /// (the coordinate columns give it). `eqx`: `=`/`X` instead of `M`.
    pub fn cigar(&self, eqx: bool) -> String {
        let n = self.qa.len();
        let mut out = String::new();
        let mut run: Option<(u8, usize)> = None;
        for k in 0..n {
            let i = if self.minus { n - 1 - k } else { k };
            let (q, s) = (self.qa[i], self.sa[i]);
            let op = if q == b'-' {
                b'D'
            } else if s == b'-' {
                b'I'
            } else if !eqx {
                b'M'
            } else if q == s {
                b'='
            } else {
                b'X'
            };
            match run.as_mut() {
                Some((o, len)) if *o == op => *len += 1,
                _ => {
                    if let Some((o, len)) = run {
                        out += &format!("{len}{}", o as char);
                    }
                    run = Some((op, 1));
                }
            }
        }
        if let Some((o, len)) = run {
            out += &format!("{len}{}", o as char);
        }
        out
    }

    /// The Seq-align's query range (plus strand, inclusive).
    fn q_range(&self) -> (u32, u32) {
        let v = self.cols.iter().filter_map(|c| c.0);
        let (a, b) = v.fold((u32::MAX, 0), |(a, b), x| (a.min(x), b.max(x)));
        (a, b)
    }

    fn s_range(&self) -> (u32, u32) {
        let v = self.cols.iter().filter_map(|c| c.1);
        v.fold((u32::MAX, 0), |(a, b), x| (a.min(x), b.max(x)))
    }

    /// `CAlnMap::GetSeqPosFromAlnPos(0, GetAlnPosFromSeqPos(1, spos))`: the
    /// query position in the column holding subject position `spos`, or −1
    /// at a query gap.
    fn query_at_subject(&self, spos: u32) -> i64 {
        match self.cols.iter().find(|c| c.1 == Some(spos)) {
            Some((Some(q), _)) => *q as i64,
            _ => -1,
        }
    }

    fn col_of_subject(&self, spos: u32) -> usize {
        self.cols.iter().position(|c| c.1 == Some(spos)).unwrap_or(0)
    }
}

// ---------------------------------------------------------------------------
// coverage

/// `Blast_HSPGetQueryCoverage` as the integer score BLAST stores.
fn pct_int(covered: f64, len: f64) -> i32 {
    let mut p = 100.0 * covered / len;
    if p < 99.0 {
        p += 0.5;
    }
    p as i32
}

/// qcovs: `GetMasterCoverage` over one subject's rows: the plus-strand
/// query ranges sorted by start, merged where they intersect.
fn qcovs(ranges: &[(u32, u32)], lf: usize) -> i32 {
    let mut v = ranges.to_vec();
    v.sort_by_key(|r| r.0);
    let mut merged: Vec<(u32, u32)> = Vec::new();
    for r in v {
        match merged.last_mut() {
            Some(p) if p.0.max(r.0) <= p.1.min(r.1) => *p = (p.0.min(r.0), p.1.max(r.1)),
            _ => merged.push(r),
        }
    }
    let cov: u32 = merged.iter().map(|r| r.1 - r.0 + 1).sum();
    if cov == 0 { -1 } else { pct_int(cov as f64, lf as f64) }
}

/// BLAST's `CRangeCollection<TSeqPos>` as qcovus uses it, verbatim: ranges
/// are `(from, to_open)` in `u32`, and every search is `std::lower_bound`
/// (a binary search, which misbehaves once a bad range has unsorted the
/// vector).
mod rangecoll {
    pub type R = (u32, u32);

    /// libstdc++ `lower_bound` with `PRangeLessPos` (`r.to_open <= pos`).
    fn lower_bound(v: &[R], from: usize, pos: u32) -> usize {
        let (mut first, mut len) = (from, v.len() - from);
        while len > 0 {
            let half = len >> 1;
            let mid = first + half;
            if v[mid].1 <= pos {
                first = mid + 1;
                len = len - half - 1;
            } else {
                len = half;
            }
        }
        first
    }

    pub fn len(r: R) -> u32 {
        if r.1 <= r.0 { 0 } else { r.1 - r.0 }
    }

    /// `x_CombineWith`
    pub fn combine(v: &mut Vec<R>, r: R) {
        let (mut pos_from, pos_to_open) = r;
        if pos_from == 0 {
            pos_from += 1; // GetWholeFrom(): prevent overflow
        }
        let b = lower_bound(v, 0, pos_from - 1);
        if b < v.len() && v[b].0 <= pos_to_open {
            let mut e = lower_bound(v, b, pos_to_open);
            // COpenRange::CombineWith
            let (x, y) = v[b];
            if r.1 > r.0 {
                v[b] = if y > x { (x.min(r.0), y.max(r.1)) } else { r };
            }
            if e < v.len() && v[e].0 <= pos_to_open {
                v[b].1 = v[e].1;
                e += 1;
            }
            if b + 1 < e {
                v.drain(b + 1..e);
            }
        } else {
            v.insert(b, r);
        }
    }

    /// `x_Subtract`
    pub fn subtract(v: &mut Vec<R>, r: R) {
        let (pos_from, pos_to_open) = r;
        let mut b = lower_bound(v, 0, pos_from);
        if b < v.len() {
            if v[b].0 < pos_from && v[b].1 > pos_to_open {
                let it = v[b];
                v.insert(b, it);
                v[b].1 = pos_from;
                v[b + 1].0 = pos_to_open;
            } else {
                if v[b].0 < pos_from {
                    v[b].1 = pos_from;
                    b += 1;
                }
                let e = lower_bound(v, b, pos_to_open);
                if e < v.len() && v[e].0 < pos_to_open {
                    v[e].0 = pos_to_open;
                }
                v.drain(b..e);
            }
        }
    }
}

/// qcovus (`GetUniqSeqCoverage`): the query covered by subject ranges not
/// covered by an earlier row of the same subject.
///
/// `warts`: BLAST's code, where a leftover subject piece ending in a
/// query-gap column maps to query position −1 (`0xFFFFFFFF`), which breaks
/// the range collection's sort order. Default: each piece maps to the query
/// residues aligned inside its columns, in a proper interval set (W1).
fn qcovus(rows: &[&Row], lf: usize, warts: bool) -> i32 {
    use rangecoll::*;
    let Some(first) = rows.first() else { return -1 };
    let fix = |a: u32, to_open: u32| -> R {
        // s_FixMinusStrandRange on CRange(from, to)
        let to = to_open.wrapping_sub(1);
        if a > to { (to, a.wrapping_add(1)) } else { (a, to_open) }
    };
    let qr = |r: &Row| {
        let (a, b) = r.q_range();
        (a, b + 1)
    };
    let sr = |r: &Row| {
        let (a, b) = r.s_range();
        (a, b + 1)
    };
    let mut subj: Vec<R> = vec![sr(first)];
    let mut query: Vec<R> = vec![qr(first)];
    for r in &rows[1..] {
        let s = sr(r);
        let mut coll = vec![s];
        for x in subj.clone() {
            subtract(&mut coll, x);
        }
        if coll.is_empty() {
            continue;
        }
        if coll[0] == s {
            let q = qr(r);
            if warts {
                combine(&mut query, fix(q.0, q.1));
            } else {
                query.push(q);
            }
            combine(&mut subj, s);
            continue;
        }
        for piece in coll {
            let (a, b) = (piece.0, piece.1 - 1);
            if warts {
                let (qa, qb) = (r.query_at_subject(a) as u32, r.query_at_subject(b) as u32);
                // CRange: SetFrom(qa), SetTo(qb)
                combine(&mut query, fix(qa, qb.wrapping_add(1)));
            } else {
                let (ca, cb) = (r.col_of_subject(a), r.col_of_subject(b));
                let (lo, hi) = (ca.min(cb), ca.max(cb));
                let qs: Vec<u32> = r.cols[lo..=hi].iter().filter_map(|c| c.0).collect();
                if let (Some(&x), Some(&y)) = (qs.iter().min(), qs.iter().max()) {
                    query.push((x, y + 1));
                }
            }
            combine(&mut subj, piece);
        }
    }
    let covered: u32 = if warts {
        query.iter().map(|&r| len(r)).fold(0u32, |a, b| a.wrapping_add(b))
    } else {
        query.sort();
        let mut c = 0u32;
        let mut end = 0u32;
        let mut started = false;
        for (a, b) in query {
            if !started || a >= end {
                c += b - a;
                end = b;
                started = true;
            } else if b > end {
                c += b - end;
                end = b;
            }
        }
        c
    };
    let covered = covered as i32;
    if covered == 0 { -1 } else { pct_int(covered as f64, lf as f64) }
}

/// The taxonomy name columns of one subject (`x_SetTaxInfo`,
/// `x_SetTaxInfoAll`): names from taxdb; BLAST names and super kingdoms
/// `-` or `unclassified` count as missing; a failed lookup leaves `N/A`
/// fillers in the name lists only when `staxids` is shown too.
struct TaxCols {
    /// the singular names as BLAST holds them (empty: none)
    sci: String,
    com: String,
    blast: String,
    king: String,
    /// the plural lists, joined with `;` (`N/A` when empty)
    scis: String,
    coms: String,
    blasts: String,
    kings: String,
}

/// `NStr::Quote`: double quotes, `"` and `\` escaped with `\`.
fn quote(s: &str) -> String {
    let mut o = String::with_capacity(s.len() + 2);
    o.push('"');
    for c in s.chars() {
        if c == '"' || c == '\\' {
            o.push('\\');
        }
        o.push(c);
    }
    o.push('"');
    o
}

impl TaxCols {
    fn new(si: &SubjectInfo, db: Option<&crate::seqdb::TaxDb>, cols: &[Col]) -> Self {
        let na = |s: String| if s.is_empty() { "N/A".to_string() } else { s };
        let valid = |s: &str| s != "-" && s != "unclassified";
        let lookup = |t: i64| db.and_then(|d| d.names(t));
        let with_ids = cols.contains(&Col::Staxids);
        let (mut sci, mut com, mut blast, mut king) = (String::new(), String::new(), String::new(), String::new());
        if let Some(t) = si.taxid {
            match lookup(t) {
                Some(n) => {
                    sci = n.sci;
                    com = n.common;
                    if valid(&n.blast) {
                        blast = n.blast;
                    }
                    if valid(&n.kingdom) {
                        king = n.kingdom;
                    }
                }
                None if with_ids => {
                    sci = "N/A".into();
                    com = "N/A".into();
                }
                None => {}
            }
        }
        let (mut scis, mut coms) = (Vec::new(), Vec::new());
        let (mut blasts, mut kings) = (BTreeSet::new(), BTreeSet::new());
        for &t in &si.taxids {
            match lookup(t) {
                Some(n) => {
                    scis.push(n.sci);
                    coms.push(n.common);
                    if valid(&n.blast) {
                        blasts.insert(n.blast);
                    }
                    if valid(&n.kingdom) {
                        kings.insert(n.kingdom);
                    }
                }
                None if with_ids => {
                    scis.push("N/A".into());
                    coms.push("N/A".into());
                }
                None => {}
            }
        }
        let join = |v: Vec<String>| na(v.join(";"));
        TaxCols {
            sci,
            com,
            blast,
            king,
            scis: join(scis),
            coms: join(coms),
            blasts: join(blasts.into_iter().collect()),
            kings: join(kings.into_iter().collect()),
        }
    }

    /// A singular name as printed: `N/A` when empty; quoted in CSV.
    fn one(s: &str, csv: bool) -> String {
        if s.is_empty() {
            "N/A".into()
        } else if csv {
            quote(s)
        } else {
            s.into()
        }
    }

    /// A plural list as printed: quoted in CSV (`"N/A"` too).
    fn list(s: &str, csv: bool) -> String {
        if csv { quote(s) } else { s.into() }
    }
}

// ---------------------------------------------------------------------------
// the writer

fn na_int(v: i32) -> String {
    if v < 0 { "N/A".into() } else { v.to_string() }
}

/// The tabular writer (`-outfmt 6`, `7`, `10`, `20`), fed one query batch
/// at a time as the engine finishes it.
pub struct TabularWriter<'a> {
    r: &'a Resolved,
    cols: Vec<Col>,
    comments: bool,
    delim: String,
    csv: bool,
    need_seq: bool,
    db_arg: String,
    subjects: HashMap<u32, SubjectInfo>,
    names: HashMap<u32, TaxCols>,
    taxdb: Option<crate::seqdb::TaxDb>,
    qids: Option<Vec<QueryIds>>,
    processed: usize,
}

impl<'a> TabularWriter<'a> {
    /// `db_arg`: the `# Database:` text.
    pub fn new(r: &'a Resolved, db_arg: &str) -> Self {
        let cols = parse_columns(&r.outfmt.columns);
        // -outfmt 10 and 20 are CSV (20 with a header line of column names)
        let delim = if !r.outfmt.delim.is_empty() {
            r.outfmt.delim.clone()
        } else if matches!(r.outfmt.kind, 10 | 20) {
            ",".into()
        } else {
            "\t".into()
        };
        let need_seq = cols.iter().any(|c| matches!(c, Col::Qseq | Col::Sseq | Col::Positive | Col::Ppos | Col::Btop));
        let taxdb = cols
            .iter()
            .any(|c| matches!(c, Col::Ssciname | Col::Scomname | Col::Sblastname | Col::Sskingdom | Col::Sscinames
                                  | Col::Scomnames | Col::Sblastnames | Col::Sskingdoms))
            .then(crate::seqdb::TaxDb::open)
            .flatten();
        TabularWriter {
            r,
            comments: r.outfmt.kind == 7,
            csv: delim == ",",
            delim,
            need_seq,
            db_arg: db_arg.to_string(),
            subjects: HashMap::new(),
            names: HashMap::new(),
            taxdb,
            qids: None,
            processed: 0,
            cols,
        }
    }

    /// Before any batch: `-outfmt 20`'s header line.
    pub fn start(&self, out: &mut Vec<u8>) {
        if self.r.outfmt.kind == 20 {
            let names: Vec<&str> = self.cols.iter().map(|&c| SPECS.iter().find(|s| s.2 == c).unwrap().0).collect();
            out.extend_from_slice(names.join(&self.delim).as_bytes());
            out.push(b'\n');
        }
    }

    /// After the last batch: `-outfmt 7`'s footer.
    pub fn finish(&self, out: &mut Vec<u8>) {
        if self.comments {
            let _ = writeln!(out, "# BLAST processed {} queries", self.processed);
        }
    }

    /// One batch: the records `range` of `recs` (all records of the run)
    /// and their hit lists.
    pub fn batch(&mut self, out: &mut Vec<u8>, tgt: &Target, recs: &[QueryRecord], range: std::ops::Range<usize>,
                 hits: &[QueryHits]) -> Result<(), String> {
        if self.qids.is_none() {
            self.qids = Some(QueryIds::all(recs, self.r.parse_deflines)?);
        }
        let TabularWriter { r, cols, comments, delim, csv, need_seq, db_arg, subjects, names, taxdb, qids, processed } =
            self;
        let (r, comments, csv, need_seq, delim) = (*r, *comments, *csv, *need_seq, delim.as_str());
        let qids = qids.as_ref().unwrap();
        let mut sblastna: HashMap<u32, Vec<u8>> = HashMap::new();
        let by_record: HashMap<usize, &QueryHits> = hits.iter().map(|h| (h.record, h)).collect();
        for rec in &recs[range] {
        let Some(range) = rec.range.clone() else { continue }; // dropped by -query_loc
        *processed += 1;
        let qh = by_record.get(&(rec.n - 1)).copied();
        let qi = &qids[rec.n - 1];
        let nrows: usize = qh.map_or(0, |h| h.lists.iter().map(|l| l.hsps.len()).sum());
        if comments {
            let _ = writeln!(out, "# BLASTN 2.17.0+");
            let _ = writeln!(out, "# Query: {}", qi.header);
            let _ = writeln!(out, "# Database: {db_arg}");
            if nrows > 0 {
                let labels: Vec<&str> = cols.iter().map(|&c| label(c)).collect();
                let _ = writeln!(out, "# Fields: {}", labels.join(", "));
            }
            let _ = writeln!(out, "# {nrows} hits found");
        }
        let Some(qh) = qh else { continue };
        let (lf, ql) = (range.start, range.len());
        // qlen and the coverage per subject: BLAST uses the -query_loc
        // argument's length, also where it runs past the query's end (W2,
        // -warts-and-all); by default the searched length, as qcovhsp
        let lf_cov = match r.query_loc {
            Some(l) if r.warts_and_all => (l.to - l.from + 1) as usize,
            Some(_) => ql,
            None => rec.residues.len(),
        };
        for l in &qh.lists {
            let si = subjects.entry(l.oid).or_insert_with(|| SubjectInfo::new(tgt, l.oid as usize, r.parse_deflines, r.warts_and_all));
            let tx = names.entry(l.oid).or_insert_with(|| TaxCols::new(si, taxdb.as_ref(), cols));
            let s = sblastna.entry(l.oid).or_insert_with(|| tgt.blastna(l.oid as usize));
            let so = tgt.offset(l.oid as usize);
            let rows: Vec<Row> = l.hsps.iter().map(|h| Row::new(h, &rec.residues, lf, ql, s, so)).collect();
            let covs = if cols.contains(&Col::Qcovs) {
                let rs: Vec<(u32, u32)> = rows.iter().map(|x| x.q_range()).collect();
                qcovs(&rs, lf_cov)
            } else {
                -1
            };
            let covus = if cols.contains(&Col::Qcovus) {
                qcovus(&rows.iter().collect::<Vec<_>>(), lf_cov, r.warts_and_all)
            } else {
                -1
            };
            for (h, row) in l.hsps.iter().zip(&rows) {
                let length = row.length();
                let gaps = row.gaps();
                // identities from the real letters, whatever else is shown;
                // BLAST takes the traceback's count unless a sequence column
                // is requested, which differs under -db_hard_mask (masked
                // bases count as mismatches there): -warts-and-all
                let nident = if need_seq || !r.warts_and_all { row.identities() } else { h.num_ident };
                let minus = row.minus;
                let (qs, qe) = if minus {
                    (lf as i32 + ql as i32 - h.q_end + 1, lf as i32 + ql as i32 - h.q_off)
                } else {
                    (lf as i32 + h.q_off + 1, lf as i32 + h.q_end)
                };
                let (ss, se) = if minus { (h.s_end + so, h.s_off + 1 + so) } else { (h.s_off + 1 + so, h.s_end + so) };
                let stats = || crate::output::rmblast_stats(&row.qa, &row.sa);
                for (k, c) in cols.iter().enumerate() {
                    if k > 0 {
                        out.extend_from_slice(delim.as_bytes());
                    }
                    let v: String = match c {
                        Col::Qseqid => qi.seqid.clone(),
                        Col::Qacc => qi.acc.clone(),
                        Col::Qaccver => qi.accver.clone(),
                        Col::Qgi => qi.gi.clone(),
                        Col::Qlen => lf_cov.to_string(),
                        Col::Sseqid => si.seqid.clone(),
                        Col::Sallseqid => si.allseqid.clone(),
                        Col::Sgi => si.gi.clone(),
                        Col::Sallgi => si.allgi.clone(),
                        Col::Sacc => si.acc.clone(),
                        Col::Saccver => si.accver.clone(),
                        Col::Sallacc => si.allacc.clone(),
                        Col::Slen => si.len.to_string(),
                        Col::Qstart => qs.to_string(),
                        Col::Qend => qe.to_string(),
                        Col::Sstart => ss.to_string(),
                        Col::Send => se.to_string(),
                        Col::Qseq => String::from_utf8_lossy(&row.qa).into_owned(),
                        Col::Sseq => String::from_utf8_lossy(&row.sa).into_owned(),
                        Col::Evalue => tabular_evalue(h.evalue),
                        Col::Bitscore => tabular_bit_score(h.bit_score),
                        Col::Score => h.score.to_string(),
                        Col::Length => length.to_string(),
                        Col::Pident => {
                            if length > 0 { format!("{:.3}", nident as f64 / length as f64 * 100.0) } else { "0".into() }
                        }
                        Col::Nident | Col::Positive => nident.to_string(),
                        Col::Mismatch => (length - nident - gaps).to_string(),
                        Col::Gapopen => row.gapopen().to_string(),
                        Col::Gaps => gaps.to_string(),
                        Col::Ppos => {
                            if length > 0 { format!("{:.2}", nident as f64 / length as f64 * 100.0) } else { "0".into() }
                        }
                        Col::Frames => if ss > se { "1/-1".into() } else { "1/1".into() },
                        Col::Qframe => "1".into(),
                        Col::Sframe => if ss > se { "-1".into() } else { "1".into() },
                        Col::Btop => row.btop(),
                        Col::Cigar => row.cigar(false),
                        Col::CigarEqx => row.cigar(true),
                        Col::Stitle => si.title.clone(),
                        Col::Salltitles => si.alltitles.clone(),
                        Col::Sstrand => if minus { "minus".into() } else { "plus".into() },
                        Col::Qcovs => na_int(covs),
                        Col::Qcovus => na_int(covus),
                        Col::Qcovhsp => na_int(pct_int((h.q_end - h.q_off) as f64, ql as f64)),
                        Col::Staxid => si.taxid.map_or("N/A".into(), |t| t.to_string()),
                        Col::Staxids => {
                            if si.taxids.is_empty() {
                                "N/A".into()
                            } else {
                                si.taxids.iter().map(|t| t.to_string()).collect::<Vec<_>>().join(";")
                            }
                        }
                        // BLAST quotes these in CSV (a "," delimiter), not the
                        // super kingdoms
                        Col::Ssciname => TaxCols::one(&tx.sci, csv),
                        Col::Scomname => TaxCols::one(&tx.com, csv),
                        Col::Sblastname => TaxCols::one(&tx.blast, csv),
                        Col::Sskingdom => TaxCols::one(&tx.king, false),
                        Col::Sscinames => TaxCols::list(&tx.scis, csv),
                        Col::Scomnames => TaxCols::list(&tx.coms, csv),
                        Col::Sblastnames => TaxCols::list(&tx.blasts, csv),
                        Col::Sskingdoms => tx.kings.clone(),
                        Col::Kdiv => format!("{:.2}", stats().0),
                        Col::CpgKdiv => format!("{:.2}", stats().1),
                        // RMBlast's argument-order swap (output.rs format_row)
                        Col::Transi => stats().3.to_string(),
                        Col::Transv => stats().4.to_string(),
                        Col::CpgSites => stats().2.to_string(),
                        Col::PercSub => format!("{:.2}", stats().5 as f64),
                        Col::PercQueryGap => format!("{:.2}", stats().6 as f64),
                        Col::PercDbGap => format!("{:.2}", stats().7 as f64),
                    };
                    out.extend_from_slice(v.as_bytes());
                }
                out.push(b'\n');
            }
        }
    }
    Ok(())
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn toks(s: &str) -> Vec<String> {
        s.split(' ').filter(|t| !t.is_empty()).map(String::from).collect()
    }

    #[test]
    fn column_lists() {
        assert_eq!(parse_columns(&toks("")), STD.to_vec());
        assert_eq!(parse_columns(&toks("qseqid\tsseqid")), STD.to_vec());
        assert_eq!(parse_columns(&toks("-qseqid")), STD.to_vec());
        assert_eq!(parse_columns(&toks("std -std")), STD.to_vec());
        assert_eq!(parse_columns(&toks("sseqid -qseqid")), vec![Col::Sseqid]);
        assert_eq!(parse_columns(&toks(" qseqid   sseqid qseqid ")), vec![Col::Qseqid, Col::Sseqid]);
        assert_eq!(parse_columns(&toks("std -evalue qlen")).len(), 12);
        assert_eq!(label(Col::Scomname), "subject com names");
        assert_eq!(parse_columns(&toks("qseqid cigar cigar_eqx")), vec![Col::Qseqid, Col::Cigar, Col::CigarEqx]);
    }

    #[test]
    fn cigars() {
        // plus: query AC-GTA vs subject ACTG-A (a D then an I)
        let r = Row { qa: b"AC-GTA".to_vec(), sa: b"ACTG-T".to_vec(), minus: false, cols: vec![] };
        assert_eq!(r.cigar(false), "2M1D1M1I1M");
        assert_eq!(r.cigar(true), "2=1D1=1I1X");
        // minus: printed on the query plus strand, the CIGAR runs the other way
        let r = Row { qa: b"AAC-G".to_vec(), sa: b"AACTG".to_vec(), minus: true, cols: vec![] };
        assert_eq!(r.cigar(false), "1M1D3M");
        assert_eq!(r.btop(), "3-T1");
    }

    #[test]
    fn titles_and_tokens() {
        assert_eq!(reader_title(b"a b\tc d"), b"a b");
        assert_eq!(reader_title(b"\tlead tab"), b"lead tab");
        assert_eq!(reader_title(b"x  y"), b"x  y");
        assert_eq!(first_token(reader_title(b"a\x01b c")), b"a");
    }

    #[test]
    fn range_collection_wart() {
        use rangecoll::*;
        let mut v = vec![(10, 20)];
        combine(&mut v, (20, 30));
        assert_eq!(v, vec![(10, 30)]);
        combine(&mut v, (40, 50));
        assert_eq!(v, vec![(10, 30), (40, 50)]);
        let mut c = vec![(5, 45)];
        for x in v.clone() {
            subtract(&mut c, x);
        }
        assert_eq!(c, vec![(5, 10), (30, 40)]);
    }
}
