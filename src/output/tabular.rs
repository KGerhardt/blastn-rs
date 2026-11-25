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

use crate::engine::{QueryHits, Target};
use crate::cli::frontend::Resolved;
use crate::query::layer::QueryRecord;
use crate::query::window::QueryWindow;
use crate::db::defline::{SeqId, worst_rank};
use crate::db::seqid::{acc, clean_title, find_gi, first_token, reader_title, seqid_list, split_defline, titles};
use crate::output::{tabular_bit_score, tabular_evalue};
use crate::traceback::{OP_DEL, OP_INS, OP_SUB, TbHsp};
use crate::output::render::{Cols, Rendered, cigar_m, shape};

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

/// The column's `-outfmt` specifier.
pub fn name(c: Col) -> &'static str {
    SPECS.iter().find(|s| s.2 == c).unwrap().0
}

/// What a column list needs from each HSP: (a column shows sequence-derived
/// values, `need_seq`; a column prints or compares the aligned letters,
/// `need_letters`; a column reads the identity count, `ident_cols`).
pub(crate) fn col_flags(cols: &[Col]) -> (bool, bool, bool) {
    let need_seq = cols.iter().any(|c| matches!(c, Col::Qseq | Col::Sseq | Col::Positive | Col::Ppos | Col::Btop));
    let need_letters = cols.iter().any(|c| {
        matches!(c, Col::Qseq | Col::Sseq | Col::Btop | Col::CigarEqx | Col::Kdiv | Col::CpgKdiv | Col::Transi
                    | Col::Transv | Col::CpgSites | Col::PercSub | Col::PercQueryGap | Col::PercDbGap)
    });
    let ident_cols = cols.iter().any(|c| matches!(c, Col::Pident | Col::Nident | Col::Positive | Col::Mismatch | Col::Ppos));
    (need_seq, need_letters, ident_cols)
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

impl QueryIds {
    /// Every record's ids, in order (dropped records included).
    /// `parse`: `-parse_deflines`, where records without an id are numbered
    /// `Query_1`, `Query_2`, … among themselves and duplicate ids are
    /// refused (BLAST would search the first record's bases for both).
    pub fn all(recs: &[QueryRecord], parse: bool) -> Result<Vec<QueryIds>, String> {
        if !parse {
            return Ok(recs.iter().map(QueryIds::plain).collect());
        }
        IdState::default().parse(recs)
    }

    /// Without `-parse_deflines`: the title's first token (or `Query_<n>`)
    /// as a local id; the reader title.
    pub fn plain(rec: &QueryRecord) -> Self {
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

/// `-parse_deflines` over a run's records, window by window in file
/// order: the records without an id numbered among themselves, and every
/// id seen, for the duplicate refusal, as a 128-bit hash with its record
/// number (about 40 bytes per record with an id, for the run).
#[derive(Default)]
pub struct IdState {
    anon: usize,
    seen: HashMap<u128, usize>,
    /// ids already checked for duplicates (a reader resuming mid-file)
    checked: bool,
}

impl IdState {
    /// Resumes after `anon` records without an id, the ids already checked
    /// for duplicates (no hashes kept).
    pub fn resume(anon: usize) -> IdState {
        IdState { anon, seen: HashMap::new(), checked: true }
    }

    /// The records without an id so far.
    pub fn anon(&self) -> usize {
        self.anon
    }

    /// The ids of the next records (they follow the ones given before).
    pub fn parse(&mut self, recs: &[QueryRecord]) -> Result<Vec<QueryIds>, String> {
        use std::hash::{Hash, Hasher};
        let mut out = Vec::with_capacity(recs.len());
        for rec in recs {
            let (id, title) = split_defline(&rec.title);
            let ids = if id.is_empty() {
                self.anon += 1;
                vec![SeqId::Local(crate::db::defline::ObjectId::Str(format!("Query_{}", self.anon)))]
            } else {
                let tok = String::from_utf8_lossy(id).into_owned();
                let ids = crate::db::defline::parse_fasta_ids(&tok)?;
                if self.checked {
                    let best = worst_rank(&ids).map(|b| b.bare_id()).unwrap_or_default();
                    out.push(QueryIds::parsed(&ids, &best, title));
                    continue;
                }
                let key = ids.iter().map(SeqId::fasta).collect::<Vec<_>>().join("|");
                let h = |salt: u8| {
                    let mut h = std::collections::hash_map::DefaultHasher::new();
                    salt.hash(&mut h);
                    key.hash(&mut h);
                    h.finish() as u128
                };
                if let Some(k) = self.seen.insert(h(0) << 64 | h(1), rec.n) {
                    return Err(format!(
                        "-parse_deflines: query records {k} and {} have the same id {tok:?}; give them distinct ids",
                        rec.n
                    ));
                }
                ids
            };
            let best = worst_rank(&ids).map(|b| b.bare_id()).unwrap_or_default();
            out.push(QueryIds::parsed(&ids, &best, title));
        }
        Ok(out)
    }
}

impl QueryIds {
    fn parsed(ids: &[SeqId], best: &str, title: &[u8]) -> QueryIds {
        let header = format!("{best} {}", String::from_utf8_lossy(title));
        QueryIds {
            seqid: unknown(seqid_list(ids)),
            acc: unknown(acc(ids, false)),
            accver: unknown(acc(ids, true)),
            gi: find_gi(ids).to_string(),
            header: header.trim_matches(|c: char| c.is_ascii_whitespace()).to_string(),
        }
    }
}

/// The ids of a batch's records, indexed by record index: the window's
/// (`-parse_deflines`, set by the run) or each record's own, made here.
pub(crate) enum BatchIds<'w> {
    Window(&'w QueryWindow),
    Own(usize, Vec<QueryIds>),
}

impl<'w> BatchIds<'w> {
    pub(crate) fn of(w: &'w QueryWindow, range: std::ops::Range<usize>, parse: bool) -> Result<Self, String> {
        if parse {
            return match w.parsed_ids() {
                Some(_) => Ok(BatchIds::Window(w)),
                None => Err("-parse_deflines: the query window has no ids".into()),
            };
        }
        Ok(BatchIds::Own(range.start, w[range].iter().map(QueryIds::plain).collect()))
    }
}

impl std::ops::Index<usize> for BatchIds<'_> {
    type Output = QueryIds;
    fn index(&self, i: usize) -> &QueryIds {
        match self {
            BatchIds::Window(w) => &w.parsed_ids().unwrap()[i - w.start()],
            BatchIds::Own(base, v) => &v[i - base],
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

impl SubjectInfo {
    /// `parse`: `-parse_deflines` (with `-subject`, the subjects' ids are
    /// parsed; `anon`: the record's number among those without an id).
    pub fn new(tgt: &Target, oid: usize, parse: bool, warts: bool) -> Self {
        match tgt {
            Target::Subjects(s) if parse => {
                let (id, title) = split_defline(&s[oid].defline);
                let ids = if id.is_empty() {
                    let anon = s[..=oid].iter().filter(|x| split_defline(&x.defline).0.is_empty()).count();
                    vec![SeqId::Local(crate::db::defline::ObjectId::Str(format!("Subject_{anon}")))]
                } else {
                    // validated when the subjects were read
                    crate::db::defline::parse_fasta_ids(&String::from_utf8_lossy(id)).unwrap_or_default()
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

use crate::seq::alphabet::{BLASTNA as LETTER, iupac_complement as complement};

/// One HSP as printed: the aligned strings with the query on its plus
/// strand (a minus-strand HSP reversed and complemented), and per column
/// the query and subject positions (full-sequence coordinates; `None` at a
/// gap) in the Seq-align's column order (the HSP's own orientation).
///
/// The reference the writer's [`crate::output::render`] functions are
/// checked against (unit tests, `BLAST_RS_OUTPUT_CHECK`); the writer
/// itself no longer builds it.
pub struct Row {
    pub qa: Vec<u8>,
    pub sa: Vec<u8>,
    pub minus: bool,
    /// per column in context order: (query position on the plus strand,
    /// subject position)
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) cols: Vec<(Option<u32>, Option<u32>)>,
}

impl Row {
    /// `res`: the query record's residues; `lf`, `ql`: the searched range's
    /// start and length; `s`: the subject from position `base` (blastna,
    /// a sentinel before: position k is `s[k - base + 1]`; the HSP's own
    /// subject range is all it reads); `so`: the searched range's offset in
    /// the subject.
    pub fn new(h: &TbHsp, res: &[u8], lf: usize, ql: usize, s: &[u8], base: i32, so: i32) -> Self {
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
                let sl = |si: i32| LETTER[s[(si - base + 1) as usize] as usize];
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
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn q_range(&self) -> (u32, u32) {
        let v = self.cols.iter().filter_map(|c| c.0);
        let (a, b) = v.fold((u32::MAX, 0), |(a, b), x| (a.min(x), b.max(x)));
        (a, b)
    }

    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn s_range(&self) -> (u32, u32) {
        let v = self.cols.iter().filter_map(|c| c.1);
        v.fold((u32::MAX, 0), |(a, b), x| (a.min(x), b.max(x)))
    }

    /// `CAlnMap::GetSeqPosFromAlnPos(0, GetAlnPosFromSeqPos(1, spos))`: the
    /// query position in the column holding subject position `spos`, or −1
    /// at a query gap.
    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn query_at_subject(&self, spos: u32) -> i64 {
        match self.cols.iter().find(|c| c.1 == Some(spos)) {
            Some((Some(q), _)) => *q as i64,
            _ => -1,
        }
    }

    #[cfg_attr(not(test), allow(dead_code))]
    pub(crate) fn col_of_subject(&self, spos: u32) -> usize {
        self.cols.iter().position(|c| c.1 == Some(spos)).unwrap_or(0)
    }
}

// ---------------------------------------------------------------------------
// coverage

/// `Blast_HSPGetQueryCoverage` as the integer score BLAST stores.
pub(crate) fn pct_int(covered: f64, len: f64) -> i32 {
    let mut p = 100.0 * covered / len;
    if p < 99.0 {
        p += 0.5;
    }
    p as i32
}

/// qcovs: `GetMasterCoverage` over one subject's rows: the plus-strand
/// query ranges sorted by start, merged where they intersect.
pub(crate) fn qcovs(ranges: &[(u32, u32)], lf: usize) -> i32 {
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
pub(crate) fn qcovus(rows: &[Cols], lf: usize, warts: bool) -> i32 {
    use rangecoll::*;
    let Some(first) = rows.first() else { return -1 };
    let fix = |a: u32, to_open: u32| -> R {
        // s_FixMinusStrandRange on CRange(from, to)
        let to = to_open.wrapping_sub(1);
        if a > to { (to, a.wrapping_add(1)) } else { (a, to_open) }
    };
    let qr = |r: &Cols| {
        let (a, b) = r.q_range();
        (a, b + 1)
    };
    let sr = |r: &Cols| {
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
                let qs: Vec<u32> = r.query_in(lo, hi).collect();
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
pub(crate) struct TaxCols {
    /// the singular names as BLAST holds them (empty: none)
    pub(crate) sci: String,
    pub(crate) com: String,
    pub(crate) blast: String,
    pub(crate) king: String,
    /// the plural lists, joined with `;` (`N/A` when empty)
    pub(crate) scis: String,
    pub(crate) coms: String,
    pub(crate) blasts: String,
    pub(crate) kings: String,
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
    pub(crate) fn new(si: &SubjectInfo, db: Option<&crate::db::seqdb::TaxDb>, cols: &[Col]) -> Self {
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
    pub(crate) fn one(s: &str, csv: bool) -> String {
        if s.is_empty() {
            "N/A".into()
        } else if csv {
            quote(s)
        } else {
            s.into()
        }
    }

    /// A plural list as printed: quoted in CSV (`"N/A"` too).
    pub(crate) fn list(s: &str, csv: bool) -> String {
        if csv { quote(s) } else { s.into() }
    }
}

// ---------------------------------------------------------------------------
// the writer

fn na_int(v: i32) -> String {
    if v < 0 { "N/A".into() } else { v.to_string() }
}

/// The `qlen` column (and the coverage columns' length): BLAST uses the
/// -query_loc argument's length, also where it runs past the query's end
/// (W2, -warts-and-all); by default the searched length `ql`.
pub(crate) fn qlen_col(r: &Resolved, rec: &QueryRecord, ql: usize) -> usize {
    match r.query_loc {
        Some(l) if r.warts_and_all => (l.to - l.from + 1) as usize,
        Some(_) => ql,
        None => rec.residues.len(),
    }
}

/// The subject cache of one batch: exactly `oids` (sorted), new ones made
/// in parallel (consecutive batches often share subjects; the cache never
/// grows with the run).
pub(crate) fn fill_subjects(subjects: &mut HashMap<u32, SubjectInfo>, oids: &[u32], th: &crate::seq::pool::Threads, tgt: &Target,
                 r: &Resolved) {
    subjects.retain(|o, _| oids.binary_search(o).is_ok());
    let missing: Vec<u32> = oids.iter().copied().filter(|o| !subjects.contains_key(o)).collect();
    let infos: Vec<SubjectInfo> = crate::seq::sched::fill(th.pool(), th.helpers(), missing.len(), |i| {
        SubjectInfo::new(tgt, missing[i] as usize, r.parse_deflines, r.warts_and_all)
    });
    for (o, si) in missing.into_iter().zip(infos) {
        subjects.insert(o, si);
    }
}

/// `BLAST_RS_OUTPUT_CHECK=1`: every row is also built the reference way
/// ([`Row`], letters for every HSP) and its shape, letters and identity
/// count asserted equal to what the writer used.
fn output_check() -> bool {
    static C: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *C.get_or_init(|| std::env::var_os("BLAST_RS_OUTPUT_CHECK").is_some())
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
    /// a column prints or compares the aligned letters (else rows are made
    /// from the edit script alone)
    need_letters: bool,
    /// a column reads the identity count
    ident_cols: bool,
    db_arg: String,
    subjects: HashMap<u32, SubjectInfo>,
    names: HashMap<u32, TaxCols>,
    taxdb: Option<crate::db::seqdb::TaxDb>,
    processed: usize,
    /// formatting threads (`-threads` > 1): the calling thread and helpers
    /// from the pool the search uses; the process's pool for `-threads`,
    /// made on the first batch unless `with_threads` gave others
    th: Option<crate::seq::pool::Threads<'a>>,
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
        let (need_seq, need_letters, ident_cols) = col_flags(&cols);
        let taxdb = cols
            .iter()
            .any(|c| matches!(c, Col::Ssciname | Col::Scomname | Col::Sblastname | Col::Sskingdom | Col::Sscinames
                                  | Col::Scomnames | Col::Sblastnames | Col::Sskingdoms))
            .then(crate::db::seqdb::TaxDb::open)
            .flatten();
        TabularWriter {
            th: None,
            r,
            comments: r.outfmt.kind == 7,
            csv: delim == ",",
            delim,
            need_seq,
            need_letters,
            ident_cols,
            db_arg: db_arg.to_string(),
            subjects: HashMap::new(),
            names: HashMap::new(),
            taxdb,
            processed: 0,
            cols,
        }
    }

    /// Before any batch: `-outfmt 20`'s header line.
    /// Format on these threads (a library caller's pool) instead of the
    /// process's.
    pub fn with_threads(mut self, th: crate::seq::pool::Threads<'a>) -> Self {
        self.th = Some(th);
        self
    }

    /// The queries written so far (`-outfmt 7`'s footer count).
    pub fn processed(&self) -> usize {
        self.processed
    }

    /// The `-outfmt 7` footer for `n` queries (writers on several threads:
    /// the sum of their counts).
    pub fn finish_n(&self, out: &mut Vec<u8>, n: usize) {
        if self.comments {
            let _ = writeln!(out, "# BLAST processed {n} queries");
        }
    }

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

    /// One batch: the records `range` of `recs` (a window of the run's
    /// records, indexed by record) and their hit lists.
    pub fn batch(&mut self, out: &mut Vec<u8>, tgt: &Target, recs: &QueryWindow, range: std::ops::Range<usize>,
                 hits: &[QueryHits]) -> Result<(), String> {
        let qids = BatchIds::of(recs, range.clone(), self.r.parse_deflines)?;
        if self.th.is_none() {
            self.th = Some(crate::seq::pool::Threads::process(self.r.threads)?);
        }
        let TabularWriter { r, cols, comments, delim, csv, need_seq, need_letters, ident_cols, db_arg, subjects, names, taxdb,
                            processed, th } = self;
        let th = th.as_ref().unwrap();
        let (r, comments, csv, need_seq, delim) = (*r, *comments, *csv, *need_seq, delim.as_str());
        // identities. Default: as the search aligned them. Under
        // -db_hard_mask the printed subject shows masked bases as N
        // (render::MASKED, never an identity), and the letters' count then
        // equals the traceback's, which saw the masks (blast_bugs.md 1.8).
        // -warts-and-all reproduces stock: the real letters' count when a
        // sequence column is shown (need_seq), else the traceback's; they
        // differ only under -db_hard_mask, so the letters are rendered for
        // the count only then
        let mask_hard = !r.warts_and_all && tgt.hard_masked();
        let letter_ident = need_seq || !r.warts_and_all;
        let render = *need_letters || (r.warts_and_all && need_seq && *ident_cols && tgt.hard_masked());
        let check = output_check();
        let qids = &qids;
        let by_record: HashMap<usize, &QueryHits> = hits.iter().map(|h| (h.record, h)).collect();
        // the batch as segments: each query's header text, then its lists
        // (formatted on the pool, each into its own buffer), in order
        enum Seg {
            Text(Vec<u8>),
            Job(usize),
        }
        let final_out = out;
        let mut segs: Vec<Seg> = Vec::new();
        let mut jobs: Vec<(&QueryRecord, &crate::hits::HitList, usize, usize, usize)> = Vec::new();
        for rec in &recs[range] {
        let mut hdr: Vec<u8> = Vec::new();
        let out = &mut hdr;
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
        segs.push(Seg::Text(std::mem::take(out)));
        let Some(qh) = qh else { continue };
        let (lf, ql) = (range.start, range.len());
        // qlen and the coverage per subject: BLAST uses the -query_loc
        // argument's length, also where it runs past the query's end (W2,
        // -warts-and-all); by default the searched length, as qcovhsp
        let lf_cov = qlen_col(r, rec, ql);
        for l in &qh.lists {
            segs.push(Seg::Job(jobs.len()));
            jobs.push((rec, l, lf, ql, lf_cov));
        }
    }
    // the batch's subjects: ids and titles, taxonomy names, the decoded
    // sequence (new ones computed in parallel; taxonomy reads one database
    // connection, so in order)
    let mut oids: Vec<u32> = jobs.iter().map(|j| j.1.oid).collect();
    oids.sort_unstable();
    oids.dedup();
    let par = th.pool();
    // the cache holds the subjects of this batch only (consecutive batches
    // often share them; it never grows with the run)
    names.retain(|o, _| oids.binary_search(o).is_ok());
    let helpers = th.helpers();
    fill_subjects(subjects, &oids, th, tgt, r);
    for &o in &oids {
        if !names.contains_key(&o) {
            let tx = TaxCols::new(&subjects[&o], taxdb.as_ref(), cols);
            names.insert(o, tx);
        }
    }
    let (subjects, names) = (&*subjects, &*names);
    let fmt = |&(rec, l, lf, ql, lf_cov): &(&QueryRecord, &crate::hits::HitList, usize, usize, usize)| -> Vec<u8> {
        let mut out: Vec<u8> = Vec::new();
        let out = &mut out;
        let qi = &qids[rec.n - 1];
        let si = &subjects[&l.oid];
        let tx = &names[&l.oid];
        let so = tgt.offset(l.oid as usize);
        let views: Vec<Cols> = l.hsps.iter().map(|h| Cols::new(h, lf, ql, so)).collect();
        let covs = if cols.contains(&Col::Qcovs) {
            let rs: Vec<(u32, u32)> = views.iter().map(|x| x.q_range()).collect();
            qcovs(&rs, lf_cov)
        } else {
            -1
        };
        let covus = if cols.contains(&Col::Qcovus) { qcovus(&views, lf_cov, r.warts_and_all) } else { -1 };
        // the subject's ambiguity runs once per list; each HSP's own
        // subject range decoded into a reused buffer when its letters are
        // needed (never the whole subject)
        let (mut runs, mut win, mut rd) = (Vec::new(), Vec::new(), Rendered::default());
        if render || check {
            tgt.amb_runs(l.oid as usize, &mut runs);
        }
        for h in &l.hsps {
            let (length, gaps, gapopen) = shape(h);
            if render || check {
                tgt.window_into(l.oid as usize, h.s_off as usize, h.s_end as usize, &runs, &mut win);
            }
            // the reference row reads the real letters
            let row = check.then(|| Row::new(h, &rec.residues, lf, ql, &win, h.s_off, so));
            if render {
                if mask_hard {
                    tgt.hard_mask_window(l.oid as usize, h.s_off as usize, &mut win);
                }
                rd.render(h, &rec.residues, lf, ql, &win, h.s_off);
            }
            if let Some(row) = row {
                assert_eq!((length, gaps, gapopen), (row.length(), row.gaps(), row.gapopen()), "OUTPUT_CHECK shape");
                if render && mask_hard {
                    assert_eq!(h.num_ident, rd.identities(), "OUTPUT_CHECK masked identities");
                } else if render {
                    assert!(rd.qa == row.qa && rd.sa == row.sa, "OUTPUT_CHECK letters");
                } else if letter_ident && *ident_cols {
                    assert_eq!(h.num_ident, row.identities(), "OUTPUT_CHECK identities");
                }
            }
            // identities from the real letters where BLAST prints those
            // (see letter_ident); equal to the traceback's count unless
            // the subject is hard-masked
            let nident = if letter_ident && render { rd.identities() } else { h.num_ident };
            let (minus, qs, qe, ss, se) = crate::output::render::coords(h, lf, ql, so);
            // the RMBlast statistics once per row (several columns read them)
            let cell = std::cell::OnceCell::new();
            let stats = || *cell.get_or_init(|| crate::output::rmblast_stats(&rd.qa, &rd.sa));
            for (k, c) in cols.iter().enumerate() {
                if k > 0 {
                    out.extend_from_slice(delim.as_bytes());
                }
                match c {
                    Col::Qseq => {
                        out.extend_from_slice(&rd.qa);
                        continue;
                    }
                    Col::Sseq => {
                        out.extend_from_slice(&rd.sa);
                        continue;
                    }
                    Col::Btop => {
                        rd.btop(out);
                        continue;
                    }
                    Col::Cigar => {
                        cigar_m(h, out);
                        continue;
                    }
                    Col::CigarEqx => {
                        rd.cigar_eqx(out);
                        continue;
                    }
                    _ => {}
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
                    Col::Evalue => tabular_evalue(h.evalue),
                    Col::Bitscore => tabular_bit_score(h.bit_score),
                    Col::Score => h.score.to_string(),
                    Col::Length => length.to_string(),
                    Col::Pident => {
                        if length > 0 { format!("{:.3}", nident as f64 / length as f64 * 100.0) } else { "0".into() }
                    }
                    Col::Nident | Col::Positive => nident.to_string(),
                    Col::Mismatch => (length - nident - gaps).to_string(),
                    Col::Gapopen => gapopen.to_string(),
                    Col::Gaps => gaps.to_string(),
                    Col::Ppos => {
                        if length > 0 { format!("{:.2}", nident as f64 / length as f64 * 100.0) } else { "0".into() }
                    }
                    Col::Frames => if ss > se { "1/-1".into() } else { "1/1".into() },
                    Col::Qframe => "1".into(),
                    Col::Sframe => if ss > se { "-1".into() } else { "1".into() },
                    Col::Qseq | Col::Sseq | Col::Btop | Col::Cigar | Col::CigarEqx => unreachable!(),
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
                    // RMBlast's argument-order swap (as rmblastn's own tabular code has it)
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
        std::mem::take(out)
    };
    let formatted: Vec<Vec<u8>> = crate::seq::sched::fill(par, helpers, jobs.len(), |i| fmt(&jobs[i]));
    for seg in segs {
        match seg {
            Seg::Text(t) => final_out.extend_from_slice(&t),
            Seg::Job(k) => final_out.extend_from_slice(&formatted[k]),
        }
    }
    Ok(())
    }
}

impl TabularWriter<'_> {
    /// [`Self::batch`]'s rows as typed hits into `b` (rmblastn's columns;
    /// the same coordinates, letters and statistics the rows print).
    pub(crate) fn hits_batch(&mut self, b: &mut crate::repeatmasker::hits::HitsBuilder, tgt: &Target,
                             recs: &QueryWindow, range: std::ops::Range<usize>, hits: &[QueryHits])
                             -> Result<(), String> {
        use crate::repeatmasker::hits;
        let qids = BatchIds::of(recs, range.clone(), self.r.parse_deflines)?;
        if self.th.is_none() {
            self.th = Some(crate::seq::pool::Threads::process(self.r.threads)?);
        }
        let r = self.r;
        let th = self.th.as_ref().unwrap();
        let by_record: HashMap<usize, &QueryHits> = hits.iter().map(|h| (h.record, h)).collect();
        // per hit list: (query index, its letters when alignments are
        // kept, record, list, searched range start and length)
        type Job<'j> = (u32, Option<std::sync::Arc<[u8]>>, &'j QueryRecord, &'j crate::hits::HitList, usize, usize);
        let mut jobs: Vec<Job> = Vec::new();
        for rec in &recs[range] {
            let Some(rg) = rec.range.clone() else { continue };
            self.processed += 1;
            let (lf, ql) = (rg.start, rg.len());
            let qh = by_record.get(&(rec.n - 1)).filter(|qh| qh.lists.iter().any(|l| !l.hsps.is_empty()));
            // the letters only for a record whose alignments are kept
            let keep = (b.keep_aln && qh.is_some()).then_some(&rec.residues[..]);
            let qi = b.query(&qids[rec.n - 1].seqid, qlen_col(r, rec, ql), keep);
            let letters = b.out.queries[qi as usize].residues.clone();
            if let Some(qh) = qh {
                for l in &qh.lists {
                    jobs.push((qi, letters.clone(), rec, l, lf, ql));
                }
            }
        }
        let mut oids: Vec<u32> = jobs.iter().map(|j| j.3.oid).collect();
        oids.sort_unstable();
        oids.dedup();
        fill_subjects(&mut self.subjects, &oids, th, tgt, r);
        let lists: Vec<Vec<hits::RmHit>> = crate::seq::sched::fill(th.pool(), th.helpers(), jobs.len(), |i| {
            let (_, letters, rec, l, lf, ql) = &jobs[i];
            let so = tgt.offset(l.oid as usize);
            let (mut runs, mut win, mut rd) = (Vec::new(), Vec::new(), Rendered::default());
            tgt.amb_runs(l.oid as usize, &mut runs);
            l.hsps
                .iter()
                .map(|h| {
                    tgt.window_into(l.oid as usize, h.s_off as usize, h.s_end as usize, &runs, &mut win);
                    if !r.warts_and_all {
                        tgt.hard_mask_window(l.oid as usize, h.s_off as usize, &mut win);
                    }
                    rd.render(h, &rec.residues, *lf, *ql, &win, h.s_off);
                    hits::hit(h.score, crate::output::render::coords(h, *lf, *ql, so), &rd, letters.as_ref())
                })
                .collect()
        });
        for (j, hs) in jobs.iter().zip(lists) {
            let si = &self.subjects[&j.3.oid];
            let s = b.subject(j.3.oid, &si.seqid, si.len);
            for mut h in hs {
                h.query = j.0;
                h.subject = s;
                b.out.hits.push(h);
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
