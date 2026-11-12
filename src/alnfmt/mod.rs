//! Alignment format conversion (docs/spec/alignment_formats.md): one record,
//! [`Alignment`], that every format is parsed into and written from.
//!
//! Formats: BLAST tabular (`-outfmt 6/7`, [`tabular`]), PAF ([`paf`]),
//! SAM ([`sam`]); the per-alignment strings CIGAR (`M` or `=`/`X`), BTOP,
//! minimap2's `cs` and SAM's `MD` live in [`strings`].
//!
//! Conventions (the record's, used by every format):
//! * the query is the read, the subject the reference (PAF/SAM roles);
//! * coordinates are 0-based half-open; the query range is on the query's
//!   plus strand, the subject range on the subject's forward strand;
//! * the edit script runs along the subject's forward strand: on a minus
//!   strand alignment the query is reverse-complemented (minimap2's `cg:Z`
//!   and SAM's CIGAR order; the reverse of BLAST's qseq/sseq/btop order);
//! * `I` = query bases missing from the subject, `D` = subject bases
//!   missing from the query.
//!
//! Conversions never drop information silently: a writer that needs
//! something the record lacks fails with an [`Error`] naming it, and
//! [`losses`] lists what a target cannot carry.

pub mod paf;
pub mod sam;
pub mod strings;
pub mod tabular;
mod tags;

use std::fmt;
use std::sync::Arc;

/// A conversion error: a message naming the missing or bad field.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Error(pub String);

impl fmt::Display for Error {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        f.write_str(&self.0)
    }
}

impl std::error::Error for Error {}

pub type Result<T> = std::result::Result<T, Error>;

pub(crate) fn err<T>(msg: impl Into<String>) -> Result<T> {
    Err(Error(msg.into()))
}

/// An edit operation.
#[derive(Clone, Copy, Debug, PartialEq, Eq, Hash)]
pub enum Op {
    /// `M`: aligned, match or mismatch not known.
    Aligned,
    /// `=`: identical residues.
    Match,
    /// `X`: different residues.
    Mismatch,
    /// `I`: query bases missing from the subject.
    Ins,
    /// `D`: subject bases missing from the query.
    Del,
}

impl Op {
    pub fn code(self) -> u8 {
        match self {
            Op::Aligned => b'M',
            Op::Match => b'=',
            Op::Mismatch => b'X',
            Op::Ins => b'I',
            Op::Del => b'D',
        }
    }

    pub fn from_code(c: u8) -> Option<Op> {
        Some(match c {
            b'M' => Op::Aligned,
            b'=' => Op::Match,
            b'X' => Op::Mismatch,
            b'I' => Op::Ins,
            b'D' => Op::Del,
            _ => return None,
        })
    }

    pub fn uses_query(self) -> bool {
        self != Op::Del
    }

    pub fn uses_subject(self) -> bool {
        self != Op::Ins
    }
}

/// A run of one operation. `q`/`s`: its query/subject letters when known
/// (exactly `len` of them, in edit-script order: the query's letters
/// reverse-complemented on a minus strand alignment); `q` only for
/// operations that use the query, `s` only for those that use the subject.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Edit {
    pub op: Op,
    pub len: u64,
    pub q: Option<Vec<u8>>,
    pub s: Option<Vec<u8>>,
}

impl Edit {
    pub fn new(op: Op, len: u64) -> Self {
        Edit { op, len, q: None, s: None }
    }
}

/// One alignment column (an expanded [`Edit`]).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Column {
    pub op: Op,
    pub q: Option<u8>,
    pub s: Option<u8>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Plus,
    Minus,
}

/// The one alignment record.
#[derive(Clone, Debug, PartialEq)]
pub struct Alignment {
    pub qname: String,
    pub qlen: Option<u64>,
    /// 0-based half-open, query plus strand.
    pub qstart: u64,
    pub qend: u64,
    pub sname: String,
    pub slen: Option<u64>,
    /// 0-based half-open, subject forward strand.
    pub sstart: u64,
    pub send: u64,
    pub strand: Strand,
    /// The edit script, subject-forward order; `None` when the source had
    /// no alignment (e.g. `-outfmt 6 std`).
    pub edits: Option<Vec<Edit>>,
    /// The whole query, plus strand, when known (FASTA, or SAM soft clips).
    pub query: Option<Arc<Vec<u8>>>,
    /// Raw score.
    pub score: Option<i64>,
    /// E-value and bit score as text (BLAST's own formatting kept).
    pub evalue: Option<String>,
    pub bitscore: Option<String>,
    /// Everything else, in order: BLAST tabular columns by their column
    /// name (only values the core fields do not reproduce), SAM/PAF tags
    /// as `tag:XX` → `T:value`, and `mapq`.
    pub extra: Vec<(String, String)>,
}

impl Alignment {
    pub fn new(qname: &str, sname: &str) -> Self {
        Alignment {
            qname: qname.into(),
            qlen: None,
            qstart: 0,
            qend: 0,
            sname: sname.into(),
            slen: None,
            sstart: 0,
            send: 0,
            strand: Strand::Plus,
            edits: None,
            query: None,
            score: None,
            evalue: None,
            bitscore: None,
            extra: Vec::new(),
        }
    }

    pub fn minus(&self) -> bool {
        self.strand == Strand::Minus
    }

    pub fn extra(&self, key: &str) -> Option<&str> {
        self.extra.iter().find(|e| e.0 == key).map(|e| e.1.as_str())
    }

    pub fn set_extra(&mut self, key: &str, v: String) {
        match self.extra.iter_mut().find(|e| e.0 == key) {
            Some(e) => e.1 = v,
            None => self.extra.push((key.into(), v)),
        }
    }

    /// Who this record is, for error messages.
    pub fn who(&self) -> String {
        format!("alignment {} vs {} (query {}-{})", self.qname, self.sname, self.qstart + 1, self.qend)
    }

    /// The edit script's columns (empty when there is none).
    pub fn columns(&self) -> Vec<Column> {
        let mut v = Vec::new();
        for e in self.edits.iter().flatten() {
            for k in 0..e.len as usize {
                v.push(Column { op: e.op, q: e.q.as_ref().map(|x| x[k]), s: e.s.as_ref().map(|x| x[k]) });
            }
        }
        v
    }

    /// True when the edit script is known and has no `M`.
    pub fn has_eqx(&self) -> bool {
        self.edits.as_ref().is_some_and(|e| e.iter().all(|e| e.op != Op::Aligned))
    }

    fn count(&self, f: impl Fn(Op) -> bool) -> Option<u64> {
        self.edits.as_ref().map(|e| e.iter().filter(|e| f(e.op)).map(|e| e.len).sum())
    }

    /// Alignment columns.
    pub fn length(&self) -> Option<u64> {
        self.count(|_| true)
    }

    pub fn identities(&self) -> Option<u64> {
        if self.has_eqx() { self.count(|o| o == Op::Match) } else { None }
    }

    pub fn mismatches(&self) -> Option<u64> {
        if self.has_eqx() { self.count(|o| o == Op::Mismatch) } else { None }
    }

    /// Gap columns (`I` + `D`).
    pub fn gaps(&self) -> Option<u64> {
        self.count(|o| matches!(o, Op::Ins | Op::Del))
    }

    /// Gap runs: maximal `I` runs plus maximal `D` runs.
    pub fn gap_opens(&self) -> Option<u64> {
        let e = self.edits.as_ref()?;
        let mut n = 0;
        let mut prev: Option<Op> = None;
        for x in e.iter().filter(|x| x.len > 0) {
            if matches!(x.op, Op::Ins | Op::Del) && prev != Some(x.op) {
                n += 1;
            }
            prev = Some(x.op);
        }
        Some(n)
    }

    /// Checks the edit script against the coordinates and lengths.
    pub fn validate(&self) -> Result<()> {
        if self.qstart > self.qend || self.sstart > self.send {
            return err(format!("{}: start after end", self.who()));
        }
        if let Some(l) = self.qlen && self.qend > l {
            return err(format!("{}: query end {} beyond query length {l}", self.who(), self.qend));
        }
        if let Some(l) = self.slen && self.send > l {
            return err(format!("{}: subject end {} beyond subject length {l}", self.who(), self.send));
        }
        if let Some(q) = &self.query && Some(q.len() as u64) != self.qlen {
            return err(format!("{}: query sequence length {} is not the query length", self.who(), q.len()));
        }
        if let Some(e) = &self.edits {
            for x in e {
                let bad = |l: &Option<Vec<u8>>, used: bool| match l {
                    Some(v) => !used || v.len() as u64 != x.len,
                    None => false,
                };
                if bad(&x.q, x.op.uses_query()) || bad(&x.s, x.op.uses_subject()) {
                    return err(format!("{}: edit letters do not fit the operations", self.who()));
                }
            }
            let ql = self.count(Op::uses_query).unwrap();
            let sl = self.count(Op::uses_subject).unwrap();
            if ql != self.qend - self.qstart {
                return err(format!(
                    "{}: the alignment uses {ql} query bases but the coordinates span {}",
                    self.who(),
                    self.qend - self.qstart
                ));
            }
            if sl != self.send - self.sstart {
                return err(format!(
                    "{}: the alignment uses {sl} subject bases but the coordinates span {}",
                    self.who(),
                    self.send - self.sstart
                ));
            }
        }
        Ok(())
    }

    /// Adds the whole query (plus strand): sets the query length, keeps
    /// the sequence and fills/checks the edit script's query letters; then
    /// [`Self::resolve`]. Letters are compared case-insensitively.
    pub fn add_query_sequence(&mut self, seq: Arc<Vec<u8>>) -> Result<()> {
        let n = seq.len() as u64;
        if let Some(l) = self.qlen && l != n {
            return err(format!("{}: query length is {l} but the query sequence has {n} bases", self.who()));
        }
        if self.qend > n {
            return err(format!("{}: query end {} beyond the query sequence ({n} bases)", self.who(), self.qend));
        }
        self.qlen = Some(n);
        if self.edits.is_some() {
            let (qs, qe, minus) = (self.qstart as usize, self.qend as usize, self.minus());
            let letters: Vec<u8> = if minus {
                seq[qs..qe].iter().rev().map(|&c| complement(c)).collect()
            } else {
                seq[qs..qe].to_vec()
            };
            self.fill(&letters, true)?;
        }
        self.query = Some(seq);
        self.resolve()
    }

    /// Adds the whole subject (forward strand): sets the subject length and
    /// fills/checks the edit script's subject letters; then [`Self::resolve`].
    pub fn add_subject_sequence(&mut self, seq: &[u8]) -> Result<()> {
        let n = seq.len() as u64;
        if let Some(l) = self.slen && l != n {
            return err(format!("{}: subject length is {l} but the subject sequence has {n} bases", self.who()));
        }
        if self.send > n {
            return err(format!("{}: subject end {} beyond the subject sequence ({n} bases)", self.who(), self.send));
        }
        self.slen = Some(n);
        if self.edits.is_some() {
            let letters = seq[self.sstart as usize..self.send as usize].to_vec();
            self.fill(&letters, false)?;
        }
        self.resolve()
    }

    /// Fills one side's letters from `letters` (that side's bases in
    /// edit-script order), checking letters already present.
    pub(crate) fn fill(&mut self, letters: &[u8], query: bool) -> Result<()> {
        let who = self.who();
        let mut k = 0usize;
        for e in self.edits.as_mut().unwrap() {
            let used = if query { e.op.uses_query() } else { e.op.uses_subject() };
            if !used {
                continue;
            }
            let n = e.len as usize;
            let src = &letters[k..k + n];
            let slot = if query { &mut e.q } else { &mut e.s };
            match slot {
                Some(have) => {
                    if let Some(i) = (0..n).find(|&i| !same_base(have[i], src[i])) {
                        return err(format!(
                            "{who}: the {} sequence has {} where the alignment has {}",
                            if query { "query" } else { "subject" },
                            src[i] as char,
                            have[i] as char
                        ));
                    }
                }
                None => *slot = Some(src.to_vec()),
            }
            k += n;
        }
        Ok(())
    }

    /// Where both letters of a column are known: `M` becomes `=` or `X`,
    /// and an `=` with different letters (or `X` with equal ones) is an
    /// error. Unknown letters on one side of an `=` column are copied from
    /// the other side.
    pub fn resolve(&mut self) -> Result<()> {
        if self.edits.is_none() {
            return Ok(());
        }
        let mut cols = self.columns();
        for c in cols.iter_mut() {
            match (c.op, c.q, c.s) {
                (Op::Aligned, Some(q), Some(s)) => c.op = if same_base(q, s) { Op::Match } else { Op::Mismatch },
                (Op::Match, Some(q), Some(s)) if !same_base(q, s) => {
                    return err(format!("{}: an = column aligns {} with {}", self.who(), q as char, s as char));
                }
                (Op::Mismatch, Some(q), Some(s)) if same_base(q, s) => {
                    return err(format!("{}: an X column aligns {} with {}", self.who(), q as char, s as char));
                }
                (Op::Match, Some(q), None) => c.s = Some(q),
                (Op::Match, None, Some(s)) => c.q = Some(s),
                _ => {}
            }
        }
        self.edits = Some(edits_from_columns(&cols));
        Ok(())
    }

    /// True when every column's query and subject letters are known.
    pub fn letters_complete(&self) -> bool {
        self.edits.as_ref().is_some_and(|e| {
            e.iter().all(|e| (!e.op.uses_query() || e.q.is_some()) && (!e.op.uses_subject() || e.s.is_some()))
        })
    }

    /// The query's aligned bases in edit-script order, when all known.
    pub fn query_letters(&self) -> Option<Vec<u8>> {
        let mut v = Vec::new();
        for e in self.edits.as_ref()?.iter().filter(|e| e.op.uses_query()) {
            v.extend_from_slice(e.q.as_ref()?);
        }
        Some(v)
    }

    /// Swaps the query and subject roles (I ↔ D; on a minus strand the
    /// edit script and its letters are reverse-complemented). The whole
    /// query sequence is dropped (it would be the subject's).
    pub fn swap_roles(&mut self) {
        std::mem::swap(&mut self.qname, &mut self.sname);
        std::mem::swap(&mut self.qlen, &mut self.slen);
        std::mem::swap(&mut self.qstart, &mut self.sstart);
        std::mem::swap(&mut self.qend, &mut self.send);
        self.query = None;
        if let Some(e) = &mut self.edits {
            for x in e.iter_mut() {
                x.op = match x.op {
                    Op::Ins => Op::Del,
                    Op::Del => Op::Ins,
                    o => o,
                };
                std::mem::swap(&mut x.q, &mut x.s);
            }
            if self.strand == Strand::Minus {
                e.reverse();
                for x in e.iter_mut() {
                    for l in [&mut x.q, &mut x.s].into_iter().flatten() {
                        l.reverse();
                        l.iter_mut().for_each(|c| *c = complement(*c));
                    }
                }
            }
        }
    }
}

/// Groups columns into runs of one operation with the same letter
/// availability (so no known letter is dropped).
pub fn edits_from_columns(cols: &[Column]) -> Vec<Edit> {
    let mut out: Vec<Edit> = Vec::new();
    for c in cols {
        let fits = out.last().is_some_and(|e| e.op == c.op && e.q.is_some() == c.q.is_some() && e.s.is_some() == c.s.is_some());
        if !fits {
            out.push(Edit { op: c.op, len: 0, q: c.q.map(|_| Vec::new()), s: c.s.map(|_| Vec::new()) });
        }
        let e = out.last_mut().unwrap();
        e.len += 1;
        if let (Some(v), Some(x)) = (e.q.as_mut(), c.q) {
            v.push(x);
        }
        if let (Some(v), Some(x)) = (e.s.as_mut(), c.s) {
            v.push(x);
        }
    }
    out
}

/// Case-insensitive residue equality (BLAST compares the printed letters;
/// soft-masked FASTA input is lower case).
pub fn same_base(a: u8, b: u8) -> bool {
    a.eq_ignore_ascii_case(&b)
}

/// IUPAC nucleotide complement, case kept; other bytes unchanged. `U`
/// complements to `A` (so it is the one non-involutive letter).
pub fn complement(c: u8) -> u8 {
    let u = match c.to_ascii_uppercase() {
        b'A' => b'T',
        b'T' | b'U' => b'A',
        b'C' => b'G',
        b'G' => b'C',
        b'R' => b'Y',
        b'Y' => b'R',
        b'K' => b'M',
        b'M' => b'K',
        b'B' => b'V',
        b'V' => b'B',
        b'D' => b'H',
        b'H' => b'D',
        x => x,
    };
    if c.is_ascii_lowercase() { u.to_ascii_lowercase() } else { u }
}

pub fn reverse_complement(s: &[u8]) -> Vec<u8> {
    s.iter().rev().map(|&c| complement(c)).collect()
}

/// A format, with what reading or writing it needs.
#[derive(Clone, Debug)]
pub enum Format {
    Tabular(tabular::Spec),
    Paf,
    Sam,
    /// Stock BLAST's `-outfmt 17` SAM (query as reference): read only.
    BlastSam,
}

/// Reads all records; the second value lists notes (e.g. skipped
/// unmapped SAM records).
pub fn read(fmt: &Format, text: &str) -> Result<(Vec<Alignment>, Vec<String>)> {
    match fmt {
        Format::Tabular(spec) => tabular::read(spec, text).map(|r| (r, Vec::new())),
        Format::Paf => paf::read(text).map(|r| (r, Vec::new())),
        Format::Sam => sam::read(text, false),
        Format::BlastSam => sam::read(text, true),
    }
}

pub fn write(fmt: &Format, recs: &[Alignment]) -> Result<String> {
    match fmt {
        Format::Tabular(spec) => tabular::write(spec, recs),
        Format::Paf => paf::write(recs),
        Format::Sam => sam::write(recs),
        Format::BlastSam => err("writing stock BLAST's SAM layout (-outfmt 17) is not supported; use sam"),
    }
}

/// What writing `recs` as `fmt` loses: `output` (the text [`write`]
/// produced) is read back and compared with `recs`. Returns each kind of
/// loss with the number of records it affects.
pub fn losses(fmt: &Format, recs: &[Alignment], output: &str) -> Result<Vec<(String, usize)>> {
    // output that cannot be read back (e.g. tabular without ids or
    // coordinates) has lost what reading needs
    let back = match read(fmt, output) {
        Ok((b, _)) => b,
        Err(e) => return Ok(vec![(format!("information needed to read it back ({e})"), recs.len())]),
    };
    if back.len() != recs.len() {
        return err(format!("internal: {} records written, {} read back", recs.len(), back.len()));
    }
    let mut tally: Vec<(String, usize)> = Vec::new();
    for (a, b) in recs.iter().zip(&back) {
        for d in differences(a, b) {
            match tally.iter_mut().find(|t| t.0 == d) {
                Some(t) => t.1 += 1,
                None => tally.push((d, 1)),
            }
        }
    }
    Ok(tally)
}

/// What `a` has that `b` lacks or has differently.
pub fn differences(a: &Alignment, b: &Alignment) -> Vec<String> {
    let mut d: Vec<String> = Vec::new();
    let mut add = |s: &str| {
        if !d.iter().any(|x| x == s) {
            d.push(s.to_string())
        }
    };
    if a.qname != b.qname {
        add("query name");
    }
    if a.sname != b.sname {
        add("subject name");
    }
    if a.qlen.is_some() && a.qlen != b.qlen {
        add("query length");
    }
    if a.slen.is_some() && a.slen != b.slen {
        add("subject length");
    }
    if (a.qstart, a.qend, a.sstart, a.send) != (b.qstart, b.qend, b.sstart, b.send) {
        add("coordinates");
    }
    if a.strand != b.strand {
        add("strand");
    }
    if a.query.is_some() && a.query != b.query {
        add("whole query sequence");
    }
    for (x, y, name) in [(&a.evalue, &b.evalue, "e-value"), (&a.bitscore, &b.bitscore, "bit score")] {
        if x.is_some() && x != y {
            add(name);
        }
    }
    if a.score.is_some() && a.score != b.score {
        add("score");
    }
    if a.edits.is_some() {
        if b.edits.is_none() {
            add("edit script");
        } else {
            let (ca, cb) = (a.columns(), b.columns());
            if ca.len() != cb.len() {
                add("edit script");
            } else {
                for (x, y) in ca.iter().zip(&cb) {
                    if x.op != y.op {
                        if x.op != Op::Aligned && y.op == Op::Aligned {
                            add("=/X distinction");
                        } else {
                            add("edit script");
                        }
                    }
                    for (p, q) in [(x.q, y.q), (x.s, y.s)] {
                        match (p, q) {
                            (Some(_), None) => add("aligned letters"),
                            (Some(u), Some(v)) if u != v => {
                                add(if same_base(u, v) { "letter case" } else { "aligned letters" })
                            }
                            _ => {}
                        }
                    }
                }
            }
        }
    }
    for (k, v) in &a.extra {
        let have = if k.starts_with("tag:") || k == "mapq" {
            b.extra(k).map(str::to_string)
        } else {
            tabular::value(b, k)
        };
        if have.as_deref() != Some(v.as_str()) {
            let what = match k.strip_prefix("tag:") {
                Some(t) => format!("tag {t}"),
                None if k == "mapq" => "mapping quality".to_string(),
                None => format!("column {k}"),
            };
            add(&what);
        }
    }
    d
}

#[cfg(test)]
mod tests;
