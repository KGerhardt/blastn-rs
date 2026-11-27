//! rmblastn hits as typed records, for callers that would otherwise parse
//! the tabular rows back. Every value is the one the row prints, and
//! [`RmHits::write_tabular`] reproduces the rows `call` returns exactly.

use crate::output::tabular::Col;
use crate::seq::alphabet::BLASTNA;
use std::fmt;
use std::io::Write as _;
use std::sync::Arc;

/// A value as `%.2f` prints it, held in hundredths. The digits are read
/// back from `format!("{:.2}", x)` so ties round as the formatter does.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Hash, Debug)]
pub struct Dec2(pub i64);

impl Dec2 {
    pub fn from_f64(x: f64) -> Dec2 {
        let mut buf = [0u8; 48];
        let mut w = &mut buf[..];
        let _ = write!(w, "{x:.2}");
        let n = 48 - w.len();
        let s = &buf[..n];
        let neg = s.first() == Some(&b'-');
        let digits = s.iter().filter(|c| c.is_ascii_digit()).fold(0i64, |v, &c| v * 10 + (c - b'0') as i64);
        let d = Dec2(if neg { -digits } else { digits });
        debug_assert_eq!(d.to_string().as_bytes(), s, "Dec2 of {x}");
        d
    }

    /// The double nearest the printed decimal, same as parsing the text.
    pub fn value(self) -> f64 {
        self.0 as f64 / 100.0
    }
}

impl fmt::Display for Dec2 {
    fn fmt(&self, f: &mut fmt::Formatter) -> fmt::Result {
        let a = self.0.unsigned_abs();
        write!(f, "{}{}.{:02}", if self.0 < 0 { "-" } else { "" }, a / 100, a % 100)
    }
}

/// One query record of a call.
#[derive(Clone, Debug)]
pub struct RmQuery {
    pub id: Arc<str>,
    pub len: u32,
    /// The residues as alignments print them (uppercase IUPAC, U as T, other
    /// letters as N). Only kept when the call outputs alignments and the
    /// record has hits.
    pub residues: Option<Arc<[u8]>>,
}

/// A subject with hits.
#[derive(Clone, Debug)]
pub struct RmSubject {
    pub oid: u32,
    pub id: Arc<str>,
    pub len: u32,
}

/// One output row.
#[derive(Clone, Debug)]
pub struct RmHit {
    /// Index into [`RmHits::queries`].
    pub query: u32,
    /// Index into [`RmHits::subjects`].
    pub subject: u32,
    pub score: i32,
    /// 1-based on the plus strand, `qstart <= qend`.
    pub qstart: u32,
    pub qend: u32,
    pub minus: bool,
    /// As printed, so `sstart > send` on the minus strand.
    pub sstart: u32,
    pub send: u32,
    pub perc_sub: Dec2,
    pub perc_query_gap: Dec2,
    pub perc_db_gap: Dec2,
    pub kdiv: Dec2,
    pub cpg_kdiv: Dec2,
    /// These hold the true counts. RMBlast prints them rotated: its `transi`
    /// column is transversions, `transv` is CpG sites and `cpg_sites` is
    /// transitions, so RepeatMasker's "CpG sites = N" is the transition count.
    pub transitions: u32,
    pub transversions: u32,
    pub cpg_sites: u32,
    /// Present when `-outfmt` asks for `qseq`, `sseq` or `btop`.
    pub aln: Option<RmAlignment>,
}

/// An alignment in printed order, query on the plus strand, stored as one
/// byte per op against the query's residues:
/// - `00nnnnnn`: n+1 matching columns
/// - `01cccc00`: mismatch with subject letter `BLASTNA[cccc]`
/// - `10cccc00`: query gap over subject letter `BLASTNA[cccc]`
/// - `11nnnnnn`: n+1 subject-gap columns
///
/// Cloning is cheap because the query letters and ops are shared.
#[derive(Clone, Debug)]
pub struct RmAlignment {
    query: Arc<[u8]>,
    q0: u32,
    ops: Arc<[u8]>,
}

const RUN: u8 = 0;
const MIS: u8 = 1;
const QGAP: u8 = 2;
const SGAP: u8 = 3;

fn code(c: u8) -> u8 {
    BLASTNA.iter().position(|&b| b == c).expect("a printed subject letter") as u8
}

impl RmAlignment {
    /// Builds from the printed strings; the reference for [`Encoder`] tests.
    #[cfg(test)]
    pub(crate) fn encode(query: Arc<[u8]>, q0: u32, qa: &[u8], sa: &[u8]) -> Self {
        let mut e = Encoder::new(query, q0);
        for (&q, &s) in qa.iter().zip(sa) {
            e.push(q, s);
        }
        e.finish()
    }

    /// (query, subject) letters of every column, in printed order.
    pub fn columns(&self) -> impl Iterator<Item = (u8, u8)> + '_ {
        let mut qi = self.q0 as usize;
        let q = &self.query;
        self.ops.iter().flat_map(move |&b| {
            let (op, n) = (b >> 6, (b & 63) as usize + 1);
            let at = qi;
            let r: Box<dyn Iterator<Item = (u8, u8)>> = match op {
                RUN => {
                    qi += n;
                    Box::new(q[at..at + n].iter().map(|&c| (c, c)))
                }
                SGAP => {
                    qi += n;
                    Box::new(q[at..at + n].iter().map(|&c| (c, b'-')))
                }
                MIS => {
                    qi += 1;
                    Box::new(std::iter::once((q[at], BLASTNA[(b >> 2 & 15) as usize])))
                }
                _ => Box::new(std::iter::once((b'-', BLASTNA[(b >> 2 & 15) as usize]))),
            };
            r
        })
    }

    /// Appends the `qseq` and `sseq` columns.
    pub fn render_into(&self, qa: &mut Vec<u8>, sa: &mut Vec<u8>) {
        let mut qi = self.q0 as usize;
        for &b in self.ops.iter() {
            let (op, n) = (b >> 6, (b & 63) as usize + 1);
            match op {
                RUN => {
                    qa.extend_from_slice(&self.query[qi..qi + n]);
                    sa.extend_from_slice(&self.query[qi..qi + n]);
                    qi += n;
                }
                SGAP => {
                    qa.extend_from_slice(&self.query[qi..qi + n]);
                    sa.extend(std::iter::repeat_n(b'-', n));
                    qi += n;
                }
                MIS => {
                    qa.push(self.query[qi]);
                    sa.push(BLASTNA[(b >> 2 & 15) as usize]);
                    qi += 1;
                }
                _ => {
                    qa.push(b'-');
                    sa.push(BLASTNA[(b >> 2 & 15) as usize]);
                }
            }
        }
    }

    /// Returns (`qseq`, `sseq`).
    pub fn render(&self) -> (String, String) {
        let (mut q, mut s) = (Vec::new(), Vec::new());
        self.render_into(&mut q, &mut s);
        (String::from_utf8(q).unwrap(), String::from_utf8(s).unwrap())
    }

    /// `qseq` without gaps.
    pub fn query_segment(&self) -> &[u8] {
        let n: usize = self.ops.iter().filter(|&&b| b >> 6 != QGAP).map(|&b| if b >> 6 == MIS { 1 } else { (b & 63) as usize + 1 }).sum();
        &self.query[self.q0 as usize..self.q0 as usize + n]
    }

    /// Number of alignment columns.
    pub fn len(&self) -> usize {
        self.ops.iter().map(|&b| if matches!(b >> 6, RUN | SGAP) { (b & 63) as usize + 1 } else { 1 }).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }

    /// Appends the `btop` column.
    pub fn btop(&self, out: &mut Vec<u8>) {
        let mut run = 0usize;
        for (q, s) in self.columns() {
            if q == s {
                run += 1;
            } else {
                if run > 0 {
                    let _ = write!(out, "{run}");
                    run = 0;
                }
                out.push(q);
                out.push(s);
            }
        }
        if run > 0 {
            let _ = write!(out, "{run}");
        }
    }
}

/// Builds an [`RmAlignment`] one column at a time, as
/// [`crate::output::render::columns`] walks them, without building letter
/// strings.
pub(crate) struct Encoder {
    query: Arc<[u8]>,
    q0: u32,
    qi: usize,
    ops: Vec<u8>,
    run: Option<(u8, u32)>,
}

impl Encoder {
    pub(crate) fn new(query: Arc<[u8]>, q0: u32) -> Self {
        Encoder { query, q0, qi: q0 as usize, ops: Vec::new(), run: None }
    }

    fn flush(&mut self) {
        if let Some((op, mut n)) = self.run.take() {
            while n > 0 {
                let k = n.min(64);
                self.ops.push(op << 6 | (k - 1) as u8);
                n -= k;
            }
        }
    }

    #[inline]
    pub(crate) fn push(&mut self, q: u8, s: u8) {
        if q != b'-' {
            debug_assert_eq!(q, self.query[self.qi], "query letter at {}", self.qi);
            self.qi += 1;
        }
        let op = if q == b'-' {
            QGAP
        } else if s == b'-' {
            SGAP
        } else if q == s {
            RUN
        } else {
            MIS
        };
        match op {
            RUN | SGAP => match self.run.as_mut() {
                Some((o, n)) if *o == op => *n += 1,
                _ => {
                    self.flush();
                    self.run = Some((op, 1));
                }
            },
            _ => {
                self.flush();
                self.ops.push(op << 6 | code(s) << 2);
            }
        }
    }

    pub(crate) fn finish(mut self) -> RmAlignment {
        self.flush();
        RmAlignment { query: self.query, q0: self.q0, ops: self.ops.into() }
    }
}

/// One call's hits, in the order of the rows `call` prints.
#[derive(Clone, Debug, Default)]
pub struct RmHits {
    pub queries: Vec<RmQuery>,
    /// Subjects with hits, in first-seen order.
    pub subjects: Vec<RmSubject>,
    pub hits: Vec<RmHit>,
}

impl RmHits {
    /// Writes the `-outfmt 6` rows for `cols` exactly as `call` prints them.
    /// Fails on a column these records do not hold; the supported ones are
    /// those matched below.
    pub fn write_tabular(&self, cols: &[Col], out: &mut Vec<u8>) -> Result<(), String> {
        let (mut qa, mut sa) = (Vec::new(), Vec::new());
        for h in &self.hits {
            let (q, s) = (&self.queries[h.query as usize], &self.subjects[h.subject as usize]);
            for (k, c) in cols.iter().enumerate() {
                if k > 0 {
                    out.push(b'\t');
                }
                let aln = || h.aln.as_ref().ok_or_else(|| "no alignment kept".to_string());
                let _ = match c {
                    Col::Score => write!(out, "{}", h.score),
                    Col::PercSub => write!(out, "{}", h.perc_sub),
                    Col::PercQueryGap => write!(out, "{}", h.perc_query_gap),
                    Col::PercDbGap => write!(out, "{}", h.perc_db_gap),
                    Col::Qseqid => write!(out, "{}", q.id),
                    Col::Qstart => write!(out, "{}", h.qstart),
                    Col::Qend => write!(out, "{}", h.qend),
                    Col::Qlen => write!(out, "{}", q.len),
                    Col::Sstrand => write!(out, "{}", if h.minus { "minus" } else { "plus" }),
                    Col::Sseqid => write!(out, "{}", s.id),
                    Col::Sstart => write!(out, "{}", h.sstart),
                    Col::Send => write!(out, "{}", h.send),
                    Col::Slen => write!(out, "{}", s.len),
                    Col::Kdiv => write!(out, "{}", h.kdiv),
                    Col::CpgKdiv => write!(out, "{}", h.cpg_kdiv),
                    // RMBlast's column rotation, see RmHit.
                    Col::Transi => write!(out, "{}", h.transversions),
                    Col::Transv => write!(out, "{}", h.cpg_sites),
                    Col::CpgSites => write!(out, "{}", h.transitions),
                    Col::Qseq | Col::Sseq => {
                        qa.clear();
                        sa.clear();
                        aln()?.render_into(&mut qa, &mut sa);
                        out.extend_from_slice(if *c == Col::Qseq { &qa } else { &sa });
                        Ok(())
                    }
                    Col::Btop => {
                        aln()?.btop(out);
                        Ok(())
                    }
                    other => return Err(format!("column {other:?} is not held by RmHits")),
                };
            }
            out.push(b'\n');
        }
        Ok(())
    }
}

/// Collects a call's hits per HSP from the same letters and statistics the
/// tabular writer uses.
pub(crate) struct HitsBuilder {
    pub(crate) out: RmHits,
    /// Set when `qseq`, `sseq` or `btop` is requested.
    pub(crate) keep_aln: bool,
    subject_of: std::collections::HashMap<u32, u32>,
}

impl HitsBuilder {
    pub(crate) fn new(keep_aln: bool) -> Self {
        HitsBuilder { out: RmHits::default(), keep_aln, subject_of: Default::default() }
    }

    /// Adds a query record. Pass `residues` only when its alignments are kept.
    pub(crate) fn query(&mut self, id: &str, len: usize, residues: Option<&[u8]>) -> u32 {
        let residues: Option<Arc<[u8]>> =
            residues.map(|r| r.iter().map(|&c| crate::output::render::query_letter(c)).collect());
        self.out.queries.push(RmQuery { id: id.into(), len: len as u32, residues });
        self.out.queries.len() as u32 - 1
    }

    pub(crate) fn subject(&mut self, oid: u32, id: &str, len: usize) -> u32 {
        let next = self.out.subjects.len() as u32;
        *self.subject_of.entry(oid).or_insert_with(|| {
            self.out.subjects.push(RmSubject { oid, id: id.into(), len: len as u32 });
            next
        })
    }
}

/// Builds one row's hit; the caller fills in the query and subject indices.
/// `coords` come from [`crate::output::render::coords`]. The columns are
/// walked once to collect the statistics and, when `query` is given, the
/// alignment.
#[allow(clippy::too_many_arguments)]
pub(crate) fn hit_from(score: i32, coords: (bool, i32, i32, i32, i32), h: &crate::traceback::TbHsp, res: &[u8],
                       lf: usize, ql: usize, win: &[u8], base: i32, query: Option<&Arc<[u8]>>) -> RmHit {
    let (minus, qs, qe, ss, se) = coords;
    let mut st = crate::output::RmStats::default();
    let mut enc = query.map(|q| Encoder::new(q.clone(), qs as u32 - 1));
    crate::output::render::columns(h, res, lf, ql, win, base, |q, s| {
        st.push(q, s);
        if let Some(e) = enc.as_mut() {
            e.push(q, s);
        }
    });
    let st = st.finish();
    RmHit {
        query: 0,
        subject: 0,
        score,
        qstart: qs as u32,
        qend: qe as u32,
        minus,
        sstart: ss as u32,
        send: se as u32,
        perc_sub: Dec2::from_f64(st.5 as f64),
        perc_query_gap: Dec2::from_f64(st.6 as f64),
        perc_db_gap: Dec2::from_f64(st.7 as f64),
        kdiv: Dec2::from_f64(st.0),
        cpg_kdiv: Dec2::from_f64(st.1),
        transitions: st.2 as u32,
        transversions: st.3 as u32,
        cpg_sites: st.4 as u32,
        aln: enc.map(Encoder::finish),
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::render::Rendered;

    #[test]
    fn dec2_matches_format() {
        let mut x: u64 = 0x1234_5678_9abc_def1;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let mut vals: Vec<f64> = (0..200000).map(|_| (next() % 2_000_000) as f64 / 10000.0).collect();
        vals.extend((0..20000).map(|k| k as f64 / 1000.0 + 0.005));
        vals.extend([0.0, 100.0, 0.125, 0.375, 2.675, 1.005, 99.995]);
        for v in vals {
            let d = Dec2::from_f64(v);
            assert_eq!(d.to_string(), format!("{v:.2}"));
            assert_eq!(d.value(), d.to_string().parse::<f64>().unwrap());
        }
    }

    #[test]
    fn alignment_round_trip() {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = |m: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % m
        };
        for _ in 0..5000 {
            let q: Vec<u8> = (0..400).map(|_| BLASTNA[next(15) as usize]).collect();
            let q0 = next(20) as usize;
            let (mut qa, mut sa, mut qi) = (Vec::new(), Vec::new(), q0);
            // Runs of up to 140 columns, crossing the 64-column op limit.
            for _ in 0..next(8) {
                let n = next(141) as usize;
                let kind = next(4);
                for _ in 0..n {
                    if qi >= q.len() {
                        break;
                    }
                    match kind {
                        0 => {
                            qa.push(q[qi]);
                            sa.push(q[qi]);
                            qi += 1;
                        }
                        1 => {
                            qa.push(q[qi]);
                            let mut s = BLASTNA[next(15) as usize];
                            if s == q[qi] {
                                s = if s == b'A' { b'C' } else { b'A' };
                            }
                            sa.push(s);
                            qi += 1;
                        }
                        2 => {
                            qa.push(b'-');
                            sa.push(BLASTNA[next(15) as usize]);
                        }
                        _ => {
                            qa.push(q[qi]);
                            sa.push(b'-');
                            qi += 1;
                        }
                    }
                }
            }
            let a = RmAlignment::encode(q.clone().into(), q0 as u32, &qa, &sa);
            let (mut rq, mut rs) = (Vec::new(), Vec::new());
            a.render_into(&mut rq, &mut rs);
            assert_eq!((&rq, &rs), (&qa, &sa));
            assert_eq!(a.columns().collect::<Vec<_>>(), qa.iter().copied().zip(sa.iter().copied()).collect::<Vec<_>>());
            assert_eq!(a.len(), qa.len());
            let seg: Vec<u8> = qa.iter().copied().filter(|&c| c != b'-').collect();
            assert_eq!(a.query_segment(), &seg[..]);
            let mut rd = Rendered::default();
            rd.qa = qa.clone();
            rd.sa = sa.clone();
            let (mut b1, mut b2) = (Vec::new(), Vec::new());
            rd.btop(&mut b1);
            a.btop(&mut b2);
            assert_eq!(b1, b2);
        }
    }
}
