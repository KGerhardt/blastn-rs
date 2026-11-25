//! rmblastn's hits as typed records (docs/plans/maskeraide_hits.md): what
//! the tabular rows of a call hold, without formatting them. A caller that
//! parses the rows back (MaskerAide) takes these instead; every value is
//! the one the row prints, and [`RmHits::write_tabular`] prints the rows
//! `call` returns, byte for byte (the identity gate).

use crate::output::tabular::Col;
use crate::seq::alphabet::BLASTNA;
use std::fmt;
use std::io::Write as _;
use std::sync::Arc;

/// A value as `%.2f` prints it, held as hundredths: the digits
/// `format!("{:.2}", x)` writes (read back from that text, never rounded
/// separately, so ties round as the formatter rounds them).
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

    /// The printed text's numeric value: the double nearest the decimal
    /// (`str::parse::<f64>` of the text gives the same).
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
    /// the `qseqid` text
    pub id: Arc<str>,
    /// the `qlen` column
    pub len: u32,
    /// the record's residues as alignments print them (uppercase IUPAC, U
    /// as T, anything else N): only when the call keeps alignments
    /// (`qseq`, `sseq` or `btop`) and the record has hits, the letters its
    /// alignments render from; `None` otherwise (no copy of the queries)
    pub residues: Option<Arc<[u8]>>,
}

/// One subject with hits.
#[derive(Clone, Debug)]
pub struct RmSubject {
    pub oid: u32,
    /// the `sseqid` text
    pub id: Arc<str>,
    /// the `slen` column
    pub len: u32,
}

/// One row.
#[derive(Clone, Debug)]
pub struct RmHit {
    /// index into [`RmHits::queries`]
    pub query: u32,
    /// index into [`RmHits::subjects`]
    pub subject: u32,
    pub score: i32,
    /// 1-based, plus strand, `qstart <= qend`
    pub qstart: u32,
    pub qend: u32,
    /// `sstrand` is "minus"
    pub minus: bool,
    /// as printed: `sstart > send` on the minus strand
    pub sstart: u32,
    pub send: u32,
    pub perc_sub: Dec2,
    pub perc_query_gap: Dec2,
    pub perc_db_gap: Dec2,
    pub kdiv: Dec2,
    pub cpg_kdiv: Dec2,
    /// True meanings. RMBlast prints them swapped: its `transi` column is
    /// `transversions`, `transv` is `cpg_sites` and `cpg_sites` is
    /// `transitions` (so RepeatMasker's "CpG sites = N" is the transition
    /// count).
    pub transitions: u32,
    pub transversions: u32,
    pub cpg_sites: u32,
    /// The alignment, when the call's `-outfmt` asks for `qseq`, `sseq` or
    /// `btop`.
    pub aln: Option<RmAlignment>,
}

/// An alignment in printed order (the query on its plus strand), encoded
/// against the query's residues: one byte per op.
/// - `00nnnnnn`: n+1 identical columns (the query's letters);
/// - `01cccc00`: a mismatch, subject letter `BLASTNA[cccc]`, query letter
///   the next residue;
/// - `10cccc00`: a query gap over subject letter `BLASTNA[cccc]`;
/// - `11nnnnnn`: n+1 subject-gap columns (the next query residues).
#[derive(Clone, Debug)]
///
/// Cloning is cheap: the query letters and the ops are shared.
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
    /// From the printed strings (`qa` over the query residues from `q0`):
    /// the tests' reference for [`Encoder`].
    #[cfg(test)]
    pub(crate) fn encode(query: Arc<[u8]>, q0: u32, qa: &[u8], sa: &[u8]) -> Self {
        let mut e = Encoder::new(query, q0);
        for (&q, &s) in qa.iter().zip(sa) {
            e.push(q, s);
        }
        e.finish()
    }

    /// The (query, subject) letters of every column, in printed order.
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

    /// The `qseq` and `sseq` columns, appended.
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

    /// (`qseq`, `sseq`).
    pub fn render(&self) -> (String, String) {
        let (mut q, mut s) = (Vec::new(), Vec::new());
        self.render_into(&mut q, &mut s);
        (String::from_utf8(q).unwrap(), String::from_utf8(s).unwrap())
    }

    /// The query letters without gaps (`qseq` with `-` removed).
    pub fn query_segment(&self) -> &[u8] {
        let n: usize = self.ops.iter().filter(|&&b| b >> 6 != QGAP).map(|&b| if b >> 6 == MIS { 1 } else { (b & 63) as usize + 1 }).sum();
        &self.query[self.q0 as usize..self.q0 as usize + n]
    }

    /// Alignment columns.
    pub fn len(&self) -> usize {
        self.ops.iter().map(|&b| if matches!(b >> 6, RUN | SGAP) { (b & 63) as usize + 1 } else { 1 }).sum()
    }

    pub fn is_empty(&self) -> bool {
        self.ops.is_empty()
    }

    /// The `btop` column, appended.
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

/// [`RmAlignment::encode`] one column at a time (printed order): the
/// typed hits push the columns as [`crate::output::render::columns`]
/// walks them, without the letter strings.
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
    /// the subjects with hits, in first-seen order
    pub subjects: Vec<RmSubject>,
    pub hits: Vec<RmHit>,
}

impl RmHits {
    /// The tabular rows (`-outfmt 6`) these hits print under `cols`, as
    /// `call` prints them. Only columns RMBlast's statistics and these
    /// records hold: score, perc_sub, perc_query_gap, perc_db_gap, qseqid,
    /// qstart, qend, qlen, sstrand, sseqid, sstart, send, slen, kdiv,
    /// cpg_kdiv, transi, transv, cpg_sites, qseq, sseq, btop.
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
                    // RMBlast's swap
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

/// The hits sink of one call: what the tabular writer's rows hold, built
/// per HSP from the same rendered letters and statistics.
pub(crate) struct HitsBuilder {
    pub(crate) out: RmHits,
    /// whether the alignments are kept (`qseq`, `sseq` or `btop` asked for)
    pub(crate) keep_aln: bool,
    subject_of: std::collections::HashMap<u32, u32>,
}

impl HitsBuilder {
    pub(crate) fn new(keep_aln: bool) -> Self {
        HitsBuilder { out: RmHits::default(), keep_aln, subject_of: Default::default() }
    }

    /// A query record; `residues` (kept as alignments print them) only for
    /// a record whose alignments are kept.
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

/// One row's hit (query and subject indices filled by the caller):
/// `coords` as [`crate::output::render::coords`] gives them; the columns
/// walked once ([`crate::output::render::columns`], the renderer's
/// arguments) into the statistics and, with `query` (the record's printed
/// letters, shared), the alignment. No letter strings are built.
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
            // runs of 0..=140 columns of one kind (crossing 64)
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
