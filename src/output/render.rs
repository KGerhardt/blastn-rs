//! One HSP as the tabular columns read it (docs/plans/decode_free_output.md
//! steps 2–4): the alignment's shape from the traceback's edit script (no
//! letters), the column walk the coverage columns need, and the aligned
//! letters rendered in printed order into reused buffers, only for the
//! columns that print or compare letters.
//!
//! Every function here equals the reference [`super::tabular::Row`] it
//! replaces (unit tests below; `BLAST_RS_OUTPUT_CHECK=1` asserts it on
//! real runs).

use crate::seq::alphabet::{BLASTNA as LETTER, iupac_complement as complement};
use crate::traceback::{OP_DEL, OP_INS, OP_SUB, TbHsp};

/// The edit script's runs that make columns, in context order.
#[inline]
fn runs(h: &TbHsp) -> impl Iterator<Item = (u8, i32)> + '_ {
    h.edit.as_deref().unwrap_or(&[]).iter().copied().filter(|&(op, n)| n > 0 && matches!(op, OP_SUB | OP_DEL | OP_INS))
}

/// (length, gaps, gap openings) of the alignment: columns; query-gap and
/// subject-gap columns; runs of query-gap and of subject-gap columns,
/// counted separately even when adjacent (`Row::gapopen`).
pub fn shape(h: &TbHsp) -> (i32, i32, i32) {
    let (mut len, mut gaps, mut opens, mut prev) = (0, 0, 0, OP_SUB);
    for (op, n) in runs(h) {
        len += n;
        if op != OP_SUB {
            gaps += n;
            if op != prev {
                opens += 1;
            }
        }
        prev = op;
    }
    (len, gaps, opens)
}

/// `cigar` (`Row::cigar(false)`): M/I/D runs along the subject's forward
/// strand, which is the edit script's own order.
pub fn cigar_m(h: &TbHsp, out: &mut Vec<u8>) {
    let mut run: Option<(u8, i32)> = None;
    for (op, n) in runs(h) {
        let c = match op {
            OP_DEL => b'D',
            OP_INS => b'I',
            _ => b'M',
        };
        match run.as_mut() {
            Some((o, len)) if *o == c => *len += n,
            _ => {
                if let Some((o, len)) = run {
                    push_run(out, len, o);
                }
                run = Some((c, n));
            }
        }
    }
    if let Some((o, len)) = run {
        push_run(out, len, o);
    }
}

fn push_run(out: &mut Vec<u8>, n: i32, op: u8) {
    let _ = std::io::Write::write_fmt(out, format_args!("{n}"));
    out.push(op);
}

/// The printed coordinates of an HSP: (minus strand, qstart, qend, sstart,
/// send), 1-based; the query on its plus strand (qstart <= qend), the
/// subject's sstart > send on a minus strand. `lf`, `ql`: the searched
/// query range's start and length; `so`: the searched subject range's
/// offset (`-subject_loc`).
#[inline]
pub fn coords(h: &TbHsp, lf: usize, ql: usize, so: i32) -> (bool, i32, i32, i32, i32) {
    let minus = h.context % 2 == 1;
    let (lf, ql) = (lf as i32, ql as i32);
    let (qs, qe) = if minus { (lf + ql - h.q_end + 1, lf + ql - h.q_off) } else { (lf + h.q_off + 1, lf + h.q_end) };
    let (ss, se) = if minus { (h.s_end + so, h.s_off + 1 + so) } else { (h.s_off + 1 + so, h.s_end + so) };
    (minus, qs, qe, ss, se)
}

/// One HSP's columns in context order as `Row` held them: (query position
/// on the plus strand, subject position), `None` at a gap. Walked on demand
/// (only the coverage columns ask).
#[derive(Clone, Copy)]
pub struct Cols<'a> {
    h: &'a TbHsp,
    lf: usize,
    ql: usize,
    so: i32,
}

impl<'a> Cols<'a> {
    pub fn new(h: &'a TbHsp, lf: usize, ql: usize, so: i32) -> Self {
        Cols { h, lf, ql, so }
    }

    pub fn iter(&self) -> impl Iterator<Item = (Option<u32>, Option<u32>)> + 'a {
        let Cols { h, lf, ql, so } = *self;
        let minus = h.context % 2 == 1;
        let qpos = move |p: i32| -> u32 { if minus { (lf + ql - 1 - p as usize) as u32 } else { (lf + p as usize) as u32 } };
        let (mut qi, mut si) = (h.q_off, h.s_off);
        runs(h).flat_map(move |(op, n)| {
            let (q0, s0) = (qi, si);
            match op {
                OP_SUB => {
                    qi += n;
                    si += n;
                }
                OP_DEL => si += n,
                _ => qi += n,
            }
            (0..n).map(move |k| match op {
                OP_SUB => (Some(qpos(q0 + k)), Some((s0 + k + so) as u32)),
                OP_DEL => (None, Some((s0 + k + so) as u32)),
                _ => (Some(qpos(q0 + k)), None),
            })
        })
    }

    /// The Seq-align's query range (plus strand, inclusive).
    pub fn q_range(&self) -> (u32, u32) {
        self.iter().filter_map(|c| c.0).fold((u32::MAX, 0), |(a, b), x| (a.min(x), b.max(x)))
    }

    pub fn s_range(&self) -> (u32, u32) {
        self.iter().filter_map(|c| c.1).fold((u32::MAX, 0), |(a, b), x| (a.min(x), b.max(x)))
    }

    /// The query position in the column holding subject position `spos`,
    /// or −1 at a query gap (`Row::query_at_subject`).
    pub fn query_at_subject(&self, spos: u32) -> i64 {
        match self.iter().find(|c| c.1 == Some(spos)) {
            Some((Some(q), _)) => q as i64,
            _ => -1,
        }
    }

    pub fn col_of_subject(&self, spos: u32) -> usize {
        self.iter().position(|c| c.1 == Some(spos)).unwrap_or(0)
    }

    /// The query positions in columns `lo..=hi`.
    pub fn query_in(&self, lo: usize, hi: usize) -> impl Iterator<Item = u32> + 'a {
        self.iter().skip(lo).take(hi + 1 - lo).filter_map(|c| c.0)
    }
}

/// Query residue → printed letter (`BLASTNA[encode(c)]`).
static QLETTER: std::sync::LazyLock<[u8; 256]> =
    std::sync::LazyLock::new(|| std::array::from_fn(|c| LETTER[crate::query::encode(c as u8) as usize]));

/// A query residue as alignments print it.
#[inline]
pub fn query_letter(c: u8) -> u8 {
    QLETTER[c as usize]
}

/// A subject base hard-masked by `-db_hard_mask`, in a rendered window
/// (one past blastna's 16 codes; [`crate::db::target::Target::hard_mask_window`]).
/// It prints as `N` and is never an identity: the search scored these bases
/// as masked, so the printed alignment and its counts say so too
/// (blast_bugs.md 1.8). Only default mode writes it; `-warts-and-all`
/// prints the real bases, as stock does.
pub const MASKED: u8 = 16;

/// Subject blastna code (or [`MASKED`]) → printed letter on the plus and
/// the minus strand.
static SLETTER: std::sync::LazyLock<[[u8; 17]; 2]> = std::sync::LazyLock::new(|| {
    let at = |c: usize, minus: bool| -> u8 {
        if c == MASKED as usize {
            b'N'
        } else if minus {
            complement(LETTER[c])
        } else {
            LETTER[c]
        }
    };
    [std::array::from_fn(|c| at(c, false)), std::array::from_fn(|c| at(c, true))]
});

/// One HSP's columns in printed order, as [`Rendered::render`] writes them
/// (same arguments), handed to `f(query letter, subject letter)` one by one
/// without building the strings: a minus-strand HSP is walked from its end,
/// its subject complemented. `-` marks a gap.
pub fn columns(h: &TbHsp, res: &[u8], lf: usize, ql: usize, s: &[u8], base: i32, mut f: impl FnMut(u8, u8)) {
    let minus = h.context % 2 == 1;
    let (ql_t, sl_t) = (&*QLETTER, &SLETTER[minus as usize]);
    let q_at = |p: i32| -> u8 {
        if minus { ql_t[res[lf + ql - 1 - p as usize] as usize] } else { ql_t[res[lf + p as usize] as usize] }
    };
    let s_at = |p: i32| sl_t[s[(p - base + 1) as usize] as usize];
    if !minus {
        let (mut qi, mut si) = (h.q_off, h.s_off);
        for (op, num) in runs(h) {
            for _ in 0..num {
                match op {
                    OP_SUB => {
                        f(q_at(qi), s_at(si));
                        qi += 1;
                        si += 1;
                    }
                    OP_DEL => {
                        f(b'-', s_at(si));
                        si += 1;
                    }
                    _ => {
                        f(q_at(qi), b'-');
                        qi += 1;
                    }
                }
            }
        }
        return;
    }
    // printed column j is context column n - 1 - j: walk from the end
    let (mut qi, mut si) = (h.q_off, h.s_off);
    for (op, num) in runs(h) {
        if op != OP_DEL {
            qi += num;
        }
        if op != OP_INS {
            si += num;
        }
    }
    let rs: Vec<(u8, i32)> = runs(h).collect();
    for &(op, num) in rs.iter().rev() {
        for _ in 0..num {
            match op {
                OP_SUB => {
                    qi -= 1;
                    si -= 1;
                    f(q_at(qi), s_at(si));
                }
                OP_DEL => {
                    si -= 1;
                    f(b'-', s_at(si));
                }
                _ => {
                    qi -= 1;
                    f(q_at(qi), b'-');
                }
            }
        }
    }
}

/// One HSP's aligned letters in printed order (the query on its plus
/// strand; a minus-strand HSP reversed, its subject complemented), in
/// buffers reused from HSP to HSP.
#[derive(Default)]
pub struct Rendered {
    pub qa: Vec<u8>,
    pub sa: Vec<u8>,
    /// per column: the subject base is [`MASKED`] (empty when no column is)
    pub masked: Vec<bool>,
    pub minus: bool,
}

impl Rendered {
    /// `res`: the query record's residues; `lf`, `ql`: the searched range's
    /// start and length; `s`: the subject from position `base` (blastna, a
    /// sentinel before: position k is `s[k - base + 1]`).
    pub fn render(&mut self, h: &TbHsp, res: &[u8], lf: usize, ql: usize, s: &[u8], base: i32) {
        let minus = h.context % 2 == 1;
        let n = shape(h).0 as usize;
        let (qa, sa) = (&mut self.qa, &mut self.sa);
        qa.clear();
        sa.clear();
        qa.resize(n, 0);
        sa.resize(n, 0);
        let masked = &mut self.masked;
        masked.clear();
        let mut mark = |at: usize, c: u8| {
            if c == MASKED {
                if masked.is_empty() {
                    masked.resize(n, false);
                }
                masked[at] = true;
            }
        };
        let (ql_t, sl_t) = (&*QLETTER, &SLETTER[minus as usize]);
        // context column k prints at k (plus) or n - 1 - k (minus); a
        // minus-strand query letter, complemented twice, is the plus
        // strand's own (iupac_complement is an involution)
        let q_at = |p: i32| -> u8 {
            if minus { ql_t[res[lf + ql - 1 - p as usize] as usize] } else { ql_t[res[lf + p as usize] as usize] }
        };
        let (mut qi, mut si, mut k) = (h.q_off, h.s_off, 0usize);
        for (op, num) in runs(h) {
            for _ in 0..num {
                let at = if minus { n - 1 - k } else { k };
                match op {
                    OP_SUB => {
                        let c = s[(si - base + 1) as usize];
                        qa[at] = q_at(qi);
                        sa[at] = sl_t[c as usize];
                        mark(at, c);
                        qi += 1;
                        si += 1;
                    }
                    OP_DEL => {
                        let c = s[(si - base + 1) as usize];
                        qa[at] = b'-';
                        sa[at] = sl_t[c as usize];
                        mark(at, c);
                        si += 1;
                    }
                    _ => {
                        qa[at] = q_at(qi);
                        sa[at] = b'-';
                        qi += 1;
                    }
                }
                k += 1;
            }
        }
        self.minus = minus;
    }

    /// Whether column `k` is a hard-masked subject base.
    #[inline]
    fn is_masked(&self, k: usize) -> bool {
        !self.masked.is_empty() && self.masked[k]
    }

    /// Whether column `k` is an identity (equal letters, not a gap, not
    /// [`MASKED`]).
    #[inline]
    fn same(&self, k: usize) -> bool {
        self.qa[k] == self.sa[k] && self.qa[k] != b'-' && !self.is_masked(k)
    }

    pub fn identities(&self) -> i32 {
        (0..self.qa.len()).filter(|&k| self.same(k)).count() as i32
    }

    /// The `btop` column (a masked column is always a letter pair).
    pub fn btop(&self, out: &mut Vec<u8>) {
        let mut run = 0;
        for (k, (&q, &s)) in self.qa.iter().zip(&self.sa).enumerate() {
            if q == s && !self.is_masked(k) {
                run += 1;
            } else {
                if run > 0 {
                    let _ = std::io::Write::write_fmt(out, format_args!("{run}"));
                    run = 0;
                }
                out.push(q);
                out.push(s);
            }
        }
        if run > 0 {
            let _ = std::io::Write::write_fmt(out, format_args!("{run}"));
        }
    }

    /// `cigar_eqx` (`Row::cigar(true)`): =/X/I/D runs along the subject's
    /// forward strand (printed order reversed on a minus strand).
    pub fn cigar_eqx(&self, out: &mut Vec<u8>) {
        let n = self.qa.len();
        let mut run: Option<(u8, i32)> = None;
        for k in 0..n {
            let i = if self.minus { n - 1 - k } else { k };
            let (q, s) = (self.qa[i], self.sa[i]);
            let op = if q == b'-' {
                b'D'
            } else if s == b'-' {
                b'I'
            } else if self.same(i) {
                b'='
            } else {
                b'X'
            };
            match run.as_mut() {
                Some((o, len)) if *o == op => *len += 1,
                _ => {
                    if let Some((o, len)) = run {
                        push_run(out, len, o);
                    }
                    run = Some((op, 1));
                }
            }
        }
        if let Some((o, len)) = run {
            push_run(out, len, o);
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::output::tabular::Row;

    /// Random HSPs (both strands, every op, adjacent same-op and zero
    /// runs, empty scripts) against the reference `Row`.
    #[test]
    fn matches_row() {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = |m: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % m
        };
        let mut rd = Rendered::default();
        for _ in 0..20000 {
            let nr = next(8) as usize;
            let edit: Vec<(u8, i32)> =
                (0..nr).map(|_| ([OP_SUB, OP_DEL, OP_INS, OP_SUB][next(4) as usize], next(6) as i32)).collect();
            let nq: i32 = edit.iter().filter(|e| e.0 != OP_DEL).map(|e| e.1).sum();
            let ns: i32 = edit.iter().filter(|e| e.0 != OP_INS).map(|e| e.1).sum();
            let (lf, extra) = (next(5) as usize, next(5) as usize);
            let q_off = next(4) as i32;
            let ql = (q_off + nq) as usize + extra;
            // residues as the query reader keeps them (IUPAC uppercase, else
            // N); subject codes 0..=14 (no gap code inside an HSP)
            let res: Vec<u8> = (0..lf + ql + 3).map(|_| b"ACGTRYMKWSBDHVN"[next(15) as usize]).collect();
            let s_off = next(10) as i32;
            let base = s_off - next(3) as i32;
            let s: Vec<u8> = (0..(s_off - base + ns + 3) as usize).map(|_| next(15) as u8).collect();
            let so = next(3) as i32;
            let h = TbHsp {
                context: next(2) as i32,
                q_off,
                q_end: q_off + nq,
                s_off,
                s_end: s_off + ns,
                edit: if next(10) == 0 { None } else { Some(edit.into()) },
                score: 0,
                q_gs: 0,
                s_gs: 0,
                num_ident: 0,
                evalue: 0.0,
                bit_score: 0.0,
            };
            let row = Row::new(&h, &res, lf, ql, &s, base, so);
            rd.render(&h, &res, lf, ql, &s, base);
            assert_eq!((rd.qa.as_slice(), rd.sa.as_slice()), (row.qa.as_slice(), row.sa.as_slice()));
            assert_eq!(shape(&h), (row.length(), row.gaps(), row.gapopen()));
            assert_eq!(rd.identities(), row.identities());
            let mut b = Vec::new();
            rd.btop(&mut b);
            assert_eq!(b, row.btop().into_bytes());
            b.clear();
            rd.cigar_eqx(&mut b);
            assert_eq!(b, row.cigar(true).into_bytes());
            b.clear();
            cigar_m(&h, &mut b);
            assert_eq!(b, row.cigar(false).into_bytes());
            let c = Cols::new(&h, lf, ql, so);
            assert_eq!(c.iter().collect::<Vec<_>>(), row.cols);
            assert_eq!((c.q_range(), c.s_range()), (row.q_range(), row.s_range()));
            for sp in 0..(s_off + ns + so + 2) as u32 {
                assert_eq!(c.query_at_subject(sp), row.query_at_subject(sp));
                assert_eq!(c.col_of_subject(sp), row.col_of_subject(sp));
            }
        }
    }

    /// Hard-masked subject bases (`MASKED`, default mode under
    /// `-db_hard_mask`): printed as N, never identities, always a btop
    /// letter pair and an X in cigar_eqx, even against a query N; on both
    /// strands.
    #[test]
    fn masked_subject_bases() {
        // query ACGTN, subject A C G T T with positions 1..=4 masked
        let res = b"ACGTN".to_vec();
        let s = vec![15, 0, MASKED, MASKED, MASKED, MASKED, 15];
        for context in [0, 1] {
            let h = TbHsp {
                context,
                q_off: 0,
                q_end: 5,
                s_off: 0,
                s_end: 5,
                edit: Some(vec![(OP_SUB, 5)].into()),
                score: 0,
                q_gs: 0,
                s_gs: 0,
                num_ident: 0,
                evalue: 0.0,
                bit_score: 0.0,
            };
            let mut rd = Rendered::default();
            rd.render(&h, &res, 0, 5, &s, 0);
            assert_eq!(rd.sa.iter().filter(|&&c| c == b'N').count(), 4);
            assert_eq!(rd.identities(), if context == 0 { 1 } else { 0 });
            let mut b = Vec::new();
            rd.btop(&mut b);
            assert_eq!(b.iter().filter(|&&c| c == b'N').count(), 4 + 1, "{}", String::from_utf8_lossy(&b));
            b.clear();
            rd.cigar_eqx(&mut b);
            assert_eq!(b, if context == 0 { b"1=4X".to_vec() } else { b"5X".to_vec() });
        }
    }
}
