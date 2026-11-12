//! rmblastn's results ordering and RepeatMasker's tabular output (the
//! stock `-outfmt "6 score perc_sub perc_query_gap perc_db_gap qseqid
//! qstart qend qlen sstrand sseqid sstart send slen kdiv cpg_kdiv transi
//! transv cpg_sites qseq sseq"`).
//!
//! Ordering (blast_hits.c): per query, subjects by best e-value (values
//! under 1e-180 equal), then top HSP score descending, then OID
//! descending (`s_EvalueCompareHSPLists`; qsort is glibc 2.35's stable
//! merge sort); within a subject, traceback's order. With RepeatMasker's
//! `-num_alignments 9999999` no hit list is ever pruned.
//!
//! Fields (objtools/align_format/tabular.cpp, with RMBlast's
//! `x_fillAlignStatsRMBlast`): coordinates are 1-based with the query on
//! its plus strand; a minus-strand hit shows the subject reversed
//! (sstart > send) and both aligned strings reverse-complemented. IDs are
//! the first space-separated token of the title (queries: FASTA deflines;
//! subjects: the database's titles, `gnl|BL_ORD_ID` databases). Decimal
//! fields print as C++ `std::fixed << setprecision(2)` (sticky across the
//! row), which Rust's `{:.2}` matches, ties included.

use crate::traceback::{OP_DEL, OP_INS, OP_SUB, TbHsp};

/// blastna code to IUPAC letter
const LETTER: &[u8; 16] = b"ACGTRYMKWSBDHVN-";

fn complement(c: u8) -> u8 {
    match c {
        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C',
        b'R' => b'Y', b'Y' => b'R', b'M' => b'K', b'K' => b'M',
        b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
        other => other, // W, S, N, '-'
    }
}

/// One (query, subject) list after traceback.
pub struct HitList {
    pub oid: u32,
    pub hsps: Vec<TbHsp>,
}

/// `s_EvalueComp`
fn evalue_cmp(a: f64, b: f64) -> std::cmp::Ordering {
    use std::cmp::Ordering::*;
    const EPS: f64 = 1.0e-180;
    if a < EPS && b < EPS {
        return Equal;
    }
    if a < b { Less } else if a > b { Greater } else { Equal }
}

/// A query's hit lists in output order (`Blast_HSPResultsSortByEvalue`,
/// then `s_BlastHitListPurge` of empty lists). `lists` come in the order
/// BLAST inserts them (subject OID order).
pub fn order_hit_lists(mut lists: Vec<HitList>) -> Vec<HitList> {
    lists.retain(|l| !l.hsps.is_empty());
    let best = |l: &HitList| l.hsps.iter().map(|h| h.evalue).fold(f64::INFINITY, f64::min);
    lists.sort_by(|a, b| {
        evalue_cmp(best(a), best(b))
            .then(b.hsps[0].score.cmp(&a.hsps[0].score))
            .then(b.oid.cmp(&a.oid))
    });
    lists
}

/// RMBlast's alignment statistics (`x_fillAlignStatsRMBlast`), the subject
/// taken as ancestral: (kdiv, cpg_kdiv, transi, transv, cpg_sites,
/// perc_sub, perc_query_gap, perc_db_gap).
pub fn rmblast_stats(qseq: &[u8], sseq: &[u8]) -> (f64, f64, i32, i32, i32, f32, f32, f32) {
    // pair classes: 1 identity, 2 transition, 3 transversion, 4 IUB match
    fn pair_type(anc: u8, der: u8) -> i32 {
        let acgt = |c: u8| matches!(c, b'A' | b'C' | b'G' | b'T');
        if acgt(anc) && acgt(der) {
            return if anc == der {
                1
            } else if matches!((anc, der), (b'C', b'T') | (b'T', b'C') | (b'A', b'G') | (b'G', b'A')) {
                2
            } else {
                3
            };
        }
        // IUB codes covering a base (the table's pairs, both orders)
        let iub = |base: u8, code: u8| match base {
            b'A' => b"DHVRWMN".contains(&code),
            b'C' => b"BHVYMSN".contains(&code),
            b'G' => b"BDVRKSN".contains(&code),
            b'T' => b"BDHYKWN".contains(&code),
            _ => false,
        };
        if iub(anc, der) || iub(der, anc) { 4 } else { 0 }
    }
    let (anc_seq, der_seq) = (sseq, qseq);
    let (mut transi, mut transv, mut cpg_sites) = (0i32, 0i32, 0i32);
    let (mut matched, mut mismatch, mut qgap, mut dgap) = (0i32, 0i32, 0i32, 0i32);
    let mut cpg_transi = 0.0f64;
    let mut unambig = 0i32;
    let mut prev_anc = b' ';
    let mut prev_type = 0;
    let (mut qlen, mut dlen) = (0i32, 0i32);
    let n = qseq.len().min(sseq.len());
    let acgt = |c: u8| matches!(c, b'A' | b'C' | b'G' | b'T');
    for i in 0..n {
        let (anc, der) = (anc_seq[i], der_seq[i]);
        let t = pair_type(anc, der);
        if prev_anc == b'C' && anc == b'G' {
            cpg_sites += 1;
            if prev_type == 2 && t == 2 {
                cpg_transi -= 1.0;
            } else if prev_type == 2 || t == 2 {
                cpg_transi -= 0.9;
            }
        }
        if qseq[i] != b'-' {
            qlen += 1;
        }
        if sseq[i] != b'-' {
            dlen += 1;
        }
        if der == b'-' || anc == b'-' {
            if qseq[i] == b'-' { qgap += 1 } else { dgap += 1 }
        } else if anc == der {
            matched += 1;
            if acgt(der) && acgt(anc) {
                unambig += 1;
            }
        } else {
            if t != 4 {
                mismatch += 1;
            }
            if acgt(der) && acgt(anc) {
                unambig += 1;
                if matches!((der, anc), (b'C', b'T') | (b'T', b'C') | (b'A', b'G') | (b'G', b'A')) {
                    transi += 1;
                    cpg_transi += 1.0;
                } else {
                    transv += 1;
                }
            }
        }
        if anc != b'-' {
            prev_type = t;
            prev_anc = anc;
        }
    }
    let _ = matched;
    let (mut kimura, mut cpg_kimura) = (100.00f64, 100.00f64);
    if unambig >= 1 {
        let p = transi as f64 / unambig as f64;
        let cpg_p = cpg_transi / unambig as f64;
        let q = transv as f64 / unambig as f64;
        let lo = (1.0 - 2.0 * p - q) * (1.0 - 2.0 * q).powf(0.5);
        if lo > 0.0 {
            kimura = (-0.5 * lo.ln()).abs() * 100.0;
        }
        let lo = (1.0 - 2.0 * cpg_p - q) * (1.0 - 2.0 * q).powf(0.5);
        if lo > 0.0 {
            cpg_kimura = (-0.5 * lo.ln()).abs() * 100.0;
        }
    }
    let perc_sub = (mismatch as f32 / qlen as f32) * 100.0;
    let perc_query_gap = (qgap as f32 / qlen as f32) * 100.0;
    let perc_db_gap = (dgap as f32 / dlen as f32) * 100.0;
    (kimura, cpg_kimura, transi, transv, cpg_sites, perc_sub, perc_query_gap, perc_db_gap)
}

/// The first space-separated token of a title (BLAST's `NStr::Split` on
/// " ").
pub fn first_token(title: &[u8]) -> &[u8] {
    title.split(|&c| c == b' ').next().unwrap_or(&[])
}

/// One output row. `q_ctx` is the HSP's query strand (blastna; `minus`:
/// the reverse complement, where its coordinates are), or a window of it
/// starting at strand position `q_base`; `q_len` the query's length; `s`
/// the subject (blastna, as `NuclDb::blastna` gives it: sentinel at 0).
#[allow(clippy::too_many_arguments)]
pub fn format_row(out: &mut Vec<u8>, h: &TbHsp, qid: &[u8], q_ctx: &[u8], q_base: usize, q_len: i32, minus: bool,
                  sid: &[u8], s: &[u8]) {
    let s_len = s.len() as i32 - 2;
    // aligned strings in the HSP's own (context) orientation
    let (mut qa, mut sa) = (Vec::new(), Vec::new());
    let (mut qi, mut si) = (h.q_off, h.s_off);
    for &(op, num) in h.edit.as_deref().unwrap_or(&[]) {
        for _ in 0..num {
            match op {
                OP_SUB => {
                    qa.push(LETTER[q_ctx[qi as usize - q_base] as usize]);
                    sa.push(LETTER[s[(si + 1) as usize] as usize]);
                    qi += 1;
                    si += 1;
                }
                OP_DEL => {
                    qa.push(b'-');
                    sa.push(LETTER[s[(si + 1) as usize] as usize]);
                    si += 1;
                }
                OP_INS => {
                    qa.push(LETTER[q_ctx[qi as usize - q_base] as usize]);
                    sa.push(b'-');
                    qi += 1;
                }
                _ => {}
            }
        }
    }
    let (q_start, q_end, s_start, s_end, strand) = if minus {
        qa = qa.iter().rev().map(|&c| complement(c)).collect();
        sa = sa.iter().rev().map(|&c| complement(c)).collect();
        (q_len - h.q_end + 1, q_len - h.q_off, h.s_end, h.s_off + 1, "minus")
    } else {
        (h.q_off + 1, h.q_end, h.s_off + 1, h.s_end, "plus")
    };
    let (kdiv, cpg_kdiv, transi, transv, cpg_sites, perc_sub, perc_qgap, perc_dgap) = rmblast_stats(&qa, &sa);
    use std::io::Write;
    let _ = write!(out, "{}\t{:.2}\t{:.2}\t{:.2}\t", h.score, perc_sub as f64, perc_qgap as f64, perc_dgap as f64);
    out.extend_from_slice(qid);
    let _ = write!(out, "\t{q_start}\t{q_end}\t{q_len}\t{strand}\t");
    out.extend_from_slice(sid);
    // RMBlast 2.17.1 calls x_fillAlignStatsRMBlast(..., m_CpGSites, m_TransI,
    // m_TransV, ...) against the parameter order (transi, transv,
    // cpg_sites), so its "transi" column holds transversions, "transv" the
    // CpG sites and "cpg_sites" the transitions. Reproduced as is.
    let _ = write!(out, "\t{s_start}\t{s_end}\t{s_len}\t{kdiv:.2}\t{cpg_kdiv:.2}\t{transv}\t{cpg_sites}\t{transi}\t");
    out.extend_from_slice(&qa);
    out.push(b'\t');
    out.extend_from_slice(&sa);
    out.push(b'\n');
}

/// C's `%.Ne`: Rust's mantissa (same half-to-even rounding of the exact
/// binary value), with C's signed, at-least-two-digit exponent.
fn c_exp(x: f64, digits: usize) -> String {
    let s = format!("{x:.digits$e}");
    let (m, e) = s.split_once('e').unwrap();
    let e: i32 = e.parse().unwrap();
    format!("{m}e{}{:02}", if e < 0 { '-' } else { '+' }, e.abs())
}

/// A tabular e-value (`CBlastTabularInfo::SetScores`; docs/spec/traceback_output.md §3.4).
pub fn tabular_evalue(e: f64) -> String {
    if e < 1.0e-180 {
        "0.0".into()
    } else if e < 0.0009 {
        c_exp(e, 2)
    } else if e < 0.1 {
        format!("{e:4.3}")
    } else if e < 1.0 {
        format!("{e:3.2}")
    } else if e < 10.0 {
        format!("{e:2.1}")
    } else {
        format!("{e:2.0}")
    }
}

/// A tabular bit score (docs/spec/traceback_output.md §3.4).
pub fn tabular_bit_score(b: f64) -> String {
    if b > 99999.0 {
        c_exp(b, 3)
    } else if b > 99.9 {
        format!("{:3}", b as i64)
    } else {
        format!("{b:4.1}")
    }
}
