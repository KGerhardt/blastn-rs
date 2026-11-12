//! RMBlast's alignment statistics columns (`x_fillAlignStatsRMBlast`):
//! kdiv, cpg_kdiv, transitions, transversions, CpG sites, perc_sub and the
//! gap percentages (the subject taken as ancestral).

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
