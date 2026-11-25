//! RMBlast's alignment statistics columns (`x_fillAlignStatsRMBlast`):
//! kdiv, cpg_kdiv, transitions, transversions, CpG sites, perc_sub and the
//! gap percentages (the subject taken as ancestral).

/// RMBlast's alignment statistics (`x_fillAlignStatsRMBlast`), the subject
/// taken as ancestral: (kdiv, cpg_kdiv, transi, transv, cpg_sites,
/// perc_sub, perc_query_gap, perc_db_gap).
pub fn rmblast_stats(qseq: &[u8], sseq: &[u8]) -> (f64, f64, i32, i32, i32, f32, f32, f32) {
    let mut st = RmStats::default();
    for (&q, &s) in qseq.iter().zip(sseq) {
        st.push(q, s);
    }
    st.finish()
}

/// Pair classes: 1 identity, 2 transition, 3 transversion, 4 IUB match.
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

/// [`rmblast_stats`] one column at a time: `push` the printed (query,
/// subject) letters in printed order, then `finish`. The same operations in
/// the same order as the loop over two letter strings, so the floating-point
/// accumulators (cpg_kdiv's +1.0, -1.0, -0.9 terms) and the two-decimal
/// values cannot drift: callers that never build the strings (the typed hits)
/// get the same columns.
pub struct RmStats {
    transi: i32,
    transv: i32,
    cpg_sites: i32,
    mismatch: i32,
    qgap: i32,
    dgap: i32,
    cpg_transi: f64,
    unambig: i32,
    prev_anc: u8,
    prev_type: i32,
    qlen: i32,
    dlen: i32,
}

impl Default for RmStats {
    fn default() -> Self {
        RmStats { transi: 0, transv: 0, cpg_sites: 0, mismatch: 0, qgap: 0, dgap: 0, cpg_transi: 0.0, unambig: 0,
                  prev_anc: b' ', prev_type: 0, qlen: 0, dlen: 0 }
    }
}

impl RmStats {
    /// One column: the query letter (derived) and the subject letter
    /// (ancestral), `-` for a gap.
    #[inline]
    pub fn push(&mut self, q: u8, s: u8) {
        let acgt = |c: u8| matches!(c, b'A' | b'C' | b'G' | b'T');
        let (anc, der) = (s, q);
        let t = pair_type(anc, der);
        if self.prev_anc == b'C' && anc == b'G' {
            self.cpg_sites += 1;
            if self.prev_type == 2 && t == 2 {
                self.cpg_transi -= 1.0;
            } else if self.prev_type == 2 || t == 2 {
                self.cpg_transi -= 0.9;
            }
        }
        if q != b'-' {
            self.qlen += 1;
        }
        if s != b'-' {
            self.dlen += 1;
        }
        if der == b'-' || anc == b'-' {
            if q == b'-' { self.qgap += 1 } else { self.dgap += 1 }
        } else if anc == der {
            if acgt(der) && acgt(anc) {
                self.unambig += 1;
            }
        } else {
            if t != 4 {
                self.mismatch += 1;
            }
            if acgt(der) && acgt(anc) {
                self.unambig += 1;
                if matches!((der, anc), (b'C', b'T') | (b'T', b'C') | (b'A', b'G') | (b'G', b'A')) {
                    self.transi += 1;
                    self.cpg_transi += 1.0;
                } else {
                    self.transv += 1;
                }
            }
        }
        if anc != b'-' {
            self.prev_type = t;
            self.prev_anc = anc;
        }
    }

    /// (kdiv, cpg_kdiv, transi, transv, cpg_sites, perc_sub, perc_query_gap,
    /// perc_db_gap), as [`rmblast_stats`].
    pub fn finish(&self) -> (f64, f64, i32, i32, i32, f32, f32, f32) {
        let (transi, transv, unambig) = (self.transi, self.transv, self.unambig);
        let (mut kimura, mut cpg_kimura) = (100.00f64, 100.00f64);
        if unambig >= 1 {
            let p = transi as f64 / unambig as f64;
            let cpg_p = self.cpg_transi / unambig as f64;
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
        let perc_sub = (self.mismatch as f32 / self.qlen as f32) * 100.0;
        let perc_query_gap = (self.qgap as f32 / self.qlen as f32) * 100.0;
        let perc_db_gap = (self.dgap as f32 / self.dlen as f32) * 100.0;
        (kimura, cpg_kimura, transi, transv, self.cpg_sites, perc_sub, perc_query_gap, perc_db_gap)
    }
}
