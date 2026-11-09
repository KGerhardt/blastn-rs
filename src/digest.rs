//! Stage digests, matching the RMB_DIGEST instrumentation of rmblastn
//! (`~/rmfast-work/build/instrument_na_ungapped.py`): an order-sensitive
//! hash of each stage's output per (query batch, subject), so identity can
//! be checked without capturing records.

use std::{fs, io};

/// One fold: `h = mix(h ^ v)`, mix being the splitmix64 finalizer.
#[inline]
pub fn mix(h: u64, v: u32) -> u64 {
    let mut h = h ^ v as u64;
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58476d1ce4e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d049bb133111eb);
    h ^ (h >> 31)
}

/// A digest file line: `batch qlen oid seeds seed_hash exts ext_hash saved`.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Line {
    pub batch: u32,
    pub qlen: u32,
    pub oid: u32,
    pub seeds: u64,
    pub seed_hash: u64,
    pub exts: u64,
    pub ext_hash: u64,
    pub saved: u64,
}

/// Per-context search parameters of one batch (`P` lines).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Param {
    pub batch: u32,
    pub context: u32,
    pub cutoff_score: i32,
    pub x_dropoff: i32,
    pub query_offset: i32,
    pub query_length: i32,
}

/// The gapped stage of one subject (`G` line, instrument_gapalign.py).
/// `batch` is that of the subject line it follows.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Gapped {
    pub batch: u32,
    pub oid: u32,
    pub inits: u64,
    pub in_hash: u64,
    pub tries: u64,
    pub try_hash: u64,
    pub hsps: u64,
    pub out_hash: u64,
    pub x_dropoff: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub min_diag_separation: i32,
    pub greedy: bool,
    pub cutoff_lo: i32,
    pub cutoff_hi: i32,
    pub cutoff_hash: u64,
}

/// A subject's HSP list as written to the HSP stream (`U` line,
/// instrument_traceback.py).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Prelim {
    pub batch: u32,
    pub oid: u32,
    pub hsps: u64,
    pub hash: u64,
}

/// An HSP list after traceback (`T` line).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Traced {
    pub batch: u32,
    pub oid: u32,
    pub query_index: u32,
    pub hsps: u64,
    pub hash: u64,
    pub tries: u64,
    pub try_hash: u64,
}

/// Traceback parameters of a batch (`EP` line) and per context (`E`).
#[derive(Clone, Debug, PartialEq)]
pub struct TbParams {
    pub batch: u32,
    pub x_dropoff_final: i32,
    pub expect: f64,
    pub gbp: bool,
    pub round_down: bool,
    pub complexity: bool,
    pub mask_level: i32,
    pub per_subject_masklevel: bool,
    pub matrix_lambda: f64,
}

#[derive(Clone, Debug, PartialEq)]
pub struct TbContext {
    pub batch: u32,
    pub context: u32,
    pub q_offset: i32,
    pub q_length: i32,
    pub eff_searchsp: i64,
    pub length_adjustment: i32,
    pub valid: bool,
    pub cutoff: i32,
    pub lambda: f64,
    pub k: f64,
    pub log_k: f64,
    pub h: f64,
}

/// A digest file: subject lines, the gapped stage's `G` lines, plus the per-batch parameter (`P`) and
/// matrix (`M`, 16x16 `matrix[q][s]`) lines when the binary writes them.
#[derive(Default)]
pub struct Digest {
    pub lines: Vec<Line>,
    pub params: Vec<Param>,
    pub matrices: Vec<(u32, Vec<i32>)>,
    pub gapped: Vec<Gapped>,
    pub prelim: Vec<Prelim>,
    pub traced: Vec<Traced>,
    pub tb_params: Vec<TbParams>,
    pub tb_contexts: Vec<TbContext>,
}

pub fn read(path: &str) -> io::Result<Digest> {
    let text = fs::read_to_string(path)?;
    let bad = |l: &str| io::Error::new(io::ErrorKind::InvalidData, format!("bad digest line: {l}"));
    let mut d = Digest::default();
    let mut tb_batches = 0u32;
    for l in text.lines() {
        let f: Vec<&str> = l.split('\t').collect();
        let int = |i: usize| f.get(i).and_then(|x| x.parse::<i64>().ok()).ok_or_else(|| bad(l));
        match f[0] {
            "P" => d.params.push(Param {
                batch: int(1)? as u32,
                context: int(2)? as u32,
                cutoff_score: int(3)? as i32,
                x_dropoff: int(4)? as i32,
                query_offset: int(5)? as i32,
                query_length: int(6)? as i32,
            }),
            "G" => {
                let x = |i: usize| f.get(i).and_then(|v| u64::from_str_radix(v, 16).ok()).ok_or_else(|| bad(l));
                let batch = d.lines.last().ok_or_else(|| bad(l))?.batch;
                d.gapped.push(Gapped {
                    batch,
                    oid: int(1)? as u32,
                    inits: int(2)? as u64,
                    in_hash: x(3)?,
                    tries: int(4)? as u64,
                    try_hash: x(5)?,
                    hsps: int(6)? as u64,
                    out_hash: x(7)?,
                    x_dropoff: int(8)? as i32,
                    gap_open: int(9)? as i32,
                    gap_extend: int(10)? as i32,
                    min_diag_separation: int(11)? as i32,
                    greedy: int(12)? != 0,
                    cutoff_lo: int(13)? as i32,
                    cutoff_hi: int(14)? as i32,
                    cutoff_hash: x(15)?,
                });
            }
            "U" | "T" | "EP" | "E" => {
                let x = |i: usize| f.get(i).and_then(|v| u64::from_str_radix(v, 16).ok()).ok_or_else(|| bad(l));
                let fl = |i: usize| f.get(i).and_then(|v| v.parse::<f64>().ok()).ok_or_else(|| bad(l));
                // U lines follow their batch's subject lines; traceback
                // lines (EP, E, T) follow the batch's EP line, one per
                // batch, written even when the batch had no hits
                let batch = if f[0] == "U" {
                    d.lines.last().ok_or_else(|| bad(l))?.batch
                } else {
                    if f[0] == "EP" {
                        tb_batches += 1;
                    }
                    tb_batches.checked_sub(1).ok_or_else(|| bad(l))?
                };
                match f[0] {
                    "U" => d.prelim.push(Prelim { batch, oid: int(1)? as u32, hsps: int(2)? as u64, hash: x(3)? }),
                    "T" => d.traced.push(Traced { batch, oid: int(1)? as u32, query_index: int(2)? as u32,
                                                  hsps: int(3)? as u64, hash: x(4)?, tries: int(5)? as u64,
                                                  try_hash: x(6)? }),
                    "EP" => d.tb_params.push(TbParams { batch, x_dropoff_final: int(1)? as i32, expect: fl(2)?,
                                                        gbp: int(3)? != 0, round_down: int(4)? != 0,
                                                        complexity: int(5)? != 0, mask_level: int(6)? as i32,
                                                        per_subject_masklevel: int(7)? != 0, matrix_lambda: fl(8)? }),
                    _ => d.tb_contexts.push(TbContext { batch, context: int(1)? as u32, q_offset: int(2)? as i32,
                                                        q_length: int(3)? as i32, eff_searchsp: int(4)?,
                                                        length_adjustment: int(5)? as i32, valid: int(6)? != 0,
                                                        cutoff: int(7)? as i32, lambda: fl(8)?, k: fl(9)?,
                                                        log_k: fl(10)?, h: fl(11)? }),
                }
            }
            // the front end's option dump and verdict (instrument_options.py),
            // the database totals (instrument_dbtotals.py), subjects and chunks
            // (instrument_subjects.py, instrument_chunks.py)
            "O" | "V" | "D" | "S" | "K" => {}
            "M" => {
                let m = (0..256).map(|k| int(k + 2).map(|v| v as i32)).collect::<Result<Vec<_>, _>>()?;
                d.matrices.push((int(1)? as u32, m));
            }
            _ => {
                if f.len() != 8 {
                    return Err(bad(l));
                }
                let x = |i: usize| u64::from_str_radix(f[i], 16).map_err(|_| bad(l));
                d.lines.push(Line {
                    batch: int(0)? as u32,
                    qlen: int(1)? as u32,
                    oid: int(2)? as u32,
                    seeds: int(3)? as u64,
                    seed_hash: x(4)?,
                    exts: int(5)? as u64,
                    ext_hash: x(6)?,
                    saved: int(7)? as u64,
                });
            }
        }
    }
    Ok(d)
}

#[cfg(test)]
mod tests {
    /// Matches s_DgMix in the instrumented na_ungapped.c (value from the C code).
    #[test]
    fn mix_matches_c() {
        let v: [i32; 8] = [0, 36502, 20, 1, 35807, 4, -1, 7];
        let h = v.iter().fold(0, |h, &x| super::mix(h, x as u32));
        assert_eq!(h, 0x72986b8890bc739a);
    }
}
