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

/// A digest file: subject lines, the gapped stage's `G` lines, plus the per-batch parameter (`P`) and
/// matrix (`M`, 16x16 `matrix[q][s]`) lines when the binary writes them.
#[derive(Default)]
pub struct Digest {
    pub lines: Vec<Line>,
    pub params: Vec<Param>,
    pub matrices: Vec<(u32, Vec<i32>)>,
    pub gapped: Vec<Gapped>,
}

pub fn read(path: &str) -> io::Result<Digest> {
    let text = fs::read_to_string(path)?;
    let bad = |l: &str| io::Error::new(io::ErrorKind::InvalidData, format!("bad digest line: {l}"));
    let mut d = Digest::default();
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
