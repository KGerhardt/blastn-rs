//! RMBlast's nucleotide scoring matrix, as `BlastScoreBlkNucleotideMatrixRead`
//! (`blast_stat.c`, RMBlast 2.17) builds it from a RepeatMasker `.matrix`
//! file:
//! 1. every entry of the 16x16 blastna matrix starts at `BLAST_SCORE_MIN`
//!    (-32768);
//! 2. the header line lists the column letters; data line i is the row of
//!    the header's i-th letter (the line's own leading letter is skipped);
//!    letters map through `IUPACNA_TO_BLASTNA`, where anything that isn't
//!    IUPAC (such as `X`, `-`) maps to 15;
//! 3. row and column 15 (the gap code, also the query's sentinel between
//!    contexts) are then set to `INT4_MIN / 2`;
//! 4. a `# FREQS` comment gives four base frequencies (required).

use std::{fs, io, path::Path};

pub const SCORE_MIN: i32 = i16::MIN as i32;
pub const SENTINEL_SCORE: i32 = i32::MIN / 2;

/// `IUPACNA_TO_BLASTNA` (`blast_encoding.c`)
pub fn iupac_to_blastna(c: u8) -> usize {
    match c.to_ascii_uppercase() {
        b'A' => 0, b'C' => 1, b'G' => 2, b'T' => 3, b'R' => 4, b'Y' => 5, b'M' => 6, b'K' => 7,
        b'W' => 8, b'S' => 9, b'B' => 10, b'D' => 11, b'H' => 12, b'V' => 13, b'N' => 14,
        _ => 15,
    }
}

pub struct NuclMatrix {
    /// `m[query code][subject code]`
    pub m: [[i32; 16]; 16],
    /// base frequencies from `# FREQS`, by blastna code
    pub freqs: [f64; 16],
}

fn bad(msg: impl Into<String>) -> io::Error {
    io::Error::new(io::ErrorKind::InvalidData, msg.into())
}

impl NuclMatrix {
    pub fn read(path: impl AsRef<Path>) -> io::Result<Self> {
        Self::parse(&fs::read_to_string(path)?)
    }

    pub fn parse(text: &str) -> io::Result<Self> {
        let mut m = [[SCORE_MIN; 16]; 16];
        let mut freqs = [0f64; 16];
        let mut num_freqs = 0;
        let mut alphabet: Vec<u8> = Vec::new();
        let mut row = 0;
        for line in text.lines() {
            let l = line.trim_start();
            if l.is_empty() {
                continue;
            }
            if let Some(c) = l.strip_prefix('#') {
                if let Some(i) = c.find("FREQS") {
                    let toks: Vec<&str> = c[i + 5..].split_whitespace().collect();
                    if toks.is_empty() || toks.len() % 2 != 0 {
                        return Err(bad("bad FREQS line"));
                    }
                    num_freqs = 0;
                    for pair in toks.chunks(2) {
                        let f: f64 = pair[1].parse().map_err(|_| bad("bad frequency"))?;
                        freqs[iupac_to_blastna(pair[0].as_bytes()[0])] = f;
                        num_freqs += 1;
                    }
                }
                continue;
            }
            let first = l.as_bytes()[0];
            if first.is_ascii_alphabetic() && alphabet.is_empty() {
                alphabet = l.split_whitespace().map(|t| t.as_bytes()[0].to_ascii_uppercase()).collect();
                continue;
            }
            let data = if first.is_ascii_alphabetic() { l[1..].trim_start() } else { l };
            if data.starts_with(|c: char| c.is_ascii_digit() || c == '-') {
                let r = iupac_to_blastna(*alphabet.get(row).ok_or_else(|| bad("more rows than columns"))?);
                let vals: Vec<&str> = data.split_whitespace().collect();
                if vals.len() != alphabet.len() {
                    return Err(bad(format!("row {row}: {} values for {} columns", vals.len(), alphabet.len())));
                }
                for (j, v) in vals.iter().enumerate() {
                    m[r][iupac_to_blastna(alphabet[j])] = v.parse().map_err(|_| bad(format!("bad value {v}")))?;
                }
                row += 1;
            }
        }
        if num_freqs != 4 || row != alphabet.len() {
            return Err(bad("expected 4 base frequencies and a square matrix"));
        }
        for i in 0..16 {
            m[15][i] = SENTINEL_SCORE;
            m[i][15] = SENTINEL_SCORE;
        }
        Ok(NuclMatrix { m, freqs })
    }
}
