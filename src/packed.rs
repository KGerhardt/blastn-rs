//! A sequence held as 2-bit bases plus its ambiguity runs: exact (every
//! blastna code is kept) at about a quarter byte per base, since genomes
//! are almost all A/C/G/T with ambiguity in few runs (assembly gaps,
//! RepeatMasker's N/X masking). Windows are decoded to blastna bytes, on
//! either strand, for the kernels.

use crate::query::{BLASTNA_COMPLEMENT, encode};
use std::io::{self, BufRead};

/// A packed byte's four bases, first base first.
const UNPACK: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = [(i >> 6) as u8 & 3, (i >> 4) as u8 & 3, (i >> 2) as u8 & 3, i as u8 & 3];
        i += 1;
    }
    t
};

/// A run of one ambiguity code (blastna 4..=15).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Run {
    start: u64,
    len: u32,
    code: u8,
}

/// A sequence: 2-bit A/C/G/T (0..=3, 4 per byte, base i in bits
/// `6 - 2 * (i % 4)` of byte `i / 4`: the first base in the high bits, as
/// in a BLAST database's `.nsq`), ambiguous positions overridden by runs.
/// At an ambiguous position the 2-bit value is a placeholder (0 here; in a
/// BLAST database, makeblastdb's substitute base, which BLAST seeds on).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct PackedSeq {
    len: usize,
    bits: Vec<u8>,
    runs: Vec<Run>,
}

impl PackedSeq {
    /// From blastna codes.
    pub fn from_blastna(codes: &[u8]) -> Self {
        let mut s = PackedSeq::default();
        s.extend_blastna(codes);
        s
    }

    /// Append blastna codes.
    pub fn extend_blastna(&mut self, codes: &[u8]) {
        for &c in codes {
            let i = self.len;
            if i % 4 == 0 {
                self.bits.push(0);
            }
            if c < 4 {
                *self.bits.last_mut().unwrap() |= c << (6 - 2 * (i % 4));
            } else {
                match self.runs.last_mut() {
                    Some(r) if r.code == c && r.start + r.len as u64 == i as u64 && r.len < u32::MAX => r.len += 1,
                    _ => self.runs.push(Run { start: i as u64, len: 1, code: c }),
                }
            }
            self.len += 1;
        }
    }

    pub fn len(&self) -> usize {
        self.len
    }

    pub fn is_empty(&self) -> bool {
        self.len == 0
    }

    /// Heap bytes held.
    pub fn heap_bytes(&self) -> usize {
        self.bits.capacity() + self.runs.capacity() * std::mem::size_of::<Run>()
    }

    /// How many of each blastna code the sequence holds.
    pub fn counts(&self) -> [u64; 16] {
        let mut n = [0u64; 16];
        // whole bytes 8 at a time by popcount (hi and lo bit of each base),
        // then the tail
        let full = self.len / 4;
        let (words, rest) = self.bits[..full].split_at(full / 8 * 8);
        for c in words.chunks_exact(8) {
            let x = u64::from_le_bytes(c.try_into().unwrap());
            let (hi, lo) = ((x >> 1) & 0x5555_5555_5555_5555, x & 0x5555_5555_5555_5555);
            n[3] += (hi & lo).count_ones() as u64;
            n[2] += (hi & !lo & 0x5555_5555_5555_5555).count_ones() as u64;
            n[1] += (!hi & lo & 0x5555_5555_5555_5555).count_ones() as u64;
            n[0] += 32 - (hi | lo).count_ones() as u64;
        }
        for &b in rest {
            for k in 0..4 {
                n[((b >> (2 * k)) & 3) as usize] += 1;
            }
        }
        for i in full * 4..self.len {
            n[self.base2(i) as usize] += 1;
        }
        // ambiguous positions were counted as their placeholder (A)
        for r in &self.runs {
            n[0] -= r.len as u64;
            n[r.code as usize] += r.len as u64;
        }
        n
    }

    #[inline]
    fn base2(&self, i: usize) -> u8 {
        (self.bits[i / 4] >> (6 - 2 * (i % 4))) & 3
    }

    /// Plus-strand blastna codes of positions `range`, appended to `out`.
    pub fn decode(&self, range: std::ops::Range<usize>, out: &mut Vec<u8>) {
        let (a, b) = (range.start, range.end.min(self.len));
        if a >= b {
            return;
        }
        let at = out.len();
        // byte by byte through a table (4 bases each), partial ends base by base
        let (fa, fb) = (a.div_ceil(4), b / 4);
        if fa >= fb {
            out.extend((a..b).map(|i| self.base2(i)));
        } else {
            out.extend((a..fa * 4).map(|i| self.base2(i)));
            for &byte in &self.bits[fa..fb] {
                out.extend_from_slice(&UNPACK[byte as usize]);
            }
            out.extend((fb * 4..b).map(|i| self.base2(i)));
        }
        // runs overlapping [a, b)
        let first = self.runs.partition_point(|r| r.start + r.len as u64 <= a as u64);
        for r in &self.runs[first..] {
            if r.start >= b as u64 {
                break;
            }
            let (s, e) = ((r.start as usize).max(a), ((r.start + r.len as u64) as usize).min(b));
            out[at + s - a..at + e - a].fill(r.code);
        }
    }

    /// Minus-strand blastna codes of minus-strand positions `range` (minus
    /// position k is the complement of plus position len - 1 - k), appended
    /// to `out`.
    pub fn decode_minus(&self, range: std::ops::Range<usize>, out: &mut Vec<u8>) {
        let (a, b) = (range.start, range.end.min(self.len));
        if a >= b {
            return;
        }
        let at = out.len();
        self.decode(self.len - b..self.len - a, out);
        out[at..].reverse();
        for c in &mut out[at..] {
            *c = BLASTNA_COMPLEMENT[*c as usize];
        }
    }

    /// The plus-strand blastna code at position `i` (< len).
    #[inline]
    pub fn code(&self, i: usize) -> u8 {
        let b = self.base2(i);
        if self.runs.is_empty() {
            return b;
        }
        let k = self.runs.partition_point(|r| r.start + r.len as u64 <= i as u64);
        match self.runs.get(k) {
            Some(r) if r.start <= i as u64 => r.code,
            _ => b,
        }
    }

    /// The 2-bit code at plus position `i` (< len), ambiguity ignored.
    #[inline]
    pub fn base2_at(&self, i: usize) -> u8 {
        self.base2(i)
    }

    /// The largest stretch [lo, hi) around plus position `i` that holds no
    /// ambiguity run (within 0..len).
    pub fn clean_around(&self, i: usize) -> (usize, usize) {
        let k = self.runs.partition_point(|r| r.start + r.len as u64 <= i as u64);
        let lo = if k == 0 { 0 } else { (self.runs[k - 1].start + self.runs[k - 1].len as u64) as usize };
        let hi = match self.runs.get(k) {
            Some(r) if r.start <= i as u64 => i, // i itself is ambiguous: empty
            Some(r) => r.start as usize,
            None => self.len,
        };
        (lo.min(i), hi)
    }

    /// The whole plus strand as blastna.
    pub fn to_blastna(&self) -> Vec<u8> {
        let mut v = Vec::with_capacity(self.len);
        self.decode(0..self.len, &mut v);
        v
    }
}

/// Reads FASTA records one at a time, packing each sequence as it reads
/// (letters encoded as `query::encode` does). Yields (title, sequence),
/// the title being the defline without its '>'.
pub struct FastaReader<R> {
    input: R,
    line: Vec<u8>,
    next_title: Option<Vec<u8>>,
    codes: Vec<u8>,
}

impl<R: BufRead> FastaReader<R> {
    pub fn new(input: R) -> Self {
        FastaReader { input, line: Vec::new(), next_title: None, codes: Vec::new() }
    }

    fn read_line(&mut self) -> io::Result<bool> {
        self.line.clear();
        let n = self.input.read_until(b'\n', &mut self.line)?;
        while matches!(self.line.last(), Some(b'\n' | b'\r')) {
            self.line.pop();
        }
        Ok(n > 0)
    }
}

impl<R: BufRead> Iterator for FastaReader<R> {
    type Item = io::Result<(Vec<u8>, PackedSeq)>;

    fn next(&mut self) -> Option<Self::Item> {
        // find the record's title
        let title = match self.next_title.take() {
            Some(t) => t,
            None => loop {
                match self.read_line() {
                    Err(e) => return Some(Err(e)),
                    Ok(false) => return None,
                    Ok(true) if self.line.first() == Some(&b'>') => break self.line[1..].to_vec(),
                    Ok(true) => continue,
                }
            },
        };
        let mut seq = PackedSeq::default();
        loop {
            match self.read_line() {
                Err(e) => return Some(Err(e)),
                Ok(false) => break,
                Ok(true) if self.line.first() == Some(&b'>') => {
                    self.next_title = Some(self.line[1..].to_vec());
                    break;
                }
                Ok(true) => {
                    self.codes.clear();
                    self.codes.extend(self.line.iter().filter(|b| !b.is_ascii_whitespace()).map(|&b| encode(b)));
                    seq.extend_blastna(&self.codes);
                }
            }
        }
        Some(Ok((title, seq)))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn round_trip_and_windows() {
        let ascii = b"ACGTNNNNACGRYTTTXXacgtnMKAC";
        let codes: Vec<u8> = ascii.iter().map(|&c| encode(c)).collect();
        let p = PackedSeq::from_blastna(&codes);
        assert_eq!(p.to_blastna(), codes);
        let mut n = [0u64; 16];
        for &c in &codes {
            n[c as usize] += 1;
        }
        assert_eq!(p.counts(), n);
        for a in 0..codes.len() {
            for b in a..=codes.len() {
                let mut w = Vec::new();
                p.decode(a..b, &mut w);
                assert_eq!(w, codes[a..b]);
                let rc: Vec<u8> = codes.iter().rev().map(|&c| BLASTNA_COMPLEMENT[c as usize]).collect();
                let mut m = Vec::new();
                p.decode_minus(a..b, &mut m);
                assert_eq!(m, rc[a..b]);
            }
        }
    }

    #[test]
    fn long_random() {
        // a few thousand bases with scattered ambiguity runs: counts (popcount
        // path) and windows (table path) against the plain codes
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut codes = Vec::new();
        for _ in 0..5003 {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            codes.push(if x % 50 == 0 { 4 + (x >> 8) as u8 % 12 } else { (x >> 20) as u8 & 3 });
        }
        let p = PackedSeq::from_blastna(&codes);
        let mut n = [0u64; 16];
        for &c in &codes {
            n[c as usize] += 1;
        }
        assert_eq!(p.counts(), n);
        for (a, b) in [(0, 5003), (1, 4999), (3, 9), (4, 8), (7, 4001), (2500, 2503)] {
            let mut w = Vec::new();
            p.decode(a..b, &mut w);
            assert_eq!(w, codes[a..b]);
        }
    }

    #[test]
    fn reader() {
        let text = b">one first\nACGT\nNNAC\n>two\n\nGGG\n";
        let recs: Vec<_> = FastaReader::new(&text[..]).map(|r| r.unwrap()).collect();
        assert_eq!(recs.len(), 2);
        assert_eq!(recs[0].0, b"one first");
        assert_eq!(recs[0].1.to_blastna(), [0, 1, 2, 3, 14, 14, 0, 1]);
        assert_eq!(recs[1].1.to_blastna(), [2, 2, 2]);
    }
}

/// Padding around each unpacked sequence, in bytes (readable on both sides:
/// the SIMD ungapped kernel and the gapped lanes read past the ends).
pub const PAD: usize = 64;

/// Base `pos` (0..=3) of a 2-bit packed sequence (4 bases per byte, first
/// base in the high bits).
#[inline]
pub fn base_at(packed: &[u8], pos: usize) -> u8 {
    (packed[pos / 4] >> (6 - 2 * (pos % 4))) & 3
}
