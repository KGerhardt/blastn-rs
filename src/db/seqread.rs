//! Fast IUPAC reads of database sequences, for blastdbcmd's output.
//!
//! A packed byte (four 2-bit bases) becomes four letters through one
//! table lookup, the ambiguity runs touching the window are found by binary
//! search over the run table in place (when its runs are sorted and
//! disjoint, as makeblastdb writes them, checked once per sequence and
//! cached), and the minus strand is a reversal plus a byte table. Output is
//! wrapped into lines in one pass and handed to the writer at once.

use std::cell::RefCell;
use std::collections::HashMap;
use std::io::{self, Write};

use crate::db::seqdb::{SeqDb, Volume};
use crate::seq::alphabet::NCBI4NA_IUPAC;

/// Packed byte to its four letters.
const QUAD: [[u8; 4]; 256] = {
    let mut t = [[0u8; 4]; 256];
    let mut b = 0;
    while b < 256 {
        let mut k = 0;
        while k < 4 {
            t[b][k] = b"ACGT"[(b >> (6 - 2 * k)) & 3];
            k += 1;
        }
        b += 1;
    }
    t
};

/// IUPAC complement; other bytes map to themselves.
const COMPLEMENT: [u8; 256] = {
    let mut t = [0u8; 256];
    let mut i = 0;
    while i < 256 {
        t[i] = i as u8;
        i += 1;
    }
    let pairs: [(u8, u8); 12] = [(b'A', b'T'), (b'T', b'A'), (b'C', b'G'), (b'G', b'C'), (b'M', b'K'), (b'K', b'M'),
                                 (b'R', b'Y'), (b'Y', b'R'), (b'V', b'B'), (b'B', b'V'), (b'H', b'D'), (b'D', b'H')];
    let mut k = 0;
    while k < pairs.len() {
        t[pairs[k].0 as usize] = pairs[k].1;
        k += 1;
    }
    t
};

/// A sequence's ambiguity runs, read in place from `.nsq`.
struct Runs<'a> {
    words: &'a [u8],
    long: bool,
    n: usize,
}

impl<'a> Runs<'a> {
    fn of(v: &'a Volume, i: usize) -> Runs<'a> {
        let raw = v.ambiguity_bytes(i);
        let w = |k: usize| u32::from_be_bytes(raw[4 * k..4 * k + 4].try_into().unwrap());
        if raw.len() < 4 {
            return Runs { words: &[], long: false, n: 0 };
        }
        let first = w(0);
        let long = first & 0x8000_0000 != 0;
        // as decode_ambiguities: the count is of words, bounded by the data
        let words = ((first & 0x7FFF_FFFF) as usize).min(raw.len() / 4 - 1);
        let stride = if long { 2 } else { 1 };
        Runs { words: &raw[4..4 + 4 * words], long, n: words.div_ceil(stride) }
    }

    fn word(&self, k: usize) -> u32 {
        self.words.get(4 * k..4 * k + 4).map_or(0, |b| u32::from_be_bytes(b.try_into().unwrap()))
    }

    /// Run `k` as (position, length, ncbi4na code).
    fn get(&self, k: usize) -> (usize, usize, u8) {
        if self.long {
            let x = self.word(2 * k);
            (self.word(2 * k + 1) as usize, (((x >> 16) & 0xFFF) + 1) as usize, (x >> 28) as u8)
        } else {
            let x = self.word(k);
            ((x & 0xFF_FFFF) as usize, (((x >> 24) & 0xF) + 1) as usize, (x >> 28) as u8)
        }
    }

    fn sorted(&self) -> bool {
        (1..self.n).all(|k| {
            let (p, l, _) = self.get(k - 1);
            p + l <= self.get(k).0
        })
    }
}

/// Reads windows of a database's sequences as IUPAC letters.
pub struct IupacReader<'a> {
    db: &'a SeqDb,
    /// Per OID, whether its run table is sorted and disjoint.
    sorted: RefCell<HashMap<usize, bool>>,
    scratch: RefCell<(Vec<u8>, Vec<u8>)>,
}

impl<'a> IupacReader<'a> {
    pub fn new(db: &'a SeqDb) -> Self {
        IupacReader { db, sorted: RefCell::new(HashMap::new()), scratch: RefCell::new((Vec::new(), Vec::new())) }
    }

    /// Appends positions `from..to` of `oid` (clamped to the sequence) to
    /// `out`, reverse-complemented when `minus`.
    pub fn read(&self, oid: usize, from: usize, to: usize, minus: bool, out: &mut Vec<u8>) {
        let (v, i) = self.db.locate(oid);
        let n = v.seq_len(i);
        let (from, to) = (from.min(n), to.min(n).max(from.min(n)));
        let start = out.len();
        out.reserve(to - from);
        let p = v.packed(i);
        let mut k = from;
        while k < to && k % 4 != 0 {
            out.push(QUAD[p[k / 4] as usize][k % 4]);
            k += 1;
        }
        let whole = to / 4;
        if k / 4 < whole {
            let bytes = &p[k / 4..whole];
            let at = out.len();
            out.resize(at + 4 * bytes.len(), 0);
            for (dst, &b) in out[at..].as_chunks_mut::<4>().0.iter_mut().zip(bytes) {
                dst.copy_from_slice(&QUAD[b as usize]);
            }
            k = whole * 4;
        }
        while k < to {
            out.push(QUAD[p[k / 4] as usize][k % 4]);
            k += 1;
        }
        let runs = Runs::of(v, i);
        if runs.n > 0 {
            let sorted = *self.sorted.borrow_mut().entry(oid).or_insert_with(|| runs.sorted());
            let w = &mut out[start..];
            let mut paint = |(pos, len, code): (usize, usize, u8)| {
                let (a, b) = (pos.max(from), (pos + len).min(to));
                if a < b {
                    w[a - from..b - from].fill(NCBI4NA_IUPAC[code as usize]);
                }
            };
            if sorted {
                // the first run ending after `from`
                let (mut lo, mut hi) = (0, runs.n);
                while lo < hi {
                    let mid = (lo + hi) / 2;
                    let (p, l, _) = runs.get(mid);
                    if p + l <= from { lo = mid + 1 } else { hi = mid }
                }
                for r in (lo..runs.n).map(|k| runs.get(k)).take_while(|r| r.0 < to) {
                    paint(r);
                }
            } else {
                for k in 0..runs.n {
                    paint(runs.get(k));
                }
            }
        }
        if minus {
            let w = &mut out[start..];
            w.reverse();
            for c in w.iter_mut() {
                *c = COMPLEMENT[*c as usize];
            }
        }
    }

    /// Writes positions `from..to` of `oid` as lines of `width` letters.
    pub fn write_lines(&self, oid: usize, from: usize, to: usize, minus: bool, width: usize, out: &mut dyn Write)
        -> io::Result<()> {
        let mut scratch = self.scratch.borrow_mut();
        let (seq, buf) = &mut *scratch;
        seq.clear();
        self.read(oid, from, to, minus, seq);
        buf.clear();
        buf.reserve(seq.len() + seq.len() / width + 1);
        for line in seq.chunks(width) {
            buf.extend_from_slice(line);
            buf.push(b'\n');
        }
        out.write_all(buf)
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::db::makeblastdb::{self, BuildTime};

    #[test]
    fn matches_plain_decode() {
        let dir = std::env::temp_dir().join(format!("seqread_{}", std::process::id()));
        std::fs::create_dir_all(&dir).unwrap();
        let fa = dir.join("in.fa");
        let mut s = String::new();
        let mut x: u64 = 7;
        for k in 0..5 {
            s.push_str(&format!(">s{k}\n"));
            for j in 0..(997 + 1313 * k) {
                x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
                let c = match (x >> 33) % 97 {
                    0..=2 => 'N',
                    3 => "RYKMSWBDHV".as_bytes()[(x >> 50) as usize % 10] as char,
                    r => b"ACGT"[(r as usize + j) % 4] as char,
                };
                s.push(c);
                if j % 211 == 0 {
                    s.push_str("NNNNNNNNNNNNNNNNNNNNNN");
                }
            }
            s.push('\n');
        }
        std::fs::write(&fa, s).unwrap();
        let out = dir.join("d");
        let args: Vec<String> = ["-dbtype", "nucl", "-in", fa.to_str().unwrap(), "-out", out.to_str().unwrap()]
            .iter()
            .map(|a| a.to_string())
            .collect();
        makeblastdb::run(&args, BuildTime::parse("2026-12-12T10:00").unwrap()).unwrap();
        let db = SeqDb::open(out.to_str().unwrap()).unwrap();
        let r = IupacReader::new(&db);
        for oid in 0..db.num_oids() {
            let full = db.iupac(oid);
            let n = full.len();
            for (a, b) in [(0, n), (1, n - 1), (3, 4), (5, 5), (n - 3, n + 10), (17, 600), (250, 251), (n, n)] {
                for minus in [false, true] {
                    let mut got = Vec::new();
                    r.read(oid, a, b, minus, &mut got);
                    let mut want = full[a.min(n)..b.min(n).max(a.min(n))].to_vec();
                    if minus {
                        want.reverse();
                        for c in want.iter_mut() {
                            *c = COMPLEMENT[*c as usize];
                        }
                    }
                    assert_eq!(got, want, "oid {oid} {a}..{b} minus {minus}");
                }
            }
        }
        assert_eq!(COMPLEMENT[b'S' as usize], b'S');
        assert_eq!(COMPLEMENT[b'N' as usize], b'N');
    }
}
