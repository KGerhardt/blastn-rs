//! The fast path of the build: records whose data lines hold nothing but
//! residues, whitespace and characters the reader drops (no gaps, no
//! comments, nothing that needs `CFastaReader`'s line rules). For those the
//! residues are just the residue bytes of the record in order, so a record
//! splits into pieces at any byte: a counting pass gives each piece its
//! first base and its number of random draws (one per ambiguous base, from
//! the generator seeded with the record's length), and a packing pass
//! packs every piece on its own. Every other record goes through the full
//! reader ([`super::Reader`]), so the database is the same either way.

use crate::seq::crandom::CRandom;

/// A piece of a record's data the packing pass handles alone.
pub(super) const PIECE: usize = 4 << 20;

/// Per byte: its NCBI4na code (1..=15) for a residue, 0 for a byte the
/// reader drops (whitespace, line ends, other characters), [`SPECIAL`] for
/// one only the full reader handles (gaps, comments, `>` and `?`).
pub(super) static TAB: [u8; 256] = table();
pub(super) const SPECIAL: u8 = 0x80;

const fn table() -> [u8; 256] {
    let mut t = [0u8; 256];
    let res: [(u8, u8); 16] = [(b'A', 1), (b'C', 2), (b'M', 3), (b'G', 4), (b'R', 5), (b'S', 6), (b'V', 7), (b'T', 8),
                               (b'U', 8), (b'W', 9), (b'Y', 10), (b'H', 11), (b'K', 12), (b'D', 13), (b'B', 14),
                               (b'N', 15)];
    let mut i = 0;
    while i < res.len() {
        t[res[i].0 as usize] = res[i].1;
        t[res[i].0.to_ascii_lowercase() as usize] = res[i].1;
        i += 1;
    }
    let sp = [b'-', b';', b'!', b'#', b'>', b'?'];
    let mut i = 0;
    while i < sp.len() {
        t[sp[i] as usize] = SPECIAL;
        i += 1;
    }
    t
}

/// What the counting pass finds in a piece.
#[derive(Clone, Copy, Default)]
pub(super) struct Count {
    /// residues
    pub res: usize,
    /// ambiguous residues (one random draw each)
    pub amb: usize,
    /// a byte only the full reader handles
    pub special: bool,
}

pub(super) fn count(d: &[u8]) -> Count {
    // a byte histogram (four tables, so neighbouring equal bytes do not
    // wait on each other's stores), then the classes summed from it
    let mut h = [[0u32; 256]; 4];
    let flush = |h: &mut [[u32; 256]; 4], tot: &mut [u64; 256]| {
        for t in h.iter_mut() {
            for (x, c) in tot.iter_mut().zip(t.iter_mut()) {
                *x += *c as u64;
                *c = 0;
            }
        }
    };
    let mut tot = [0u64; 256];
    // u32 counters: flushed every 2^30 bytes
    for block in d.chunks(1 << 30) {
        let mut q = block.chunks_exact(4);
        for c in &mut q {
            h[0][c[0] as usize] += 1;
            h[1][c[1] as usize] += 1;
            h[2][c[2] as usize] += 1;
            h[3][c[3] as usize] += 1;
        }
        for &b in q.remainder() {
            h[0][b as usize] += 1;
        }
        flush(&mut h, &mut tot);
    }
    let (mut res, mut amb, mut special) = (0usize, 0usize, false);
    for (b, &n) in tot.iter().enumerate() {
        if n == 0 {
            continue;
        }
        let c = TAB[b];
        if c & SPECIAL != 0 {
            special = true;
        } else if c != 0 {
            res += n as usize;
            if c & (c - 1) != 0 {
                amb += n as usize;
            }
        }
    }
    Count { res, amb, special }
}

/// Per byte for packing: the 2-bit base of A, C, G, T (either case), [`AMB`]
/// for another residue, [`DROP`] for a byte the reader drops.
static V2: [u8; 256] = v2();
const AMB: u8 = 4;
const DROP: u8 = 5;

const fn v2() -> [u8; 256] {
    let mut t = [DROP; 256];
    let mut b = 0;
    while b < 256 {
        t[b] = match TAB[b] {
            0 => DROP,
            1 => 0,
            2 => 1,
            4 => 2,
            8 => 3,
            _ => AMB,
        };
        b += 1;
    }
    t
}

/// A packed piece: `bytes[0]` is the record's packed byte `start / 4`
/// (bases before `start` in it left 0), and the piece's ambiguity runs
/// `(code, start, end)`, maximal within the piece and not yet capped.
pub(super) struct Packed {
    pub bytes: Vec<u8>,
    pub runs: Vec<(u8, usize, usize)>,
}

/// Packs a counted piece (no special bytes) whose first residue is the
/// record's base `start`; `rng` is the record's generator as it stands
/// before the piece's first draw (`None` when the piece has no ambiguous
/// residue).
pub(super) fn pack(d: &[u8], start: usize, mut rng: Option<CRandom>) -> Packed {
    let mut bytes = Vec::with_capacity(d.len() / 4 + 2);
    let mut runs: Vec<(u8, usize, usize)> = Vec::new();
    // acc holds k bases (the first `start % 4` of them the zero bases
    // before the piece in its first byte)
    let (mut acc, mut k, mut i) = (0u8, start % 4, start);
    for &b in d {
        let mut v = V2[b as usize];
        if v > 3 {
            if v == DROP {
                continue;
            }
            let a = TAB[b as usize];
            match runs.last_mut() {
                Some(r) if r.0 == a && r.2 == i => r.2 += 1,
                _ => runs.push((a, i, i + 1)),
            }
            v = super::resolve(a, rng.as_mut().expect("a generator for an ambiguous piece"));
        }
        acc = (acc << 2) | v;
        k += 1;
        i += 1;
        if k == 4 {
            bytes.push(acc);
            acc = 0;
            k = 0;
        }
    }
    if k > 0 {
        bytes.push(acc << (2 * (4 - k)));
    }
    Packed { bytes, runs }
}

/// The record's ambiguity runs from its pieces' runs: runs that meet at a
/// piece boundary joined, then each cut into runs of at most 0xFFF from
/// its start (as makeblastdb extends a run while it is shorter than 0xFFF).
pub(super) fn cap_runs<'a>(pieces: impl Iterator<Item = &'a [(u8, usize, usize)]>) -> Vec<(u8, usize, usize)> {
    let mut whole: Vec<(u8, usize, usize)> = Vec::new();
    for p in pieces {
        for &(c, s, e) in p {
            match whole.last_mut() {
                Some(r) if r.0 == c && r.2 == s => r.2 = e,
                _ => whole.push((c, s, e)),
            }
        }
    }
    let mut out = Vec::with_capacity(whole.len());
    for (c, s, e) in whole {
        let mut a = s;
        while a < e {
            let b = (a + 0xFFF).min(e);
            out.push((c, a, b));
            a = b;
        }
    }
    out
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The pieces of any cut give the packing of the whole sequence.
    #[test]
    fn pieces_pack_as_the_whole() {
        let mut r = CRandom::new(7);
        let alphabet = b"ACGTacgtNNNNNNNNnRYKMSWBDHVU \n\r0*xE";
        for len in [0usize, 1, 2, 3, 5, 17, 300, 9000, 30000] {
            let d: Vec<u8> = (0..len)
                .map(|i| {
                    // N runs longer than 0xFFF as well as scattered codes
                    if (i / 9000) % 2 == 1 || (i / 500) % 7 == 3 { b'N' } else { alphabet[r.get() as usize % alphabet.len()] }
                })
                .collect();
            let whole = count(&d);
            let seq: Vec<u8> = d.iter().filter(|&&b| TAB[b as usize] != 0).map(|b| b.to_ascii_uppercase()).collect();
            assert_eq!(seq.len(), whole.res);
            if whole.res == 0 {
                continue;
            }
            let (want, want_amb) = super::super::pack(&seq);
            for cuts in [vec![], vec![len / 2], vec![1, 2, 3, len / 3, len / 2 + 1], (1..len).step_by(7).collect()] {
                let mut bounds = vec![0];
                bounds.extend(cuts.into_iter().filter(|&c| c > 0 && c < len));
                bounds.push(len);
                bounds.sort_unstable();
                bounds.dedup();
                let n = whole.res;
                let mut g = (whole.amb > 0).then(|| CRandom::new(n as u32));
                let mut out = vec![0u8; n / 4 + 1];
                let mut runs = Vec::new();
                let mut start = 0;
                for w in bounds.windows(2) {
                    let piece = &d[w[0]..w[1]];
                    let c = count(piece);
                    let st = if c.amb > 0 { g.clone() } else { None };
                    if let Some(g) = g.as_mut() {
                        for _ in 0..c.amb {
                            g.get();
                        }
                    }
                    let p = pack(piece, start, st);
                    for (j, b) in p.bytes.iter().enumerate() {
                        out[start / 4 + j] |= b;
                    }
                    runs.push(p.runs);
                    start += c.res;
                }
                let last = out.len() - 1;
                out[last] = (out[last] & !3) | (n & 3) as u8;
                assert_eq!(out, want, "len {len}");
                let runs = cap_runs(runs.iter().map(|r| r.as_slice()));
                assert_eq!(super::super::amb_block(n, &runs), want_amb, "len {len}");
            }
        }
    }
}
