//! The SIMD X-drop kernel, every backend this CPU runs, against the
//! reference `extend_exact` on random
//! matrices (with walls), sequences (with ambiguity codes and several
//! contexts), X-drops and seed positions.

use blast_rs::{query::Query, extend::ungapped, extend::xdrop_simd::{Kernel, SimdQuery}};

struct Rng(u64);
impl Rng {
    fn next(&mut self) -> u64 {
        self.0 ^= self.0 << 13;
        self.0 ^= self.0 >> 7;
        self.0 ^= self.0 << 17;
        self.0
    }
    fn below(&mut self, n: u64) -> u64 {
        self.next() % n
    }
    fn range(&mut self, lo: i64, hi: i64) -> i64 {
        lo + self.below((hi - lo + 1) as u64) as i64
    }
}

/// Unpacked bases with blastdb-style padding, plus the 2-bit packed form.
fn subject(rng: &mut Rng, len: usize) -> (Vec<u8>, usize, Vec<u8>) {
    let bases: Vec<u8> = (0..len).map(|_| rng.below(4) as u8).collect();
    let mut padded = vec![0u8; 64];
    padded.extend_from_slice(&bases);
    padded.resize(padded.len() + 64, 0);
    let mut packed = vec![0u8; len / 4 + 1];
    for (i, &b) in bases.iter().enumerate() {
        packed[i / 4] |= b << (6 - 2 * (i % 4));
    }
    (padded, 64, packed)
}

#[test]
fn simd_matches_reference_on_random_inputs() {
    let kernels = Kernel::available();
    if kernels.is_empty() {
        eprintln!("no SIMD kernel here; skipping");
        return;
    }
    let mut rng = Rng(0x9E37_79B9_7F4A_7C15);
    let mut checked = 0;
    for round in 0..2000 {
        // matrix: mostly real scores in [-127, 127], match-heavy diagonal,
        // some walls; sentinel column and row as walls
        let max_x = [0, 5, 34, 150, 450, 1600, 2400, 30000][round % 8];
        let wall = -(max_x as i64) - rng.range(1, 2_000_000_000.min(1 << 30));
        let mut m = [[0i32; 16]; 16];
        let pos = rng.range(1, 127);
        for (qc, row) in m.iter_mut().enumerate() {
            for (sc, v) in row.iter_mut().enumerate() {
                *v = if qc == 15 || sc == 15 || rng.below(20) == 0 {
                    wall as i32
                } else if qc == sc && qc < 4 {
                    // every 4th round: a same-base score that doesn't help
                    // (like identity.matrix's T:T = -3), so the run jump is off
                    if round % 4 == 3 && qc == 3 { rng.range(-5, 0) as i32 } else { rng.range(1, pos) as i32 }
                } else {
                    rng.range(-127, 127.min(pos / 2)) as i32
                };
            }
        }
        // query: 1-3 sequences, some ambiguity codes, repeats to get long walks
        let nq = rng.range(1, 3) as usize;
        let seqs: Vec<Vec<u8>> = (0..nq)
            .map(|_| {
                let len = rng.range(1, 300) as usize;
                (0..len).map(|_| if rng.below(30) == 0 { rng.range(4, 14) as u8 } else { rng.below(4) as u8 }).collect()
            })
            .collect();
        let q = Query::from_seqs(&seqs);
        let s_len0 = rng.range(1, 400) as usize;
        let (padded, s0, packed) = subject(&mut rng, s_len0);
        let s_len = padded.len() - 128;
        // make the subject share stretches with the query, so extensions run
        let mut padded = padded;
        let mut packed = packed;
        if rng.below(2) == 0 {
            let qa = rng.below(q.blast_len() as u64) as usize;
            let sa = rng.below(s_len as u64) as usize;
            for k in 0..(q.blast_len() - qa).min(s_len - sa) {
                let c = q.at(qa + k);
                if c < 4 && rng.below(8) != 0 {
                    padded[s0 + sa + k] = c;
                    let i = sa + k;
                    packed[i / 4] = (packed[i / 4] & !(3 << (6 - 2 * (i % 4)))) | (c << (6 - 2 * (i % 4)));
                }
            }
        }
        let xs: Vec<i32> = vec![max_x; q.contexts.len()];
        let simds: Vec<SimdQuery> = kernels.iter().map(|&k| {
            SimdQuery::new_with(k, &q.buf, q.blast_len(), &m, &xs).unwrap_or_else(|| panic!("round {round}: matrix should qualify"))
        }).collect();
        for _ in 0..200 {
            let q_off = rng.below(q.blast_len() as u64) as usize;
            let s_off = rng.below(s_len as u64) as usize;
            let x = rng.range(0, max_x as i64) as i32;
            let a = ungapped::extend_exact(&q, &packed, s_len, &m, q_off, s_off, x);
            for simd in &simds {
                let b = simd.extend(&padded, s0, s_len, q_off, s_off, x);
                assert_eq!(a, b, "{:?}: round {round}: q_off {q_off} s_off {s_off} x {x} max_x {max_x}", simd.kernel());
                let c = simd.extend_packed(&packed, s_len, q_off, s_off, x);
                assert_eq!(a, c, "{:?} packed: round {round}: q_off {q_off} s_off {s_off} x {x}", simd.kernel());
                checked += 1;
            }
        }
    }
    eprintln!("{checked} random extensions identical ({kernels:?})");
}
