//! The assembly gapped DP (`dyn_prog`) against the literal port
//! (`dyn_prog_ref`) on random matrices (with BLAST's -32768 fill and
//! sentinel column), related query/subject pairs (so alignments run long),
//! gap costs, X-drops, ungapped scores and start points, including starts
//! near either end of either sequence. Starts are drawn as seeds occur: a
//! whole word (at least 9 bases here) fits after them, plus the +3 shift.

use blast_rs::{gapped::{self, GappedParams}, matrix::SENTINEL_SCORE, query::Query};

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

fn matrix(rng: &mut Rng) -> [[i32; 16]; 16] {
    let mut m = [[0i32; 16]; 16];
    for (i, row) in m.iter_mut().enumerate() {
        for (j, v) in row.iter_mut().enumerate() {
            *v = if i == 15 || j == 15 {
                SENTINEL_SCORE
            } else if i < 4 && j < 4 {
                if i == j { rng.range(3, 12) as i32 } else { rng.range(-20, 2) as i32 }
            } else if rng.below(4) == 0 {
                -32768
            } else {
                rng.range(-6, 1) as i32
            };
        }
    }
    m
}

#[test]
fn asm_dp_matches_reference() {
    let mut rng = Rng(0x9e3779b97f4a7c15);
    let (mut ws_a, mut ws_r) = (gapped::Workspace::default(), gapped::Workspace::default());
    let mut runs = 0;
    for _ in 0..2000 {
        let m = matrix(&mut rng);
        let gap_open = rng.range(0, 30) as i32;
        let gap_extend = rng.range(1, 8) as i32;
        let xdrop = rng.range(1, 300) as i32;
        let gp = GappedParams::new(&m, gap_open, gap_extend, xdrop, 0, 0);
        // subject: random bases; queries: mutated slices of it (with
        // ambiguity codes and indels) plus an unrelated one
        let s_len = rng.range(12, 3000) as usize;
        let sb: Vec<u8> = (0..s_len).map(|_| rng.below(4) as u8).collect();
        let mut seqs = Vec::new();
        for _ in 0..rng.range(1, 3) {
            let (a, b) = (rng.below(s_len as u64) as usize, rng.below(s_len as u64) as usize);
            let (a, b) = (a.min(b), a.max(b) + 1);
            let div = rng.range(0, 30) as u64;
            let mut q = Vec::new();
            for &c in &sb[a..b] {
                match rng.below(100) {
                    r if r < div / 3 => {}                                  // deletion
                    r if r < 2 * div / 3 => q.extend([c, rng.below(4) as u8]), // insertion
                    r if r < div => q.push(rng.below(4) as u8),             // substitution
                    _ if rng.below(200) == 0 => q.push(rng.range(4, 14) as u8),
                    _ => q.push(c),
                }
            }
            while q.len() < 12 {
                q.push(rng.below(4) as u8);
            }
            seqs.push(q);
        }
        seqs.push((0..rng.range(12, 500)).map(|_| rng.below(4) as u8).collect());
        let q = Query::from_seqs(&seqs);
        for _ in 0..50 {
            let c = rng.below(q.contexts.len() as u64) as usize;
            let (cs, cl) = (q.contexts[c].start, q.contexts[c].len as i32);
            let edge = |rng: &mut Rng, len: i64| {
                let hi = len - 9 + 3;
                if rng.below(4) == 0 { [0, 1, 2, 3, hi - 3, hi - 2, hi - 1, hi][rng.below(8) as usize] } else { rng.range(0, hi) }
            };
            let q_off = edge(&mut rng, cl as i64) as i32;
            let s_off = edge(&mut rng, s_len as i64) as i32;
            let ungapped = rng.range(1, 400) as i32;
            let r = gapped::dyn_prog_ref::<false>(&mut ws_r, &gp, &q, cs, cl, &sb, q_off, s_off, ungapped);
            let a = gapped::dyn_prog::<false>(&mut ws_a, &gp, &q, cs, cl, &sb, q_off, s_off, ungapped);
            assert_eq!(a, r, "context {c} len {cl}, q_off {q_off}, s_off {s_off}, s_len {s_len}, \
                              gaps {gap_open}/{gap_extend}, xdrop {xdrop}, ungapped {ungapped}");
            runs += 1;
        }
    }
    eprintln!("{runs} DPs identical");
}
