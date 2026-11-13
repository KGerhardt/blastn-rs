//! The assembly gapped DP (`dyn_prog`) against the literal port
//! (`dyn_prog_ref`) on random matrices (with BLAST's -32768 fill and
//! sentinel column), related query/subject pairs (so alignments run long),
//! gap costs, X-drops, ungapped scores and start points, including starts
//! near either end of either sequence. Starts are drawn as seeds occur: a
//! whole word (at least 9 bases here) fits after them, plus the +3 shift.

use blast_rs::{extend::gapped::{self, GappedParams}, scoring::matrix::SENTINEL_SCORE, query::Query};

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
        // the same bases 2-bit packed, exactly (len + 3) / 4 bytes
        let mut packed = vec![0u8; s_len.div_ceil(4)];
        for (k, &c) in sb.iter().enumerate() {
            packed[k / 4] |= c << (6 - 2 * (k % 4));
        }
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
            let p = gapped::dyn_prog_s::<false>(&mut ws_a, &gp, &q, cs, cl, gapped::Sb::Packed(&packed, s_len), q_off,
                                                s_off, ungapped);
            assert_eq!(p, r, "packed subject: context {c}, q_off {q_off}, s_off {s_off}, s_len {s_len}");
            runs += 1;
        }
    }
    eprintln!("{runs} DPs identical");
}

/// The lane engine (`gapped_simd`), every backend and width this CPU runs, against the
/// literal DP on the same kind of random tasks, in batches (so lanes are
/// refilled mid-flight), with some huge X-drops that force evictions.
#[test]
fn simd_engine_matches_reference() {
    use blast_rs::extend::gapped::lanes::{self as gapped_simd, Engine};
    use lane_gen::{Rng, gen_round};
    let mut rng = Rng(0x2545f4914f6cdd1d);
    let mut ws = gapped::Workspace::default();
    let mut eng = Engine::default();
    let (mut total, mut evicted) = (0usize, 0u64);
    for round in 0..300 {
        let (gp, _q, _sb, tasks, _packed, ptasks) = gen_round(&mut rng, round);
        let want: Vec<_> = tasks.iter().map(|t| unsafe { t.run_ref(&mut ws, &gp) }).collect();
        let mut backends: Vec<(&str, Box<dyn Fn(&mut Engine, &mut gapped::Workspace, &mut [(i32, i32, i32)])>)> = Vec::new();
        backends.push(("dispatch", Box::new(|e, w, o| gapped_simd::run(e, w, &gp, &tasks, o))));
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx2") {
                backends.push(("avx2", Box::new(|e, w, o| unsafe { gapped_simd::x86::run_avx2(e, w, &gp, &tasks, o) })));
                backends.push(("avx2 i16", Box::new(|e, w, o| unsafe { gapped_simd::x86::run_avx2_16(e, w, &gp, &tasks, o) })));
            }
            if std::is_x86_feature_detected!("sse4.1") {
                backends.push(("sse4.1", Box::new(|e, w, o| unsafe { gapped_simd::x86::run_sse41(e, w, &gp, &tasks, o) })));
                backends.push(("sse4.1 i16", Box::new(|e, w, o| unsafe { gapped_simd::x86::run_sse41_16(e, w, &gp, &tasks, o) })));
            }
            if std::is_x86_feature_detected!("avx512f") {
                backends.push(("avx512", Box::new(|e, w, o| unsafe { gapped_simd::x86::run_avx512(e, w, &gp, &tasks, o) })));
            }
            if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
                backends.push(("avx512 i16", Box::new(|e, w, o| unsafe { gapped_simd::x86::run_avx512_16(e, w, &gp, &tasks, o) })));
            }
        }
        // the same DPs on the packed subject: the dispatched lanes and the
        // literal DP agree with the bytes' results
        {
            let mut got = vec![(0, 0, 0); ptasks.len()];
            gapped_simd::run(&mut eng, &mut ws, &gp, &ptasks, &mut got);
            let lit: Vec<_> = ptasks.iter().map(|t| unsafe { t.run_ref(&mut ws, &gp) }).collect();
            assert_eq!(got, want, "packed subject, lanes: round {round}");
            assert_eq!(lit, want, "packed subject, literal DP: round {round}");
        }
        for (name, f) in &backends {
            let mut got = vec![(0, 0, 0); tasks.len()];
            let before = eng.counts.3;
            f(&mut eng, &mut ws, &mut got);
            evicted += eng.counts.3 - before;
            for (k, (g, w)) in got.iter().zip(&want).enumerate() {
                if g != w {
                    let mut alone = [(0, 0, 0)];
                    gapped_simd::run(&mut eng, &mut ws, &gp, &tasks[k..k + 1], &mut alone);
                    panic!("{name}: round {round} task {k} of {} {:?}: got {g:?}, want {w:?} (alone {:?}); \
                            gapped_lane_debug traces the first failing pair", tasks.len(), tasks[k], alone[0]);
                }
            }
        }
        total += tasks.len() * backends.len();
    }
    let ev = if gapped_simd::COUNTING { format!("{evicted} evicted to scalar") } else { "eviction count needs --features kstats".into() };
    eprintln!("{total} lane DPs identical over every backend here (dispatch: {}); {ev}", gapped_simd::backend());
}

mod lane_gen {
    use blast_rs::{extend::gapped::{DpTask, GappedParams, PackedSrc}, scoring::matrix::SENTINEL_SCORE, query::Query};
    include!("gapped_random/gen.rs");
}
