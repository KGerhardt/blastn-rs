//! ublocks: how much of the ungapped walks could be skipped block by block.
//!
//!   ublocks <db prefix> <query fasta> <word_size> <digest.tsv>
//!
//! For every extension BLAST performs (single-batch call), walk it exactly,
//! then cut each pass into blocks of L steps from the seed and ask whether a
//! block is *quiet*: given the running sum since the last improvement `s0`
//! and the threshold `thr` at its start, no step in it can improve (`s0 +
//! max prefix <= 0`) or stop (`s0 + min prefix >= thr`). A quiet block can
//! be skipped by adding its total. Two tests:
//! - exact: the block's true prefix max / min;
//! - bound: per step, the match score is exact (the query base is known) and
//!   a mismatch lies between the min and max of the row's other entries;
//!   ambiguous query codes take the row's min and max. Gains and losses are
//!   summed without regard to order (what an XOR + popcount could give).
//!
//! Reports the share of walked steps inside quiet blocks, per pass and L.

use blast_rs::{
    blastdb::NuclDb,
    digest,
    query::{Query, read_fasta},
    seed::{self, LibIndex, SeedParams},
    ungapped::{self, UngappedParams},
};
use std::env;

struct Step {
    score: i32,
    lo: i32,
    hi: i32,
}

/// Walk one pass exactly over `n` possible steps (`at(i)` gives step i),
/// stopping where BLAST stops. Returns the walked steps and, for each, the
/// sum since the last improvement and the threshold before it; plus the
/// pass's best score.
fn pass(n: usize, at: impl Fn(usize) -> Step, x: i32, left_score: Option<i32>) -> (Vec<Step>, Vec<(i32, i32)>, i32) {
    let (mut steps, mut state) = (Vec::new(), Vec::new());
    let (mut score, mut sum) = (left_score.unwrap_or(0), 0);
    let mut thr = x;
    for i in 0..n {
        let st = at(i);
        state.push((sum, thr));
        sum += st.score;
        steps.push(st);
        if sum > 0 {
            score += sum;
            sum = 0;
            if left_score.is_some() {
                thr = if -score > x { -score } else { x };
            }
        } else if sum < thr {
            break;
        }
    }
    (steps, state, score)
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let w: usize = a[3].parse().unwrap();
    let db = NuclDb::open(&a[1]).unwrap();
    let idx = LibIndex::build(&db);
    let q = Query::from_seqs(&read_fasta(&a[2]).unwrap());
    let dg = digest::read(&a[4]).unwrap();
    let mut m = [[0i32; 16]; 16];
    for i in 0..16 {
        m[i].copy_from_slice(&dg.matrices[0].1[16 * i..16 * i + 16]);
    }
    let ps: Vec<_> = dg.params.iter().filter(|p| p.batch == 0).collect();
    let up = UngappedParams {
        matrix: m,
        x_dropoff: ps.iter().map(|p| p.x_dropoff).collect(),
        cutoff: ps.iter().map(|p| p.cutoff_score).collect(),
    };
    let sp = SeedParams::for_query(&q, w);
    let hits = seed::find_hits(&db, &idx, &q, &sp);
    let exts = ungapped::run_batch(&db, &q, &sp, &up, &hits);
    let ctx = |q_off: usize| q.contexts.partition_point(|c| c.start <= q_off) - 1;

    // per (query code, subject base): the step's score and its bounds
    let mut table = [[(0i32, 0i32, 0i32); 4]; 16];
    for code in 0..16usize {
        let row = &m[code];
        for s in 0..4usize {
            let score = row[s];
            table[code][s] = if code < 4 && s == code {
                (score, score, score)
            } else if code < 4 {
                let others = (0..4).filter(|&b| b != code).map(|b| row[b]);
                (score, others.clone().min().unwrap(), others.max().unwrap())
            } else {
                (score, *row[..4].iter().min().unwrap(), *row[..4].iter().max().unwrap())
            };
        }
    }
    let step = |code: u8, s: u8| -> Step {
        let (score, lo, hi) = table[code as usize][s as usize];
        Step { score, lo, hi }
    };

    let sizes = [8usize, 16, 32, 64];
    // [pass][size] -> (walked steps, steps in exact-quiet blocks, steps in bound-quiet blocks)
    let mut tally = [[(0u64, 0u64, 0u64); 4]; 2];
    for e in &exts {
        let (qo, so) = (e.q_off as usize, e.s_off as usize);
        let sb = db.bases(e.oid as usize);
        let x = -up.x_dropoff[ctx(qo)];
        let nl = so.min(qo);
        let (left, lstate, left_score) = pass(nl, |i| step(q.at(qo - 1 - i), sb[so - 1 - i]), x, None);
        let nr = (q.blast_len() - qo).min(sb.len() - so);
        let (right, rstate, _) = pass(nr, |i| step(q.at(qo + i), sb[so + i]), x, Some(left_score));
        for (pi, (steps, state)) in [(&left, &lstate), (&right, &rstate)].into_iter().enumerate() {
            let walked = state.len();
            for (si, &l) in sizes.iter().enumerate() {
                let t = &mut tally[pi][si];
                t.0 += walked as u64;
                let mut b0 = 0;
                while b0 < walked {
                    let b1 = (b0 + l).min(walked);
                    let (s0, thr) = state[b0];
                    // exact prefix max/min over the block
                    let (mut p, mut pmax, mut pmin) = (0, i32::MIN, i32::MAX);
                    let (mut gain, mut loss) = (0, 0);
                    for st in &steps[b0..b1] {
                        p += st.score;
                        pmax = pmax.max(p);
                        pmin = pmin.min(p);
                        gain += st.hi.max(0);
                        loss += (-st.lo).max(0);
                    }
                    let full = b1 - b0 == l;
                    if full && s0 + pmax <= 0 && s0 + pmin >= thr {
                        t.1 += l as u64;
                    }
                    if full && s0 + gain <= 0 && s0 - loss >= thr {
                        t.2 += l as u64;
                    }
                    b0 = b1;
                }
            }
        }
    }
    println!("{} extensions; share of walked steps in quiet (skippable) blocks:", exts.len());
    for (pi, name) in ["left", "right"].iter().enumerate() {
        for (si, l) in sizes.iter().enumerate() {
            let (w, e, b) = tally[pi][si];
            println!("{name:>5} L={l:<3} walked {w:>11}  exact-quiet {:5.1}%  bound-quiet {:5.1}%",
                     100.0 * e as f64 / w as f64, 100.0 * b as f64 / w as f64);
        }
    }
}
