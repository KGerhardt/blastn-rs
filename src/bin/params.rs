//! params: derive the ungapped stage's per-batch parameters (matrix, and
//! later cutoffs and X-drops) from a call's arguments, and compare them with
//! the values an RMB_DIGEST file recorded.
//!
//!   params <BLASTMAT dir> <matrix name> <digest.tsv>...   (one matrix per call)

use blast_rs::{digest, matrix::NuclMatrix};
use std::{env, process::exit};

fn main() {
    let a: Vec<String> = env::args().collect();
    if a.len() < 4 {
        eprintln!("usage: params <BLASTMAT dir> <matrix name> <digest.tsv>...");
        exit(2);
    }
    let nm = NuclMatrix::read(format!("{}/{}", a[1], a[2])).expect("read matrix");
    let ours: Vec<i32> = nm.m.iter().flatten().copied().collect();
    let (mut ok, mut bad) = (0, 0);
    for p in &a[3..] {
        let d = digest::read(p).expect("read digest");
        for (b, m) in &d.matrices {
            if *m == ours {
                ok += 1;
            } else {
                bad += 1;
                if bad <= 3 {
                    let diffs: Vec<_> = (0..256).filter(|&k| m[k] != ours[k]).take(6)
                        .map(|k| format!("[{}][{}] ours {} blast {}", k / 16, k % 16, ours[k], m[k])).collect();
                    println!("{p} batch {b}: {}", diffs.join(", "));
                }
            }
        }
    }
    println!("{}\tmatrix batches identical {ok}, different {bad}", a[2]);
    exit(if bad == 0 { 0 } else { 1 });
}
