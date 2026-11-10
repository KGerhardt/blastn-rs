//! kacheck: blast-rs's reward/penalty statistics for one sequence, printed
//! like the C harness `~/rmfast-work/build/ka_harness/ka` (which calls
//! BLAST's own `BlastSetup_ScoreBlkInit`), for a line-by-line comparison
//! (tests/blastn/ka_gate.py).
//!
//!   kacheck reward penalty gap_open gap_extend gapped seqfile [dblen nseqs]
//!
//! The sequence is read as the harness reads it (every non-space character
//! outside `>` lines, IUPAC → blastna); context 0 is the plus strand and
//! context 1 the reverse complement. MATRIX=1 also prints the matrix;
//! DBSIZE and SEARCHSP stand for -dbsize and -searchsp; WARTS=1 for
//! -warts-and-all (BLAST's wrapping search space).

use blast_rs::blastn::options::fmt_g17 as g;
use blast_rs::blastn::stats::*;

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let (reward, penalty): (i32, i32) = (a[0].parse().unwrap(), a[1].parse().unwrap());
    let (go, ge): (i32, i32) = (a[2].parse().unwrap(), a[3].parse().unwrap());
    let gapped = a[4] == "1";
    let text = std::fs::read(&a[5]).unwrap();
    let (mut raw, mut inhdr) = (Vec::new(), false);
    for &c in &text {
        if c == b'>' {
            inhdr = true;
            continue;
        }
        if c == b'\n' {
            inhdr = false;
            continue;
        }
        if !inhdr && c > b' ' {
            raw.push(blast_rs::matrix::iupac_to_blastna(c) as u8);
        }
    }
    const COMP: [u8; 16] = [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 13, 12, 11, 10, 14, 15];
    let minus: Vec<u8> = raw.iter().rev().map(|&c| COMP[c as usize]).collect();
    let contexts = [raw.clone(), minus];

    let mat = RpMatrix::new(reward, penalty);
    // ungapped blocks for valid contexts
    let mut sfp: Vec<Option<ScoreFreq>> = Vec::new();
    let mut kbp: Vec<Option<Karlin>> = Vec::new();
    let std = std_freqs();
    for ctx in &contexts {
        if ctx.is_empty() {
            sfp.push(None);
            kbp.push(None);
            continue;
        }
        let sf = score_freq(&mat, &residue_freqs(ctx), &std);
        match ungapped(&sf) {
            Some(k) => {
                sfp.push(Some(sf));
                kbp.push(Some(k));
            }
            None => {
                sfp.push(None);
                kbp.push(None);
            }
        }
    }
    let any_valid = kbp.iter().any(Option::is_some);
    let mut status = if any_valid { 0 } else { 1 };
    // gapped blocks
    let mut gap_lines: Vec<String> = Vec::new();
    let mut round_down = false;
    if gapped {
        status = 0;
        for (c, k) in kbp.iter().enumerate() {
            let Some(k) = k else { continue };
            match nucl_table(reward, penalty) {
                Ok(t) => {
                    round_down = t.round_down;
                    match blast_rs::blastn::stats::gapped(&t, go, ge, k, reward, penalty) {
                        Ok(gk) => gap_lines.push(format!("gapped {c} {} {} {} {}", g(gk.lambda), g(gk.k), g(gk.log_k), g(gk.h))),
                        Err(_) => {
                            gap_lines.push(format!("gapped {c} 0 0 0 0"));
                            status = -1;
                            break;
                        }
                    }
                }
                Err(_) => {
                    gap_lines.push(format!("gapped {c} 0 0 0 0"));
                    status = -1;
                    break;
                }
            }
        }
    }
    println!("status {status} round_down {} lo {} hi {}", round_down as i32, mat.loscore, mat.hiscore);
    if std::env::var("MATRIX").is_ok() {
        for row in &mat.m {
            let r: Vec<String> = row.iter().map(|&v| if v < -1000 { "-99".into() } else { v.to_string() }).collect();
            println!(" {}", r.join(" "));
        }
    }
    let ideal = ungapped(&score_freq(&mat, &std, &std));
    if let Some(k) = ideal {
        println!("ideal {} {} {} {}", g(k.lambda), g(k.k), g(k.log_k), g(k.h));
    }
    // gapped blocks per context, for the effective lengths
    let gap_blocks: Vec<Option<Karlin>> = (0..2)
        .map(|c| {
            gap_lines.iter().find(|l| l.starts_with(&format!("gapped {c} "))).and_then(|l| {
                let f: Vec<f64> = l.split(' ').skip(2).map(|x| x.parse().unwrap()).collect();
                (f[0] != 0.0).then(|| Karlin { lambda: f[0], k: f[1], log_k: f[2], h: f[3] })
            })
        })
        .collect();
    let dblen: i64 = a.get(6).map_or(1_000_000, |x| x.parse().unwrap());
    let nseqs: i32 = a.get(7).map_or(1, |x| x.parse().unwrap());
    let env_i64 = |k: &str| std::env::var(k).ok().map_or(0, |v| v.parse::<i64>().unwrap());
    let ctxs: Vec<EffLenContext> = (0..2)
        .map(|c| EffLenContext { query_length: contexts[c].len() as i32, ungapped: kbp[c].as_ref(),
                                 gapped: gap_blocks[c].as_ref() })
        .collect();
    // the harness computes effective lengths only when setup succeeded
    let eff = (status == 0 || !gapped).then(|| eff_lengths(reward, penalty, go, ge, gapped, &ctxs, dblen, nseqs,
                                                           env_i64("DBSIZE"), env_i64("SEARCHSP"),
                                                           std::env::var("WARTS").is_ok()));
    for c in 0..2 {
        if let Some(sf) = &sfp[c] {
            println!("sfp {c} avg {} obs {}..{}", g(sf.score_avg), sf.obs_min, sf.obs_max);
        }
        match &kbp[c] {
            Some(k) => println!("ungapped {c} {} {} {} {}", g(k.lambda), g(k.k), g(k.log_k), g(k.h)),
            None => println!("ungapped {c} NULL valid=0"),
        }
        if let Some(l) = gap_lines.iter().find(|l| l.starts_with(&format!("gapped {c} "))) {
            println!("{l}");
        }
        if let Some(k) = &kbp[c] {
            match alpha_beta(reward, penalty, go, ge, k, gapped) {
                Some((al, be)) => println!("alphabeta {c} {} {}", g(al), g(be)),
                None => println!("alphabeta {c} unsupported"),
            }
        }
    }
    if let Some(e) = eff {
        for (c, x) in e.iter().enumerate() {
            println!("efflen {c} adj {} searchsp {}", x.length_adjustment, x.searchsp);
        }
    }
}
