//! gbench: measure the gapped stage on one single-batch call.
//!
//!   gbench <db prefix> <query fasta> <word_size> <digest.tsv> [once]
//!
//! With `once`, one timed pass and no shape report (for callgrind).
//!
//! Runs seeding and the ungapped stage (BLAST's parameters from the digest),
//! then times the gapped stage over every subject and reports the shape of
//! its DPs: rows, cells and band width per DP, and where the best score sits.

use blast_rs::{
    blastdb::NuclDb,
    digest,
    gapped::{self, GappedParams, InitHsp},
    query::{Query, read_fasta},
    seed::{self, LibIndex, SeedParams},
    ungapped::{self, UngappedParams},
};
use std::{collections::BTreeMap, env, time::Instant};

fn pct(v: &mut [u32], ps: &[f64]) -> Vec<u32> {
    v.sort_unstable();
    ps.iter().map(|p| v[((v.len() - 1) as f64 * p) as usize]).collect()
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let w: usize = a[3].parse().unwrap();
    let db = NuclDb::open(&a[1]).unwrap();
    let idx = LibIndex::build(&db);
    let q = Query::from_seqs(&read_fasta(&a[2]).unwrap());
    let dg = digest::read(&a[4]).unwrap();
    let mut matrix = [[0i32; 16]; 16];
    let m0 = &dg.matrices[0].1;
    for i in 0..16 { matrix[i].copy_from_slice(&m0[16 * i..16 * i + 16]); }
    let ps: Vec<_> = dg.params.iter().filter(|p| p.batch == 0).collect();
    let up = UngappedParams { matrix, x_dropoff: ps.iter().map(|p| p.x_dropoff).collect(),
                              cutoff: ps.iter().map(|p| p.cutoff_score).collect() };
    let sp = SeedParams::for_query(&q, w);
    let hits = seed::find_hits(&db, &idx, &q, &sp);
    let exts = ungapped::run_batch(&db, &q, &sp, &up, &hits);
    let g = &dg.gapped[0];
    let gp = GappedParams { min_diag_separation: g.min_diag_separation,
                            ..GappedParams::new(&matrix, g.gap_open, g.gap_extend, g.x_dropoff, g.cutoff_lo, q.contexts.len()) };
    let mut by_oid: BTreeMap<u32, Vec<InitHsp>> = BTreeMap::new();
    for e in exts.iter().filter(|e| e.saved) {
        by_oid.entry(e.oid).or_default().push(InitHsp::from(e));
    }
    let mut ws = gapped::Workspace::default();
    let mut best = f64::MAX;
    let (mut n_try, mut n_hsp) = (0, 0);
    let reps = if a.get(5).map(String::as_str) == Some("once") { 1 } else { 5 };
    for _ in 0..reps {
        let t = Instant::now();
        (n_try, n_hsp) = (0, 0);
        for (oid, inits) in &by_oid {
            let mut v = inits.clone();
            let (tr, h) = gapped::run_subject::<false>(&mut ws, &gp, &q, db.bases(*oid as usize), &mut v);
            n_try += tr.len();
            n_hsp += h.len();
        }
        best = best.min(t.elapsed().as_secs_f64());
    }
    println!("stage: {} subjects, {} initial HSPs, {n_try} gapped extensions, {n_hsp} HSPs; best of 5 {:.3} s",
             by_oid.len(), by_oid.values().map(|v| v.len()).sum::<usize>(), best);

    if reps == 1 {
        return;
    }
    // shape: every DP with counters, plus the scores of each extension
    let mut scores = Vec::new();
    for (oid, inits) in &by_oid {
        let mut v = inits.clone();
        let (tr, _) = gapped::run_subject::<true>(&mut ws, &gp, &q, db.bases(*oid as usize), &mut v);
        scores.extend(tr.iter().map(|t| t.score));
    }
    let runs = &ws.stats.runs;
    let cells: u64 = runs.iter().map(|r| r.1 as u64).sum();
    println!("DPs: {} ({} per extension); cells {} total, {:.0} ns/cell over the stage",
             runs.len(), runs.len() as f64 / n_try as f64, cells, best * 1e9 / cells as f64);
    let ps = [0.1, 0.5, 0.9, 0.99, 1.0];
    let col = |f: &dyn Fn(&(u32, u32, u32, u32)) -> u32| pct(&mut runs.iter().map(f).collect::<Vec<_>>(), &ps);
    println!("percentiles {ps:?}");
    println!("  rows per DP     {:?}", col(&|r| r.0));
    println!("  cells per DP    {:?}", col(&|r| r.1));
    println!("  widest row      {:?}", col(&|r| r.2));
    println!("  cells per row   {:?}", col(&|r| if r.0 > 0 { r.1 / r.0 } else { 0 }));
    println!("  rows after best {:?}", col(&|r| r.0 - r.3));
    let tail: u64 = runs.iter().map(|r| if r.0 > 0 { (r.0 - r.3) as u64 * (r.1 / r.0) as u64 } else { 0 }).sum();
    println!("  cells after the best row (approx.): {:.0}%", 100.0 * tail as f64 / cells as f64);
    let cut = gp.cutoff[0];
    let pass = scores.iter().filter(|&&s| s >= cut).count();
    let mut sc: Vec<u32> = scores.iter().map(|&s| s.max(0) as u32).collect();
    println!("extension scores {:?} (cutoff {cut}); {pass} of {} reach it", pct(&mut sc, &ps), scores.len());
}
