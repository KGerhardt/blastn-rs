//! ungapped: run seeding and the ungapped stage for one rmblastn call and
//! prove both identical to BLAST's, given an RMB_DIGEST file with parameter
//! lines.
//!
//!   ungapped <db prefix> <query fasta> <word_size> <digest.tsv>
//!            [--params <BLASTMAT dir> <matrix> <gapopen> <gapextend> <xdrop_ungap> <min_raw_gapped_score>]
//!
//! Without --params the matrix and each context's cutoff and X-drop come
//! from the digest (BLAST's values). With --params they are derived from the
//! call's arguments (`params`, `matrix`), checked against the digest, and
//! used for the run. Batching uses this stage's own saved-extension counts.

use blast_rs::{
    batch::{BatchSizeMixer, take_batch},
    blastdb::NuclDb,
    digest::{self, Line, mix},
    query::{Query, read_fasta},
    matrix::NuclMatrix,
    params::{self, Scoring},
    seed::{self, LibIndex, SeedParams},
    ungapped::{self, UngappedParams},
};
use std::{collections::{BTreeMap, BTreeSet}, env, process::exit, time::{Duration, Instant}};

#[derive(Default, Debug, PartialEq, Eq)]
struct Subject {
    seeds: u64,
    seed_hash: u64,
    exts: u64,
    ext_hash: u64,
    saved: u64,
}

fn main() {
    let a: Vec<String> = env::args().collect();
    if !(a.len() == 5 || (a.len() == 12 && a[5] == "--params")) {
        eprintln!("usage: ungapped <db prefix> <query fasta> <word_size> <digest.tsv> [--params <BLASTMAT dir> <matrix> <gapopen> <gapextend> <xdrop_ungap> <min_raw_gapped_score>]");
        exit(2);
    }
    let derived = (a.len() == 12).then(|| {
        let n = |i: usize| a[i].parse::<i32>().expect("number");
        let m = NuclMatrix::read(format!("{}/{}", a[6], a[7])).expect("read matrix");
        (a[7].clone(), m, n(8), n(9), n(10), n(11))
    });
    let word_size: usize = a[3].parse().expect("word_size");
    let db = NuclDb::open(&a[1]).expect("open db");
    let idx = LibIndex::build(&db);
    let seqs = read_fasta(&a[2]).expect("read query");
    let lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    let db_len: usize = (0..db.num_seqs()).map(|i| db.len(i)).sum();
    let avg_len = (db_len / db.num_seqs().max(1)) as i64;
    let mut param_diffs = 0usize;
    let dg = digest::read(&a[4]).expect("read digest");

    let mut by_batch: BTreeMap<u32, Vec<&Line>> = BTreeMap::new();
    for l in &dg.lines {
        by_batch.entry(l.batch).or_default().push(l);
    }

    let mut mixer = BatchSizeMixer::for_db(db_len as i64);
    let mut size = mixer.batch_size(None);
    let (mut next, mut b, mut ok) = (0, 0u32, true);
    let (mut t_seed, mut t_ext, mut n_hits, mut n_ext, mut n_saved) = (Duration::ZERO, Duration::ZERO, 0, 0, 0);
    while next < seqs.len() {
        let n = take_batch(&lens[next..], size);
        let q = Query::from_seqs(&seqs[next..next + n]);
        next += n;
        let sp = SeedParams::for_query(&q, word_size);

        // BLAST's parameters for this batch
        let params: Vec<_> = dg.params.iter().filter(|p| p.batch == b).collect();
        let Some((_, m)) = dg.matrices.iter().find(|(mb, _)| *mb == b) else {
            println!("batch {b}: no parameter lines in the digest (old binary?)");
            exit(1);
        };
        let ctx_ok = params.len() == q.contexts.len()
            && params.iter().zip(&q.contexts).all(|(p, c)| p.query_offset as usize == c.start && p.query_length as usize == c.len);
        if !ctx_ok {
            println!("batch {b}: contexts differ from BLAST's P lines");
            ok = false;
            break;
        }
        let mut matrix = [[0i32; 16]; 16];
        for i in 0..16 {
            matrix[i].copy_from_slice(&m[16 * i..16 * i + 16]);
        }
        let mut up = UngappedParams {
            matrix,
            x_dropoff: params.iter().map(|p| p.x_dropoff).collect(),
            cutoff: params.iter().map(|p| p.cutoff_score).collect(),
        };
        if let Some((name, nm, go, ge, xu, mrg)) = &derived {
            let sc = Scoring { matrix_name: name, matrix: nm, gap_open: *go, gap_extend: *ge,
                               xdrop_ungap: *xu, min_raw_gapped_score: *mrg };
            let cp = params::derive(&sc, &q, avg_len);
            if nm.m != up.matrix {
                param_diffs += 1;
                println!("batch {b}: derived matrix differs");
            }
            for (c, p) in params.iter().enumerate() {
                if (cp.cutoff[c], cp.x_dropoff[c]) != (p.cutoff_score, p.x_dropoff) {
                    param_diffs += 1;
                    if param_diffs <= 5 {
                        println!("batch {b} context {c} (len {}): derived cutoff {} xdrop {}, BLAST {} {}",
                                 q.contexts[c].len, cp.cutoff[c], cp.x_dropoff[c], p.cutoff_score, p.x_dropoff);
                    }
                }
            }
            up = UngappedParams { matrix: nm.m, x_dropoff: cp.x_dropoff, cutoff: cp.cutoff };
        }

        let t = Instant::now();
        let hits = seed::find_hits(&db, &idx, &q, &sp);
        t_seed += t.elapsed();
        let t = Instant::now();
        let exts = ungapped::run_batch(&db, &q, &sp, &up, &hits);
        t_ext += t.elapsed();
        let saved = exts.iter().filter(|e| e.saved).count();
        (n_hits, n_ext, n_saved) = (n_hits + hits.len(), n_ext + exts.len(), n_saved + saved);

        let mut ours: BTreeMap<u32, Subject> = BTreeMap::new();
        for h in &hits {
            let s = ours.entry(h.oid).or_default();
            s.seeds += 1;
            s.seed_hash = mix(mix(mix(s.seed_hash, h.oid), h.q_off), h.s_off);
        }
        for e in &exts {
            let s = ours.entry(e.oid).or_default();
            s.exts += 1;
            s.saved += e.saved as u64;
            let mut x = s.ext_hash;
            for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length, e.score] {
                x = mix(x, v as u32);
            }
            s.ext_hash = x;
        }
        let theirs: BTreeMap<u32, Subject> = by_batch.get(&b).map_or(BTreeMap::new(), |v| {
            v.iter().map(|l| (l.oid, Subject { seeds: l.seeds, seed_hash: l.seed_hash, exts: l.exts,
                                               ext_hash: l.ext_hash, saved: l.saved })).collect()
        });
        let mut bad_seed = Vec::new();
        let mut bad_ext = Vec::new();
        for oid in ours.keys().chain(theirs.keys()).collect::<BTreeSet<_>>() {
            let (x, y) = (ours.get(oid), theirs.get(oid));
            let (xs, ys) = (x.map(|s| (s.seeds, s.seed_hash)), y.map(|s| (s.seeds, s.seed_hash)));
            if xs != ys {
                bad_seed.push(*oid);
            } else if x.map(|s| (s.exts, s.ext_hash, s.saved)) != y.map(|s| (s.exts, s.ext_hash, s.saved)) {
                bad_ext.push((*oid, x.map(|s| (s.exts, s.saved)), y.map(|s| (s.exts, s.saved))));
            }
        }
        print!("batch {b}\tqlen {} {:?}/{:?} lut {}: {} hits, {} extensions, {} saved (cutoffs {:?}, xdrop {:?})",
               q.blast_len(), sp.table, sp.extender, sp.lut, hits.len(), exts.len(), saved,
               up.cutoff.iter().collect::<BTreeSet<_>>(), up.x_dropoff.iter().collect::<BTreeSet<_>>());
        if bad_seed.is_empty() && bad_ext.is_empty() {
            println!("  identical");
        } else {
            println!("  DIFFER: seeds in {} subjects, extensions in {}", bad_seed.len(), bad_ext.len());
            bad_seed.iter().take(3).for_each(|o| println!("    seeds differ, oid {o}"));
            bad_ext.iter().take(8).for_each(|(o, x, y)| println!("    oid {o}: ours (exts, saved) {x:?}, BLAST {y:?}"));
            ok = false;
            break;
        }
        size = mixer.batch_size(Some(saved as i32));
        b += 1;
    }
    if ok && by_batch.keys().any(|&k| k >= b) {
        println!("  BLAST has lines for batch {} we never ran", by_batch.keys().last().unwrap());
        ok = false;
    }
    println!("totals\t{n_hits} hits, {n_ext} extensions, {n_saved} saved; seeding {t_seed:.1?}, ungapped {t_ext:.1?}");
    if derived.is_some() {
        println!("params\t{param_diffs} parameter differences from BLAST's");
        ok &= param_diffs == 0;
    }
    println!("RESULT\t{}", if ok { "identical (seeds and extensions, every subject)" } else { "DIFFERENT" });
    exit(if ok { 0 } else { 1 });
}
