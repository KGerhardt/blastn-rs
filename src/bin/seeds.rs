//! seeds: find rmblastn's word hits for one call and, given an RMB_DIGEST
//! file from the instrumented rmblastn, prove them identical to BLAST's.
//!
//!   seeds <db prefix> <query fasta> <word_size> [digest.tsv]
//!
//! Query sequences are batched as rmblastn batches them. The batch sizes
//! after the first depend on saved ungapped extensions, which this stage
//! doesn't compute; they're taken from the digest's `saved` column.

use blast_rs::{
    batch::{BatchSizeMixer, take_batch},
    blastdb::NuclDb,
    digest::{self, Line, mix},
    query::{Query, read_fasta},
    seed::{self, Hit, LibIndex, SeedParams},
};
use std::{collections::BTreeMap, env, process::exit, time::{Duration, Instant}};

/// Per-subject (count, hash) of hits, for subjects with any hit.
fn digest_hits(hits: &[Hit]) -> BTreeMap<u32, (u64, u64)> {
    let mut m: BTreeMap<u32, (u64, u64)> = BTreeMap::new();
    for h in hits {
        let e = m.entry(h.oid).or_default();
        e.0 += 1;
        e.1 = mix(mix(mix(e.1, h.oid), h.q_off), h.s_off);
    }
    m
}

fn main() {
    let a: Vec<String> = env::args().collect();
    if a.len() < 4 {
        eprintln!("usage: seeds <db prefix> <query fasta> <word_size> [digest.tsv]");
        exit(2);
    }
    let word_size: usize = a[3].parse().expect("word_size");

    let t = Instant::now();
    let db = NuclDb::open(&a[1]).expect("open db");
    let idx = LibIndex::build(&db);
    let t_idx = t.elapsed();
    let seqs = read_fasta(&a[2]).expect("read query");
    let lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    let db_len: usize = (0..db.num_seqs()).map(|i| db.len(i)).sum();
    println!("library\t{} seqs, {} bases; read + index {:.1?}", db.num_seqs(), db_len, t_idx);
    println!("query\t{} seqs, {} bases", seqs.len(), lens.iter().sum::<usize>());

    // BLAST's digest lines, grouped by batch
    let blast: Option<Vec<Vec<Line>>> = a.get(4).map(|p| {
        let mut by: Vec<Vec<Line>> = Vec::new();
        for l in digest::read(p).expect("read digest").lines {
            let b = l.batch as usize;
            if by.len() <= b {
                by.resize(b + 1, Vec::new());
            }
            by[b].push(l);
        }
        by
    });

    let mut mixer = BatchSizeMixer::for_db(db_len as i64);
    let mut size = mixer.batch_size(None);
    let (mut next, mut b, mut total, mut t_seed, mut ok) = (0, 0, 0, Duration::ZERO, true);
    while next < seqs.len() {
        let n = take_batch(&lens[next..], size);
        let q = Query::from_seqs(&seqs[next..next + n]);
        let p = SeedParams::for_query(&q, word_size);
        let t = Instant::now();
        let hits = seed::find_hits(&db, &idx, &q, &p);
        t_seed += t.elapsed();
        total += hits.len();
        print!("batch {b}\tseqs {}..{} (size {size}), qlen {}, {:?} table, word {} lut {} step {}, {:?}: {} hits",
               next, next + n, q.blast_len(), p.table, p.word_size, p.lut, p.step, p.extender, hits.len());
        next += n;

        let Some(blast) = &blast else {
            println!();
            size = mixer.batch_size(None);
            b += 1;
            continue;
        };
        let theirs: &[Line] = blast.get(b).map_or(&[], |v| v.as_slice());
        let ours = digest_hits(&hits);
        let mut bad = Vec::new();
        if theirs.iter().any(|l| l.qlen as usize != q.blast_len()) {
            bad.push(format!("query length: ours {}, BLAST {}", q.blast_len(), theirs[0].qlen));
        }
        let want: BTreeMap<u32, (u64, u64)> =
            theirs.iter().map(|l| (l.oid, (l.seeds, l.seed_hash))).collect();
        for oid in ours.keys().chain(want.keys()).collect::<std::collections::BTreeSet<_>>() {
            let (x, y) = (ours.get(oid), want.get(oid));
            if x != y {
                bad.push(format!("oid {oid}: ours {x:?}, BLAST {y:?} (count, hash)"));
            }
        }
        if bad.is_empty() {
            println!("  identical over {} subjects", ours.len());
        } else {
            println!("  DIFFER in {} subjects", bad.len());
            bad.iter().take(10).for_each(|s| println!("    {s}"));
            println!("    (rerun rmblastn with RMB_DUMP_OID=<oid> to see one subject's records)");
            ok = false;
            break;
        }
        let saved: u64 = theirs.iter().map(|l| l.saved).sum();
        size = mixer.batch_size(Some(saved as i32));
        b += 1;
    }
    println!("hits\t{total} in {t_seed:.1?}");
    if let Some(blast) = &blast {
        // batches without any seed leave no lines, so BLAST may list fewer
        if ok && blast.len() > b {
            println!("  BLAST has lines for {} batches, we ran {b}", blast.len());
            ok = false;
        }
        println!("RESULT\t{}", if ok { "identical (same hits, same order, every subject)" } else { "DIFFERENT" });
        exit(if ok { 0 } else { 1 });
    }
}
