//! seed_fm: BLAST blastn's contiguous seeds for one query batch, found with
//! FM-indexes (src/seed_fm.rs), checked against an RMB_DIGEST file from
//! `blastn.digest` (same query, database and word size, `-dust no`,
//! `-num_threads 1`).
//!
//!   seed_fm <db prefix> <query fasta> <word_size> [digest.tsv]
//!           [--layout chunk|pack|volume] [--pack BASES] [--sample N]
//!           [--threads N] [--repeat N]
//!
//! The digest writes one line per word-finder call (subject chunk) with any
//! seed; they are compared in file order as (oid, seeds, seed_hash).
//! Also reports which simpler orders would have matched (the "subject
//! start position" hypothesis and refinements).

use blast_rs::{
    blastdb::NuclDb,
    digest::{self, mix},
    query::{Query, read_fasta},
    seed::{LutType, SeedParams},
    seed_fm::{FmDb, Layout, Seed, Stats, find_seeds},
};
use std::{env, process::exit, time::Instant};

/// (oid, count, hash) per chunk with seeds, in chunk order.
fn lines(idx: &FmDb, seeds: &[Seed]) -> Vec<(u32, u64, u64)> {
    let mut out: Vec<(u32, u32, u64, u64)> = Vec::new();
    for s in seeds {
        let oid = idx.chunks[s.chunk as usize].oid;
        if out.last().map(|l| l.0) != Some(s.chunk) {
            out.push((s.chunk, oid, 0, 0));
        }
        let l = out.last_mut().unwrap();
        l.2 += 1;
        l.3 = mix(mix(mix(l.3, oid), s.q_off), s.s_off);
    }
    out.into_iter().map(|l| (l.1, l.2, l.3)).collect()
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let mut pos = Vec::new();
    let (mut layout, mut sample, mut threads, mut pack, mut repeat) = ("pack".to_string(), 32usize, 4usize, 5_000_000usize, 1usize);
    let mut i = 1;
    while i < a.len() {
        match a[i].as_str() {
            "--layout" => { layout = a[i + 1].clone(); i += 1; }
            "--sample" => { sample = a[i + 1].parse().unwrap(); i += 1; }
            "--threads" => { threads = a[i + 1].parse().unwrap(); i += 1; }
            "--pack" => { pack = a[i + 1].parse().unwrap(); i += 1; }
            "--repeat" => { repeat = a[i + 1].parse().unwrap(); i += 1; }
            _ => pos.push(a[i].clone()),
        }
        i += 1;
    }
    if pos.len() < 3 {
        eprintln!("usage: seed_fm <db> <query.fa> <word_size> [digest] [--layout chunk|pack|volume] [--sample N] [--threads N]");
        exit(2);
    }
    let ws: usize = pos[2].parse().expect("word_size");
    let layout = match layout.as_str() {
        "chunk" => Layout::Chunk,
        "volume" => Layout::Volume,
        _ => Layout::Pack(pack),
    };

    let t = Instant::now();
    let db = NuclDb::open(&pos[0]).expect("open db");
    let t_open = t.elapsed();
    let t = Instant::now();
    let idx = FmDb::build(&db, layout, sample, threads);
    let t_build = t.elapsed();
    let bases: usize = (0..db.num_seqs()).map(|i| db.len(i)).sum();
    println!("index\t{layout:?} sample {sample}: {} seqs, {bases} bases, {} chunks, {} blocks, {} bytes ({:.3} B/base); open {t_open:.1?}, build {t_build:.1?} on {threads} threads",
             db.num_seqs(), idx.chunks.len(), idx.blocks.len(), idx.bytes(), idx.bytes() as f64 / bases.max(1) as f64);

    let seqs = read_fasta(&pos[1]).expect("read query");
    let q = Query::from_seqs(&seqs);
    let p = SeedParams::for_query(&q, ws);
    let mut st = Stats::default();
    let t = Instant::now();
    let mut seeds = Vec::new();
    for _ in 0..repeat {
        st = Stats::default();
        seeds = find_seeds(&db, &idx, &q, &p, &mut st);
    }
    let t_seed = t.elapsed() / repeat as u32;
    println!("query\tqlen {}, {:?} table, word {} lut {} step {}, {:?}", q.blast_len(), p.table, p.word_size, p.lut, p.step, p.extender);
    println!("seeding\t{t_seed:.2?} (words {:.2?}, search+locate {:.2?}, extend+sort {:.2?}); windows {}, keys {}, found {}, occurrences {} (max {}), LF search {}, located {}, LF locate {}, candidates {}, seeds {}",
             st.t_words, st.t_search, st.t_extend, st.windows, st.keys, st.keys_found, st.occurrences, st.max_occ,
             st.fm.lf_search, st.fm.located, st.fm.lf_locate, st.candidates, st.seeds);

    let ours = lines(&idx, &seeds);
    let Some(dpath) = pos.get(3) else { return };
    let d = digest::read(dpath).expect("read digest");
    let theirs: Vec<(u32, u64, u64)> = d.lines.iter().map(|l| (l.oid, l.seeds, l.seed_hash)).collect();
    let mut bad = Vec::new();
    if let Some(l) = d.lines.iter().find(|l| l.qlen as usize != q.blast_len()) {
        bad.push(format!("query length: ours {}, BLAST {}", q.blast_len(), l.qlen));
    }
    // one query batch: batch numbers go up only at a subject's later chunks
    if ours.len() != theirs.len() {
        bad.push(format!("calls with seeds: ours {}, BLAST {}", ours.len(), theirs.len()));
    }
    for (k, (x, y)) in ours.iter().zip(&theirs).enumerate() {
        if x != y {
            bad.push(format!("call {k}: ours (oid, seeds, hash) {x:?}, BLAST {y:?}"));
        }
    }

    // alternative orders, for the hypothesis
    let chain_desc = p.table == LutType::Mb;
    let variant = |key: &dyn Fn(&Seed) -> (u32, u32, i64)| {
        let mut v = seeds.clone();
        v.sort_by_key(|s| key(s));
        let l = lines(&idx, &v);
        l.iter().zip(&theirs).filter(|(x, y)| x == y).count()
    };
    let chain = |q: u32| if chain_desc { -(q as i64) } else { q as i64 };
    let v_s_qasc = variant(&|s| (s.chunk, s.s_off, s.q_off as i64));
    let v_s_chain = variant(&|s| (s.chunk, s.s_off, chain(s.q_off)));
    let v_p_qrep = variant(&|s| (s.chunk, s.p, chain(s.q_off)));
    let v_diag = variant(&|s| (s.chunk, s.s_off, s.q_off as i64 - s.s_off as i64));
    // the exact key from the reported offsets alone: scan cell, then diagonal
    let st = p.step as u32;
    let v_cell_diag = variant(&|s| (s.chunk, s.s_off.div_ceil(st), chain(s.q_off) - chain(s.s_off)));
    // sorted by start position within each (whole) subject: chunks merged
    let unchunked = {
        let mut v: Vec<(u32, u32, u32)> = Vec::new();
        for s in &seeds {
            let c = &idx.chunks[s.chunk as usize];
            v.push((c.oid, c.offset + s.s_off, s.q_off));
        }
        v.sort();
        v.dedup();
        let mut l: Vec<(u32, u64, u64)> = Vec::new();
        for (oid, s, qq) in v {
            if l.last().map(|x| x.0) != Some(oid) {
                l.push((oid, 0, 0));
            }
            let x = l.last_mut().unwrap();
            x.1 += 1;
            x.2 = mix(mix(mix(x.2, oid), qq), s);
        }
        l.iter().zip(&theirs).filter(|(x, y)| x == y).count()
    };
    let n = theirs.len();
    println!("orders\tof {n} BLAST calls, matching: exact key {}; (chunk, s_off, q asc) {v_s_qasc}; (chunk, s_off, chain q) {v_s_chain}; (chunk, p, chain on reported q) {v_p_qrep};  (chunk, s_off, diag) {v_diag}; (chunk, ⌈s_off/step⌉, chain diag) {v_cell_diag}; (subject, global s, q asc; no chunks) {unchunked}",
             n - bad.len().min(n));
    if bad.is_empty() {
        println!("RESULT\tidentical ({} calls, {} seeds)", ours.len(), seeds.len());
    } else {
        println!("RESULT\tDIFFERENT");
        bad.iter().take(10).for_each(|s| println!("  {s}"));
        exit(1);
    }
}
