//! compat_run: RepeatMasker's batches of a genome, searched against one
//! library in parallel (`compat`), one rmblastn-equivalent call per batch.
//!
//!   compat_run <genome.fa> <db prefix> <BLASTMAT dir> <out dir> <threads> <rmblastn args...>
//!
//! Writes `<out dir>/batch-<n>.fa` (the batch's query FASTA as RepeatMasker
//! writes it, sequence letters as blastna prints them) and
//! `<out dir>/batch-<n>.tsv` (the call's tabular output), n from 1.
//! With COMPAT_QUERIES=<dir>, batch n's queries are read from
//! `<dir>/batch-<n>.fa` instead (the batch as earlier stages masked it),
//! and, where `<dir>/batch-<n>.args` exists (one argument per line), its
//! parameters from those rmblastn arguments (RepeatMasker picks matrices
//! by batch GC).

use blast_rs::{
    compat::{self, FRAGMENT_LENGTH, OVERLAP_LENGTH},
    query::{read_fasta, read_fasta_titles},
    search::{Library, SearchParams},
};
use std::{env, fs, process::exit, time::Instant};

const LETTER: &[u8; 16] = b"ACGTRYMKWSBDHVN-";

fn main() {
    let a: Vec<String> = env::args().collect();
    if a.len() < 6 {
        eprintln!("usage: compat_run <genome.fa> <db prefix> <BLASTMAT dir> <out dir> <threads> <rmblastn args...>");
        exit(2);
    }
    let p = SearchParams::from_rmblastn_args(&a[6..], &a[3]).unwrap_or_else(|e| {
        eprintln!("rmblastn arguments: {e}");
        exit(2);
    });
    let threads: usize = a[5].parse().expect("threads");
    let t = Instant::now();
    let lib = Library::open(&a[2]).expect("open library");
    let t_lib = t.elapsed();
    let seqs = read_fasta(&a[1]).expect("read genome");
    let titles = read_fasta_titles(&a[1]).expect("read genome titles");
    // RepeatMasker's IDs and descriptions: /\s*(\S+)\s*(.*)/
    let split: Vec<(&[u8], &[u8])> = titles.iter().map(|t| {
        let t = t.trim_ascii_start();
        let n = t.iter().position(|c| c.is_ascii_whitespace()).unwrap_or(t.len());
        (&t[..n], t[n..].trim_ascii_start())
    }).collect();
    let ids: Vec<&[u8]> = split.iter().map(|s| s.0).collect();
    let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();

    let batches = compat::batches(&qs, FRAGMENT_LENGTH, OVERLAP_LENGTH);
    let queries: Vec<Vec<Vec<u8>>> = match env::var("COMPAT_QUERIES") {
        Ok(dir) => (1..=batches.len()).map(|n| read_fasta(format!("{dir}/batch-{n}.fa")).expect("batch queries")).collect(),
        Err(_) => batches.iter().map(|b| b.queries(&qs).into_iter().map(|q| q.to_vec()).collect()).collect(),
    };
    let per_batch: Vec<Option<SearchParams>> = (1..=batches.len()).map(|n| {
        let dir = env::var("COMPAT_QUERIES").ok()?;
        let text = fs::read_to_string(format!("{dir}/batch-{n}.args")).ok()?;
        let args: Vec<&str> = text.lines().collect();
        Some(SearchParams::from_rmblastn_args(&args, &a[3]).expect("batch arguments"))
    }).collect();
    let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("thread pool");
    let t = Instant::now();
    let hits = pool.install(|| compat::search(&lib, &queries, |k| per_batch[k].as_ref().unwrap_or(&p)));
    let t_search = t.elapsed();

    let out = &a[4];
    fs::create_dir_all(out).expect("out dir");
    let mut rows = 0usize;
    for (k, ((b, h), bq)) in batches.iter().zip(&hits).zip(&queries).enumerate() {
        let (mut fa, mut fa_n) = (Vec::new(), 0);
        for pc in &b.pieces {
            fa.push(b'>');
            fa.extend_from_slice(&pc.query_id(ids[pc.seq]));
            let desc = split[pc.seq].1;
            if !desc.is_empty() {
                fa.push(b' ');
                fa.extend_from_slice(desc);
            }
            fa.push(b'\n');
            let s = &bq[fa_n];
            fa_n += 1;
            for ch in s.chunks(50) {
                fa.extend(ch.iter().map(|&c| LETTER[c as usize]));
                fa.push(b'\n');
            }
        }
        fs::write(format!("{out}/batch-{}.fa", k + 1), fa).expect("write batch");
        let mut tsv = Vec::new();
        compat::write_tabular(&mut tsv, &lib, &ids, std::slice::from_ref(b), std::slice::from_ref(bq),
                              std::slice::from_ref(h));
        rows += tsv.iter().filter(|&&c| c == b'\n').count();
        fs::write(format!("{out}/batch-{}.tsv", k + 1), tsv).expect("write output");
    }
    println!("{} batches, {} rows; library {:.2?}, search {:.2?} on {threads} threads", batches.len(), rows, t_lib,
             t_search);
}
