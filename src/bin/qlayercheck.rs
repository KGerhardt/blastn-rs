//! qlayercheck: the query batches and context layout blastn would use for a
//! command line, as the digest's `P` lines show them (batch, context,
//! offset, length; tests/blastn/qlayer_gate.py compares them):
//!
//!   P  batch  context  offset  length
//!
//! With `$BATCH_SIZE` every batch is printed; with the batch-size mixer
//! only the first, since later sizes depend on the previous batch's
//! search (its saved ungapped extensions). No query splitting yet.

use blast_rs::batch::{Batcher, take_batch};
use blast_rs::blastn::{cli, frontend::{Program, Strand, Target, Task}, query_layer};
use blast_rs::{fasta, seqdb::SeqDb, subjects};
use std::io::Write;

fn die(e: impl std::fmt::Display) -> ! {
    eprintln!("qlayercheck: {e}");
    std::process::exit(2);
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let r = cli::resolve_or_exit(Program::Blastn, &argv);
    let (recs, _rep) = query_layer::read(&r.query, r.query_loc).unwrap_or_else(|e| die(e));
    let lo = query_layer::LayerOptions::from_resolved(&r);
    // GetDbTotalLength: the database's total length, or the -subject set's
    let total = match &r.target {
        Target::Db(name) => SeqDb::open(name).unwrap_or_else(|e| die(e)).totals().total_length,
        Target::Subject { path, range } => {
            let raw = fasta::read_file(std::path::Path::new(path)).unwrap_or_else(|e| die(e));
            let mut rep = subjects::ReadReport::default();
            let srecs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| die(e));
            let subs = subjects::build(&srecs, range.map(|x| (x.from, x.to)), r.lcase_masking).unwrap_or_else(|e| die(e));
            subjects::totals(&subs).total_length as i32 as i64
        }
    };
    let mega = matches!(r.task, Task::Megablast | Task::DcMegablast);
    let mut batcher = Batcher::new(mega, total).unwrap_or_else(|e| die(e));
    // batching reads whole records: full lengths; records dropped by
    // -query_loc are read but add nothing and are not in the batch
    let lens: Vec<usize> = recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    let mut size = batcher.first();
    let (mut at, mut batch) = (0usize, 0usize);
    while at < recs.len() {
        let n = take_batch(&lens[at..], size);
        if n == 0 {
            die("a batch size that reads nothing (CHUNK_SIZE 1000?)");
        }
        let kept: Vec<&query_layer::QueryRecord> = recs[at..at + n].iter().filter(|x| x.range.is_some()).collect();
        if !kept.is_empty() {
            let b = query_layer::build(&kept, &lo).unwrap_or_else(|e| die(e));
            // the digest prints from first_context (1 with -strand minus)
            let first = usize::from(r.strand == Strand::Minus);
            for (ci, c) in b.query.contexts.iter().enumerate().skip(first) {
                writeln!(out, "P\t{batch}\t{ci}\t{}\t{}", c.start, c.len).unwrap();
            }
            batch += 1;
        }
        at += n;
        if !batcher.is_fixed() {
            break;
        }
        size = batcher.next(0);
    }
}
