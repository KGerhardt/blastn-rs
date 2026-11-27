//! Prints the query batches and context layout blastn would use for a
//! command line, in the form of the digest's `P` lines:
//!
//!   P  batch  context  offset  length
//!
//! Setups are numbered as in the digest, one per batch or per chunk of a
//! split batch. With `$BATCH_SIZE` every batch is printed. Otherwise the next
//! batch size depends on the search, so batches are only followed while the
//! previous one was split, since its chunks report 0 extensions.

use blast_rs::query::batch::{Batcher, take_batch};
use blast_rs::{cli, cli::frontend::{Program, Strand, Target, Task}, query::layer as query_layer};
use blast_rs::{seq::fasta, db::seqdb::SeqDb, db::subjects};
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
    // GetDbTotalLength, for the database or the -subject set.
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
    // Batching counts full record lengths. Records dropped by -query_loc are
    // read but count as 0 and are not in the batch.
    let lens: Vec<usize> = recs.iter().map(|x| if x.range.is_some() { x.residues.len() } else { 0 }).collect();
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    let mut size = batcher.first();
    let (mut at, mut setup) = (0usize, 0usize);
    let chunk = blast_rs::query::batch::chunk_size(mega).unwrap_or_else(|e| die(e));
    let overlap = query_layer::overlap_size().unwrap_or_else(|e| die(e));
    while at < recs.len() {
        let n = take_batch(&lens[at..], size);
        if n == 0 {
            die("a batch size that reads nothing (CHUNK_SIZE 1000?)");
        }
        let kept: Vec<&query_layer::QueryRecord> = recs[at..at + n].iter().filter(|x| x.range.is_some()).collect();
        let mut split = false;
        if !kept.is_empty() {
            // The digest starts at first_context, which is 1 with -strand minus.
            let first = usize::from(r.strand == Strand::Minus);
            let lens: Vec<usize> = kept.iter().map(|x| x.len()).collect();
            let plan = query_layer::plan_chunks(&lens, chunk, overlap, r.core.gapped_calculation);
            let batches = match &plan {
                None => vec![query_layer::build(&kept, &lo).unwrap_or_else(|e| die(e))],
                Some(chunks) => {
                    split = true;
                    let stored: Vec<Vec<(u32, u32)>> = kept
                        .iter()
                        .map(|x| query_layer::stored_masks(x, &lo))
                        .collect::<Result<_, _>>()
                        .unwrap_or_else(|e| die(e));
                    chunks
                        .iter()
                        .map(|c| query_layer::build_chunk(&kept, &stored, c, &lo).unwrap_or_else(|e| die(e)))
                        .collect()
                }
            };
            for b in batches {
                for (ci, c) in b.query.contexts.iter().enumerate().skip(first) {
                    writeln!(out, "P\t{setup}\t{ci}\t{}\t{}", c.start, c.len).unwrap();
                }
                if std::env::var_os("QLAYER_MASKS").is_some() {
                    for (qi, m) in b.masks.iter().enumerate() {
                        writeln!(out, "K\t{setup}\t{qi}\t{m:?}").unwrap();
                    }
                }
                setup += 1;
            }
        }
        at += n;
        if !batcher.is_fixed() && !split {
            break;
        }
        size = batcher.next(0);
    }
}
