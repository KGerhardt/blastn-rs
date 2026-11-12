//! paramcheck: a blastn command line's derived search parameters for the
//! first query batch, as the digest's P / E / EP / G lines show them
//! (tests/blastn/params_gate.py normalises BLAST's lines to this form):
//!
//!   P  context cutoff x_dropoff length
//!   E  context length eff_searchsp length_adjustment valid hit_cutoff lambda K logK H
//!   EP gap_x_dropoff_final round_down
//!   G  gap_x_dropoff hit_cutoff_min hit_cutoff_max
//!
//! With SCORES=<file> of `sstrand<TAB>score` rows (BLAST's
//! `-outfmt "6 sstrand score"` for a single query), also one row per score:
//!
//!   R  sstrand score evalue bitscore    (tabular formatting)
//!
//! Supports `-subject` and a single query batch (the gate's queries are
//! short); no masking (pass `-dust no`), the query read as plain FASTA.

use blast_rs::{cli, cli::frontend::{Program, Strand, Target}, cli::options::fmt_g17 as g};
use blast_rs::{scoring::params, query, db::subjects};

fn fail(e: String) -> ! {
    eprintln!("BLAST error: {e}");
    std::process::exit(2);
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let r = cli::resolve_or_exit(Program::Blastn, &argv);
    // the one FASTA reader; each record's bases in blastna
    let seqs: Vec<Vec<u8>> = blast_rs::seq::fasta::read_file(std::path::Path::new(&r.query))
        .unwrap_or_else(|e| fail(e))
        .iter()
        .map(|rec| rec.lines.concat().into_iter().filter(|b| !b.is_ascii_whitespace()).map(query::encode).collect())
        .collect();
    let (plus, minus) = match r.strand {
        Strand::Both => (true, true),
        Strand::Plus => (true, false),
        Strand::Minus => (false, true),
    };
    let q = query::Query::from_seqs_strands(&seqs, plus, minus);
    let Target::Subject { path, range } = &r.target else { fail("paramcheck supports -subject only".into()) };
    let raw = blast_rs::seq::fasta::read_file(std::path::Path::new(path)).unwrap_or_else(|e| fail(e));
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| fail(e));
    let loc = range.map(|x| (x.from, x.to));
    let subj = subjects::build(&recs, loc, r.lcase_masking).unwrap_or_else(|e| fail(e));
    let t = subjects::totals(&subj);

    let mat;
    let matrix = match &r.core.matrix {
        Some(name) => {
            let dir = std::env::var("BLASTMAT").unwrap_or_else(|_| ".".into());
            mat = blast_rs::scoring::matrix::NuclMatrix::read(std::path::Path::new(&dir).join(name))
                .unwrap_or_else(|e| fail(e.to_string()));
            Some((name.as_str(), &mat))
        }
        None => None,
    };
    let sc = params::Scoring::from_core(&r.core, matrix);
    let space = params::SearchSpace {
        avg_subject_len: t.avg_len as i64,
        dbsize: r.core.db_length,
        searchsp: r.core.searchsp_eff,
        warts_and_all: r.warts_and_all,
        ..params::SearchSpace::new(t.used_total_length, t.used_num_seqs)
    };
    let bp = params::derive_batch(&sc, &params::query_contexts(&q), &space).unwrap_or_else(|e| fail(e));
    let n = q.contexts.len();
    // BLAST's first_context: 1 for -strand minus
    let first = (r.strand == Strand::Minus) as usize;
    for c in first..n {
        println!("P\t{c}\t{}\t{}\t{}", bp.context.cutoff[c], bp.context.x_dropoff[c], q.contexts[c].len);
    }
    for c in first..n {
        // the E line shows the gapped block (none for an ungapped search)
        let k = bp.stats.karlin[c].filter(|_| sc.gapped).map_or(["0".to_string(), "0".into(), "0".into(), "0".into()],
                                          |k| [g(k.lambda), g(k.k), g(k.log_k), g(k.h)]);
        println!("E\t{c}\t{}\t{}\t{}\t{}\t{}\t{}", q.contexts[c].len, bp.stats.eff_searchsp[c],
                 bp.stats.length_adjustment[c], bp.context.valid[c] as i32, bp.hit_cutoff[c], k.join("\t"));
    }
    println!("EP\t{}\t{}", bp.gap_x_dropoff_final, bp.round_down as i32);
    // over every context, as the G line's instrumentation reads them
    let (lo, hi) = (bp.hit_cutoff[first..].iter().min().unwrap(), bp.hit_cutoff[first..].iter().max().unwrap());
    println!("G\t{}\t{lo}\t{hi}", bp.gap_x_dropoff);
    if let Ok(path) = std::env::var("SCORES") {
        let text = std::fs::read_to_string(path).unwrap_or_else(|e| fail(e.to_string()));
        for line in text.lines().filter(|l| !l.is_empty()) {
            let (strand, score) = line.split_once('\t').unwrap();
            let score: i32 = score.trim().parse().unwrap();
            let c = (strand == "minus") as usize;   // single query: context 0 plus, 1 minus
            let k = bp.stats.karlin[c].as_ref();
            let e = params::evalue(k, score, bp.stats.eff_searchsp[c], bp.round_down);
            println!("R\t{strand}\t{score}\t{}\t{}", blast_rs::output::tabular_evalue(e),
                     blast_rs::output::tabular_bit_score(params::bit_score(k, score)));
        }
    }
}
