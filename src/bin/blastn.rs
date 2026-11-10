//! blastn: blast-rs's general blastn (docs/blastn_plan.md). So far the
//! front end: BLAST 2.17's command line, task defaults and option checks,
//! with BLAST's verdicts and exit codes. Accepted command lines stop with
//! an error until the search engine is ported (milestones M1-M6).
//!
//! With `BLAST_RS_DIGEST=<path>`, appends the resolved options in the
//! format of the instrumented BLAST's `O` line (when BLAST would reach its
//! option dump) and a verdict line `V <class> <message>`;
//! `tests/blastn/frontend.sh` compares them with BLAST.

use blast_rs::blastn::{cli, frontend::{Program, Resolved, Strand}};
use blast_rs::{fasta, subjects};
use rayon::prelude::*;
use std::io::{Read, Write};
use std::{env, process::exit};

/// `-mask-out FILE`: one BED line per final mask interval of every query
/// (the union of the `-mask-algo` maskers and, with `-lcase_masking`, the
/// lower-case runs), 0-based half-open, full-query coordinates, within
/// `-query_loc`. The name column is the defline's first word.
fn write_masks(r: &Resolved, path: &str) -> Result<(), String> {
    let raw = if r.query == "-" {
        let mut b = Vec::new();
        std::io::stdin().read_to_end(&mut b).map_err(|e| e.to_string())?;
        fasta::read_bytes(&b)?
    } else {
        fasta::read_file(std::path::Path::new(&r.query))?
    };
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep)?;
    let f = std::fs::File::create(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out = std::io::BufWriter::new(f);
    let minus = r.strand == Strand::Minus;
    // records in parallel (and, inside ULTRA, windows); written in input order
    let recs: Vec<_> = recs.iter().filter(|x| !x.residues.is_empty()).collect();
    let masks: Vec<Vec<std::ops::Range<u32>>> = recs
        .par_iter()
        .map(|rec| {
            let seq = &rec.residues;
            let last = seq.len() - 1;
            let loc = match r.query_loc {
                Some(l) => (l.from as usize).min(last)..(l.to as usize).min(last) + 1,
                None => 0..seq.len(),
            };
            let lcase = r.lcase_masking.then_some(&rec.masks[..]);
            r.masking.final_masks(seq, loc, minus, lcase)
        })
        .collect::<Result<_, String>>()?;
    for (rec, m) in recs.iter().zip(masks) {
        let name = rec.defline.split(|c| c.is_ascii_whitespace()).next().unwrap_or(&[]);
        let name = String::from_utf8_lossy(name);
        for x in m {
            writeln!(out, "{name}\t{}\t{}", x.start, x.end).map_err(|e| e.to_string())?;
        }
    }
    out.flush().map_err(|e| e.to_string())
}

fn main() {
    let argv: Vec<String> = env::args().skip(1).collect();
    if argv.iter().any(|a| a == "-h" || a == "-help") {
        println!("USAGE\n  blastn [options]: BLAST 2.17 blastn options; see `blastn -help` of NCBI BLAST+ 2.17.");
        println!("  blast-rs adds: -task rmblastn with RMBlast's -matrix, -complexity_adjust, -mask_level,");
        println!("  -mask_level_algo, -matrix_lambda/_k/_alpha/_beta; -clean-input (repair problem input).");
        return;
    }
    if argv.iter().any(|a| a == "-version") {
        println!("blastn: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return;
    }
    let res = cli::resolve_or_exit(Program::Blastn, &argv);
    for w in &res.warnings {
        eprintln!("Warning: [blastn] {w}");
    }
    if let Some(path) = &res.mask_out {
        // masking work (e.g. ULTRA's windows) runs on -num_threads threads;
        // the masks never depend on the count
        let pool = rayon::ThreadPoolBuilder::new().num_threads(res.threads).build();
        let r = match pool {
            Ok(pool) => pool.install(|| write_masks(&res, path)),
            Err(e) => Err(e.to_string()),
        };
        if let Err(e) = r {
            eprintln!("BLAST query/options error: {e}");
            exit(1);
        }
    }
    eprintln!(
        "blast-rs: blastn {} options accepted; the search engine for blastn mode is not implemented yet",
        res.task.name()
    );
    exit(1);
}
