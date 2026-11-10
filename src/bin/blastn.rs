//! blastn: blast-rs's general blastn (docs/blastn_plan.md). So far the
//! front end: BLAST 2.17's command line, task defaults and option checks,
//! with BLAST's verdicts and exit codes. Accepted command lines stop with
//! an error until the search engine is ported (milestones M1-M6).
//!
//! With `BLAST_RS_DIGEST=<path>`, appends the resolved options in the
//! format of the instrumented BLAST's `O` line (when BLAST would reach its
//! option dump) and a verdict line `V <class> <message>`;
//! `tests/blastn/frontend.sh` compares them with BLAST.

use blast_rs::blastn::engine::{self, RunOptions};
use blast_rs::blastn::{cli, frontend::{Program, Resolved}, query_layer};
use rayon::prelude::*;
use std::io::Write;
use std::{env, process::exit};

/// `-mask-out FILE`: one BED line per final mask interval of every query
/// (the union of the `-mask-algo` maskers and, with `-lcase_masking`, the
/// lower-case runs), 0-based half-open, full-query coordinates, within
/// `-query_loc`. The name column is the defline's first word.
fn write_masks(r: &Resolved, path: &str) -> Result<(), String> {
    let (recs, _rep) = query_layer::read(&r.query, r.query_loc)?;
    let lo = query_layer::LayerOptions::from_resolved(r);
    let f = std::fs::File::create(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out = std::io::BufWriter::new(f);
    // records in parallel (and, inside ULTRA, windows); written in input order
    let masks: Vec<Vec<(u32, u32)>> =
        recs.par_iter().map(|rec| query_layer::query_masks(rec, &lo)).collect::<Result<_, String>>()?;
    for (rec, m) in recs.iter().zip(masks) {
        let (Some(range), id) = (&rec.range, rec.id()) else { continue };
        for (a, b) in m {
            writeln!(out, "{id}\t{}\t{}", a as usize + range.start, b as usize + 1 + range.start)
                .map_err(|e| e.to_string())?;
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
    // the front-end gate (BLAST_RS_DIGEST) only needs the resolved options
    if env::var_os("BLAST_RS_DIGEST").is_some() {
        exit(1);
    }
    if let Err(e) = search(&res) {
        eprintln!("BLAST engine error: {e}");
        exit(3);
    }
}

/// The search and its tabular output (`-outfmt 6`, default columns so far).
fn search(res: &Resolved) -> Result<(), String> {
    let cols = &res.outfmt.columns;
    if res.outfmt.kind != 6 || !(cols.is_empty() || cols.iter().all(|c| c == "std")) {
        return Err("only -outfmt 6 with the default (std) columns is implemented so far".into());
    }
    let (recs, hits) = engine::run(res, RunOptions::default(), &mut ())?;
    let tgt = engine::Target::open(res)?;
    let delim = if res.outfmt.delim.is_empty() { "\t" } else { res.outfmt.delim.as_str() };
    let mut buf = Vec::new();
    for qh in &hits {
        for l in &qh.lists {
            for h in &l.hsps {
                engine::std_row(&mut buf, &recs[qh.record], &tgt, l.oid, h, delim);
            }
        }
    }
    let mut w: Box<dyn Write> = if res.out == "-" {
        Box::new(std::io::stdout().lock())
    } else {
        Box::new(std::fs::File::create(&res.out).map_err(|e| format!("{}: {e}", res.out))?)
    };
    w.write_all(&buf).map_err(|e| e.to_string())
}
