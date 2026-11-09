//! blastn: blast-rs's general blastn (docs/blastn_plan.md). So far the
//! front end: BLAST 2.17's command line, task defaults and option checks,
//! with BLAST's verdicts and exit codes. Accepted command lines stop with
//! an error until the search engine is ported (milestones M1-M6).
//!
//! With `BLAST_RS_DIGEST=<path>`, appends the resolved options in the
//! format of the instrumented BLAST's `O` line (when BLAST would reach its
//! option dump) and a verdict line `V <class> <message>`;
//! `tests/blastn/frontend.sh` compares them with BLAST.

use blast_rs::blastn::{cli, frontend::Program};
use std::{env, process::exit};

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
    eprintln!(
        "blast-rs: blastn {} options accepted; the search engine for blastn mode is not implemented yet",
        res.task.name()
    );
    exit(1);
}
