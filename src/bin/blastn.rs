//! blastn: blast-rs's general blastn (docs/blastn_plan.md). So far the
//! front end: BLAST 2.17's command line, task defaults and option checks,
//! with BLAST's verdicts and exit codes. Accepted command lines stop with
//! an error until the search engine is ported (milestones M1-M6).
//!
//! With `BLAST_RS_DIGEST=<path>`, appends the resolved options in the
//! format of the instrumented BLAST's `O` line (when BLAST would reach its
//! option dump) and a verdict line `V <class> <message>`;
//! `tests/blastn/frontend.sh` compares them with BLAST.

use blast_rs::blastn::frontend::{self, Class};
use std::{env, io::Write, process::exit};

fn digest(lines: &[String]) {
    if let Ok(p) = env::var("BLAST_RS_DIGEST") {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(&p) {
            for l in lines {
                let _ = writeln!(f, "{l}");
            }
        }
    }
}

fn main() {
    let argv: Vec<String> = env::args().skip(1).collect();
    if argv.iter().any(|a| a == "-h" || a == "-help") {
        println!("USAGE\n  blastn [options]: BLAST 2.17 blastn options; see `blastn -help` of NCBI BLAST+ 2.17.");
        println!("  blast-rs adds: -matrix <name> (custom scoring matrix), -clean-input (repair problem input).");
        return;
    }
    if argv.iter().any(|a| a == "-version") {
        println!("blastn: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return;
    }
    match frontend::resolve(&argv) {
        Err(r) => {
            let mut d = Vec::new();
            if let Some(o) = &r.options {
                d.push(o.dump());
            }
            d.push(format!("V\t{}\t{}", r.class.name(), r.msg.replace('\n', " ")));
            digest(&d);
            let prefix = match r.class {
                Class::Arg => "Command line argument error: ",
                Class::Input | Class::Options => "BLAST query/options error: ",
                Class::InputEngine | Class::Engine => "BLAST engine error: ",
                Class::Other => "Error: ",
                Class::NoStatistics | Class::NotPorted => "blast-rs: ",
            };
            eprintln!("{prefix}{}", r.msg);
            exit(r.class.exit_code());
        }
        Ok(res) => {
            digest(&[res.core.dump(), "V\taccept\t".to_string()]);
            for w in &res.warnings {
                eprintln!("Warning: [blastn] {w}");
            }
            eprintln!("blast-rs: blastn {} options accepted; the search engine for blastn mode is not implemented yet", res.task.name());
            exit(1);
        }
    }
}
