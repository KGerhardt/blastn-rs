//! The command line (`args`: CArgs parsing; `frontend`: task defaults,
//! checks and verdicts; `options`: the resolved option structs). Here: the
//! front end as both programs run it (`blastn`, `rmblastn`): resolve
//! the command line, report a refusal the way BLAST does (message prefix,
//! exit code), and with `BLAST_RS_DIGEST=<path>` append the resolved
//! options (`O`, when BLAST would reach its option dump) and the verdict
//! (`V <class> <message>`), which `tests/blastn/frontend.sh` compares with
//! the instrumented BLAST.

pub mod args;
pub mod frontend;
pub mod options;

use self::frontend::{Class, Program, Resolved};
use std::io::Write;

fn digest(lines: &[String]) {
    if let Ok(p) = std::env::var("BLAST_RS_DIGEST") {
        if let Ok(mut f) = std::fs::OpenOptions::new().create(true).append(true).open(&p) {
            for l in lines {
                let _ = writeln!(f, "{l}");
            }
        }
    }
}

/// Resolve `argv` for `program`; on a refusal, print it and exit with
/// BLAST's exit code.
pub fn resolve_or_exit(program: Program, argv: &[String]) -> Resolved {
    match frontend::resolve_program(program, argv) {
        Ok(res) => {
            digest(&[res.core.dump(), "V\taccept\t".to_string()]);
            res
        }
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
            std::process::exit(r.class.exit_code());
        }
    }
}
