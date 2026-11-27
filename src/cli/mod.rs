//! Command line handling for blastn and rmblastn. `args` parses arguments
//! like CArgs, `frontend` applies task defaults and checks, and `options`
//! holds the resolved option structs. Errors are reported with BLAST's
//! message prefixes and exit codes.
//!
//! With `BLAST_RS_DIGEST=<path>`, the resolved options (an `O` line) and the
//! verdict (`V <class> <message>`) are appended to that file, for
//! comparison with an instrumented BLAST build.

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

/// Resolves `argv` for `program`. On error, prints the message and exits
/// with BLAST's exit code.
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

// Helpers to remove blast-rs's own flags before BLAST's front end sees them.

/// Removes `flag` from a command line and reports whether it was there.
pub fn take_flag(argv: Vec<String>, flag: &str) -> (Vec<String>, bool) {
    let n = argv.len();
    let v: Vec<String> = argv.into_iter().filter(|a| a != flag).collect();
    let had = v.len() != n;
    (v, had)
}

/// Removes `-name value` or `-name=value` from a command line.
pub fn take_opt(argv: Vec<String>, name: &str) -> (Vec<String>, Option<String>) {
    let mut out = Vec::with_capacity(argv.len());
    let mut val = None;
    let eq = format!("{name}=");
    let mut it = argv.into_iter();
    while let Some(a) = it.next() {
        if a == name {
            val = it.next();
        } else if let Some(v) = a.strip_prefix(&eq) {
            val = Some(v.to_string());
        } else {
            out.push(a);
        }
    }
    (out, val)
}
