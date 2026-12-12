//! Drop-in for `blastdbcmd` on nucleotide databases. See
//! `blast_rs::blastdbcmd` for what is supported.
//!
//! Uses the system allocator: a run is short, and most runs fetch one
//! sequence, so process start-up is most of the cost.

use std::io::{self, Write};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let stdout = io::stdout();
    let mut out = io::BufWriter::with_capacity(1 << 16, stdout.lock());
    let mut err = io::stderr().lock();
    let status = blast_rs::blastdbcmd::run(&args, &mut out, &mut err);
    let _ = out.flush();
    std::process::exit(status);
}
