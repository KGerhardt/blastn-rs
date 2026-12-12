//! Drop-in for `dustmasker` on FASTA input. See
//! `blast_rs::query::mask::dustmasker`.

use std::io::{self, Write};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut out = io::BufWriter::with_capacity(1 << 16, io::stdout().lock());
    let mut err = io::stderr().lock();
    let status = blast_rs::query::mask::dustmasker::run(&args, &mut io::stdin().lock(), &mut out, &mut err);
    let _ = out.flush();
    std::process::exit(status);
}
