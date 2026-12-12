//! Drop-in for `blastdb_aliastool`'s GI file conversion. See
//! `blast_rs::db::aliastool`.

use std::io::{self, Write};

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut out = io::stdout().lock();
    let mut err = io::stderr().lock();
    let status = blast_rs::db::aliastool::run(&args, &mut out, &mut err);
    let _ = out.flush();
    std::process::exit(status);
}
