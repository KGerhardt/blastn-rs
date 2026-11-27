//! Drop-in for `makeblastdb -dbtype nucl` as RepeatMasker runs it. The
//! output matches BLAST's apart from the build time. See
//! `blast_rs::makeblastdb` for what is supported.
//!
//! `BLAST_RS_BUILD_TIME=YYYY-MM-DDTHH:MM` fixes the recorded build time so
//! databases can be compared byte for byte.

use blast_rs::makeblastdb::{self, BuildTime};
use std::{env, process::exit};

blast_rs::binary_allocator!();

fn main() {
    blast_rs::alloc::startup();
    let args: Vec<String> = env::args().skip(1).collect();
    if args.iter().any(|a| a == "-version") {
        println!("makeblastdb: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return;
    }
    let time = match env::var("BLAST_RS_BUILD_TIME") {
        Ok(t) => BuildTime::parse(&t).unwrap_or_else(|| {
            eprintln!("BLAST_RS_BUILD_TIME must be YYYY-MM-DDTHH:MM");
            exit(1)
        }),
        Err(_) => BuildTime::now(),
    };
    match makeblastdb::run(&args, time) {
        Ok(log) => print!("{log}"),
        Err(e) => {
            eprintln!("BLAST Database creation error: {e}");
            exit(1);
        }
    }
}
