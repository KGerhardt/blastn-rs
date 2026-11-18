//! rmblastn: a drop-in for RMBlast's `rmblastn` as RepeatMasker runs it
//! (`RMBLAST_DIR` pointing at a directory holding this binary and the
//! stock BLAST tools). One call: every query of `-query` (a FASTA file, or
//! standard input when it is `-` or absent) against the `-db` library,
//! tabular rows on standard output (or `-out`), byte-identical to rmblastn.
//! The matrix is read from `$BLASTMAT`, as rmblastn does. What is
//! supported: `blast_rs::rmblastn`.

use blast_rs::rmblastn::{self, Libraries};
use std::{
    env,
    io::{self, Read, Write},
    path::Path,
    process::exit,
};

fn fail(msg: impl std::fmt::Display) -> ! {
    eprintln!("BLAST query/options error: {msg}");
    exit(1);
}

blast_rs::binary_allocator!();

fn main() {
    blast_rs::alloc::startup();
    blast_rs::seq::pool::pin_global();
    let args: Vec<String> = env::args().skip(1).collect();
    if args.iter().any(|a| a == "-version") {
        println!("{}", rmblastn::version());
        return;
    }
    // BLAST's front end first: the same verdicts, exit codes and option
    // dump as RMBlast's rmblastn (blast_rs::cli); the search below then
    // supports RepeatMasker's options
    // a result database (`-outfmt parquet|arrow|sqlite`, or a database
    // `-out` extension) instead of text: the front end sees `-outfmt 6`
    #[cfg(feature = "store")]
    let (front, store) = blast_rs::output::store::from_argv(&args).unwrap_or_else(|e| {
        eprintln!("Command line argument error: {e}");
        exit(1)
    });
    #[cfg(not(feature = "store"))]
    let front = args.clone();
    blast_rs::cli::resolve_or_exit(blast_rs::cli::frontend::Program::Rmblastn, &front);
    let query = match rmblastn::query_path(&args) {
        Some(path) => std::fs::read(path).unwrap_or_else(|e| fail(format!("cannot read {path}: {e}"))),
        None => {
            let mut t = Vec::new();
            io::stdin().read_to_end(&mut t).unwrap_or_else(|e| fail(format!("cannot read standard input: {e}")));
            t
        }
    };
    let matrix_dir = env::var("BLASTMAT").unwrap_or_else(|_| ".".into());
    #[cfg(feature = "store")]
    if store.is_some() {
        rmblastn::call_store(&args, Path::new(&matrix_dir), &query, &Libraries::default()).unwrap_or_else(|e| fail(e));
        blast_rs::extend::gapped::report_wave_counts();
        return;
    }
    let rows = rmblastn::call(&args, Path::new(&matrix_dir), &query, &Libraries::default()).unwrap_or_else(|e| fail(e));
    blast_rs::extend::gapped::report_wave_counts();
    let res = match rmblastn::out_path(&args) {
        Some(path) => std::fs::write(path, &rows),
        None => io::stdout().lock().write_all(&rows),
    };
    res.unwrap_or_else(|e| fail(format!("cannot write output: {e}")));
}
