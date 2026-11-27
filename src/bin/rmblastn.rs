//! Drop-in for RMBlast's `rmblastn` as RepeatMasker runs it. Point
//! `RMBLAST_DIR` at a directory holding this binary and the stock BLAST
//! tools. Searches every query of `-query` (a FASTA file, or standard input
//! when `-` or absent) against the `-db` library and writes the same tabular
//! rows as rmblastn. The matrix is read from `$BLASTMAT`. See
//! `blast_rs::rmblastn` for what is supported.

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
    let given: Vec<String> = env::args().skip(1).collect();
    let given_all = given.clone();
    // Our own flags. -stream writes text to stdout during the run, and `-out`
    // then names the result database. -store PATH sets where the result
    // database behind text output goes.
    let (args, stream) = blast_rs::cli::take_flag(given, "-stream");
    let (args, store_arg) = blast_rs::cli::take_opt(args, "-store");
    let (args, stream_out) = if stream { blast_rs::cli::take_opt(args, "-out") } else { (args, None) };
    if args.iter().any(|a| a == "-version") {
        println!("{}", rmblastn::version());
        return;
    }
    // Run BLAST's front end first so errors, exit codes and the option dump
    // match rmblastn. For result database output (`-outfmt parquet|arrow|sqlite`
    // or a database `-out` extension) the front end sees `-outfmt 6`.
    #[cfg(feature = "store")]
    let (front, store) = blast_rs::output::store::from_argv(&args).unwrap_or_else(|e| {
        eprintln!("Command line argument error: {e}");
        exit(1)
    });
    #[cfg(feature = "store")]
    if stream && store.is_some() {
        eprintln!("Command line argument error: -stream writes text (-outfmt 6 or 7) to standard output");
        exit(1);
    }
    #[cfg(not(feature = "store"))]
    let front = args.clone();
    let res = blast_rs::cli::resolve_or_exit(blast_rs::cli::frontend::Program::Rmblastn, &front);
    // A -procs worker runs only the search and sends its batches to the
    // parent process over standard input/output.
    #[cfg(feature = "store")]
    if blast_rs::engine::procs::is_worker() {
        let matrix_dir = env::var("BLASTMAT").unwrap_or_else(|_| ".".into());
        rmblastn::procs_worker(res, Path::new(&matrix_dir), &Libraries::default())
            .unwrap_or_else(|e| blast_rs::engine::procs::worker_exit(&e));
        return;
    }
    blast_rs::engine::procs::binary(&given_all);
    // A query file is read in windows as the search goes. Standard input, or
    // a path that is not a plain file, is read whole first.
    let file = rmblastn::query_path(&args).filter(|p| {
        cfg!(feature = "store")
            && std::fs::File::open(p).and_then(|f| f.metadata()).map(|m| !m.is_dir()).unwrap_or(false)
    });
    let query = match rmblastn::query_path(&args) {
        _ if file.is_some() => Vec::new(),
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
        if file.is_none() {
            blast_rs::engine::procs::note(&res, "the query is standard input (or not a plain file)");
        }
        match file {
            Some(_) => rmblastn::call_store_file(&args, Path::new(&matrix_dir), &Libraries::default()),
            None => rmblastn::call_store(&args, Path::new(&matrix_dir), &query, &Libraries::default()),
        }
        .unwrap_or_else(|e| fail(e));
        blast_rs::extend::gapped::report_wave_counts();
        return;
    }
    // Text output: the search writes a result database and the text is
    // rendered from it at the end, or streamed as well with -stream.
    #[cfg(feature = "store")]
    {
        let kept = blast_rs::output::store::kept_path(&res, store_arg.as_deref().or(stream_out.as_deref()));
        let libs = Libraries::default();
        if file.is_none() {
            blast_rs::engine::procs::note(&res, "the query is standard input (or not a plain file)");
        } else if stream {
            blast_rs::engine::procs::note(&res, "-stream renders its text in one process");
        }
        if stream {
            let mut out = io::stdout().lock();
            match file {
                Some(_) => rmblastn::call_kept_file_stream(&args, Path::new(&matrix_dir), &libs, &kept, &mut out),
                None => rmblastn::call_kept(&args, Path::new(&matrix_dir), &query, &libs, &kept, Some(&mut out)),
            }
            .unwrap_or_else(|e| fail(e));
            blast_rs::extend::gapped::report_wave_counts();
            return;
        }
        match file {
            Some(_) => rmblastn::call_kept_file(&args, Path::new(&matrix_dir), &libs, &kept),
            None => rmblastn::call_kept(&args, Path::new(&matrix_dir), &query, &libs, &kept, None),
        }
        .unwrap_or_else(|e| fail(e));
        blast_rs::extend::gapped::report_wave_counts();
        let mut out: Box<dyn Write> = match rmblastn::out_path(&args) {
            Some(path) => Box::new(io::BufWriter::new(
                std::fs::File::create(path).unwrap_or_else(|e| fail(format!("cannot write output: {e}"))))),
            None => Box::new(io::stdout().lock()),
        };
        let r = blast_rs::results::Results::open(&kept).unwrap_or_else(|e| fail(e));
        blast_rs::results::view_with(&r, &res.outfmt.spec(), &mut *out,
                                       &blast_rs::results::ViewOptions { threads: res.threads, ..Default::default() })
            .and_then(|_| out.flush().map_err(|e| e.to_string()))
            .unwrap_or_else(|e| fail(format!("cannot write output: {e}")));
    }
    #[cfg(not(feature = "store"))]
    {
        let _ = (stream, store_arg, stream_out, res);
        let rows = rmblastn::call(&args, Path::new(&matrix_dir), &query, &Libraries::default()).unwrap_or_else(|e| fail(e));
        blast_rs::extend::gapped::report_wave_counts();
        let res = match rmblastn::out_path(&args) {
            Some(path) => std::fs::write(path, &rows),
            None => io::stdout().lock().write_all(&rows),
        };
        res.unwrap_or_else(|e| fail(format!("cannot write output: {e}")));
    }
}
