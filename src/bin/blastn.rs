//! blastn: blast-rs's blastn (docs/plan.md): BLAST 2.17's command line,
//! task defaults and option checks with BLAST's verdicts and exit codes,
//! the search, and tabular output (`-outfmt 6/7/10/20`; 6 std by default).
//!
//! With `BLAST_RS_DIGEST=<path>`, appends the resolved options in the
//! format of the instrumented BLAST's `O` line (when BLAST would reach its
//! option dump) and a verdict line `V <class> <message>`;
//! `tests/gates/frontend.sh` compares them with BLAST.

use blast_rs::engine::{self, RunOptions};
use blast_rs::{cli, cli::frontend::{Program, Resolved, Target}, query::layer as query_layer, output::tabular};
use rayon::prelude::*;
use std::io::Write;
use std::{env, process::exit};

/// `-mask-out FILE`: one BED line per final mask interval of every query
/// (the union of the `-mask-algo` maskers and, with `-lcase_masking`, the
/// lower-case runs), 0-based half-open, full-query coordinates, within
/// `-query_loc`. The name column is the defline's first word.
fn write_masks(r: &Resolved, path: &str) -> Result<(), String> {
    let (recs, _rep) = query_layer::read(&r.query, r.query_loc)?;
    let lo = query_layer::LayerOptions::from_resolved(r);
    let f = std::fs::File::create(path).map_err(|e| format!("{path}: {e}"))?;
    let mut out = std::io::BufWriter::new(f);
    // records in parallel on the run's pool (and, inside ULTRA, windows);
    // serial at one thread (never rayon's global pool); input order
    let one = |rec| query_layer::query_masks(rec, &lo);
    let masks: Vec<Vec<(u32, u32)>> = if blast_rs::seq::pool::join_ok() {
        recs.par_iter().map(one).collect::<Result<_, String>>()?
    } else {
        recs.iter().map(one).collect::<Result<_, String>>()?
    };
    for (rec, m) in recs.iter().zip(masks) {
        let (Some(range), id) = (&rec.range, rec.id()) else { continue };
        for (a, b) in m {
            writeln!(out, "{id}\t{}\t{}", a as usize + range.start, b as usize + 1 + range.start)
                .map_err(|e| e.to_string())?;
        }
    }
    out.flush().map_err(|e| e.to_string())
}

fn main() {
    let given: Vec<String> = env::args().skip(1).collect();
    // `-outfmt parquet|arrow|sqlite [columns]` or a database `-out`
    // extension: a result database instead of text (blast_rs::output::store)
    #[cfg(feature = "store")]
    let (argv, store) = blast_rs::output::store::from_argv(&given).unwrap_or_else(|e| {
        eprintln!("Command line argument error: {e}");
        exit(1)
    });
    #[cfg(not(feature = "store"))]
    let argv = given.clone();
    if argv.iter().any(|a| a == "-h" || a == "-help") {
        println!("USAGE\n  blastn [options]: BLAST 2.17 blastn options; see `blastn -help` of NCBI BLAST+ 2.17.");
        println!("  blast-rs adds: -task rmblastn with RMBlast's -matrix, -complexity_adjust, -mask_level,");
        println!("  -mask_level_algo, -matrix_lambda/_k/_alpha/_beta; -clean-input (repair problem input);");
        println!("  -outfmt \"parquet|arrow|sqlite [columns]\" -out FILE (a result database; -query-table also lists");
        println!("  every searched query); see blastres.");
        return;
    }
    if argv.iter().any(|a| a == "-version") {
        println!("blastn: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return;
    }
    blast_rs::seq::pool::pin_global();
    let res = cli::resolve_or_exit(Program::Blastn, &argv);
    for w in &res.warnings {
        eprintln!("Warning: [blastn] {w}");
    }
    if let Some(path) = &res.mask_out {
        // masking work (e.g. ULTRA's windows) runs on -num_threads threads;
        // the masks never depend on the count
        let r = match blast_rs::seq::pool::get(res.threads) {
            Ok(Some(pool)) => pool.install(|| write_masks(&res, path)),
            Ok(None) => write_masks(&res, path),
            Err(e) => Err(e),
        };
        if let Err(e) = r {
            eprintln!("BLAST query/options error: {e}");
            exit(1);
        }
    }
    // the front-end gate (BLAST_RS_DIGEST) only needs the resolved options
    if env::var_os("BLAST_RS_DIGEST").is_some() {
        exit(1);
    }
    #[cfg(feature = "store")]
    if let Some(spec) = store {
        finish(search_store(&res, &spec, &given));
        return;
    }
    // -out is opened before the search, as BLAST's argument check does
    let out: Box<dyn Write> = if res.out == "-" {
        Box::new(std::io::stdout())
    } else {
        match std::fs::File::create(&res.out) {
            Ok(f) => Box::new(std::io::BufWriter::new(f)),
            Err(_) => {
                eprintln!("Command line argument error: Argument \"out\". File is not accessible:  `{}'", res.out);
                exit(1);
            }
        }
    };
    finish(search(&res, out));
}

/// Reports the search's outcome with BLAST's messages and exit codes.
fn finish(r: Result<(), String>) {
    blast_rs::extend::gapped::report_wave_counts();
    if let Err(e) = r {
        if e.starts_with(blast_rs::db::mask::OPTIONS_ERROR) {
            eprintln!("{e}");
            exit(1);
        }
        if e.starts_with(engine::DB_ERROR) {
            eprintln!("{e}");
            exit(2);
        }
        eprintln!("BLAST engine error: {e}");
        exit(3);
    }
}

fn db_arg(res: &Resolved) -> String {
    match &res.target {
        Target::Db(name) => name.trim().to_string(),
        Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    }
}

/// The search into a result database (Parquet, Arrow IPC or SQLite).
#[cfg(feature = "store")]
fn search_store(res: &Resolved, spec: &blast_rs::output::store::StoreSpec, argv: &[String]) -> Result<(), String> {
    use blast_rs::output::store;
    let db_arg = db_arg(res);
    let meta = store::run_metadata("blastn", res, argv, &db_arg, &spec.columns);
    let mut sw = store::StoreWriter::new(res, spec, meta).unwrap_or_else(|e| {
        eprintln!("Command line argument error: Argument \"out\". File is not accessible:  `{}' ({e})", spec.path);
        exit(1);
    });
    // rows in completion order (each carries its query index and ranks:
    // blastres puts them back in BLAST's order); parts waiting on a slow
    // one spill beside the output
    let out = engine::OutOptions { unordered: true, spill: Some(engine::spill::Spill::beside(&spec.path)) };
    engine::run_with_out(res, RunOptions::default(), &out, &mut (), &mut |tgt, recs, range, hits| {
        sw.batch(tgt, recs, range, &hits)
    })?;
    sw.finish()
}

/// The search and its tabular output (`-outfmt 6` / `7`).
fn search(res: &Resolved, mut w: Box<dyn Write>) -> Result<(), String> {
    let db_arg = db_arg(res);
    let mut tw = tabular::TabularWriter::new(res, &db_arg);
    let mut buf = Vec::new();
    tw.start(&mut buf);
    // each batch is written as soon as it is done, in query order; parts
    // that finish ahead of their turn spill beside the output
    let out = engine::OutOptions { unordered: false, spill: Some(engine::spill::Spill::beside(&res.out)) };
    engine::run_with_out(res, RunOptions::default(), &out, &mut (), &mut |tgt, recs, range, hits| {
        // formatted and written in slices of queries of about 64k rows, so
        // a large batch's text is never held whole (hits are in record
        // order)
        const ROWS: usize = 1 << 16;
        let (mut start, mut a, mut rows) = (range.start, 0usize, 0usize);
        for (i, h) in hits.iter().enumerate() {
            rows += h.lists.iter().map(|l| l.hsps.len()).sum::<usize>();
            if rows >= ROWS && i + 1 < hits.len() {
                let end = h.record + 1;
                tw.batch(&mut buf, tgt, recs, start..end, &hits[a..=i])?;
                w.write_all(&buf).map_err(|e| e.to_string())?;
                buf.clear();
                (start, a, rows) = (end, i + 1, 0);
            }
        }
        tw.batch(&mut buf, tgt, recs, start..range.end, &hits[a..])?;
        w.write_all(&buf).and_then(|_| w.flush()).map_err(|e| e.to_string())?;
        buf.clear();
        Ok(())
    })?;
    tw.finish(&mut buf);
    w.write_all(&buf).and_then(|_| w.flush()).map_err(|e| e.to_string())
}
