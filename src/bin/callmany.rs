//! Usage: callmany <run> [-threads T] [-warts-and-all]
//!
//! Replays every captured rmblastn call of a RepeatMasker run through
//! `rmblastn::call_many` on a pool of T workers (default 1), each call also
//! given `-num_threads T`. Outputs are written to stdout in call order.
//! Runs from the directory in `ORACLE`, since the calls' -db paths are
//! relative to it. Captured calls are read from
//! `$BLASTN_RS_TESTDATA/runs/<run>`; `ORACLE` defaults to
//! `$BLASTN_RS_TESTDATA/oracle/blastprof`.

use blast_rs::rmblastn;
use std::io::Write;
use std::path::{Path, PathBuf};

/// Root of the external reference data, from BLASTN_RS_TESTDATA.
fn testdata() -> String {
    std::env::var("BLASTN_RS_TESTDATA").unwrap_or_else(|_| {
        eprintln!("set BLASTN_RS_TESTDATA to the test data root (see tests/oracle/README.md)");
        std::process::exit(2)
    })
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let run = a.first().expect("usage: callmany <run> [-threads T]");
    let threads: usize = a.iter().position(|x| x == "-threads").and_then(|i| a.get(i + 1)).map_or(1, |t| t.parse().unwrap());
    let warts = a.iter().any(|x| x == "-warts-and-all");
    let e = PathBuf::from(format!("{}/runs/{run}/oracle/engine", testdata()));
    let mut names: Vec<String> = std::fs::read_dir(e.join("rmblastn"))
        .unwrap()
        .filter_map(|d| d.ok()?.file_name().into_string().ok()?.strip_suffix(".meta").map(String::from))
        .filter(|n| e.join("rmblastn").join(format!("{n}.out.zst")).exists())
        .collect();
    names.sort();
    let mut calls: Vec<(Vec<String>, PathBuf, Vec<u8>)> = Vec::new();
    for n in &names {
        let meta = std::fs::read_to_string(e.join("rmblastn").join(format!("{n}.meta"))).unwrap();
        let (mut args, mut sha, mut mat) = (Vec::new(), String::new(), PathBuf::new());
        for l in meta.lines() {
            match l.split_once('\t') {
                Some(("arg", v)) => args.push(v.to_string()),
                Some(("query_sha1", v)) => sha = v.to_string(),
                Some(("BLASTMAT", v)) => mat = v.into(),
                _ => {}
            }
        }
        let mut kept = Vec::new();
        let mut it = args.into_iter();
        while let Some(x) = it.next() {
            match x.as_str() {
                "-num_threads" | "-query" => {
                    it.next();
                }
                "-db" => {
                    let d = it.next().unwrap();
                    let gator = Path::new(&d).file_name().is_some_and(|f| f == "edta_gator.fa");
                    kept.push(x);
                    kept.push(if gator { "db/edta_gator.fa".into() } else { d });
                }
                _ => kept.push(x),
            }
        }
        kept.extend(["-num_threads".to_string(), threads.to_string()]);
        if warts {
            kept.push("-warts-and-all".into());
        }
        calls.push((kept, mat, std::fs::read(e.join("blobs").join(&sha)).unwrap()));
    }
    std::env::set_current_dir(std::env::var("ORACLE").unwrap_or_else(|_| format!("{}/oracle/blastprof", testdata()))).unwrap();
    let libs = rmblastn::Libraries::default();
    let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
    let many: Vec<rmblastn::Call> =
        calls.iter().map(|(args, mat, q)| rmblastn::Call { args, matrix_dir: mat, query: q }).collect();
    let mut out = std::io::stdout().lock();
    let mut failed = false;
    for (n, r) in names.iter().zip(rmblastn::call_many(&many, &libs, &pool)) {
        match r {
            Ok(b) => out.write_all(&b).unwrap(),
            Err(e) => {
                eprintln!("{n}: {e}");
                failed = true;
            }
        }
    }
    blast_rs::engine::timing::report();
    std::process::exit(i32::from(failed));
}
