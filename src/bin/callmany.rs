//! callmany <run> [-threads T] [-warts-and-all]: every captured rmblastn call of a RepeatMasker
//! run (as tests/oracle/check_cli.sh finds them) through
//! `rmblastn::call_many` on a pool of T workers (default 1), each call with
//! `-num_threads T`; the outputs concatenated in call order on stdout (the
//! threading benchmark's per-call-set workload: tests/bench/threads.py);
//! `-warts-and-all` is passed on to every call.
//! Runs from the oracle directory (`ORACLE`, default
//! ~/rmfast-work/oracle/blastprof): the calls' -db paths are relative to it.

use blast_rs::rmblastn;
use std::io::Write;
use std::path::{Path, PathBuf};

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let run = a.first().expect("usage: callmany <run> [-threads T]");
    let threads: usize = a.iter().position(|x| x == "-threads").and_then(|i| a.get(i + 1)).map_or(1, |t| t.parse().unwrap());
    let warts = a.iter().any(|x| x == "-warts-and-all");
    let home = std::env::var("HOME").unwrap();
    let e = PathBuf::from(format!("{home}/rmfast-work/runs/{run}/oracle/engine"));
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
    std::env::set_current_dir(std::env::var("ORACLE").unwrap_or(format!("{home}/rmfast-work/oracle/blastprof"))).unwrap();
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
