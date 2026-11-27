//! Session store round trip. Captured RepeatMasker rmblastn calls run
//! through `call_hits_rows` and are appended to one session in reverse
//! order. Rendering the session must give the captured RMBlast output in
//! append order, each call's typed hits must print the same rows, and the
//! calls table must list every call.
//!
//! Needs locally captured rmblastn calls under BLASTN_RS_TESTDATA and
//! `zstd`; skipped when they are missing. `REPLAYS` sets the number of calls
//! (default 12).

#![cfg(feature = "store")]

use blast_rs::output::store::session::{Session, calls_path};
use blast_rs::results::{self, Filter, Results};
use blast_rs::rmblastn::{Libraries, call_hits_rows, parse_columns};
use std::path::{Path, PathBuf};

struct Captured {
    name: String,
    args: Vec<String>,
    query: Vec<u8>,
    matrix_dir: PathBuf,
    expected: Vec<u8>,
}

fn captured(engine: &Path, n: usize) -> Vec<Captured> {
    let mut metas: Vec<PathBuf> = std::fs::read_dir(engine.join("rmblastn"))
        .map(|d| d.filter_map(|e| e.ok().map(|e| e.path())).filter(|p| p.extension().is_some_and(|x| x == "meta")).collect())
        .unwrap_or_default();
    metas.sort();
    let mut out = Vec::new();
    for m in metas {
        if out.len() >= n {
            break;
        }
        let name = m.file_stem().unwrap().to_string_lossy().into_owned();
        let zst = m.with_file_name(format!("{name}.out.zst"));
        if !zst.exists() {
            continue;
        }
        let text = std::fs::read_to_string(&m).unwrap();
        let field = |k: &str| text.lines().find_map(|l| l.strip_prefix(&format!("{k}\t")).map(String::from));
        let mut args: Vec<String> = text.lines().filter_map(|l| l.strip_prefix("arg\t").map(String::from)).collect();
        let sha = field("query_sha1").unwrap();
        let blob = engine.join("blobs").join(&sha);
        for i in 0..args.len() {
            if args[i] == "-query" && i + 1 < args.len() {
                args[i + 1] = blob.to_string_lossy().into_owned();
            }
        }
        let expected = std::process::Command::new("zstd").args(["-dcq"]).arg(&zst).output().unwrap().stdout;
        out.push(Captured {
            name,
            args,
            query: std::fs::read(&blob).unwrap(),
            matrix_dir: PathBuf::from(field("BLASTMAT").unwrap()),
            expected,
        });
    }
    out
}

#[test]
fn session_store_renders_the_captured_calls() {
    let Ok(td) = std::env::var("BLASTN_RS_TESTDATA").map(PathBuf::from) else {
        eprintln!("skipped: BLASTN_RS_TESTDATA not set");
        return;
    };
    let engine = td.join("runs/alu_chr21_1M/oracle/engine");
    let oracle = std::env::var("ORACLE").map(PathBuf::from).unwrap_or_else(|_| td.join("oracle/blastprof"));
    let have_zstd = std::process::Command::new("zstd").arg("-V").output().is_ok();
    if !engine.join("rmblastn").is_dir() || !oracle.is_dir() || !have_zstd {
        eprintln!("skipped: captured RepeatMasker calls, the oracle directory or zstd not found");
        return;
    }
    let n = std::env::var("REPLAYS").ok().and_then(|s| s.parse().ok()).unwrap_or(12);
    let calls = captured(&engine, n);
    assert!(!calls.is_empty());
    // Library paths in the captured calls are relative to this directory.
    std::env::set_current_dir(&oracle).unwrap();
    let dir = std::env::temp_dir().join(format!("blast_rs_session_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let path = dir.join("session.parquet");
    let session = Session::open(&path).unwrap();
    let libs = Libraries::default();
    let mut done = Vec::new();
    let mut cols = String::new();
    for c in &calls {
        let (hits, rows) = call_hits_rows(&c.args, &c.matrix_dir, &c.query, &libs, &session)
            .unwrap_or_else(|e| panic!("{}: {e}", c.name));
        let spec = c.args.iter().find_map(|a| a.strip_prefix("-outfmt=6 ")).expect("-outfmt=6 columns");
        cols = spec.to_string();
        let toks: Vec<String> = spec.split_whitespace().map(String::from).collect();
        let mut text = Vec::new();
        hits.write_tabular(&parse_columns(&toks), &mut text).unwrap();
        assert!(text == c.expected, "{}: typed hits differ from the captured output", c.name);
        done.push((c, rows));
    }
    // Append in reverse; the file keeps append order.
    let mut expected = Vec::new();
    for (k, (c, rows)) in done.into_iter().rev().enumerate() {
        let run = session.append(&c.name, rows).unwrap();
        assert_eq!(run as usize, k);
        expected.extend_from_slice(&c.expected);
    }
    session.finish().unwrap();
    let r = Results::open(&path).unwrap();
    let mut text = Vec::new();
    results::view(&r, &format!("6 {cols}"), &mut text).unwrap();
    assert!(text == expected, "the session's text differs from the captured calls in append order");
    // Every call is in the calls table, with or without hits.
    let c = Results::open(calls_path(&path)).unwrap();
    let rows: usize = c.read(&Filter::default()).unwrap().iter().map(|b| b.num_rows()).sum();
    assert_eq!(rows, calls.len());
    std::fs::remove_dir_all(&dir).ok();
}
