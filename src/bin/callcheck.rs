//! callcheck <run> [threads [pool]]: every captured rmblastn call of a RepeatMasker
//! run (as tests/oracle/check_cli.sh finds them) through the library API,
//! compared byte for byte with rmblastn's captured output, four ways:
//! - `call`, one call at a time (the process pool, `-num_threads` threads);
//! - `call_in` one at a time from outside an idle pool of `threads`
//!   workers (helpers run);
//! - `call_in` with every call submitted at once from the pool's own workers
//!   (a busy pool: helper jobs mostly never run; each call must still be
//!   right and cost about its one-thread time);
//! - `call_many` (new calls first, helping only at the tail).
//! Each call gets `-num_threads <threads>` (default 8); the pool has `pool`
//! workers (default `threads`). Prints per mode the
//! identical/differ counts and wall time.

use blast_rs::rayon::prelude::*;
use blast_rs::rmblastn;
use std::path::{Path, PathBuf};

struct Call {
    name: String,
    args: Vec<String>,
    mat: PathBuf,
    query: Vec<u8>,
    want: Vec<u8>,
}

fn load(run: &str, threads: usize) -> Vec<Call> {
    let home = std::env::var("HOME").unwrap();
    let e = PathBuf::from(format!("{home}/rmfast-work/runs/{run}/oracle/engine"));
    let mut names: Vec<_> = std::fs::read_dir(e.join("rmblastn"))
        .unwrap()
        .filter_map(|d| d.ok()?.file_name().into_string().ok()?.strip_suffix(".meta").map(String::from))
        .collect();
    names.sort();
    let mut calls = Vec::new();
    for name in names {
        let out = e.join("rmblastn").join(format!("{name}.out.zst"));
        if !out.exists() {
            continue;
        }
        let meta = std::fs::read_to_string(e.join("rmblastn").join(format!("{name}.meta"))).unwrap();
        let (mut args, mut sha, mut mat) = (Vec::new(), String::new(), PathBuf::new());
        for l in meta.lines() {
            let mut f = l.splitn(2, '\t');
            match (f.next(), f.next()) {
                (Some("arg"), Some(v)) => args.push(v.to_string()),
                (Some("query_sha1"), Some(v)) => sha = v.to_string(),
                (Some("BLASTMAT"), Some(v)) => mat = v.into(),
                _ => {}
            }
        }
        let mut kept = Vec::new();
        let mut it = args.into_iter();
        while let Some(a) = it.next() {
            match a.as_str() {
                "-num_threads" => {
                    it.next();
                }
                "-query" => {
                    it.next();
                }
                "-db" => {
                    let d = it.next().unwrap();
                    kept.push(a);
                    kept.push(if Path::new(&d).file_name().is_some_and(|f| f == "edta_gator.fa") {
                        "db/edta_gator.fa".into()
                    } else {
                        d
                    });
                }
                _ => kept.push(a),
            }
        }
        kept.push("-num_threads".into());
        kept.push(threads.to_string());
        let want = std::process::Command::new("zstd").args(["-dcq"]).arg(&out).output().unwrap().stdout;
        let query = std::fs::read(e.join("blobs").join(&sha)).unwrap();
        calls.push(Call { name, args: kept, mat, query, want });
    }
    calls
}

/// The process's CPU seconds so far (user + system, /proc/self/stat).
fn cpu() -> f64 {
    let s = std::fs::read_to_string("/proc/self/stat").unwrap_or_default();
    let f: Vec<&str> = s.rsplit(')').next().unwrap_or("").split_whitespace().collect();
    let tick = |i: usize| f.get(i).and_then(|x| x.parse::<f64>().ok()).unwrap_or(0.0);
    (tick(11) + tick(12)) / 100.0
}

fn report(mode: &str, calls: &[Call], outs: Vec<Result<Vec<u8>, String>>, t: std::time::Instant,
          c0: &mut [u64; 8], cpu0: f64) -> bool {
    let c = blast_rs::engine::timing::sched_counts();
    let d: Vec<u64> = c.iter().zip(c0.iter()).map(|(a, b)| a - b).collect();
    *c0 = c;
    let mut differ = Vec::new();
    for (c, o) in calls.iter().zip(&outs) {
        if o.as_ref().map_or(true, |o| *o != c.want) {
            differ.push(c.name.clone());
        }
    }
    println!("{mode:10} {} identical {} differ  {:.2} s  cpu {:.2} s  items real {} (+{} merged) spec {} (caller {}) waits {} jobs {} hash recomputed {}/{}{}",
             calls.len() - differ.len(), differ.len(), t.elapsed().as_secs_f64(), cpu() - cpu0, d[0], d[7], d[1], d[2], d[3], d[4], d[6], d[5],
             if differ.is_empty() { String::new() } else { format!("  e.g. {}", differ[0]) });
    differ.is_empty()
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    let run = a.first().expect("usage: callcheck <run> [threads]");
    let threads: usize = a.get(1).map_or(8, |t| t.parse().unwrap());
    let workers: usize = a.get(2).map_or(threads, |t| t.parse().unwrap());
    let calls = load(run, threads);
    let home = std::env::var("HOME").unwrap();
    std::env::set_current_dir(std::env::var("ORACLE").unwrap_or(format!("{home}/rmfast-work/oracle/blastprof"))).unwrap();
    let libs = rmblastn::Libraries::default();
    let one = |c: &Call, pool: Option<&blast_rs::rayon::ThreadPool>| match pool {
        Some(p) => rmblastn::call_in(&c.args, &c.mat, &c.query, &libs, p),
        None => rmblastn::call(&c.args, &c.mat, &c.query, &libs),
    };
    // warm the library cache so the modes compare searching, not opening
    for c in &calls {
        let _ = one(c, None);
    }
    let mut ok = true;
    let mut c0 = blast_rs::engine::timing::sched_counts();
    let (t, cpu0) = (std::time::Instant::now(), cpu());
    let outs = calls.iter().map(|c| one(c, None)).collect();
    ok &= report("call", &calls, outs, t, &mut c0, cpu0);
    let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(workers).build().unwrap();
    let (t, cpu0) = (std::time::Instant::now(), cpu());
    let outs = calls.iter().map(|c| one(c, Some(&pool))).collect();
    ok &= report("idle pool", &calls, outs, t, &mut c0, cpu0);
    blast_rs::engine::timing::reset();
    let (t, cpu0) = (std::time::Instant::now(), cpu());
    let outs = pool.install(|| calls.par_iter().map(|c| one(c, Some(&pool))).collect());
    ok &= report("busy pool", &calls, outs, t, &mut c0, cpu0);
    // BLAST_RS_TIMING: the busy-pool mode's phase times, summed over calls
    blast_rs::engine::timing::report();
    let (t, cpu0) = (std::time::Instant::now(), cpu());
    let many: Vec<rmblastn::Call> =
        calls.iter().map(|c| rmblastn::Call { args: &c.args, matrix_dir: &c.mat, query: &c.query }).collect();
    let outs = rmblastn::call_many(&many, &libs, &pool);
    ok &= report("call_many", &calls, outs, t, &mut c0, cpu0);
    std::process::exit(if ok { 0 } else { 1 });
}
