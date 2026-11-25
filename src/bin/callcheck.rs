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
//!
//! `CALLCHECK=session`: what the session store's Parquet copy costs typed
//! hits (docs/plans/library_api.md S3): wall and CPU with and without it,
//! the appends' serial time, and the hits checked as in G1.
//!
//! `CALLCHECK=hits`: the typed results instead (docs/plans/maskeraide_hits.md
//! §5): `call_hits_many` printed by `RmHits::write_tabular` against the
//! captured output (G1); the same with `qseq sseq` dropped from `-outfmt`
//! (no alignment kept) against the captured rows less those two fields;
//! each alignment's `btop()` against the `btop` column `call` prints, and
//! its `query_segment()` against `qseq` without gaps (G2).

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
          c0: &mut [u64; 6], cpu0: f64) -> bool {
    let c = blast_rs::engine::timing::sched_counts();
    let d: Vec<u64> = c.iter().zip(c0.iter()).map(|(a, b)| a - b).collect();
    *c0 = c;
    let mut differ = Vec::new();
    for (c, o) in calls.iter().zip(&outs) {
        if o.as_ref().map_or(true, |o| *o != c.want) {
            differ.push(c.name.clone());
        }
    }
    println!("{mode:10} {} identical {} differ  {:.2} s  cpu {:.2} s  items caller {} (+{} merged) helpers {} (caller {}) waits {} jobs {}{}",
             calls.len() - differ.len(), differ.len(), t.elapsed().as_secs_f64(), cpu() - cpu0, d[0], d[5], d[1], d[2], d[3], d[4],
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
    #[cfg(feature = "store")]
    if std::env::var("CALLCHECK").as_deref() == Ok("session") {
        std::process::exit(if session(&calls, &libs, workers) { 0 } else { 1 });
    }
    #[cfg(feature = "store")]
    if std::env::var("CALLCHECK").as_deref() == Ok("merged") {
        std::process::exit(if merged(&calls, &libs, workers) { 0 } else { 1 });
    }
    #[cfg(feature = "store")]
    if std::env::var("CALLCHECK").as_deref() == Ok("search") {
        std::process::exit(if search(&calls, &libs, workers) { 0 } else { 1 });
    }
    if matches!(std::env::var("CALLCHECK").as_deref(), Ok("session") | Ok("search")) {
        eprintln!("CALLCHECK=session and =search need the store feature");
        std::process::exit(2);
    }
    if std::env::var("CALLCHECK").as_deref() == Ok("hits") {
        std::process::exit(if hits(&calls, &libs, workers) { 0 } else { 1 });
    }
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

/// The `-outfmt` value's columns of `args`, and `args` with it replaced by
/// `f(columns)`.
fn with_cols(args: &[String], f: impl Fn(&[String]) -> Vec<String>) -> (Vec<String>, Vec<String>) {
    // `-outfmt <v>` or `-outfmt=<v>`
    let (k, pre) = match args.iter().position(|a| a == "-outfmt") {
        Some(k) => (k + 1, ""),
        None => (args.iter().position(|a| a.starts_with("-outfmt=")).expect("-outfmt"), "-outfmt="),
    };
    let toks: Vec<String> = args[k][pre.len()..].split_whitespace().map(String::from).collect();
    let cols = toks[1..].to_vec();
    let mut new = args.to_vec();
    new[k] = format!("{pre}{}", std::iter::once(toks[0].clone()).chain(f(&cols)).collect::<Vec<_>>().join(" "));
    (cols, new)
}

/// `CALLCHECK=session` (docs/plans/library_api.md S3): what the session
/// store's Parquet copy costs a caller of typed hits. Every call as typed
/// hits only (`call_hits_in`), then as typed hits plus its store rows
/// (`call_hits_rows_in`), appended in call order to one session and finished;
/// wall and CPU of each, the second's hits checked as in G1, and the rows
/// stored against the hits.
#[cfg(feature = "store")]
fn session(calls: &[Call], libs: &rmblastn::Libraries, workers: usize) -> bool {
    use blast_rs::output::store::session::Session;
    let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(workers).build().unwrap();
    // warm the library cache
    for c in calls.iter().take(1) {
        let _ = rmblastn::call_hits(&c.args, &c.mat, &c.query, libs);
    }
    let rows = |h: &rmblastn::RmHits, c: &Call| {
        let (cols, _) = with_cols(&c.args, |c| c.to_vec());
        let mut out = Vec::new();
        h.write_tabular(&rmblastn::parse_columns(&cols), &mut out).is_ok() && out == c.want
    };
    let mut ok = true;
    for round in 0..2 {
        let (t, cpu0) = (std::time::Instant::now(), cpu());
        let res: Vec<_> = pool.install(|| {
            calls.par_iter().map(|c| rmblastn::call_hits_in(&c.args, &c.mat, &c.query, libs, &pool)).collect()
        });
        let (w1, c1) = (t.elapsed().as_secs_f64(), cpu() - cpu0);
        let bad1 = calls.iter().zip(&res).filter(|(c, r)| !r.as_ref().is_ok_and(|h| rows(h, c))).count();
        let dir = std::env::temp_dir().join(format!("callcheck_session_{}", std::process::id()));
        let _ = std::fs::create_dir_all(&dir);
        let path = dir.join("session.parquet");
        let (t, cpu0) = (std::time::Instant::now(), cpu());
        let s = Session::open(&path).expect("session");
        let res: Vec<_> = pool.install(|| {
            calls.par_iter().map(|c| rmblastn::call_hits_rows_in(&c.args, &c.mat, &c.query, libs, &pool, &s)).collect()
        });
        let t_calls = t.elapsed().as_secs_f64();
        let mut bad2 = 0;
        let mut nrows = 0u64;
        for (c, r) in calls.iter().zip(res) {
            match r {
                Ok((h, cr)) => {
                    bad2 += usize::from(!rows(&h, c));
                    nrows += h.hits.len() as u64;
                    s.append(&c.name, cr).expect("append");
                }
                Err(_) => bad2 += 1,
            }
        }
        let t_app = t.elapsed().as_secs_f64() - t_calls;
        s.finish().expect("finish");
        let (w2, c2) = (t.elapsed().as_secs_f64(), cpu() - cpu0);
        println!("  session: calls {t_calls:.2} s, appends {t_app:.2} s, finish {:.2} s", w2 - t_calls - t_app);
        let size = std::fs::metadata(&path).map_or(0, |m| m.len());
        let _ = std::fs::remove_dir_all(&dir);
        println!("round {round}: hits only {w1:.2} s wall {c1:.2} s CPU ({bad1} differ); hits + session {w2:.2} s wall \
                  {c2:.2} s CPU ({bad2} differ); CPU +{:.1}%, {nrows} rows, {:.1} MB",
                 100.0 * (c2 / c1.max(1e-9) - 1.0), size as f64 / 1e6);
        ok &= bad1 == 0 && bad2 == 0;
    }
    ok
}

/// A FASTA query as owned (title, residues) records.
#[cfg(feature = "store")]
fn fasta_records(q: &[u8]) -> Vec<(Vec<u8>, Vec<u8>)> {
    let mut recs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
    for line in q.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        match line.strip_prefix(b">") {
            Some(t) => recs.push((t.to_vec(), Vec::new())),
            None => {
                if let Some(r) = recs.last_mut() {
                    r.1.extend_from_slice(line);
                }
            }
        }
    }
    recs
}

/// `CALLCHECK=merged` (docs/plans/library_api.md S4, mode 3's shape): the
/// calls grouped by their arguments (the same stage, matrix and library),
/// each group's records, call after call, through ONE `rmblastn::search`.
/// Its rows must be the group's captured outputs in call order: default
/// mode searches each query as if alone, so a call's batching can't change
/// a record's hits. Prints per group the records, hits, time and peak RSS.
#[cfg(feature = "store")]
fn merged(calls: &[Call], libs: &rmblastn::Libraries, workers: usize) -> bool {
    let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(workers).build().unwrap();
    let dir = std::env::temp_dir().join(format!("callcheck_merged_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    let mut groups: Vec<(Vec<String>, Vec<&Call>)> = Vec::new();
    for c in calls {
        let key: Vec<String> = blast_rs::cli::take_opt(c.args.clone(), "-query").0;
        match groups.iter_mut().find(|g| g.0 == key) {
            Some(g) => g.1.push(c),
            None => groups.push((key, vec![c])),
        }
    }
    let mut ok = true;
    for (gi, (key, cs)) in groups.iter().enumerate() {
        let recs: Vec<(Vec<u8>, Vec<u8>)> = cs.iter().flat_map(|c| fasta_records(&c.query)).collect();
        let want: Vec<u8> = cs.iter().flat_map(|c| c.want.iter().copied()).collect();
        let refs = recs.iter().map(|(t, r)| rmblastn::QueryRef { title: t, residues: r });
        let (cols, _) = with_cols(&cs[0].args, |c| c.to_vec());
        let cols = rmblastn::parse_columns(&cols);
        let kept = dir.join(format!("g{gi}.parquet"));
        let mut out = Vec::new();
        let (mut next, mut order_ok, mut rows) = (0usize, true, 0usize);
        let (t, cpu0) = (std::time::Instant::now(), cpu());
        let r = rmblastn::search(key, &cs[0].mat, libs, Some(&pool), refs, &kept.to_string_lossy(), |first, n, h| {
            order_ok &= first == next;
            next = first + n;
            rows += h.hits.len();
            h.write_tabular(&cols, &mut out)
        });
        let good = r.is_ok() && order_ok && next == recs.len() && out == want;
        ok &= good;
        let res: usize = recs.iter().map(|r| r.1.len()).sum();
        println!("group {gi}: {} calls, {} records, {:.1} Mb, {rows} hits: {}  {:.2} s wall {:.2} s CPU{}", cs.len(),
                 recs.len(), res as f64 / 1e6, if good { "identical" } else { "DIFFER" }, t.elapsed().as_secs_f64(),
                 cpu() - cpu0, r.err().map_or(String::new(), |e| format!("  ({e})")));
    }
    let _ = std::fs::remove_dir_all(&dir);
    ok
}

/// `CALLCHECK=search` (docs/plans/library_api.md S4): every call's query
/// as borrowed records through `rmblastn::search` (helpers from a pool of
/// `workers`): the fragments must come contiguous and in record order,
/// cover every record, and print the call's captured rows when
/// concatenated; each call's Parquet copy is checked for its row count.
/// `BLAST_RS_QUERY_WINDOW` (small) makes many windows, out of order.
#[cfg(feature = "store")]
fn search(calls: &[Call], libs: &rmblastn::Libraries, workers: usize) -> bool {
    let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(workers).build().unwrap();
    let dir = std::env::temp_dir().join(format!("callcheck_search_{}", std::process::id()));
    let _ = std::fs::create_dir_all(&dir);
    let (t, cpu0) = (std::time::Instant::now(), cpu());
    let mut bad = Vec::new();
    let (mut nrec, mut nhits) = (0usize, 0usize);
    for c in calls {
        // the query as owned records, handed over borrowed
        let mut recs: Vec<(Vec<u8>, Vec<u8>)> = Vec::new();
        for line in c.query.split(|&b| b == b'\n') {
            let line = line.strip_suffix(b"\r").unwrap_or(line);
            match line.strip_prefix(b">") {
                Some(t) => recs.push((t.to_vec(), Vec::new())),
                None => {
                    if let Some(r) = recs.last_mut() {
                        r.1.extend_from_slice(line);
                    }
                }
            }
        }
        let refs = recs.iter().map(|(t, r)| rmblastn::QueryRef { title: t, residues: r });
        let (cols, _) = with_cols(&c.args, |c| c.to_vec());
        let cols = rmblastn::parse_columns(&cols);
        let kept = dir.join(format!("{}.parquet", c.name));
        let mut out = Vec::new();
        let (mut next, mut order_ok, mut rows) = (0usize, true, 0usize);
        let r = rmblastn::search(&c.args, &c.mat, libs, Some(&pool), refs, &kept.to_string_lossy(), |first, n, h| {
            order_ok &= first == next;
            next = first + n;
            rows += h.hits.len();
            h.write_tabular(&cols, &mut out)
        });
        let stored = blast_rs::results::Results::open(&kept)
            .and_then(|f| f.read(&blast_rs::results::Filter::default()))
            .ok()
            .map(|v| v.iter().map(|b| b.num_rows() as u64).sum::<u64>());
        let good = matches!(r, Ok(k) if k == recs.len()) && order_ok && next == recs.len() && out == c.want
            && stored == Some(rows as u64);
        if !good {
            bad.push(format!("{} (ok {} order {order_ok} covered {next}/{} same {} stored {stored:?}/{rows})", c.name,
                             r.is_ok(), recs.len(), out == c.want));
        }
        nrec += recs.len();
        nhits += rows;
    }
    let _ = std::fs::remove_dir_all(&dir);
    println!("search     {} identical {} differ  {:.2} s wall {:.2} s CPU  ({nrec} records, {nhits} hits){}",
             calls.len() - bad.len(), bad.len(), t.elapsed().as_secs_f64(), cpu() - cpu0,
             bad.first().map_or(String::new(), |b| format!("  e.g. {b}")));
    bad.is_empty()
}

fn hits(calls: &[Call], libs: &rmblastn::Libraries, workers: usize) -> bool {
    let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(workers).build().unwrap();
    let mut ok = true;
    // G1: the rows from typed hits
    let t = std::time::Instant::now();
    let many: Vec<rmblastn::Call> =
        calls.iter().map(|c| rmblastn::Call { args: &c.args, matrix_dir: &c.mat, query: &c.query }).collect();
    let res = rmblastn::call_hits_many(&many, libs, &pool);
    let mut bad = Vec::new();
    let mut nhits = 0usize;
    for (c, r) in calls.iter().zip(&res) {
        let (cols, _) = with_cols(&c.args, |c| c.to_vec());
        let mut out = Vec::new();
        let good = r.as_ref().is_ok_and(|h| {
            nhits += h.hits.len();
            h.write_tabular(&rmblastn::parse_columns(&cols), &mut out).is_ok() && out == c.want
        });
        if !good {
            bad.push(c.name.clone());
        }
    }
    println!("hits       {} identical {} differ  {:.2} s  ({nhits} hits){}", calls.len() - bad.len(), bad.len(),
             t.elapsed().as_secs_f64(), bad.first().map_or(String::new(), |b| format!("  e.g. {b}")));
    ok &= bad.is_empty();
    // without qseq/sseq: no alignment kept, rows less the two fields
    let t = std::time::Instant::now();
    let short: Vec<(Vec<String>, Vec<String>)> =
        calls.iter().map(|c| with_cols(&c.args, |c| c.iter().filter(|x| !matches!(x.as_str(), "qseq" | "sseq")).cloned().collect())).collect();
    let many: Vec<rmblastn::Call> = calls
        .iter()
        .zip(&short)
        .map(|(c, s)| rmblastn::Call { args: &s.1, matrix_dir: &c.mat, query: &c.query })
        .collect();
    let res18 = rmblastn::call_hits_many(&many, libs, &pool);
    let mut bad = Vec::new();
    for ((c, s), r) in calls.iter().zip(&short).zip(&res18) {
        let (keep, _) = with_cols(&s.1, |c| c.to_vec());
        let idx: Vec<usize> = s.0.iter().enumerate().filter(|(_, x)| !matches!(x.as_str(), "qseq" | "sseq")).map(|(i, _)| i).collect();
        let mut want = Vec::new();
        for line in c.want.split(|&b| b == b'\n').filter(|l| !l.is_empty()) {
            let f: Vec<&[u8]> = line.split(|&b| b == b'\t').collect();
            want.extend_from_slice(&idx.iter().map(|&i| f[i]).collect::<Vec<_>>().join(&b'\t'));
            want.push(b'\n');
        }
        let mut out = Vec::new();
        let good = r.as_ref().is_ok_and(|h| {
            h.hits.iter().all(|x| x.aln.is_none())
                && h.write_tabular(&rmblastn::parse_columns(&keep), &mut out).is_ok()
                && out == want
        });
        if !good {
            bad.push(c.name.clone());
        }
    }
    println!("hits-18    {} identical {} differ  {:.2} s{}", calls.len() - bad.len(), bad.len(), t.elapsed().as_secs_f64(),
             bad.first().map_or(String::new(), |b| format!("  e.g. {b}")));
    ok &= bad.is_empty();
    // G2: btop and the query segment
    let t = std::time::Instant::now();
    let wide: Vec<(Vec<String>, Vec<String>)> =
        calls.iter().map(|c| with_cols(&c.args, |c| c.iter().cloned().chain(["btop".to_string()]).collect())).collect();
    let many: Vec<rmblastn::Call> = calls
        .iter()
        .zip(&wide)
        .map(|(c, w)| rmblastn::Call { args: &w.1, matrix_dir: &c.mat, query: &c.query })
        .collect();
    let texts = rmblastn::call_many(&many, libs, &pool);
    let mut bad = Vec::new();
    for ((c, w), (txt, h)) in calls.iter().zip(&wide).zip(texts.iter().zip(&res)) {
        let qseq = w.0.iter().position(|x| x == "qseq").unwrap();
        let good = match (txt, h) {
            (Ok(txt), Ok(h)) => {
                let rows: Vec<&[u8]> = txt.split(|&b| b == b'\n').filter(|l| !l.is_empty()).collect();
                rows.len() == h.hits.len()
                    && rows.iter().zip(&h.hits).all(|(row, x)| {
                        let f: Vec<&[u8]> = row.split(|&b| b == b'\t').collect();
                        let a = x.aln.as_ref().unwrap();
                        let mut b = Vec::new();
                        a.btop(&mut b);
                        let seg: Vec<u8> = f[qseq].iter().copied().filter(|&c| c != b'-').collect();
                        b == *f.last().unwrap() && a.query_segment() == &seg[..] && a.len() == f[qseq].len()
                    })
            }
            _ => false,
        };
        if !good {
            bad.push(c.name.clone());
        }
    }
    println!("btop/seg   {} identical {} differ  {:.2} s{}", calls.len() - bad.len(), bad.len(), t.elapsed().as_secs_f64(),
             bad.first().map_or(String::new(), |b| format!("  e.g. {b}")));
    ok && bad.is_empty()
}
