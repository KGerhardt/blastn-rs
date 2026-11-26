//! `-procs K` (docs/decisions.md, "Worker processes"): the run's threads
//! shared among K worker processes of about T/K threads each, so each
//! process's address-space lock (page faults, the allocator's
//! mmap/munmap/madvise) is shared by its own threads only, and its hot
//! data stays near them (8 threads: one AMD CCX and its L3).
//!
//! The parent process (the `blastn` or `rmblastn` program as run) starts K
//! copies of its own executable with the same command line and
//! `BLAST_RS_PROCS_WORKER` set; each is the ordinary engine on its share
//! of the threads. Through each worker's standard input and output (a
//! framed binary protocol, [`write_frame`]):
//!
//! - the parent sends an init frame: the worker's threads, its share of
//!   the decoded-subject budget (the run's total unchanged), and what only
//!   the whole input decides: the default mode's contiguous table choice
//!   ([`seed_rule`], as the one-process run makes it), or under
//!   `-warts-and-all` the file's partitions ([`LazyParts`]; the parent
//!   reads the file once, as one process does) and the worker's share of
//!   them (contiguous, by threads);
//! - default mode: a worker's query reader asks the parent for the next
//!   unit when it runs out (a byte range of the query file cut at record
//!   starts, about the window size it wants, with its first record's
//!   index and `-parse_deflines` count), so workers pull work as they go;
//!   the parent cuts the file as it is asked ([`Starts`]; ids checked
//!   there, before any of them is searched);
//! - each finished batch goes back as the caller's encoded result rows
//!   (the result database's batches, tagged with their record range); the
//!   parent decodes them and hands them to the run's own sink (the result
//!   database writer: any order, its order index puts them back), so every
//!   output is the one-process run's;
//! - at the end, the worker's run-wide counters (`BLAST_RS_TIMING`) and
//!   peak RSS, summed or listed by the parent.
//!
//! The database is opened by each worker (memory-mapped: shared through
//! the page cache). A worker that fails, or ends without its summary,
//! fails the run; the others are stopped.

use super::*;
use crate::query::window::{Checkpoint, Starts};
use std::io::{BufReader, BufWriter, Read, Write};
use std::sync::{Arc, Mutex, OnceLock};

/// The environment variable marking a worker process (its index).
const ENV_WORKER: &str = "BLAST_RS_PROCS_WORKER";

/// The command line a binary was given (its workers get the same); set
/// only by the `blastn` and `rmblastn` programs.
static ARGV: OnceLock<Vec<String>> = OnceLock::new();

/// Called by the `blastn` and `rmblastn` programs with their command
/// line: worker processes may be started (a library caller never does).
pub fn binary(argv: &[String]) {
    let _ = ARGV.set(argv.to_vec());
}

/// Whether this process is a worker of a `-procs` run.
pub fn is_worker() -> bool {
    std::env::var_os(ENV_WORKER).is_some()
}

/// A worker's error when its parent closed the protocol (the parent then
/// reports the run's error; the worker leaves quietly).
const PARENT_GONE: &str = "worker: the parent process stopped";

/// A worker's failure: its message on standard error (none when the
/// parent stopped first: the parent's says why), exit code 3.
pub fn worker_exit(e: &str) -> ! {
    if !e.starts_with(PARENT_GONE) && !e.starts_with("worker: the parent process:") {
        eprintln!("BLAST engine error: {e}");
    }
    std::process::exit(3)
}

/// A `-procs` run's workers: the threads of each (T/K, the remainder
/// spread over the first ones).
#[derive(Clone, Debug)]
pub struct Procs {
    pub threads: Vec<usize>,
}

/// Prints why a `-procs` run runs as one process.
pub fn note(r: &Resolved, why: &str) {
    if r.procs > 1 && !is_worker() {
        eprintln!("Note: -procs {}: {why}; running as one process", r.procs);
    }
}

/// Refuses `-procs` outside the `blastn` and `rmblastn` programs: worker
/// processes are copies of the running executable, which for a library
/// caller is its own program (for Python, the interpreter). A library
/// caller uses `-num_threads`.
pub fn in_process(r: &Resolved) -> Result<(), String> {
    if r.procs > 1 && ARGV.get().is_none() && !is_worker() {
        return Err(format!(
            "-procs {}: worker processes are started by the blastn and rmblastn programs only \
             (they run copies of the program itself); in process, use -num_threads",
            r.procs
        ));
    }
    Ok(())
}

/// The run's worker processes (`None`: the run is one process, as by
/// default; with `-procs` given, a one-line note says why). A library
/// caller's `-procs` is refused ([`in_process`]).
pub fn plan(r: &Resolved) -> Result<Option<Procs>, String> {
    in_process(r)?;
    if r.procs <= 1 || is_worker() {
        return Ok(None);
    }
    let rmblast = r.program == crate::cli::frontend::Program::Rmblastn;
    let file = if rmblast {
        r.query != "-" && std::fs::metadata(&r.query).map(|m| m.is_file()).unwrap_or(false)
    } else {
        crate::query::window::seekable(&r.query)
    };
    if !file {
        note(r, "the query is not a plain FASTA/FASTQ file (standard input, compressed or empty), so it can't be cut into byte ranges");
        return Ok(None);
    }
    if !per_query(r) && Batcher::new(false, 0).map(|b| b.is_fixed()).unwrap_or(true) {
        note(r, "-warts-and-all with $BATCH_SIZE cuts its batches from the whole file");
        return Ok(None);
    }
    Ok(Some(Procs { threads: split(r.threads, r.procs) }))
}

/// `t` threads over `k` processes: t/k each, the remainder one each to the
/// first ones.
fn split(t: usize, k: usize) -> Vec<usize> {
    let k = k.clamp(1, t.max(1));
    (0..k).map(|i| t / k + usize::from(i < t % k)).collect()
}

// ---------------------------------------------------------------------------
// frames: a tag byte, a little-endian u64 length, the payload

fn write_frame(w: &mut impl Write, tag: u8, payload: &[u8]) -> std::io::Result<()> {
    w.write_all(&[tag])?;
    w.write_all(&(payload.len() as u64).to_le_bytes())?;
    w.write_all(payload)?;
    w.flush()
}

/// The next frame, or `None` at the end of the input.
fn read_frame(r: &mut impl Read) -> std::io::Result<Option<(u8, Vec<u8>)>> {
    let mut tag = [0u8; 1];
    match r.read(&mut tag)? {
        0 => return Ok(None),
        _ => {}
    }
    let mut n = [0u8; 8];
    r.read_exact(&mut n)?;
    let mut p = vec![0u8; u64::from_le_bytes(n) as usize];
    r.read_exact(&mut p)?;
    Ok(Some((tag[0], p)))
}

/// A payload being written.
#[derive(Default)]
struct Enc(Vec<u8>);

impl Enc {
    fn u64(&mut self, x: u64) -> &mut Self {
        self.0.extend_from_slice(&x.to_le_bytes());
        self
    }
    fn bytes(&mut self, b: &[u8]) -> &mut Self {
        self.u64(b.len() as u64);
        self.0.extend_from_slice(b);
        self
    }
}

/// A payload being read.
struct Dec<'a>(&'a [u8]);

impl<'a> Dec<'a> {
    fn u64(&mut self) -> Result<u64, String> {
        let (a, b) = self.0.split_at_checked(8).ok_or("worker protocol: a short frame")?;
        self.0 = b;
        Ok(u64::from_le_bytes(a.try_into().unwrap()))
    }
    fn bytes(&mut self) -> Result<&'a [u8], String> {
        let n = self.u64()? as usize;
        let (a, b) = self.0.split_at_checked(n).ok_or("worker protocol: a short frame")?;
        self.0 = b;
        Ok(a)
    }
}

const NO_LEN: u64 = u64::MAX;

fn lut_code(t: LutType) -> u64 {
    match t {
        LutType::SmallNa => 0,
        LutType::Na => 1,
        LutType::Mb => 2,
    }
}

fn lut_type(c: u64) -> Result<LutType, String> {
    Ok(match c {
        0 => LutType::SmallNa,
        1 => LutType::Na,
        2 => LutType::Mb,
        _ => return Err("worker protocol: a bad table type".into()),
    })
}

// ---------------------------------------------------------------------------
// what the parent decides for the whole input

/// The default mode's contiguous table choice ([`run_seed_rule`]) as the
/// one-process run makes it: on the records from the start until the
/// choice can't change ([`seed_settled`]), else on every record. `None`:
/// no rule (a discontiguous template, or `-warts-and-all`).
fn seed_rule(r: &Resolved) -> Result<Option<(LutType, usize)>, String> {
    if !per_query(r) || r.core.mb_template_length != 0 {
        return Ok(None);
    }
    let lo = LayerOptions::from_resolved(r);
    let ws = r.core.word_size as usize;
    let th = crate::seq::pool::Threads::process(r.threads)?;
    let mut rd = QueryReader::open(&r.query, r.program == crate::cli::frontend::Program::Rmblastn, r.query_loc)?;
    let (mut recs, mut stored) = (Vec::new(), Vec::new());
    let mut size = 1usize << 16;
    while let Some(w) = rd.window(size)? {
        let w = w.into_records();
        let m = crate::seq::sched::fill(th.pool(), th.helpers(), w.len(), |i| query_layer::stored_masks(&w[i], &lo));
        for x in m {
            stored.push(x?);
        }
        recs.extend(w);
        if seed_settled(&recs, &stored, &lo, ws) {
            break;
        }
        size = size.saturating_mul(2);
    }
    Ok(Some(run_seed_rule(&recs, &stored, &lo, ws)?))
}

/// `-warts-and-all`'s partitions of the query file ([`LazyParts::scan`]:
/// the file read once, `-parse_deflines` ids checked).
fn warts_parts(r: &Resolved) -> Result<LazyParts, String> {
    LazyParts { path: r.query.clone(), loc: r.query_loc, parse: r.parse_deflines,
                rmblast: r.program == crate::cli::frontend::Program::Rmblastn, p: r.query_parts.max(1), records: 0,
                total: 0, checks: Vec::new(), mine: None }
        .scan(r)
}

/// `-warts-and-all`'s P partitions over the workers: contiguous, in
/// proportion to their threads.
fn warts_shares(p: usize, threads: &[usize]) -> Vec<std::ops::Range<usize>> {
    let total: usize = threads.iter().sum::<usize>().max(1);
    let mut upto = 0usize;
    threads.iter().map(|&t| {
        let a = p * upto / total;
        upto += t;
        a..p * upto / total
    }).collect()
}

fn put_lazy(e: &mut Enc, lz: &LazyParts, mine: std::ops::Range<usize>) {
    e.u64(lz.p as u64).u64(lz.records as u64).u64(lz.total as u64).u64((lz.total >> 64) as u64);
    e.u64(mine.start as u64).u64(mine.end as u64).u64(lz.checks.len() as u64);
    for c in &lz.checks {
        e.u64(c.offset).u64(c.index as u64).u64(c.cum as u64).u64((c.cum >> 64) as u64).u64(c.anon as u64);
    }
}

fn get_lazy(d: &mut Dec, r: &Resolved) -> Result<LazyParts, String> {
    let p = d.u64()? as usize;
    let records = d.u64()? as usize;
    let total = d.u64()? as u128 | (d.u64()? as u128) << 64;
    let mine = d.u64()? as usize..d.u64()? as usize;
    let n = d.u64()? as usize;
    let mut checks = Vec::with_capacity(n);
    for _ in 0..n {
        let offset = d.u64()?;
        let index = d.u64()? as usize;
        let cum = d.u64()? as u128 | (d.u64()? as u128) << 64;
        checks.push(Checkpoint { offset, index, cum, anon: d.u64()? as usize });
    }
    Ok(LazyParts { path: r.query.clone(), loc: r.query_loc, parse: r.parse_deflines,
                   rmblast: r.program == crate::cli::frontend::Program::Rmblastn, p, records, total, checks,
                   mine: Some(mine) })
}

// ---------------------------------------------------------------------------
// the parent

/// A worker's end: its counters and peak RSS (kB) once it sent them.
struct Summary {
    hwm_kb: u64,
}

enum Msg<X> {
    Batch(X),
    Summary(usize, Vec<u8>),
    End(usize, Result<(), String>),
    Fail(String),
}

/// Runs the search in the worker processes of `procs`: their batches,
/// decoded by `decode` (on a thread per worker), go to `sink` (on this
/// thread) in completion order. `extra`: the caller's payload for its
/// workers ([`Init::extra`]). Returns the number of query records.
pub fn run_parent<X: Send>(r: &Resolved, tgt: &Target, procs: &Procs, extra: &[u8],
                           decode: &(dyn Fn(&[u8]) -> Result<X, String> + Sync), sink: &mut SendSink<X>)
                           -> Result<usize, String> {
    let t_all = std::time::Instant::now();
    let argv = ARGV.get().ok_or("-procs: no command line")?;
    let exe = std::env::current_exe().map_err(|e| format!("-procs: this program's path: {e}"))?;
    let k = procs.threads.len();
    let mut kids = Vec::with_capacity(k);
    for i in 0..k {
        let child = std::process::Command::new(&exe)
            .args(argv)
            .env(ENV_WORKER, i.to_string())
            .stdin(std::process::Stdio::piped())
            .stdout(std::process::Stdio::piped())
            .stderr(std::process::Stdio::inherit())
            .spawn();
        match child {
            Ok(c) => kids.push(c),
            Err(e) => {
                stop(&mut kids);
                return Err(format!("-procs: cannot start worker process {i}: {e}"));
            }
        }
    }
    let res = parent_inner(r, tgt, procs, extra, decode, sink, &mut kids);
    if res.is_err() {
        stop(&mut kids);
    }
    timing::add(7, t_all);
    res
}

/// Kills and reaps the workers still running.
fn stop(kids: &mut [std::process::Child]) {
    for c in kids.iter_mut() {
        let _ = c.kill();
        let _ = c.wait();
    }
}

fn parent_inner<X: Send>(r: &Resolved, tgt: &Target, procs: &Procs, extra: &[u8],
                         decode: &(dyn Fn(&[u8]) -> Result<X, String> + Sync), sink: &mut SendSink<X>,
                         kids: &mut [std::process::Child]) -> Result<usize, String> {
    let k = kids.len();
    let total_threads: usize = procs.threads.iter().sum();
    let rmblast = r.program == crate::cli::frontend::Program::Rmblastn;
    // the whole input's facts, while the workers open the database
    let t = std::time::Instant::now();
    let lazy = if per_query(r) { None } else { Some(warts_parts(r)?) };
    let seed = seed_rule(r)?;
    timing::add(0, t);
    let size = std::fs::metadata(&r.query).map(|m| m.len()).ok();
    let budget = subjcache::budget(total_threads, r.subject_memory);
    let mut stdins = Vec::with_capacity(k);
    for (i, c) in kids.iter_mut().enumerate() {
        let t = procs.threads[i];
        let mut e = Enc::default();
        e.u64(i as u64).u64(k as u64).u64(t as u64);
        e.u64((budget as u128 * t as u128 / total_threads.max(1) as u128) as u64);
        e.u64(size.map_or(NO_LEN, |n| (n as u128 * t as u128 / total_threads.max(1) as u128) as u64));
        match seed {
            Some((lut, w)) => e.u64(2).u64(lut_code(lut)).u64(w as u64),
            None => e.u64(1),
        };
        e.bytes(extra);
        match &lazy {
            Some(lz) => {
                e.u64(1);
                put_lazy(&mut e, lz, warts_shares(lz.p, &procs.threads)[i].clone());
            }
            None => {
                e.u64(0);
            }
        }
        let mut w = c.stdin.take().ok_or("-procs: a worker's input")?;
        write_frame(&mut w, b'I', &e.0).map_err(|e| format!("-procs: worker process {i}: {e}"))?;
        stdins.push(Some(w));
    }
    let outs: Vec<std::process::ChildStdout> =
        kids.iter_mut().map(|c| c.stdout.take().ok_or("-procs: a worker's output")).collect::<Result<_, _>>()?;
    let units = std::sync::atomic::AtomicUsize::new(0);
    let unit_counts: Vec<std::sync::atomic::AtomicUsize> = (0..k).map(|_| Default::default()).collect();
    let records = std::sync::atomic::AtomicUsize::new(0);
    let mut summaries: Vec<Option<Summary>> = (0..k).map(|_| None).collect();
    let result = std::thread::scope(|s| -> Result<(), String> {
        // the dispatcher: units as the workers ask, cut from the file as it
        // goes
        let (main_tx, main_rx) = std::sync::mpsc::sync_channel::<Msg<X>>(4 * k);
        let (want_tx, want_rx) = std::sync::mpsc::channel::<(usize, u64)>();
        {
            let main_tx = main_tx.clone();
            let (units, unit_counts, records) = (&units, &unit_counts, &records);
            let default_mode = lazy.is_none();
            // a unit: the window the worker asks for, at most an even share
            // of the file (an input of fewer windows than workers still
            // reaches them all)
            let share = size.map_or(u64::MAX, |n| n.div_ceil(k as u64).max(1));
            s.spawn(move || {
                let mut stdins = stdins;
                let mut ids = r.parse_deflines.then(crate::output::tabular::IdState::default);
                let mut scan = if default_mode {
                    match Starts::open(&r.query, rmblast, ids.as_mut()) {
                        Ok(s) => Some(s),
                        Err(e) => {
                            let _ = main_tx.send(Msg::Fail(e));
                            return;
                        }
                    }
                } else {
                    None
                };
                let mut next: Option<Checkpoint> = None;
                let mut started = false;
                let mut failed = false;
                for (i, want) in want_rx {
                    if failed {
                        continue;
                    }
                    let unit = (|| -> Result<Option<(Checkpoint, u64)>, String> {
                        let Some(sc) = scan.as_mut() else { return Ok(None) };
                        if !started {
                            next = sc.next_start()?;
                            started = true;
                        }
                        let Some(from) = next.take() else { return Ok(None) };
                        loop {
                            match sc.next_start()? {
                                None => {
                                    records.store(sc.done().0, std::sync::atomic::Ordering::Relaxed);
                                    return Ok(Some((from, NO_LEN)));
                                }
                                Some(c) if c.offset - from.offset >= want.clamp(1, share) => {
                                    let len = c.offset - from.offset;
                                    next = Some(c);
                                    return Ok(Some((from, len)));
                                }
                                Some(_) => {}
                            }
                        }
                    })();
                    let frame = match unit {
                        Ok(Some((c, len))) => {
                            units.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            unit_counts[i].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
                            let mut e = Enc::default();
                            e.u64(c.offset).u64(len).u64(c.index as u64).u64(c.anon as u64);
                            (b'U', e.0)
                        }
                        Ok(None) => (b'X', Vec::new()),
                        Err(e) => {
                            failed = true;
                            // the workers' next asks find their input closed
                            stdins.iter_mut().for_each(|x| drop(x.take()));
                            let _ = main_tx.send(Msg::Fail(e));
                            continue;
                        }
                    };
                    if let Some(w) = stdins[i].as_mut() {
                        // a worker gone: its reader reports it
                        if write_frame(w, frame.0, &frame.1).is_err() {
                            stdins[i] = None;
                        }
                    }
                }
            });
        }
        for (i, out) in outs.into_iter().enumerate() {
            let (main_tx, want_tx) = (main_tx.clone(), want_tx.clone());
            s.spawn(move || {
                let mut rd = BufReader::with_capacity(1 << 20, out);
                let mut summed = false;
                let end = loop {
                    let f = match read_frame(&mut rd) {
                        Ok(f) => f,
                        Err(e) => break Err(e.to_string()),
                    };
                    match f {
                        None if summed => break Ok(()),
                        None => break Err("it ended without finishing".into()),
                        Some((b'R', p)) => {
                            let want = Dec(&p).u64();
                            match want {
                                Ok(w) => {
                                    let _ = want_tx.send((i, w));
                                }
                                Err(e) => break Err(e),
                            }
                        }
                        Some((b'B', p)) => match decode(&p) {
                            Ok(x) => {
                                if main_tx.send(Msg::Batch(x)).is_err() {
                                    break Ok(());
                                }
                            }
                            Err(e) => break Err(e),
                        },
                        Some((b'S', p)) => {
                            summed = true;
                            let _ = main_tx.send(Msg::Summary(i, p));
                        }
                        Some((t, _)) => break Err(format!("worker protocol: an unknown frame {t}")),
                    }
                };
                drop(want_tx);
                let _ = main_tx.send(Msg::End(i, end));
            });
        }
        drop((main_tx, want_tx));
        let mut err: Option<String> = None;
        let mut ended = 0usize;
        let kill = |kids: &mut [std::process::Child]| {
            for c in kids.iter_mut() {
                let _ = c.kill();
            }
        };
        for msg in main_rx {
            match msg {
                Msg::Batch(x) => {
                    if err.is_none() {
                        let t = std::time::Instant::now();
                        if let Err(e) = sink(tgt, x) {
                            err = Some(e);
                            kill(kids);
                        }
                        timing::add(6, t);
                    }
                }
                Msg::Summary(i, p) => {
                    let mut d = Dec(&p);
                    let hwm_kb = d.u64().unwrap_or(0);
                    let n = d.u64().unwrap_or(0) as usize;
                    let v: Vec<u64> = (0..n).map_while(|_| d.u64().ok()).collect();
                    timing::absorb(&v);
                    summaries[i] = Some(Summary { hwm_kb });
                }
                Msg::End(i, end) => {
                    ended += 1;
                    let status = kids[i].wait();
                    if err.is_none() {
                        let failed = match (&end, &status) {
                            (Err(e), _) => Some(e.clone()),
                            (_, Err(e)) => Some(e.to_string()),
                            (_, Ok(st)) if !st.success() => Some(st.to_string()),
                            _ => None,
                        };
                        if let Some(why) = failed {
                            err = Some(format!("-procs: worker process {i} of {k} failed ({why})"));
                            kill(kids);
                        }
                    }
                    if ended == k {
                        break;
                    }
                }
                Msg::Fail(e) => {
                    if err.is_none() {
                        err = Some(e);
                        kill(kids);
                    }
                }
            }
        }
        err.map_or(Ok(()), Err)
    });
    result?;
    if timing::on() {
        let list = |v: Vec<String>| v.join(",");
        eprintln!("timing procs workers {k} threads {} {} {} ({}) worker peak rss MB {}",
                  list(procs.threads.iter().map(|t| t.to_string()).collect()),
                  if lazy.is_some() { "partitions" } else { "units" },
                  match &lazy {
                      Some(lz) => lz.p,
                      None => units.load(std::sync::atomic::Ordering::Relaxed),
                  },
                  match &lazy {
                      Some(lz) => list(warts_shares(lz.p, &procs.threads).iter().map(|m| format!("{}..{}", m.start, m.end))
                                       .collect()),
                      None => list(unit_counts.iter().map(|u| u.load(std::sync::atomic::Ordering::Relaxed).to_string())
                                   .collect()),
                  },
                  list(summaries.iter().map(|s| s.as_ref().map_or("?".into(), |s| format!("{:.1}", s.hwm_kb as f64 / 1024.0)))
                       .collect()));
    }
    Ok(match &lazy {
        Some(lz) => lz.records,
        None => records.into_inner(),
    })
}

// ---------------------------------------------------------------------------
// a worker

/// What a worker is told before it searches.
pub struct Init {
    pub index: usize,
    /// its threads
    pub threads: usize,
    /// its share of the decoded-subject budget, bytes
    pub subject_bytes: usize,
    size: Option<u64>,
    seed: Option<(LutType, usize)>,
    lazy: Option<Vec<u8>>,
    /// the caller's payload ([`run_parent`]'s `extra`)
    pub extra: Vec<u8>,
}

/// A worker's init frame from the parent (on standard input).
pub fn worker_init() -> Result<Init, String> {
    let f = read_frame(&mut std::io::stdin().lock()).map_err(|e| format!("worker: {e}"))?;
    let Some((b'I', p)) = f else { return Err("worker: no init frame from the parent process".into()) };
    let mut d = Dec(&p);
    let index = d.u64()? as usize;
    let _k = d.u64()?;
    let threads = d.u64()? as usize;
    let subject_bytes = d.u64()? as usize;
    let size = Some(d.u64()?).filter(|&n| n != NO_LEN);
    let seed = match d.u64()? {
        2 => Some((lut_type(d.u64()?)?, d.u64()? as usize)),
        _ => None,
    };
    let extra = d.bytes()?.to_vec();
    // the partitions are read once the worker's options are set
    let lazy = match d.u64()? {
        1 => Some(d.0.to_vec()),
        _ => None,
    };
    Ok(Init { index, threads, subject_bytes, size, seed, lazy, extra })
}

/// A worker's units of the query file, asked of the parent.
pub(crate) struct Units {
    out: Arc<Mutex<BufWriter<std::fs::File>>>,
    path: String,
    rmblast: bool,
    loc: Option<crate::query::Range>,
    parse: bool,
}

impl Units {
    /// The next unit, about `want` bytes: its reader and (`-parse_deflines`)
    /// id numbering; `None`: no more.
    pub(crate) fn next(&mut self, want: usize)
                       -> Result<Option<(QueryReader, Option<crate::output::tabular::IdState>)>, String> {
        let lost = |e: std::io::Error| format!("worker: the parent process: {e}");
        {
            let mut w = self.out.lock().unwrap_or_else(|e| e.into_inner());
            let mut e = Enc::default();
            e.u64(want as u64);
            write_frame(&mut *w, b'R', &e.0).map_err(lost)?;
        }
        let f = read_frame(&mut std::io::stdin().lock()).map_err(lost)?;
        match f {
            Some((b'U', p)) => {
                let mut d = Dec(&p);
                let offset = d.u64()?;
                let len = Some(d.u64()?).filter(|&n| n != NO_LEN);
                let index = d.u64()? as usize;
                let anon = d.u64()? as usize;
                let c = Checkpoint { offset, index, cum: 0, anon };
                let rd = QueryReader::open_range(&self.path, &c, len, self.rmblast, self.loc)?;
                Ok(Some((rd, self.parse.then(|| crate::output::tabular::IdState::resume(anon)))))
            }
            Some((b'X', _)) => Ok(None),
            Some((t, _)) => Err(format!("worker protocol: an unknown frame {t}")),
            None => Err(PARENT_GONE.into()),
        }
    }
}

/// A worker's search: `r` (its threads and subject budget set from
/// `init`) on its units or partitions, each finished batch encoded by
/// `each` (on the thread that ran it) and sent to the parent; then its
/// counters.
pub fn run_worker(r: &Resolved, tgt: &Target, init: &Init, each: &EachHook<Vec<u8>>) -> Result<(), String> {
    let fd = std::io::stdout().lock();
    let file = std::os::fd::AsFd::as_fd(&fd).try_clone_to_owned().map_err(|e| format!("worker: {e}"))?;
    drop(fd);
    let out = Arc::new(Mutex::new(BufWriter::with_capacity(1 << 20, std::fs::File::from(file))));
    let rmblast = r.program == crate::cli::frontend::Program::Rmblastn;
    let units = Units { out: out.clone(), path: r.query.clone(), rmblast, loc: r.query_loc, parse: r.parse_deflines };
    let lazy = match &init.lazy {
        Some(b) => Some(get_lazy(&mut Dec(b), r)?),
        None => None,
    };
    let seed = if lazy.is_some() { None } else { Some(init.seed) };
    let t = std::time::Instant::now();
    let feed = Feed::worker(r, units, seed, lazy, init.size)?;
    timing::add(0, t);
    let th = crate::seq::pool::Threads::process(r.threads)?;
    let mut sink = |_: &Target, x: Vec<u8>| -> Result<(), String> {
        let mut w = out.lock().unwrap_or_else(|e| e.into_inner());
        write_frame(&mut *w, b'B', &x).map_err(|e| format!("worker: the parent process: {e}"))
    };
    let cap = 2 * r.threads.max(1);
    let res = run_on_inner(r, feed, tgt, RunOptions::default(), Output::Drain(each, &mut sink, cap), th, &mut ());
    crate::query::mask::ultra::release();
    res?;
    let mut e = Enc::default();
    let v = timing::snapshot();
    e.u64(timing::rss_kb().0).u64(v.len() as u64);
    for x in v {
        e.u64(x);
    }
    let mut w = out.lock().unwrap_or_else(|e| e.into_inner());
    write_frame(&mut *w, b'S', &e.0).map_err(|e| format!("worker: the parent process: {e}"))
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn threads_split_spreads_the_remainder() {
        assert_eq!(split(8, 2), vec![4, 4]);
        assert_eq!(split(7, 3), vec![3, 2, 2]);
        assert_eq!(split(3, 5), vec![1, 1, 1]);
        assert_eq!(split(64, 8).iter().sum::<usize>(), 64);
    }

    #[test]
    fn warts_shares_tile_the_partitions() {
        assert_eq!(warts_shares(8, &[4, 4]), vec![0..4, 4..8]);
        assert_eq!(warts_shares(4, &[3, 3, 2]), vec![0..1, 1..3, 3..4]);
        assert_eq!(warts_shares(2, &[1, 1, 1, 1]), vec![0..0, 0..1, 1..1, 1..2]);
    }

    #[test]
    fn library_callers_cannot_start_workers() {
        // no binary() here: the test harness is a library caller
        let q = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"); // any readable file
        let res = |a: &[&str]| crate::cli::frontend::resolve_program(crate::cli::frontend::Program::Blastn, a).unwrap();
        let one = res(&["-query", q, "-db", "d", "-num_threads", "2"]);
        assert!(in_process(&one).is_ok());
        let two = res(&["-query", q, "-db", "d", "-num_threads", "2", "-procs", "2"]);
        let e = in_process(&two).unwrap_err();
        assert!(e.contains("-procs 2") && e.contains("-num_threads"), "{e}");
        assert!(plan(&two).is_err());
    }

    #[test]
    fn frames_round_trip() {
        let mut v = Vec::new();
        write_frame(&mut v, b'B', b"abc").unwrap();
        write_frame(&mut v, b'X', b"").unwrap();
        let mut r = std::io::Cursor::new(v);
        assert_eq!(read_frame(&mut r).unwrap(), Some((b'B', b"abc".to_vec())));
        assert_eq!(read_frame(&mut r).unwrap(), Some((b'X', Vec::new())));
        assert_eq!(read_frame(&mut r).unwrap(), None);
    }
}
