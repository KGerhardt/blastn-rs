//! Per-phase timing and memory diagnostics, printed to stderr when
//! BLAST_RS_TIMING is set.

use std::sync::atomic::{AtomicU64, Ordering::Relaxed};
use std::time::Instant;

pub(crate) const PHASES: [&str; 8] =
    ["read queries", "open target", "setup", "lookup", "units", "traceback", "output", "total"];
static NS: [AtomicU64; 8] = [const { AtomicU64::new(0) }; 8];

static FLT: [AtomicU64; 8] = [const { AtomicU64::new(0) }; 8];

/// Output work done on the row-building threads, summed over threads:
/// build ns, encode ns, batches encoded. The `output` phase covers only the
/// writer thread.
static OUT_NS: [AtomicU64; 3] = [const { AtomicU64::new(0) }; 3];

/// Adds the time since `t0` to output work `i` (0 build, 1 encode) and
/// returns now.
pub fn add_output(i: usize, t0: Instant) -> Instant {
    let now = Instant::now();
    OUT_NS[i].fetch_add((now - t0).as_nanos() as u64, Relaxed);
    if i == 1 {
        OUT_NS[2].fetch_add(1, Relaxed);
    }
    now
}

thread_local! {
    /// This thread's minor fault count at its last [`add`].
    static LAST_FLT: std::cell::Cell<u64> = const { std::cell::Cell::new(u64::MAX) };
}

/// This thread's minor page faults so far, or 0 off Linux.
pub(crate) fn thread_faults() -> u64 {
    #[cfg(target_os = "linux")]
    {
        let mut u: libc::rusage = unsafe { std::mem::zeroed() };
        // SAFETY: getrusage writes the struct
        if unsafe { libc::getrusage(libc::RUSAGE_THREAD, &mut u) } == 0 {
            return u.ru_minflt as u64;
        }
    }
    0
}

/// Adds the time since `t0` to phase `i` and returns now. With timing on,
/// the thread's minor faults since its previous call are charged to `i`.
pub(crate) fn add(i: usize, t0: Instant) -> Instant {
    let now = Instant::now();
    let ns = (now - t0).as_nanos() as u64;
    NS[i].fetch_add(ns, Relaxed);
    if on() {
        let f = thread_faults();
        let last = LAST_FLT.with(|c| c.replace(f));
        if last != u64::MAX {
            FLT[i].fetch_add(f.saturating_sub(last), Relaxed);
        }
    }
    if i == 4 || i == 5 {
        bump_thread(i, ns);
    }
    now
}

/// Scheduler counters so far, for measurement tools.
pub fn sched_counts() -> [u64; 6] {
    let c = crate::seq::sched::recorded();
    std::array::from_fn(|i| c[i])
}

/// Counters a worker process sends to its parent. The layout must match
/// [`absorb`].
pub(crate) fn snapshot() -> Vec<u64> {
    let mut v: Vec<u64> = NS[..7].iter().chain(&FLT).chain(&STAGE_NS).chain(&STAGE_COUNTS)
        .chain(super::subjcache::COUNTS.iter()).map(|x| x.load(Relaxed)).collect();
    v.extend(crate::seq::sched::recorded());
    v.extend(OUT_NS.iter().map(|x| x.load(Relaxed)));
    v
}

/// Adds a worker's [`snapshot`] to this process's counters. Peak held
/// subject bytes become the sum of the workers' peaks.
pub(crate) fn absorb(v: &[u64]) {
    let all = NS[..7].iter().chain(&FLT).chain(&STAGE_NS).chain(&STAGE_COUNTS).chain(super::subjcache::COUNTS.iter());
    let mut n = 0;
    for (x, &d) in all.zip(v) {
        x.fetch_add(d, Relaxed);
        n += 1;
    }
    if let Some(cf) = v.get(n..n + 7) {
        crate::seq::sched::add_recorded(cf);
    }
    for (x, &d) in OUT_NS.iter().zip(v.get(n + 7..).unwrap_or(&[])) {
        x.fetch_add(d, Relaxed);
    }
}

/// Zeroes the phase times.
pub fn reset() {
    for x in &NS {
        x.store(0, Relaxed);
    }
}

/// Prints the timing report to stderr when BLAST_RS_TIMING is set.
pub fn report() {
    if std::env::var_os("BLAST_RS_TIMING").is_none() {
        return;
    }
    // The library API records no total, so use the sum of the phases.
    let sum: u64 = NS[..7].iter().map(|x| x.load(Relaxed)).sum();
    let total = (if NS[7].load(Relaxed) == 0 { sum } else { NS[7].load(Relaxed) }).max(1) as f64;
    for (i, name) in PHASES.iter().enumerate() {
        let ns = if i == 7 { total } else { NS[i].load(Relaxed) as f64 };
        eprintln!("timing {name:13} {:8.3} s {:5.1}%", ns / 1e9, 100.0 * ns / total);
    }
    eprintln!("timing output build {:.3} thread-s, encode {:.3} thread-s ({} batches), write {:.3} s",
              OUT_NS[0].load(Relaxed) as f64 / 1e9, OUT_NS[1].load(Relaxed) as f64 / 1e9, OUT_NS[2].load(Relaxed),
              NS[6].load(Relaxed) as f64 / 1e9);
    let f: Vec<String> = PHASES[..7].iter().zip(&FLT).map(|(n, x)| format!("{n}={}", x.load(Relaxed))).collect();
    eprintln!("timing minor faults by phase (a thread's since its previous phase) {}", f.join(" "));
    report_stages();
    crate::kstats::report();
    let cf = crate::seq::sched::recorded();
    eprintln!("timing scheduled items caller {} (+{} merged) helpers {} (caller {}) waits {} helper jobs {}", cf[0], cf[5],
              cf[1], cf[2], cf[3], cf[4]);
    eprintln!("timing commit wait {:8.3} s (caller parked on a helper's head item)", cf[6] as f64 / 1e9);
    let sc: Vec<u64> = super::subjcache::COUNTS.iter().map(|x| x.load(Relaxed)).collect();
    eprintln!("timing traceback shared subjects requested {} fallbacks {} decoded {} bytes {:.1} MB peak_held {:.1} MB",
              sc[0], sc[1], sc[2], sc[3] as f64 / 1e6, sc[4] as f64 / 1e6);
    let (hwm, _) = rss_kb();
    eprintln!("timing peak rss {:8.1} MB (VmHWM)", hwm as f64 / 1024.0);
    eprintln!("timing allocator {}", crate::alloc::name());
}

pub(crate) fn on() -> bool {
    static ON: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
    *ON.get_or_init(|| std::env::var_os("BLAST_RS_TIMING").is_some())
}

/// (VmHWM, VmRSS) in kB from /proc/self/status, 0 where unreadable.
pub(crate) fn rss_kb() -> (u64, u64) {
    let s = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    let get = |k: &str| {
        s.lines()
            .find(|l| l.starts_with(k))
            .and_then(|l| l.split_whitespace().nth(1))
            .and_then(|v| v.parse().ok())
            .unwrap_or(0)
    };
    (get("VmHWM:"), get("VmRSS:"))
}

thread_local! {
    /// Largest prelim hit lists in bytes handed to the traceback on this
    /// thread since the last [`take_prelim_peak`].
    static PRELIM_PEAK: std::cell::Cell<usize> = const { std::cell::Cell::new(0) };
}

/// Records the size of a batch's prelim hit lists before the traceback.
pub(crate) fn note_prelim<H>(lists: &[Vec<crate::hits::list::List<H>>]) {
    if !on() {
        return;
    }
    let b: usize = lists
        .iter()
        .flatten()
        .map(|l| std::mem::size_of::<crate::hits::list::List<H>>() + l.hsps.capacity() * std::mem::size_of::<H>())
        .sum();
    PRELIM_PEAK.with(|c| c.set(c.get().max(b)));
}

fn take_prelim_peak() -> usize {
    PRELIM_PEAK.with(|c| c.replace(0))
}

/// Bytes of glibc heap in use, or 0 elsewhere. Compared with RSS this shows
/// how much free memory the arenas keep.
fn heap_in_use() -> u64 {
    #[cfg(all(target_os = "linux", target_env = "gnu"))]
    {
        // mallinfo2 needs glibc 2.33+, so look it up at run time and fall
        // back to malloc_info on older systems.
        type MallInfo2 = unsafe extern "C" fn() -> libc::mallinfo2;
        static MI2: std::sync::OnceLock<Option<MallInfo2>> = std::sync::OnceLock::new();
        let f = MI2.get_or_init(|| {
            if std::env::var_os("BLAST_RS_NO_MALLINFO2").is_some() {
                return None;
            }
            // SAFETY: dlsym with a NUL-terminated name; a non-null result is
            // glibc's mallinfo2, whose signature this is
            let p = unsafe { libc::dlsym(std::ptr::null_mut(), c"mallinfo2".as_ptr()) };
            (!p.is_null()).then(|| unsafe { std::mem::transmute::<*mut libc::c_void, MallInfo2>(p) })
        });
        match f {
            Some(f) => {
                // SAFETY: mallinfo2 only reads the allocator's counters
                let m = unsafe { f() };
                (m.uordblks + m.hblkhd) as u64
            }
            None => heap_in_use_xml().unwrap_or(0),
        }
    }
    #[cfg(not(all(target_os = "linux", target_env = "gnu")))]
    {
        0
    }
}

/// Heap in use from malloc_info, for any glibc version: current system
/// bytes minus free chunks, plus mmapped chunks.
#[cfg(all(target_os = "linux", target_env = "gnu"))]
fn heap_in_use_xml() -> Option<u64> {
    let mut buf: *mut libc::c_char = std::ptr::null_mut();
    let mut len: libc::size_t = 0;
    // SAFETY: open_memstream fills buf/len, valid after fclose; buf is
    // freed with free(3) as its contract asks
    let text = unsafe {
        let f = libc::open_memstream(&mut buf, &mut len);
        if f.is_null() {
            return None;
        }
        libc::malloc_info(0, f);
        libc::fclose(f);
        if buf.is_null() {
            return None;
        }
        let s = String::from_utf8_lossy(std::slice::from_raw_parts(buf as *const u8, len)).into_owned();
        libc::free(buf as *mut libc::c_void);
        s
    };
    xml_in_use(&text)
}

/// Parses the totals after the last `</heap>` in malloc_info output.
#[cfg_attr(not(all(target_os = "linux", target_env = "gnu")), allow(dead_code))]
fn xml_in_use(text: &str) -> Option<u64> {
    let tail = &text[text.rfind("</heap>")?..];
    let size = |key: &str| -> Option<u64> {
        let rest = &tail[tail.find(key)? + key.len()..];
        let v = &rest[rest.find("size=\"")? + 6..];
        v[..v.find('"')?].parse().ok()
    };
    let current = size("<system type=\"current\"")?;
    let free = size("<total type=\"fast\"")? + size("<total type=\"rest\"")?;
    Some(current.saturating_sub(free) + size("<total type=\"mmap\"").unwrap_or(0))
}

/// Per-part record for the BLAST_RS_TIMING diagnostics.
type PartRec = (f64, f64, bool, u64, usize, u64, [u64; 6]);

pub(crate) struct PartDiag {
    t0: Instant,
    caller: std::thread::ThreadId,
    in_flight: std::sync::atomic::AtomicUsize,
    peak: std::sync::atomic::AtomicUsize,
    /// Per part: start s, wall s, run by a helper, VmRSS kB after, largest
    /// prelim hit list bytes, heap bytes in use after, per-thread stage ns.
    rec: std::sync::Mutex<Vec<Option<PartRec>>>,
}

impl PartDiag {
    pub(crate) fn new(n: usize) -> Self {
        PartDiag {
            t0: Instant::now(),
            caller: std::thread::current().id(),
            in_flight: 0.into(),
            peak: 0.into(),
            rec: std::sync::Mutex::new(vec![None; n]),
        }
    }

    /// Runs part `k` with `f` and records it.
    pub(crate) fn part<X>(&self, k: usize, f: impl FnOnce() -> X) -> X {
        let now = self.in_flight.fetch_add(1, Relaxed) + 1;
        self.peak.fetch_max(now, Relaxed);
        let t = Instant::now();
        take_prelim_peak();
        take_thread();
        let x = f();
        let th = take_thread();
        let secs = t.elapsed().as_secs_f64();
        self.in_flight.fetch_sub(1, Relaxed);
        let helper = std::thread::current().id() != self.caller;
        let (_, rss) = rss_kb();
        let rec = ((t - self.t0).as_secs_f64(), secs, helper, rss, take_prelim_peak(), heap_in_use(), th);
        let mut all = self.rec.lock().unwrap_or_else(|e| e.into_inner());
        if all.len() <= k {
            // streamed parts are numbered as they arrive
            all.resize(k + 1, None);
        }
        all[k] = Some(rec);
        x
    }

    /// Prints per-part lines and a summary. `sizes[k]` is (first record,
    /// records, bases, unmasked bases, split).
    pub(crate) fn report(&self, sizes: &[(usize, usize, usize, usize, bool)]) {
        let rec = self.rec.lock().unwrap_or_else(|e| e.into_inner());
        let mut secs: Vec<f64> = Vec::new();
        for (k, &(first, n, bases, um, split)) in sizes.iter().enumerate() {
            let Some((start, s, helper, rss, prelim, heap, th)) = rec.get(k).copied().flatten() else { continue };
            secs.push(s);
            eprintln!("timing part {k} recs {first}+{n} bases {bases} unmasked {um} split {} start {start:.3} secs {s:.3} by {} rss_mb {:.1} prelim_mb {:.1} heap_mb {:.1}",
                      u8::from(split), if helper { "helper" } else { "caller" }, rss as f64 / 1024.0,
                      prelim as f64 / 1048576.0, heap as f64 / 1048576.0);
            let f = |i: usize| th[i] as f64 / 1e9;
            eprintln!("timing part {k} on_thread units {:.3} traceback {:.3} scan_ung {:.3} gapped {:.3} finalize {:.3}",
                      f(4), f(5), f(0), f(2), f(3));
        }
        secs.sort_by(f64::total_cmp);
        let q = |f: f64| secs.get(((secs.len() as f64 - 1.0) * f).round() as usize).copied().unwrap_or(0.0);
        eprintln!("timing parts done {} secs sum {:.3} min {:.3} median {:.3} max {:.3} in_flight_peak {} wall {:.3}",
                  secs.len(), secs.iter().sum::<f64>(), q(0.0), q(0.5), q(1.0), self.peak.load(Relaxed),
                  self.t0.elapsed().as_secs_f64());
    }
}

static STAGE_NS: [AtomicU64; 4] = [const { AtomicU64::new(0) }; 4];
/// Seeds and initial HSPs.
static STAGE_COUNTS: [AtomicU64; 2] = [const { AtomicU64::new(0) }; 2];

thread_local! {
    /// This thread's stage and phase ns since the last [`take_thread`], i.e.
    /// a part's own share when it runs on one thread.
    static THREAD_NS: std::cell::Cell<[u64; 6]> = const { std::cell::Cell::new([0; 6]) };
}

fn bump_thread(i: usize, ns: u64) {
    THREAD_NS.with(|c| {
        let mut a = c.get();
        a[i] += ns;
        c.set(a);
    });
}

/// Adds the time since `t0` to prelim stage `i`.
pub(crate) fn stage(i: usize, t0: Instant) {
    let ns = t0.elapsed().as_nanos() as u64;
    STAGE_NS[i].fetch_add(ns, Relaxed);
    bump_thread(i, ns);
}

/// Adds one chunk's seed and initial HSP counts.
pub(crate) fn stage_counts(seeds: u64, inits: u64) {
    STAGE_COUNTS[0].fetch_add(seeds, Relaxed);
    STAGE_COUNTS[1].fetch_add(inits, Relaxed);
}

fn take_thread() -> [u64; 6] {
    THREAD_NS.with(|c| c.replace([0; 6]))
}

fn report_stages() {
    let ns: Vec<f64> = STAGE_NS.iter().map(|x| x.load(Relaxed) as f64 / 1e9).collect();
    let tb = NS[5].load(Relaxed) as f64 / 1e9;
    let all = ns[0] + ns[2] + ns[3] + tb;
    let row = |name: &str, s: f64| eprintln!("timing stage {name:15} {s:9.3} thread-s {:5.1}%", 100.0 * s / all.max(1e-9));
    row("scan+ungapped", ns[0]);
    row("gapped prelim", ns[2]);
    row("finalize", ns[3]);
    row("traceback", tb);
    eprintln!("timing stage counts seeds {} initial_hsps {} ",
              STAGE_COUNTS[0].load(Relaxed), STAGE_COUNTS[1].load(Relaxed));
}
