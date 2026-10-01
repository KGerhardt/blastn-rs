//! perf_scan: performance mode's gate 1 — seeding and the ungapped stage
//! streamed along whole sequences (`perf::scan_sequence`), one thread.
//!
//!   perf_scan <genome.fa> <db prefix> <BLASTMAT dir> <rmblastn args...>
//!
//! Prints seeds, extensions and saved extensions per sequence base (both
//! strands counted, as the compatibility-mode figures are), time, and the
//! most diagonals tracked at once. With PERF_BASELINE=1 it also runs compatibility
//! mode's seeding and ungapped stage on the same sequences, cut into
//! RepeatMasker's batches (one thread), for comparison. With
//! PERF_THREADS=<n> the scan runs by regions (`perf::REGION`) on n
//! threads, and prints a hash of every saved extension in order, which
//! must not depend on n. With PERF_COMPARE=1, each sequence is also run
//! through compatibility mode's pipeline as one whole query with exact
//! diagonal tracking, and its saved extensions compared with the scan's
//! (as sets: the scan runs in genome order, BLAST per subject).

use blast_rs::{
    compat,
    digest::mix,
    perf::{self, WordIndex},
    query::read_fasta,
    search::{self, Library, Observer, SearchParams},
    seed::Hit,
    ungapped::Extension,
};
use std::{env, process::exit, time::{Duration, Instant}};

/// Counts live heap bytes and their peak (to tell live memory from what
/// the allocator keeps).
struct Counting;
static LIVE: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);
static PEAK: std::sync::atomic::AtomicUsize = std::sync::atomic::AtomicUsize::new(0);

unsafe impl std::alloc::GlobalAlloc for Counting {
    unsafe fn alloc(&self, l: std::alloc::Layout) -> *mut u8 {
        let p = unsafe { std::alloc::System.alloc(l) };
        if !p.is_null() {
            let now = LIVE.fetch_add(l.size(), std::sync::atomic::Ordering::Relaxed) + l.size();
            PEAK.fetch_max(now, std::sync::atomic::Ordering::Relaxed);
        }
        p
    }
    unsafe fn dealloc(&self, p: *mut u8, l: std::alloc::Layout) {
        unsafe { std::alloc::System.dealloc(p, l) };
        LIVE.fetch_sub(l.size(), std::sync::atomic::Ordering::Relaxed);
    }
    unsafe fn realloc(&self, p: *mut u8, l: std::alloc::Layout, new: usize) -> *mut u8 {
        let q = unsafe { std::alloc::System.realloc(p, l, new) };
        if !q.is_null() {
            if new > l.size() {
                let now = LIVE.fetch_add(new - l.size(), std::sync::atomic::Ordering::Relaxed) + new - l.size();
                PEAK.fetch_max(now, std::sync::atomic::Ordering::Relaxed);
            } else {
                LIVE.fetch_sub(l.size() - new, std::sync::atomic::Ordering::Relaxed);
            }
        }
        q
    }
}

#[global_allocator]
static ALLOC: Counting = Counting;

/// Hash of every subject's gapped-stage results, and the subject count.
#[derive(Default)]
struct GappedHash(u64, usize);

impl Observer for GappedHash {
    fn gapped(&mut self, oid: u32, _: &[blast_rs::gapped::InitHsp], tries: &[blast_rs::gapped::Try],
              hsps: &[blast_rs::gapped::Hsp]) {
        let mut h = mix(self.0, oid);
        for t in tries {
            for v in [t.index, t.score, t.q_start, t.q_stop, t.s_start, t.s_stop, t.saved as i32] {
                h = mix(h, v as u32);
            }
        }
        for x in hsps {
            for v in [x.score, x.q_off, x.q_end, x.s_off, x.s_end] {
                h = mix(h, v as u32);
            }
        }
        self.0 = h;
        self.1 += 1;
    }
}

/// Collects compatibility mode's saved extensions.
#[derive(Default)]
struct Collect(Vec<Extension>);

impl Observer for Collect {
    fn extensions(&mut self, e: &[Extension]) {
        self.0.extend(e.iter().filter(|e| e.saved));
    }
}

/// Times compatibility mode's seeding + ungapped stage (stopping each
/// call's clock when the ungapped stage is done) and counts its work.
#[derive(Default)]
struct Baseline {
    start: Option<Instant>,
    time: Duration,
    seeds: u64,
    exts: u64,
    saved: u64,
}

impl Observer for Baseline {
    fn batch(&mut self, _: &search::BatchInfo) {
        self.start = Some(Instant::now());
    }
    fn seeds(&mut self, h: &[Hit]) {
        self.seeds += h.len() as u64;
    }
    fn extensions(&mut self, e: &[Extension]) {
        self.exts += e.len() as u64;
        self.saved += e.iter().filter(|e| e.saved).count() as u64;
    }
    fn ungapped_done(&mut self) {
        self.time += self.start.take().unwrap().elapsed();
    }
}

fn main() {
    let a: Vec<String> = env::args().collect();
    if a.len() < 4 {
        eprintln!("usage: perf_scan <genome.fa> <db prefix> <BLASTMAT dir> <rmblastn args...>");
        exit(2);
    }
    let p = SearchParams::from_rmblastn_args(&a[4..], &a[3]).unwrap_or_else(|e| {
        eprintln!("rmblastn arguments: {e}");
        exit(2);
    });
    let t = Instant::now();
    let lib = Library::open(&a[2]).expect("open library");
    let idx = WordIndex::for_params(&lib.db, &p);
    let lut = p.word_size.min(12);
    let t_idx = t.elapsed();
    let seqs = read_fasta(&a[1]).expect("read genome");
    let bases: usize = seqs.iter().map(|s| s.len()).sum();
    let t = Instant::now();
    let (mut seeds, mut exts, mut saved, mut maxd, mut slots) = (0u64, 0u64, 0u64, 0usize, 0usize);
    let (mut score_sum, mut hash, mut warm) = (0i64, 0u64, 0u64);
    let fold = |h: u64, x: &perf::Saved| {
        [x.oid, x.minus as u32, x.q_start as u32, x.s_start as u32, x.length as u32, x.score as u32]
            .iter().fold(h, |h, &v| mix(h, v))
    };
    // (the pipeline mode skips the plain scan)
    let plain_scan = env::var("PERF_PIPELINE").is_err();
    match env::var("PERF_THREADS").ok().map(|v| v.parse::<usize>().expect("PERF_THREADS")) {
        None => {
            for s in seqs.iter().filter(|_| plain_scan) {
                let st = perf::scan_sequence(&lib, &idx, &p, s, |x| {
                    score_sum += x.score as i64;
                    hash = fold(hash, &x);
                });
                (seeds, exts, saved, maxd) = (seeds + st.seeds, exts + st.extensions, saved + st.saved, maxd.max(st.max_diagonals));
                slots = slots.max(st.table_slots);
            }
        }
        Some(threads) => {
            use rayon::prelude::*;
            let sps: Vec<perf::StrandParams> = seqs.iter().map(|s| perf::StrandParams::new(&lib, &p, s)).collect();
            let rl = env::var("PERF_REGION").ok().map(|v| v.parse::<usize>().expect("PERF_REGION")).unwrap_or(perf::REGION);
            let regions: Vec<(usize, bool, std::ops::Range<usize>)> = seqs.iter().enumerate()
                .flat_map(|(i, s)| [false, true].into_iter().flat_map(move |m| {
                    (0..s.len()).step_by(rl).map(move |a| (i, m, a..(a + rl).min(s.len())))
                }))
                .collect();
            let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("thread pool");
            let out: Vec<(perf::ScanStats, u64, i64)> = pool.install(|| regions.par_iter().map(|(i, m, r)| {
                let (mut h, mut ss) = (0u64, 0i64);
                let st = perf::scan_region(&lib, &idx, &p, &sps[*i], &seqs[*i], *m, r.clone(), |x| {
                    ss += x.score as i64;
                    h = fold(h, &x);
                });
                (st, h, ss)
            }).collect());
            for (st, h, ss) in out {
                (seeds, exts, saved, maxd) = (seeds + st.seeds, exts + st.extensions, saved + st.saved, maxd.max(st.max_diagonals));
                (hash, score_sum, warm) = (mix(mix(hash, h as u32), (h >> 32) as u32), score_sum + ss, warm + st.warm_up_extensions);
                slots = slots.max(st.table_slots);
            }
            println!("{} regions on {threads} threads; {warm} warm-up extensions", regions.len());
        }
    }
    let t_scan = t.elapsed();
    let b2 = 2.0 * bases as f64;
    println!("{} seqs, {bases} bases; W{} lut {lut}; library + index {t_idx:.2?}", seqs.len(), p.word_size);
    println!("seeds {seeds} ({:.2}/base), extensions {exts} ({:.2}/base), saved {saved} ({:.4}/base), score sum {score_sum}, hash {hash:016x}",
             seeds as f64 / b2, exts as f64 / b2, saved as f64 / b2);
    if let Ok(threads) = env::var("PERF_PIPELINE") {
        // the streaming pipeline vs one whole-sequence call per sequence
        let threads: usize = threads.parse().expect("PERF_PIPELINE=<threads>");
        let rl = env::var("PERF_REGION").ok().map(|v| v.parse::<usize>().expect("PERF_REGION")).unwrap_or(perf::REGION);
        let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let titles = blast_rs::query::read_fasta_titles(&a[1]).expect("titles");
        let ids: Vec<&[u8]> = titles.iter().map(|t| blast_rs::output::first_token(t)).collect();
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().expect("thread pool");
        // each sequence's rows are written as it is emitted, not kept
        let out_path = env::var("PERF_OUT").unwrap_or_else(|_| "/dev/null".into());
        let file = std::sync::Mutex::new((std::io::BufWriter::new(std::fs::File::create(&out_path).expect("output file")), 0usize));
        // PERF_SAMPLE=<seconds>: print the live heap that often
        if let Some(secs) = env::var("PERF_SAMPLE").ok().map(|v| v.parse::<u64>().expect("PERF_SAMPLE")) {
            let t0 = Instant::now();
            std::thread::spawn(move || loop {
                std::thread::sleep(std::time::Duration::from_secs(secs));
                eprintln!("SAMPLE {:6.0} s live {} MB", t0.elapsed().as_secs_f64(), LIVE.load(std::sync::atomic::Ordering::Relaxed) >> 20);
            });
        }
        let base_live = LIVE.load(std::sync::atomic::Ordering::Relaxed);
        PEAK.store(base_live, std::sync::atomic::Ordering::Relaxed);
        let t = Instant::now();
        let mut opts = perf::PerfOptions { region_len: rl, ..Default::default() };
        if let Ok(v) = env::var("PERF_SLACK") {
            opts.release_slack = v.parse().expect("PERF_SLACK");
        }
        let stats = pool.install(|| perf::search_with(&lib, &idx, &p, &qs, &opts, |i, hits| {
            if env::var("PERF_SAMPLE").is_ok() {
                eprintln!("EMIT seq {i}: live {} MB", LIVE.load(std::sync::atomic::Ordering::Relaxed) >> 20);
            }
            let mut txt = Vec::new();
            search::write_tabular(&mut txt, &lib, &ids[i..i + 1], &qs[i..i + 1], std::slice::from_ref(&hits));
            let mut f = file.lock().unwrap();
            use std::io::Write;
            f.0.write_all(&txt).expect("write output");
            f.1 += txt.iter().filter(|&&c| c == b'\n').count();
        }));
        let (mut w, rows) = file.into_inner().unwrap();
        use std::io::Write;
        w.flush().expect("flush");
        let t_pipe = t.elapsed();
        println!("pipeline: {rows} rows on {threads} threads, regions of {rl}; {t_pipe:.2?}; live heap peak {} MB (before the pipeline {} MB); {} subjects recomputed (release slack {}); reruns {} groups / {} initial HSPs; seams {} edge groups, {} initial HSPs",
                 PEAK.load(std::sync::atomic::Ordering::Relaxed) >> 20, base_live >> 20, stats.recomputed, opts.release_slack,
                 stats.reruns, stats.rerun_inits, stats.seam_actives, stats.seam_inits);
        // PERF_EXPECT=<stock rmblastn output for the same sequences, whole>
        // (needs PERF_OUT)
        if let Ok(path) = env::var("PERF_EXPECT") {
            let ours = std::fs::read(&out_path).expect("read output");
            let want = std::fs::read(&path).expect("read expected");
            let (a, b): (Vec<&[u8]>, Vec<&[u8]>) = (ours.split(|&c| c == b'\n').collect(), want.split(|&c| c == b'\n').collect());
            let differ = a.iter().zip(&b).filter(|(x, y)| x != y).count();
            println!("rmblastn: {} rows; {}", b.len().saturating_sub(1),
                     if ours == want { "output BYTE-IDENTICAL".to_string() } else { format!("{differ} rows differ") });
            if let Some((x, y)) = a.iter().zip(&b).find(|(x, y)| x != y) {
                println!("  first difference:\n    ours     {}\n    rmblastn {}", String::from_utf8_lossy(&x[..x.len().min(160)]),
                         String::from_utf8_lossy(&y[..y.len().min(160)]));
            }
        }
        if env::var("PERF_REFERENCE").is_ok() {
            let ours = std::fs::read(&out_path).expect("read output (needs PERF_OUT)");
            let t = Instant::now();
            let reference: Vec<Vec<blast_rs::output::HitList>> =
                qs.iter().map(|s| search::search_call(&lib, &p, &[s]).pop().unwrap()).collect();
            let t_ref = t.elapsed();
            let mut theirs = Vec::new();
            search::write_tabular(&mut theirs, &lib, &ids, &qs, &reference);
            let (a, b): (Vec<&[u8]>, Vec<&[u8]>) = (ours.split(|&c| c == b'\n').collect(), theirs.split(|&c| c == b'\n').collect());
            let differ = a.iter().zip(&b).filter(|(x, y)| x != y).count();
            println!("reference (one whole-sequence call each, 1 thread): {} rows, {t_ref:.2?}; {}",
                     b.len() - 1, if ours == theirs { "output IDENTICAL".to_string() } else { format!("{differ} rows differ") });
            if ours != theirs {
                if let Some((x, y)) = a.iter().zip(&b).find(|(x, y)| x != y) {
                    println!("  first difference:\n    ours   {}\n    theirs {}", String::from_utf8_lossy(&x[..x.len().min(160)]),
                             String::from_utf8_lossy(&y[..y.len().min(160)]));
                }
            }
        }
    }
    if env::var("PERF_STALE").is_ok() {
        // does a reused workspace change results? fresh vs after other work
        let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        for engine in [search::GappedEngine::Lanes, search::GappedEngine::Scalar] {
            let mut pe = SearchParams::from_rmblastn_args(&a[4..], &a[3]).unwrap();
            pe.gapped_engine = engine;
            let run = |w: &mut search::Workspace, s: &[u8]| {
                let mut g = GappedHash::default();
                let h = search::search_call_with(&lib, &pe, &[s], w, &mut g);
                (g.0, h.iter().flat_map(|l| l.iter()).map(|l| l.hsps.len()).sum::<usize>())
            };
            let fresh = run(&mut search::Workspace::default(), qs[0]);
            let mut w = search::Workspace::default();
            // dirty the workspace with other sequence pieces first
            let other: Vec<u8> = qs[0].iter().rev().copied().collect();
            for k in 0..4 {
                let piece = &other[k * other.len() / 5..(k + 1) * other.len() / 5];
                run(&mut w, piece);
            }
            let reused = run(&mut w, qs[0]);
            println!("stale {engine:?}: fresh {:016x} ({} hsps), reused {:016x} ({} hsps) -> {}", fresh.0, fresh.1, reused.0,
                     reused.1, if fresh == reused { "SAME" } else { "DIFFERENT" });
        }
    }
    if env::var("PERF_ENGINES").is_ok() {
        // one whole-sequence call per sequence: SIMD lanes vs scalar gapped DP
        let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let ids: Vec<&[u8]> = qs.iter().map(|_| &b"q"[..]).collect();
        let mut txt = Vec::new();
        for engine in [search::GappedEngine::Lanes, search::GappedEngine::Scalar] {
            let mut pe = SearchParams::from_rmblastn_args(&a[4..], &a[3]).unwrap();
            pe.gapped_engine = engine;
            let mut g = GappedHash::default();
            let hits: Vec<_> = qs.iter().map(|s| search::search_call_with(&lib, &pe, &[s], &mut search::Workspace::default(), &mut g).pop().unwrap()).collect();
            let mut t = Vec::new();
            search::write_tabular(&mut t, &lib, &ids, &qs, &hits);
            println!("engine {engine:?}: {} rows, gapped hash {:016x}", t.iter().filter(|&&c| c == b'\n').count(), g.0);
            txt.push(t);
        }
        println!("lanes vs scalar: {}", if txt[0] == txt[1] { "IDENTICAL" } else { "DIFFER" });
    }
    if env::var("PERF_GROUPED").is_ok() {
        // the gapped stage on whole-sequence queries, grouped vs BLAST's loop
        for (i, s) in seqs.iter().enumerate() {
            let mut out = Vec::new();
            for engine in [search::GappedEngine::Scalar, search::GappedEngine::Grouped] {
                let mut pe = SearchParams::from_rmblastn_args(&a[4..], &a[3]).unwrap();
                pe.gapped_engine = engine;
                let mut g = GappedHash::default();
                let t = Instant::now();
                let hits = search::search_call_with(&lib, &pe, &[&s[..]], &mut search::Workspace::default(), &mut g);
                let rows: usize = hits.iter().flat_map(|l| l.iter()).map(|l| l.hsps.len()).sum();
                let mut txt = Vec::new();
                search::write_tabular(&mut txt, &lib, &[b"q"], &[&s[..]], &hits);
                out.push((g.0, g.1, rows, txt, t.elapsed()));
            }
            use std::sync::atomic::Ordering::Relaxed;
            println!("  traceback: {} groups, {} lists split, {} equal-comparing neighbours after merging",
                     blast_rs::traceback::TB_GROUPS.load(Relaxed), blast_rs::traceback::TB_SPLIT_LISTS.load(Relaxed),
                     blast_rs::traceback::TB_TIES.load(Relaxed));
            for c in [&blast_rs::traceback::TB_GROUPS, &blast_rs::traceback::TB_SPLIT_LISTS, &blast_rs::traceback::TB_TIES] {
                c.store(0, Relaxed);
            }
            println!("grouped seq {i} ({} bases): {} subjects, {} groups; gapped results {}, final rows {} vs {} {}; {:.2?} vs {:.2?}",
                     s.len(), out[0].1, blast_rs::gapped::GROUPS.load(std::sync::atomic::Ordering::Relaxed),
                     if out[0].0 == out[1].0 { "IDENTICAL" } else { "DIFFER" }, out[0].2, out[1].2,
                     if out[0].3 == out[1].3 { "(output IDENTICAL)" } else { "(output DIFFERS)" }, out[0].4, out[1].4);
            blast_rs::gapped::GROUPS.store(0, std::sync::atomic::Ordering::Relaxed);
        }
    }
    if env::var("PERF_COMPARE").is_ok() {
        let mut pe = SearchParams::from_rmblastn_args(&a[4..], &a[3]).unwrap();
        pe.exact_diagonals = true;
        for (i, s) in seqs.iter().enumerate() {
            let mut ours: Vec<(u32, bool, usize, usize, usize, i32)> = Vec::new();
            match env::var("PERF_COMPARE_REGION").ok().map(|v| v.parse::<usize>().expect("PERF_COMPARE_REGION")) {
                // the scan cut into regions of this length
                Some(rl) => {
                    let sp = perf::StrandParams::new(&lib, &p, s);
                    for m in [false, true] {
                        for a in (0..s.len()).step_by(rl) {
                            perf::scan_region(&lib, &idx, &p, &sp, s, m, a..(a + rl).min(s.len()), |x| {
                                ours.push((x.oid, x.minus, x.q_start, x.s_start, x.length, x.score))
                            });
                        }
                    }
                }
                None => {
                    perf::scan_sequence(&lib, &idx, &p, s, |x| ours.push((x.oid, x.minus, x.q_start, x.s_start, x.length, x.score)));
                }
            }
            let mut c = Collect::default();
            let t = Instant::now();
            search::search_call_with(&lib, &pe, &[&s[..]], &mut search::Workspace::default(), &mut c);
            let t_c = t.elapsed();
            let minus0 = s.len() + 1;
            let mut theirs: Vec<(u32, bool, usize, usize, usize, i32)> = c.0.iter().map(|e| {
                let m = e.q_start as usize >= minus0;
                let q = if m { e.q_start as usize - minus0 } else { e.q_start as usize };
                (e.oid, m, q, e.s_start as usize, e.length as usize, e.score)
            }).collect();
            ours.sort_unstable();
            theirs.sort_unstable();
            let only_ours = ours.iter().filter(|x| theirs.binary_search(x).is_err()).count();
            let only_theirs = theirs.iter().filter(|x| ours.binary_search(x).is_err()).count();
            let minus_diffs = ours.iter().filter(|x| theirs.binary_search(x).is_err() && x.1).count()
                + theirs.iter().filter(|x| ours.binary_search(x).is_err() && x.1).count();
            println!("  differences on the minus strand: {minus_diffs} of {}", only_ours + only_theirs);
            println!("compare seq {i} ({} bases): scan {} saved, BLAST-order (exact diagonals, whole query, {t_c:.2?}) {}; only in scan {only_ours}, only in BLAST-order {only_theirs}{}",
                     s.len(), ours.len(), theirs.len(), if ours == theirs { " -> IDENTICAL" } else { "" });
        }
    }
    if env::var("PERF_BASELINE").is_ok() {
        let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
        let batches = compat::batches(&qs, compat::FRAGMENT_LENGTH, compat::OVERLAP_LENGTH);
        let mut obs = Baseline::default();
        let mut w = search::Workspace::default();
        let covered: usize = batches.iter().map(|b| b.len).sum();
        for b in &batches {
            // stop after the ungapped stage: the gapped stage's work isn't timed
            let q = b.queries(&qs);
            search::search_call_with(&lib, &p, &q, &mut w, &mut obs);
        }
        let c2 = 2.0 * covered as f64;
        println!("compat: {} batches, {covered} bases (overlaps included); seeds {:.2}/base, extensions {:.2}/base, saved {:.4}/base; seeding + ungapped {:.2?} ({:.1} ns per base)",
                 batches.len(), obs.seeds as f64 / c2, obs.exts as f64 / c2, obs.saved as f64 / c2, obs.time,
                 obs.time.as_secs_f64() * 1e9 / c2);
    }
    println!("scan {t_scan:.2?} ({:.1} ns per base, both strands); most live diagonals {maxd}, table {slots} cells",
             t_scan.as_secs_f64() * 1e9 / b2);
}
