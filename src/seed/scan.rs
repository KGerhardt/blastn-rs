//! BLAST's own seeding, ported: a query lookup table and an ordered scan of
//! each subject (chunk), every lookup hit passed through BLAST's extender
//! (`BlastNaWordFinder` in `na_ungapped.c`, the scanners of
//! `blast_nascan.c`, the tables of `blast_nalookup.c`). The hits come out
//! in the order BLAST hands them to its diagonal routine, which is what
//! the `last_hit` bookkeeping downstream depends on (docs/spec/seed_order.md).
//!
//! Track A of the seeding experiments (docs/research/seed_scan_findings.md). The
//! table choice and the extenders are `seed.rs`'s, proven on rmblastn; this
//! module replaces its sorted-index merge with the scan itself, so the
//! order needs no correction.
//!
//! Contiguous tables (SmallNa, Na, MB): one table width `lut`, words probed
//! at `p = r0, r0+step, …, r_end` of each scan range. Discontiguous MB
//! (dc-megablast and `-template_*`): one or two templates, every position.

use crate::query::{AMBIGUOUS, Query};
pub use crate::query::layer::lookup_segments;
use crate::seed::{self, CompressedQuery, Extender, LutType, SeedParams};
use crate::seed::sparse::Chains;
use crate::seq::keep::Keep;

/// A discontiguous template (`EDiscTemplateType`): window length and the
/// used positions, left to right.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Template {
    pub name: &'static str,
    pub length: usize,
    /// the window positions whose bases form the key, left to right
    pub used: Vec<usize>,
}

/// Templates as `s_FillDiscMBTable` / `ComputeDiscontiguousIndex` read them
/// (docs/spec/seed_order.md §2): `1` = used base.
const TEMPLATES: &[(&str, usize, u8, &str)] = &[
    // (name, word size, type: 0 coding / 1 optimal, pattern)
    ("11_16_coding", 11, 0, "1101101101101101"),
    ("12_16_coding", 12, 0, "1111101101101101"),
    ("11_18_coding", 11, 0, "101101100101101101"),
    ("12_18_coding", 12, 0, "101101101101101101"),
    ("11_21_coding", 11, 0, "100101100101100101101"),
    ("12_21_coding", 12, 0, "100101101101100101101"),
    ("11_16_optimal", 11, 1, "1110010110110111"),
    ("12_16_optimal", 12, 1, "1110110110110111"),
    ("11_18_optimal", 11, 1, "111010010110010111"),
    ("12_18_optimal", 12, 1, "111010110010110111"),
    ("11_21_optimal", 11, 1, "111010010100010010111"),
    ("12_21_optimal", 12, 1, "111010010110010010111"),
];

impl Template {
    /// The template of `word_size` (11/12), `length` (16/18/21), `kind`
    /// 0 coding or 1 optimal.
    pub fn get(word_size: usize, length: usize, kind: u8) -> Option<Template> {
        TEMPLATES.iter().find(|t| t.1 == word_size && t.2 == kind && t.3.len() == length).map(|t| Template {
            name: t.0,
            length,
            used: t.3.bytes().enumerate().filter(|&(_, c)| c == b'1').map(|(i, _)| i).collect(),
        })
    }
}

/// How the table was chosen and how it scans, for reports.
#[derive(Clone, Debug)]
pub struct Plan {
    pub table: LutType,
    pub word_size: usize,
    pub lut: usize,
    pub step: usize,
    pub extender: Extender,
    /// the extender as BLAST names it
    pub extender_name: &'static str,
    /// the scanner BLAST picks (`BlastChooseNucleotideScanSubject`)
    pub scanner: String,
    /// discontiguous templates (empty: contiguous)
    pub templates: Vec<Template>,
    pub approx: usize,
    pub max_q_off: usize,
}

/// A query batch's lookup table: every word's query offsets in chain
/// order, one `Chains` per template (one for contiguous tables).
pub struct Lookup {
    pub plan: Plan,
    params: SeedParams,
    tables: Vec<Chains>,
    /// scan contiguous tables in prefetched blocks ([`Lookup::scan_blocked`]):
    /// set when the table and the query outgrow this core's L2 cache, so a
    /// probe's reads would otherwise miss one after another
    blocked: bool,
    /// the query packed for the word-wise exact extender (tables that can
    /// use `Extender::Exact`: not SmallNa, `lut < word_size`)
    pq: Option<seed::PackedQuery>,
    /// discontiguous kernel: (template index into TEMPLATES, two
    /// templates); unused for contiguous tables
    disc_kernel: (usize, bool),
    /// which discontiguous kernel variant scans (measured in the run)
    disc_choice: DiscChoice,
}

/// In-run choice among the discontiguous kernel variants (bit 0: pext
/// keys, only with BMI2; bit 1: block pipeline). Every variant gives the
/// same hits in the same order, so the choice (and the timing noise in
/// it) never changes a result. Scans run in slices of at most
/// [`Self::SLICE`] positions:
/// - first every candidate is timed, slice by slice on the least measured
///   one, until each has [`Self::MIN`] positions; candidates more than
///   [`Self::MARGIN`] slower per position than the best are dropped;
/// - then the fastest survivor (the leader) scans, and one slice in
///   [`Self::EVERY`] goes to another survivor and the next one to the
///   leader, both timed, so the choice follows the input as the scan
///   moves on (sums halve past [`Self::WINDOW`] positions).
/// `BLAST_RS_DISC_KERNEL=0..3` forces a variant;
/// `BLAST_RS_DISC_KERNEL_REPORT=1` prints the choices.
struct DiscChoice {
    /// the leader, read without the lock
    leader: std::sync::atomic::AtomicU8,
    /// set once the first round is done
    settled: std::sync::atomic::AtomicBool,
    /// more than one survivor (the leader is challenged)
    contested: std::sync::atomic::AtomicBool,
    state: std::sync::Mutex<ChoiceState>,
}

#[derive(Default)]
struct ChoiceState {
    /// (ns, positions) per variant
    acc: [(u64, u64); 4],
    alive: Vec<u8>,
    turn: usize,
}

/// How a slice runs: on which variant, and whether it is timed.
enum Slice {
    Timed(u8),
    Plain(u8),
}

thread_local! {
    static SLICES: std::cell::Cell<u32> = const { std::cell::Cell::new(0) };
}

impl DiscChoice {
    const SLICE: usize = 1 << 14;
    const MIN: u64 = 1 << 20;
    const MARGIN: f64 = 1.25;
    const EVERY: u32 = 16;
    const WINDOW: u64 = 1 << 26;

    fn candidates() -> &'static [u8] {
        if disc::has_bmi2() { &[0, 1, 2, 3] } else { &[0, 2] }
    }

    fn forced() -> Option<u8> {
        static F: std::sync::OnceLock<Option<u8>> = std::sync::OnceLock::new();
        *F.get_or_init(|| {
            let k: u8 = std::env::var("BLAST_RS_DISC_KERNEL").ok()?.parse().ok()?;
            (k < 4 && (k & 1 == 0 || disc::has_bmi2())).then_some(k)
        })
    }

    fn report() -> bool {
        static R: std::sync::OnceLock<bool> = std::sync::OnceLock::new();
        *R.get_or_init(|| std::env::var_os("BLAST_RS_DISC_KERNEL_REPORT").is_some())
    }

    fn new() -> Self {
        use std::sync::atomic::{AtomicBool, AtomicU8};
        let forced = Self::forced();
        let alive = match forced {
            Some(k) => vec![k],
            None => Self::candidates().to_vec(),
        };
        DiscChoice {
            leader: AtomicU8::new(alive[0]),
            settled: AtomicBool::new(forced.is_some()),
            contested: AtomicBool::new(forced.is_none()),
            state: std::sync::Mutex::new(ChoiceState { alive, ..Default::default() }),
        }
    }

    /// The variant and timing of the next slice.
    fn next(&self) -> Slice {
        use std::sync::atomic::Ordering::Relaxed;
        if !self.contested.load(Relaxed) {
            return Slice::Plain(self.leader.load(Relaxed));
        }
        if !self.settled.load(Relaxed) {
            let st = self.state.lock().unwrap();
            return Slice::Timed(*st.alive.iter().min_by_key(|&&k| st.acc[k as usize].1).unwrap());
        }
        let c = SLICES.with(|n| {
            let c = n.get();
            n.set(c.wrapping_add(1));
            c
        });
        match c % Self::EVERY {
            0 => {
                let mut st = self.state.lock().unwrap();
                let leader = self.leader.load(Relaxed);
                let others: Vec<u8> = st.alive.iter().copied().filter(|&k| k != leader).collect();
                if others.is_empty() {
                    return Slice::Plain(leader);
                }
                st.turn = st.turn.wrapping_add(1);
                Slice::Timed(others[st.turn % others.len()])
            }
            1 => Slice::Timed(self.leader.load(Relaxed)),
            _ => Slice::Plain(self.leader.load(Relaxed)),
        }
    }

    /// Add a timed slice; settle the first round, prune, pick the leader.
    fn record(&self, k: u8, ns: u64, positions: u64) {
        use std::sync::atomic::Ordering::Relaxed;
        let mut st = self.state.lock().unwrap();
        let a = &mut st.acc[k as usize];
        a.0 += ns;
        a.1 += positions;
        if a.1 > Self::WINDOW {
            a.0 /= 2;
            a.1 /= 2;
        }
        let settled = self.settled.load(Relaxed);
        if !settled && st.alive.iter().any(|&c| st.acc[c as usize].1 < Self::MIN) {
            return;
        }
        let rate = |c: u8| st.acc[c as usize].0 as f64 / st.acc[c as usize].1.max(1) as f64;
        let best = st.alive.iter().copied().min_by(|&x, &y| rate(x).total_cmp(&rate(y))).unwrap();
        if !settled {
            let keep: Vec<u8> = st.alive.iter().copied().filter(|&c| rate(c) <= Self::MARGIN * rate(best)).collect();
            if Self::report() {
                let r: Vec<String> = st.alive.iter().map(|&c| format!("{c}: {:.3}", rate(c))).collect();
                eprintln!("disc kernels ns/pos {}; leader {best}, kept {keep:?}", r.join(", "));
            }
            self.contested.store(keep.len() > 1, Relaxed);
            st.alive = keep;
            self.leader.store(best, Relaxed);
            self.settled.store(true, Relaxed);
        } else if best != self.leader.load(Relaxed) {
            if Self::report() {
                let r: Vec<String> = st.alive.iter().map(|&c| format!("{c}: {:.3}", rate(c))).collect();
                eprintln!("disc kernels ns/pos {}; leader now {best}", r.join(", "));
            }
            self.leader.store(best, Relaxed);
        }
    }
}

/// Probes per block of the pipelined contiguous scan: enough independent
/// misses in flight per stage to cover memory latency, small enough that a
/// block's prefetched lines are still in L1 when read.
const BLOCK: usize = 64;

/// Whether a table of `footprint` bytes scanned against a query buffer of
/// `qlen` bytes is worth the block pipeline: it is when the two don't fit
/// in L2 together (or L2's size is unknown; the result is the same).
fn wants_blocks(footprint: usize, qlen: usize) -> bool {
    crate::seed::sparse::l2_bytes().is_none_or(|l2| footprint + qlen > l2)
}

fn scanner_name(table: LutType, lut: usize, step: usize, templates: &[Template]) -> String {
    use LutType::*;
    let s = match table {
        Na => if lut == 8 && step == 4 { "Na_8_4".into() } else { "Na_Any".into() },
        SmallNa => match (lut, step) {
            (4, 1) | (5, 1) | (6, 1) | (6, 2) | (7, 1) | (7, 2) | (7, 3) | (8, 4) => format!("SmallNa_{lut}_{step}"),
            (8, _) if step % 4 != 0 => format!("SmallNa_8_{}Mod4", step % 4),
            _ => "SmallNa_Any".into(),
        },
        Mb if !templates.is_empty() => {
            if templates.len() == 2 {
                "MB_Disc_TwoTemplates_1".into()
            } else if templates[0].name == "11_18_coding" {
                "MB_Disc_11_18_1".into()
            } else if templates[0].name == "11_21_coding" {
                "MB_Disc_11_21_1".into()
            } else {
                "MB_Disc_1".into()
            }
        }
        Mb => match (lut, step) {
            // s_MBChooseScanSubject: width 9 step 1 falls through to _Any
            (9, 2) => "MB_9_2".into(),
            (10, 1) | (10, 2) | (10, 3) => format!("MB_{lut}_{step}"),
            (11, _) if step % 4 != 0 => format!("MB_11_{}Mod4", step % 4),
            _ => "MB_Any".into(),
        },
    };
    s
}

fn extender_name(table: LutType, e: Extender, lut: usize, step: usize) -> &'static str {
    match e {
        Extender::Direct => "Direct",
        Extender::SmallOneByte => "SmallNaExtendAlignedOneByte",
        Extender::Small => "SmallNaExtend",
        Extender::Exact => {
            if table != LutType::SmallNa && lut % 4 == 0 && step % 4 == 0 { "NaExtendAligned" } else { "NaExtend" }
        }
    }
}

/// `EstimateNumTableEntries`: (Σ right - left, max right).
pub fn estimate(segs: &[(i64, i64)]) -> (usize, usize) {
    let approx: i64 = segs.iter().map(|&(l, r)| r - l).sum();
    let max_q_off = segs.iter().map(|&(_, r)| r).max().unwrap_or(0);
    (approx.max(0) as usize, max_q_off.max(0) as usize)
}

/// The `width`-long windows with no ambiguous base that start in
/// `from..=to`, scanning q_offs `l..=r` (`l` at most `width - 1` before
/// `from`, so the run of clean bases is exact): `f(start, bases)`, the
/// window's bases two bits each, its last base lowest.
fn windows(q: &Query, (l, r): (usize, usize), (from, to): (usize, usize), width: usize, mut f: impl FnMut(usize, u64)) {
    let wmask = if width >= 32 { u64::MAX } else { (1u64 << (2 * width)) - 1 };
    let (mut acc, mut clean) = (0u64, 0usize);
    // q_off k is buf[k + 1]
    for (k, &c) in (l..).zip(&q.buf[l + 1..=r + 1]) {
        if c & AMBIGUOUS != 0 {
            clean = 0;
            continue;
        }
        acc = (acc << 2 | c as u64) & wmask;
        clean += 1;
        if clean >= width && k + 1 - width >= from {
            if k + 1 - width > to {
                break;
            }
            f(k + 1 - width, acc);
        }
    }
}

/// Sort table words (`key << 32 | start`, keys of `bits` bits, the starts
/// ascending) by key, then start: a stable LSD radix sort on the key in
/// passes of at most 12 bits (the counts stay in L1), O(n) where a
/// comparison sort is O(n log n).
fn sort_words(words: &mut Vec<u64>, bits: usize, keep: &mut Keep) {
    if words.len() < 4096 || !words.is_sorted_by_key(|&w| w as u32) {
        words.sort_unstable();
        return;
    }
    let passes = bits.div_ceil(12).max(1);
    let digit = bits.div_ceil(passes);
    // one more than needed: the chains' storage reuses this buffer
    // (`Chains::new_in`, offsets and heads as u32 pairs)
    let mut tmp = keep.take(words.len() + 1, crate::seed::sparse::huge_vec::<u64>);
    tmp.resize(words.len(), 0);
    let mut count = vec![0usize; 1 << digit];
    for pass in 0..passes {
        let shift = 32 + pass * digit;
        let m = (1u64 << digit) - 1;
        count.fill(0);
        for &w in words.iter() {
            count[(w >> shift & m) as usize] += 1;
        }
        let mut sum = 0;
        for c in count.iter_mut() {
            (*c, sum) = (sum, sum + *c);
        }
        for &w in words.iter() {
            let d = (w >> shift & m) as usize;
            tmp[count[d]] = w;
            count[d] += 1;
        }
        std::mem::swap(words, &mut tmp);
    }
    keep.give(tmp);
}

/// The table's words, `key(window) << 32 | start` for every window
/// [`windows`] yields in a segment at least `min_seg` long, sorted (keys
/// of `bits` bits). Inside a rayon pool (a run's `-threads` pool) the
/// segments are cut into pieces collected in parallel and the words
/// sorted in parallel; the keys are unique, so the table is the same
/// either way. A piece emits the windows starting in its range, scanning
/// from `width - 1` positions before it.
fn collect_words(q: &Query, segs: &[(i64, i64)], width: usize, min_seg: usize, bits: usize,
                 key: impl Fn(u64) -> u64 + Sync, keep: &mut Keep) -> Vec<u64> {
    let mut kept_segs: Vec<(usize, usize)> = Vec::with_capacity(segs.len());
    kept_segs.extend(segs
        .iter()
        .filter(|&&(l, r)| r >= l && ((r - l + 1) as usize) >= min_seg)
        .map(|&(l, r)| (l as usize, r as usize)));
    let segs = kept_segs;
    let threads = if crate::seq::pool::join_ok() { rayon::current_num_threads() } else { 1 };
    if threads <= 1 {
        let mut words = keep.take(segs.iter().map(|&(l, r)| r + 1 - l).sum::<usize>() + 1, crate::seed::sparse::huge_vec::<u64>);
        for &seg in &segs {
            windows(q, seg, seg, width, |st, w| words.push(key(w) << 32 | st as u64));
        }
        sort_words(&mut words, bits, keep);
        return words;
    }
    use rayon::prelude::*;
    let total: usize = segs.iter().map(|&(l, r)| r + 1 - l).sum();
    let size = (total / (4 * threads)).max(1 << 16);
    let mut pieces: Vec<((usize, usize), (usize, usize))> = Vec::new();
    for &(l, r) in &segs {
        let mut a = l;
        while a <= r {
            let b = (a + size - 1).min(r);
            pieces.push(((a.saturating_sub(width - 1).max(l), r), (a, b)));
            a = b + 1;
        }
    }
    let parts: Vec<Vec<u64>> = pieces
        .par_iter()
        .map(|&(scan, range)| {
            let mut out = Vec::new();
            windows(q, scan, range, width, |st, w| out.push(key(w) << 32 | st as u64));
            out
        })
        .collect();
    let mut words: Vec<u64> = parts.concat();
    words.par_sort_unstable();
    words
}

/// The contiguous table (type, `lut`) BLAST builds for the lookup
/// segments `segs` of one query laid out alone from q_off `base`
/// (`choose_lookup` on the segments' estimate in the query's own
/// coordinates, then the SmallNa overflow fallback on its words).
pub fn seed_choice(q: &Query, word_size: usize, segs: &[(i64, i64)], base: i64) -> (LutType, usize) {
    let (approx, max_q_off) = estimate(segs);
    let max_q_off = (max_q_off as i64 - base).max(0) as usize;
    let (table, lut) = seed::choose_lookup(word_size, approx, max_q_off);
    if table == LutType::SmallNa && small_overflows(&collect_words(q, segs, lut, word_size, 2 * lut, |w| w & ((1u64 << (2 * lut)) - 1),
                                                                   &mut Keep::default())) {
        return (LutType::Na, lut);
    }
    (table, lut)
}

/// `s_BlastSmallNaLookupFinalize`'s overflow: 2 + Σ (n+1) over cells with
/// n > 1 reaches 32768 (`words` sorted by key).
fn small_overflows(words: &[u64]) -> bool {
    let mut cells = 2;
    let mut i = 0;
    while i < words.len() {
        let n = words[i..].partition_point(|&x| x >> 32 == words[i] >> 32);
        if n > 1 {
            cells += n + 1;
        }
        i += n;
    }
    cells >= 32768
}

impl Lookup {
    /// `LookupTableWrapInit` for a contiguous blastn table over the lookup
    /// segments: table choice from the segments' estimate, words of each
    /// segment at least `word_size` long, the SmallNa overflow fallback,
    /// then the extender (`BlastChooseNaExtend`).
    pub fn contiguous(q: &Query, word_size: usize, segs: &[(i64, i64)]) -> Self {
        Self::contiguous_with(q, word_size, segs, None)
    }

    /// [`Self::contiguous`], or with `forced` the table type and `lut`
    /// given (chosen by the caller for more than this setup), with no
    /// SmallNa overflow fallback.
    pub fn contiguous_with(q: &Query, word_size: usize, segs: &[(i64, i64)], forced: Option<(LutType, usize)>) -> Self {
        Self::contiguous_in(q, word_size, segs, forced, &mut Keep::default())
    }

    /// [`Self::contiguous_with`] in buffers from `keep` (the words, their
    /// sort buffer, the chains); [`Self::recycle`] hands them back.
    pub fn contiguous_in(q: &Query, word_size: usize, segs: &[(i64, i64)], forced: Option<(LutType, usize)>,
                         keep: &mut Keep) -> Self {
        let (approx, max_q_off) = estimate(segs);
        let (mut table, lut) = forced.unwrap_or_else(|| seed::choose_lookup(word_size, approx, max_q_off));
        let mask = (1u64 << (2 * lut)) - 1;
        let words = collect_words(q, segs, lut, word_size, 2 * lut, |w| w & mask, keep);
        if table == LutType::SmallNa && forced.is_none() && small_overflows(&words) {
            table = LutType::Na;
        }
        let step = word_size - lut + 1;
        let extender = if lut == word_size {
            Extender::Direct
        } else if table != LutType::SmallNa {
            Extender::Exact
        } else if lut % 4 == 0 && step % 4 == 0 && word_size - lut <= 4 {
            Extender::SmallOneByte
        } else {
            Extender::Small
        };
        let params = SeedParams { table, extender, word_size, lut, step };
        let chains = Chains::new_in(&words, 2 * lut, table == LutType::Mb, keep);
        keep.give(words);
        let plan = Plan {
            table,
            word_size,
            lut,
            step,
            extender,
            extender_name: extender_name(table, extender, lut, step),
            scanner: scanner_name(table, lut, step, &[]),
            templates: Vec::new(),
            approx,
            max_q_off,
        };
        let pq = (table != LutType::SmallNa && lut < word_size).then(|| seed::PackedQuery::new_in(q, keep));
        // the packed copy: a quarter byte per base plus a never-match bit
        let qbytes = if pq.is_some() { q.buf.len() * 3 / 8 } else { q.buf.len() };
        let blocked = wants_blocks(chains.footprint(), qbytes);
        Lookup { plan, params, tables: vec![chains], blocked, pq, disc_kernel: (0, false), disc_choice: DiscChoice::new() }
    }

    /// Hand the table's big buffers (chains, packed query) to `keep` for
    /// the next table built on this thread.
    pub fn recycle(self, keep: &mut Keep) {
        for c in self.tables {
            c.recycle(keep);
        }
        if let Some(pq) = self.pq {
            pq.recycle(keep);
        }
    }

    /// The discontiguous megablast table (`s_FillDiscMBTable`): one or two
    /// templates, keyed by the used bases of each window with no ambiguous
    /// base anywhere in it (don't-care positions included), no segment
    /// length test, chains newest first.
    pub fn discontiguous(q: &Query, word_size: usize, templates: Vec<Template>, segs: &[(i64, i64)]) -> Self {
        Self::discontiguous_in(q, word_size, templates, segs, &mut Keep::default())
    }

    /// [`Self::discontiguous`] in buffers from `keep` (as
    /// [`Self::contiguous_in`]).
    pub fn discontiguous_in(q: &Query, word_size: usize, templates: Vec<Template>, segs: &[(i64, i64)],
                            keep: &mut Keep) -> Self {
        let (approx, max_q_off) = estimate(segs);
        let len = templates[0].length;
        let mut tables = Vec::new();
        for t in &templates {
            let runs = t.runs();
            let words = collect_words(q, segs, len, 0, 2 * word_size,
                                      |w| runs.iter().fold(0u64, |c, &(m, sh)| c | (w & m) >> sh), keep);
            tables.push(Chains::new_in(&words, 2 * word_size, true, keep));
            keep.give(words);
        }
        let params = SeedParams { table: LutType::Mb, extender: Extender::Direct, word_size: len, lut: len, step: 1 };
        let plan = Plan {
            table: LutType::Mb,
            word_size,
            lut: word_size,
            step: 1,
            extender: Extender::Direct,
            extender_name: "Direct",
            scanner: scanner_name(LutType::Mb, word_size, 1, &templates),
            templates,
            approx,
            max_q_off,
        };
        let ti = TEMPLATES.iter().position(|t| t.0 == plan.templates[0].name).expect("a known template");
        let two = plan.templates.len() == 2;
        if two {
            // the two-template kernels pair coding `k` with optimal `k + 6`
            assert!(ti < 6 && TEMPLATES[ti + 6].0 == plan.templates[1].name);
        }
        Lookup { plan, params, tables, disc_kernel: (ti, two), disc_choice: DiscChoice::new(), blocked: false, pq: None }
    }

    /// The table's lookup callback (`s_SmallNaLookup`, `s_NaLookup`,
    /// `s_MBLookup`) as `s_IsSeedMasked` uses it: is query offset `q_pos`
    /// listed under the `lut`-long word `code`? (Contiguous tables.)
    pub fn listed(&self, code: u64, q_pos: usize) -> bool {
        let code = (code & ((1u64 << (2 * self.params.lut)) - 1)) as usize;
        self.tables[0].get(code).iter().any(|&x| x as usize == q_pos)
    }

    /// The lookup table's word length and full word length
    /// (`lut_word_length`, `word_length` as the word finder passes them;
    /// both the template length for discontiguous tables).
    pub fn word_lengths(&self) -> (usize, usize) {
        match self.plan.templates.first() {
            Some(t) => (t.length, t.length),
            None => (self.params.lut, self.params.word_size),
        }
    }

    /// The window length a hit covers in the scan (`lut`, or the template
    /// length).
    fn window(&self) -> usize {
        self.plan.templates.first().map_or(self.params.lut, |t| t.length)
    }

    /// Scan one subject chunk (`packed` from the chunk's first byte, `len`
    /// bases) as `BlastNaWordFinder` does; `emit(q_off, s_off)` gets every
    /// hit that survives the extender, in BLAST's order.
    ///
    /// `emit(q_off, s_off, s_range)`: `s_range` is the scan range's open end
    /// (the chunk length when unmasked), as the word finder receives it.
    ///
    /// `ranges`: the chunk's scan ranges when the subject is masked
    /// (`subject->mask_type` set), `None` otherwise. A masked subject is
    /// scanned per range from `left + word_length - lut` to `right - lut`,
    /// with the generic extenders and `s_range = right`.
    pub fn scan(&self, q: &Query, cq: &CompressedQuery, packed: &[u8], len: usize, ranges: Option<&[(i32, i32)]>,
                mut emit: impl FnMut(u32, u32, u32)) {
        let w = self.window();
        let p = &self.params;
        let whole = [(0i32, len as i32)];
        let (ranges, extender, r0_shift) = match ranges {
            None => (&whole[..], p.extender, 0),
            Some(r) => {
                let e = match p.extender {
                    Extender::Direct => Extender::Direct,
                    _ if p.table == LutType::SmallNa => Extender::Small,
                    _ => Extender::Exact,
                };
                // word_length - lut_word_length (0 for discontiguous)
                (r, e, if self.plan.templates.is_empty() { p.word_size - p.lut } else { 0 })
            }
        };
        for &(left, right) in ranges {
            let (r0, r_end) = (left as i64 + r0_shift as i64, right as i64 - w as i64);
            if r0 > r_end {
                continue;
            }
            let (r0, r_end, s_range) = (r0 as usize, r_end as usize, right as usize);
            if self.plan.templates.is_empty() {
                self.scan_contiguous(q, cq, packed, r0, r_end, s_range, extender, &mut emit);
            } else {
                self.scan_discontiguous(packed, r0, r_end, s_range, &mut emit);
            }
        }
    }

    /// The contiguous scan with the extender chosen once, outside the
    /// probe loop. `pf_q(q_off)` prefetches the query bytes the extender
    /// will read for a hit at `q_off`.
    #[allow(clippy::too_many_arguments)]
    fn scan_contiguous(&self, q: &Query, cq: &CompressedQuery, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                       extender: Extender, emit: &mut impl FnMut(u32, u32, u32)) {
        let p = &self.params;
        let ext_to = p.word_size - p.lut;
        let qb = q.buf.as_ptr();
        // the left extension reads back from q_off, the right one from
        // q_off + lut (blastna buffer: q_off k is buf[k + 1])
        let pf_q = |qo: usize| {
            crate::seed::sparse::prefetch(qb.wrapping_add(qo).wrapping_sub(ext_to));
            crate::seed::sparse::prefetch(qb.wrapping_add(qo + p.lut + ext_to + 1));
        };
        match extender {
            Extender::Direct => self.scan_with(packed, r0, r_end, s_range, |_| {}, |qo, pos| Some((qo, pos)), emit),
            Extender::Exact => match &self.pq {
                Some(pq) => self.scan_with(packed, r0, r_end, s_range, |qo| pq.prefetch(qo, p),
                                           |qo, pos| pq.extend(q, packed, s_range, qo, pos, p), emit),
                None => self.scan_with(packed, r0, r_end, s_range, pf_q,
                                       |qo, pos| seed::extend_exact(q, packed, s_range, qo, pos, p), emit),
            },
            Extender::SmallOneByte => self.scan_with(packed, r0, r_end, s_range, pf_q,
                |qo, pos| seed::extend_small_one_byte(q, cq, packed, s_range, qo, pos, p), emit),
            Extender::Small => self.scan_with(packed, r0, r_end, s_range, pf_q,
                                              |qo, pos| seed::extend_small(q, cq, packed, s_range, qo, pos, p), emit),
        }
    }

    /// Probe `r0, r0 + step, …, r_end`; every chain entry of a present
    /// word goes through `ext(q_off, s_off)`, and the words it returns to
    /// `emit` in scan order.
    #[allow(clippy::too_many_arguments)]
    #[inline(always)]
    fn scan_with(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize, pf_q: impl Fn(usize),
                 ext: impl Fn(usize, usize) -> Option<(usize, usize)>, emit: &mut impl FnMut(u32, u32, u32)) {
        if self.blocked {
            return self.scan_blocked(packed, r0, r_end, s_range, pf_q, ext, emit);
        }
        let (t, lut, step) = (&self.tables[0], self.params.lut, self.params.step);
        let mut pos = r0;
        while pos <= r_end {
            let code = word_at(packed, pos, lut) as usize;
            if t.present(code) {
                for &qo in t.chain(code) {
                    if let Some((qw, sw)) = ext(qo as usize, pos) {
                        emit(qw as u32, sw as u32, s_range as u32);
                    }
                }
            }
            pos += step;
        }
    }

    /// `scan_with` for tables that don't fit in cache: the probes go in
    /// blocks of [`BLOCK`], each table level read by a stage of its own
    /// after the previous stage prefetched it, so a block's misses overlap
    /// instead of each probe waiting out its PV -> rank -> head -> chain ->
    /// query chain. The next block's codes and PV words are fetched while
    /// this block's chains are in flight. The extensions and `emit` run
    /// last, in scan order, so the hits (and everything the diagonal state
    /// downstream does with them) are exactly the plain loop's.
    #[allow(clippy::too_many_arguments)]
    fn scan_blocked(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize, pf_q: impl Fn(usize),
                    ext: impl Fn(usize, usize) -> Option<(usize, usize)>, emit: &mut impl FnMut(u32, u32, u32)) {
        let (t, lut, step) = (&self.tables[0], self.params.lut, self.params.step);
        // a block's codes, PV words prefetched; returns how many
        let fill = |from: usize, codes: &mut [u32; BLOCK]| -> usize {
            let n = ((r_end - from) / step + 1).min(BLOCK);
            codes_at(packed, from, step, lut, &mut codes[..n]);
            for &c in &codes[..n] {
                t.pf_pv(c as usize);
            }
            n
        };
        let mut codes = [0u32; BLOCK];
        let mut codes_next = [0u32; BLOCK];
        // present probes: (block index, code), then (pos, head index),
        // then (pos, chain start, chain end)
        let mut found = [(0u32, 0u32); BLOCK];
        let mut chains = [(0u32, 0u32, 0u32); BLOCK];
        let mut pos = r0;
        let mut n = fill(pos, &mut codes);
        while n > 0 {
            // PV tests; rank words prefetched
            // (branch-free: about a third of a genome's probes are
            // present, an unpredictable branch)
            let mut m = 0;
            for (k, &c) in codes[..n].iter().enumerate() {
                found[m] = (k as u32, c);
                m += t.present(c as usize) as usize;
            }
            for f in &found[..m] {
                t.pf_rank(f.1 as usize);
            }
            // head indexes; heads prefetched
            for f in &mut found[..m] {
                let i = t.head_index(f.1 as usize);
                t.pf_head(i);
                *f = ((pos + f.0 as usize * step) as u32, i as u32);
            }
            // the next block's codes and PV words, overlapping the heads
            let next = pos + n * step;
            let n_next = if next <= r_end { fill(next, &mut codes_next) } else { 0 };
            // chain ranges; chain starts prefetched
            for (c, &(ps, i)) in chains.iter_mut().zip(&found[..m]) {
                let (a, b) = t.range(i as usize);
                t.pf_offs(a);
                *c = (ps, a as u32, b as u32);
            }
            // the query bytes of every chain entry
            for &(_, a, b) in &chains[..m] {
                for &qo in &t.offs()[a as usize..b as usize] {
                    pf_q(qo as usize);
                }
            }
            // extensions and hits, in scan order
            for &(ps, a, b) in &chains[..m] {
                for &qo in &t.offs()[a as usize..b as usize] {
                    if let Some((qw, sw)) = ext(qo as usize, ps as usize) {
                        emit(qw as u32, sw as u32, s_range as u32);
                    }
                }
            }
            pos = next;
            std::mem::swap(&mut codes, &mut codes_next);
            n = n_next;
        }
    }

    /// The discontiguous scan (`s_MB_DiscWordScanSubject_*`): every
    /// position, template 0's key then template 1's, on a kernel
    /// specialised per template (compile-time masks), one packed byte per
    /// four positions. Four variants give the same hits in the same order:
    /// keys from (mask, shift) runs or BMI2 `pext` (microcoded on some
    /// CPUs), probes branching per position or pipelined per 64-position
    /// block (better when many positions hit and the chains miss the
    /// cache). The table picks one by in-run measurement ([`DiscChoice`]).
    fn scan_discontiguous(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                          emit: &mut impl FnMut(u32, u32, u32)) {
        let mut p = r0;
        while p <= r_end {
            let e = (p + DiscChoice::SLICE - 1).min(r_end);
            match self.disc_choice.next() {
                Slice::Plain(k) => self.disc_run(k, packed, p, e, s_range, emit),
                Slice::Timed(k) => {
                    let t = std::time::Instant::now();
                    self.disc_run(k, packed, p, e, s_range, emit);
                    self.disc_choice.record(k, t.elapsed().as_nanos() as u64, (e + 1 - p) as u64);
                }
            }
            p = e + 1;
        }
    }

    /// Scan with kernel variant `kern` (bit 0: pext keys, bit 1: block
    /// pipeline).
    fn disc_run(&self, kern: u8, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                emit: &mut impl FnMut(u32, u32, u32)) {
        let (a, two) = self.disc_kernel;
        macro_rules! go { ($($k:literal)* ; $($c:literal)*) => { match (a, two) {
            $(($k, false) => disc::scan::<$k, $k, false>(self, kern, packed, r0, r_end, s_range, emit),)*
            // two templates: coding `k` with optimal `k + 6`
            $(($c, true) => disc::scan::<$c, { $c + 6 }, true>(self, kern, packed, r0, r_end, s_range, emit),)*
            _ => unreachable!("no discontiguous kernel {a}"),
        } } }
        go!(0 1 2 3 4 5 6 7 8 9 10 11; 0 1 2 3 4 5);
    }

    /// Template-agnostic reference scan (the kernels' unit tests).
    #[cfg(test)]
    fn scan_discontiguous_ref(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                              emit: &mut impl FnMut(u32, u32, u32)) {
        let w = self.window();
        let wmask = if 2 * w == 64 { u64::MAX } else { (1u64 << (2 * w)) - 1 };
        let runs: Vec<Vec<(u64, u32)>> = self.plan.templates.iter().map(|t| t.runs()).collect();
        let mut acc = 0u64;
        for i in r0..r0 + w - 1 {
            acc = acc << 2 | crate::seq::packed::base_at(packed, i) as u64;
        }
        for pos in r0..=r_end {
            acc = (acc << 2 | crate::seq::packed::base_at(packed, pos + w - 1) as u64) & wmask;
            for (k, r) in runs.iter().enumerate() {
                let key = r.iter().fold(0u64, |c, &(m, sh)| c | (acc & m) >> sh) as usize;
                let t = &self.tables[k];
                if !t.present(key) {
                    continue;
                }
                for &qo in t.chain(key) {
                    emit(qo, pos as u32, s_range as u32);
                }
            }
        }
    }
}

/// The discontiguous scan kernels, monomorphised per template (`A`, and
/// `B` when `TWO`) and key builder.
mod disc {
    use super::{Lookup, TEMPLATES};
    use crate::seq::packed::base_at;

    pub(super) fn has_bmi2() -> bool {
        #[cfg(target_arch = "x86_64")]
        {
            std::arch::is_x86_feature_detected!("bmi2")
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            false
        }
    }

    /// The pext mask of a template over a window whose last base is lowest.
    #[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
    const fn pext_mask(pat: &str) -> u64 {
        let b = pat.as_bytes();
        let l = b.len();
        let mut m = 0u64;
        let mut i = 0;
        while i < l {
            if b[i] == b'1' {
                m |= 3u64 << (2 * (l - 1 - i));
            }
            i += 1;
        }
        m
    }

    /// `Template::runs` at compile time, padded to 8 (count second).
    const fn runs_of(pat: &str) -> ([(u64, u32); 8], usize) {
        let b = pat.as_bytes();
        let l = b.len();
        let mut used = [0usize; 12];
        let mut n = 0;
        let mut i = 0;
        while i < l {
            if b[i] == b'1' {
                used[n] = i;
                n += 1;
            }
            i += 1;
        }
        let mut out = [(0u64, 0u32); 8];
        let mut k = 0;
        let mut j = 0;
        while j < n {
            let mut e = j;
            while e + 1 < n && used[e + 1] == used[e] + 1 {
                e += 1;
            }
            let (i0, i1) = (used[j], used[e]);
            let lo = 2 * (l - 1 - i1);
            let width = 2 * (i1 - i0 + 1);
            out[k] = (((1u64 << width) - 1) << lo, (lo - 2 * (n - 1 - e)) as u32);
            k += 1;
            j = e + 1;
        }
        (out, k)
    }

    /// The key of window `win` (last base lowest; bits above the window
    /// ignored) under template `T`; `P`: with `pext` (only inside a
    /// `bmi2` function).
    #[inline(always)]
    pub(super) fn key<const T: usize, const P: bool>(win: u64) -> usize {
        #[cfg(target_arch = "x86_64")]
        if P {
            // SAFETY: P is only set in kernels compiled with bmi2, entered
            // after runtime detection
            return unsafe { std::arch::x86_64::_pext_u64(win, const { pext_mask(TEMPLATES[T].3) }) as usize };
        }
        let (r, n) = const { runs_of(TEMPLATES[T].3) };
        let mut c = 0u64;
        macro_rules! term { ($($i:literal)*) => { $( if $i < n { c |= (win & r[$i].0) >> r[$i].1; } )* } }
        term!(0 1 2 3 4 5 6 7);
        c as usize
    }

    /// A table's presence bits as a slice covering every key of `bits`
    /// bits, so the probe needs no bounds check.
    #[inline(always)]
    fn pv(t: &crate::seed::sparse::Chains, bits: usize) -> &[u64] {
        let pv = &t.pv[..];
        assert!(pv.len() << 6 >= 1usize << bits);
        pv
    }

    #[inline(always)]
    fn present(pv: &[u64], k: usize) -> bool {
        // SAFETY: k < 2^bits <= 64 * pv.len() (checked in `pv`)
        unsafe { *pv.get_unchecked(k >> 6) >> (k & 63) & 1 != 0 }
    }

    #[inline(always)]
    fn bit(pv: &[u64], k: usize) -> u64 {
        // SAFETY: as `present`
        unsafe { *pv.get_unchecked(k >> 6) >> (k & 63) & 1 }
    }

    use crate::seed::sparse::prefetch;

    /// Pipeline stages over the present keys `m` of a block: key (in
    /// `k[i]`) → head index (prefetch the head), then head → chain bounds
    /// `k[i]..e[i]` (prefetch the chain).
    #[inline(always)]
    fn stage(t: &crate::seed::sparse::Chains, k: &mut [u32; 64], e: &mut [u32; 64], m: u64) {
        let (pv, rank, heads, offs) = t.parts();
        let mut x = m;
        while x != 0 {
            let i = x.trailing_zeros() as usize;
            x &= x - 1;
            let c = k[i] as usize;
            let w = c >> 6;
            let h = rank[w] as usize + (pv[w] & ((1u64 << (c & 63)) - 1)).count_ones() as usize;
            prefetch(heads.as_ptr().wrapping_add(h));
            k[i] = h as u32;
        }
        let mut x = m;
        while x != 0 {
            let i = x.trailing_zeros() as usize;
            x &= x - 1;
            let h = k[i] as usize;
            let (a, b) = (heads[h], heads[h + 1]);
            prefetch(offs.as_ptr().wrapping_add(a as usize));
            k[i] = a;
            e[i] = b;
        }
    }

    /// The scan proper: positions `r0..=r_end` in order.
    #[inline(always)]
    fn body<const A: usize, const B: usize, const TWO: bool, const P: bool, const PF: bool>(
        l: &Lookup, packed: &[u8], r0: usize, r_end: usize, s_range: usize, emit: &mut impl FnMut(u32, u32, u32)) {
        let w = const { TEMPLATES[A].3.len() };
        let bits = 2 * l.plan.word_size;
        debug_assert_eq!(bits, 2 * TEMPLATES[A].1);
        let t0 = &l.tables[0];
        let t1 = &l.tables[TWO as usize];
        let (pv0, pv1) = (pv(t0, bits), pv(t1, bits));
        let s_range = s_range as u32;
        // a macro, not a closure: the probe must inline into the loop
        macro_rules! probe { ($win:expr, $pos:expr) => {{
            let (win, pos) = ($win, $pos);
            let k = key::<A, P>(win);
            if present(pv0, k) {
                for &qo in t0.chain(k) {
                    emit(qo, pos as u32, s_range);
                }
            }
            if TWO {
                let k = key::<B, P>(win);
                if present(pv1, k) {
                    for &qo in t1.chain(k) {
                        emit(qo, pos as u32, s_range);
                    }
                }
            }
        }} }
        // the window's newest base lowest; bits above it are don't-cares
        let mut acc = 0u64;
        for i in r0..r0 + w - 1 {
            acc = acc << 2 | base_at(packed, i) as u64;
        }
        let mut pos = r0;
        // to the first position whose newest base starts a byte
        while pos <= r_end && (pos + w - 1) % 4 != 0 {
            acc = acc << 2 | base_at(packed, pos + w - 1) as u64;
            probe!(acc, pos);
            pos += 1;
        }
        // blocks of 64 positions (16 packed bytes), pipelined: all keys and
        // presence bits first, then for the present ones the head index
        // (prefetching the head), the chain bounds (prefetching the
        // chain), and the hits in order
        if PF {
            while pos + 63 <= r_end {
                let b0 = (pos + w - 1) / 4;
                let bytes: &[u8; 16] = packed[b0..b0 + 16].try_into().unwrap();
                let mut k0 = [0u32; 64];
                let mut k1 = [0u32; 64];
                let (mut m0, mut m1) = (0u64, 0u64);
                for (bi, &b) in bytes.iter().enumerate() {
                    acc = acc << 8 | b as u64;
                    for j in 0..4 {
                        let win = acc >> (6 - 2 * j);
                        let i = 4 * bi + j;
                        let k = key::<A, P>(win);
                        k0[i] = k as u32;
                        m0 |= bit(pv0, k) << i;
                        if TWO {
                            let k = key::<B, P>(win);
                            k1[i] = k as u32;
                            m1 |= bit(pv1, k) << i;
                        }
                    }
                }
                if m0 | m1 != 0 {
                    let (mut e0, mut e1) = ([0u32; 64], [0u32; 64]);
                    stage(t0, &mut k0, &mut e0, m0);
                    if TWO {
                        stage(t1, &mut k1, &mut e1, m1);
                    }
                    let offs0 = t0.parts().3;
                    let offs1 = t1.parts().3;
                    let mut m = m0 | m1;
                    while m != 0 {
                        let i = m.trailing_zeros() as usize;
                        m &= m - 1;
                        let p = (pos + i) as u32;
                        if m0 >> i & 1 != 0 {
                            for &qo in &offs0[k0[i] as usize..e0[i] as usize] {
                                emit(qo, p, s_range);
                            }
                        }
                        if TWO && m1 >> i & 1 != 0 {
                            for &qo in &offs1[k1[i] as usize..e1[i] as usize] {
                                emit(qo, p, s_range);
                            }
                        }
                    }
                }
                pos += 64;
            }
        }
        // four positions per packed byte: their newest bases are its bases
        if pos <= r_end {
            let n4 = (r_end + 1 - pos) / 4;
            let b0 = (pos + w - 1) / 4;
            for &b in &packed[b0..b0 + n4] {
                acc = acc << 8 | b as u64;
                probe!(acc >> 6, pos);
                probe!(acc >> 4, pos + 1);
                probe!(acc >> 2, pos + 2);
                probe!(acc, pos + 3);
                pos += 4;
            }
        }
        while pos <= r_end {
            acc = acc << 2 | base_at(packed, pos + w - 1) as u64;
            probe!(acc, pos);
            pos += 1;
        }
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "bmi2")]
    unsafe fn body_bmi2<const A: usize, const B: usize, const TWO: bool, const PF: bool>(
        l: &Lookup, packed: &[u8], r0: usize, r_end: usize, s_range: usize, emit: &mut impl FnMut(u32, u32, u32)) {
        body::<A, B, TWO, true, PF>(l, packed, r0, r_end, s_range, emit)
    }

    /// Scan with variant `kern` (bit 0: pext, only after BMI2 detection;
    /// bit 1: block pipeline).
    #[inline(always)]
    pub(super) fn scan<const A: usize, const B: usize, const TWO: bool>(
        l: &Lookup, kern: u8, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
        emit: &mut impl FnMut(u32, u32, u32)) {
        #[cfg(target_arch = "x86_64")]
        if kern & 1 != 0 {
            // SAFETY: the pext variants are only chosen when the CPU has bmi2
            return unsafe {
                if kern & 2 != 0 {
                    body_bmi2::<A, B, TWO, true>(l, packed, r0, r_end, s_range, emit)
                } else {
                    body_bmi2::<A, B, TWO, false>(l, packed, r0, r_end, s_range, emit)
                }
            };
        }
        if kern & 2 != 0 {
            body::<A, B, TWO, false, true>(l, packed, r0, r_end, s_range, emit)
        } else {
            body::<A, B, TWO, false, false>(l, packed, r0, r_end, s_range, emit)
        }
    }
}

impl Template {
    /// `ComputeDiscontiguousIndex` as (mask, shift) pairs over an
    /// accumulator whose low `2 * length` bits are the window, its last
    /// base lowest: one pair per run of used positions.
    pub fn runs(&self) -> Vec<(u64, u32)> {
        let (l, n) = (self.length, self.used.len());
        let mut out = Vec::new();
        let mut j = 0;
        while j < n {
            let mut e = j;
            while e + 1 < n && self.used[e + 1] == self.used[e] + 1 {
                e += 1;
            }
            let (i0, i1) = (self.used[j], self.used[e]);
            let lo = 2 * (l - 1 - i1);
            let width = 2 * (i1 - i0 + 1);
            let mask = ((1u64 << width) - 1) << lo;
            let shift = (lo - 2 * (n - 1 - e)) as u32;
            out.push((mask, shift));
            j = e + 1;
        }
        out
    }
}

/// `word_at` for `out.len()` positions `from, from + step, …`: when the
/// last one's 8-byte read stays inside `packed`, without per-word bounds
/// checks.
#[inline(always)]
fn codes_at(packed: &[u8], from: usize, step: usize, lut: usize, out: &mut [u32]) {
    let Some(last) = out.len().checked_sub(1).map(|k| from + k * step) else { return };
    if last / 4 + 8 > packed.len() {
        for (k, c) in out.iter_mut().enumerate() {
            *c = word_at(packed, from + k * step, lut);
        }
        return;
    }
    let p = packed.as_ptr();
    for (k, c) in out.iter_mut().enumerate() {
        let pos = from + k * step;
        // SAFETY: pos / 4 + 8 <= last / 4 + 8 <= packed.len()
        let x = u64::from_be(unsafe { (p.add(pos / 4) as *const u64).read_unaligned() });
        *c = ((x << (2 * (pos % 4))) >> (64 - 2 * lut)) as u32;
    }
}

/// The `lut`-base word starting at subject position `pos` (first base in
/// the high bits); bytes past the buffer read as 0.
#[inline(always)]
fn word_at(packed: &[u8], pos: usize, lut: usize) -> u32 {
    let i = pos / 4;
    let x = if i + 4 <= packed.len() {
        u32::from_be_bytes(packed[i..i + 4].try_into().unwrap())
    } else {
        (0..4).fold(0u32, |x, k| x << 8 | packed.get(i + k).copied().unwrap_or(0) as u32)
    };
    let shift = 32 - 2 * (pos % 4 + lut);
    (x >> shift) & ((1u32 << (2 * lut)) - 1)
}

#[cfg(test)]
mod tests {
    use super::*;

    /// The (mask, shift) runs give the used bases concatenated left to
    /// right, for every template.
    #[test]
    fn template_runs() {
        let mut x = 0x9e3779b97f4a7c15u64;
        for &(_, w, kind, pat) in TEMPLATES {
            let t = Template::get(w, pat.len(), kind).unwrap();
            assert_eq!(t.used.len(), w);
            let r = t.runs();
            for _ in 0..100 {
                x ^= x << 13;
                x ^= x >> 7;
                x ^= x << 17;
                let acc = x & ((1u64 << (2 * t.length)) - 1);
                let base = |i: usize| (acc >> (2 * (t.length - 1 - i))) & 3;
                let want = t.used.iter().fold(0u64, |k, &u| k << 2 | base(u));
                let got = r.iter().fold(0u64, |c, &(m, sh)| c | (acc & m) >> sh);
                assert_eq!(got, want, "{}", t.name);
            }
        }
    }

    fn rng(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x
    }

    /// The hits of a scan, plain loop or block pipeline.
    fn hits(lk: &mut Lookup, blocked: bool, q: &Query, packed: &[u8], len: usize, ranges: Option<&[(i32, i32)]>)
            -> Vec<(u32, u32, u32)> {
        lk.blocked = blocked;
        let cq = CompressedQuery::new(q);
        let mut out = Vec::new();
        lk.scan(q, &cq, packed, len, ranges, |a, b, c| out.push((a, b, c)));
        out
    }

    /// The block pipeline yields the plain loop's hits in the same order,
    /// for every contiguous table and extender, with ambiguous query bases,
    /// subjects sharing (mutated) query stretches, and masked ranges.
    #[test]
    fn blocked_scan_matches_plain() {
        let mut x = 0x2545f4914f6cdd1du64;
        for &(qlen, ws) in &[(300usize, 4usize), (2000, 7), (3000, 8), (20000, 11), (5000, 11), (40000, 12), (300000, 16),
                             (100000, 20), (60000, 28), (500, 28)] {
            let mut seq: Vec<u8> = (0..qlen).map(|_| (rng(&mut x) % 4) as u8).collect();
            // repeats (long chains) and ambiguity codes
            let unit: Vec<u8> = (0..37).map(|_| (rng(&mut x) % 4) as u8).collect();
            for k in 0..qlen / 10 {
                seq[k] = unit[k % unit.len()];
            }
            for _ in 0..qlen / 500 + 1 {
                let i = (rng(&mut x) as usize) % qlen;
                seq[i] = 14;
            }
            let q = Query::from_seqs(&[&seq]);
            let segs = lookup_segments(&q, &[]);
            let mut lk = Lookup::contiguous(&q, ws, &segs);
            // subject: random with query pieces, a few bases mutated
            let slen = 50000;
            let mut subj: Vec<u8> = (0..slen).map(|_| (rng(&mut x) % 4) as u8).collect();
            for _ in 0..200 {
                let (a, b) = ((rng(&mut x) as usize) % qlen, (rng(&mut x) as usize) % (slen - 100));
                for k in 0..(rng(&mut x) as usize % 80).min(qlen - a) {
                    subj[b + k] = seq[a + k] & 3;
                }
                subj[b + 30] = (rng(&mut x) % 4) as u8;
            }
            let mut packed = vec![0u8; slen / 4 + 1];
            for (i, &c) in subj.iter().enumerate() {
                packed[i / 4] |= c << (6 - 2 * (i % 4));
            }
            let ranges = [(0i32, 900i32), (1000, 1013), (2000, 40000), (45000, slen as i32)];
            for r in [None, Some(&ranges[..])] {
                let a = hits(&mut lk, false, &q, &packed, slen, r);
                let b = hits(&mut lk, true, &q, &packed, slen, r);
                assert!(!a.is_empty(), "ws {ws}");
                assert_eq!(a, b, "ws {ws} {:?}", lk.plan.extender);
            }
        }
    }

    /// A seed class's shared table (queries whose own choice is equal,
    /// laid out together) reports per query exactly the hits, in the same
    /// order, that the query's own table reports searched alone, for every
    /// contiguous choice (SmallNa, Na, Mb; all extenders), with masks
    /// (lookup segments) and masked subject ranges.
    #[test]
    fn seed_class_probes_match_own_tables() {
        let mut x = 0x6a09e667f3bcc909u64;
        for round in 0..40 {
            let ws = [4usize, 7, 8, 11, 11, 12, 16, 20, 28, 28][round % 10];
            let n = 2 + (rng(&mut x) % 6) as usize;
            let unit: Vec<u8> = (0..23).map(|_| (rng(&mut x) % 4) as u8).collect();
            let seqs: Vec<Vec<u8>> = (0..n)
                .map(|_| {
                    let len = 30 + (rng(&mut x) % [400u64, 3000, 20000][round % 3]) as usize;
                    (0..len)
                        .map(|k| if k % 97 < 20 { unit[k % 23] } else if rng(&mut x) % 400 == 0 { 14 } else { (rng(&mut x) % 4) as u8 })
                        .collect()
                })
                .collect();
            let strands = [(true, true), (true, false), (false, true)][round % 3];
            // masks: a stretch per query
            let masks: Vec<Vec<(u32, u32)>> = seqs.iter().map(|s| if s.len() > 60 { vec![(10, 25)] } else { vec![] }).collect();
            let q = Query::from_seqs_strands(&seqs, strands.0, strands.1);
            let segs = lookup_segments(&q, &masks);
            // the subject: random with query pieces
            let slen = 30000;
            let mut subj: Vec<u8> = (0..slen).map(|_| (rng(&mut x) % 4) as u8).collect();
            for _ in 0..150 {
                let s = &seqs[(rng(&mut x) as usize) % n];
                let (a, b) = ((rng(&mut x) as usize) % s.len(), (rng(&mut x) as usize) % (slen - 100));
                for k in 0..(rng(&mut x) as usize % 90).min(s.len() - a) {
                    subj[b + k] = s[a + k] & 3;
                }
            }
            let packed: Vec<u8> = subj.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
            let ranges = [(0i32, 7000i32), (7100, 7130), (8000, slen as i32)];
            let r = if round % 4 == 3 { Some(&ranges[..]) } else { None };
            // every query's own choice; the class of the first query's
            let segs_of = |k: usize| -> Vec<(i64, i64)> {
                segs.iter().copied().filter(|&(l, _)| q.context_at(l as usize) / 2 == k).collect()
            };
            let choices: Vec<(LutType, usize)> =
                (0..n).map(|k| seed_choice(&q, ws, &segs_of(k), q.query_frame(2 * k).0 as i64)).collect();
            let class: Vec<usize> = (0..n).filter(|&k| choices[k] == choices[0]).collect();
            let csegs: Vec<(i64, i64)> = class.iter().flat_map(|&k| segs_of(k)).collect();
            let shared = Lookup::contiguous_with(&q, ws, &csegs, Some(choices[0]));
            let cq = CompressedQuery::per_query(&q);
            let mut got: Vec<Vec<(u32, u32, u32)>> = vec![Vec::new(); n];
            shared.scan(&q, &cq, &packed, slen, r, |a, b, c| got[q.context_at(a as usize) / 2].push((a, b, c)));
            for &k in &class {
                let (base, _) = q.query_frame(2 * k);
                let alone = Query::from_seqs_strands(&seqs[k..k + 1], strands.0, strands.1);
                let asegs = lookup_segments(&alone, &masks[k..k + 1]);
                let own = Lookup::contiguous(&alone, ws, &asegs);
                assert_eq!((own.plan.table, own.plan.lut), choices[k], "round {round} query {k}: choice");
                let acq = CompressedQuery::new(&alone);
                let mut want = Vec::new();
                own.scan(&alone, &acq, &packed, slen, r, |a, b, c| want.push((a + base as u32, b, c)));
                assert_eq!(got[k], want, "round {round} query {k} ws {ws} {:?}", choices[k]);
            }
        }
    }

    /// `collect_words` (rolling keys, radix sort) gives the words of the
    /// direct definition: every clean window's key from its bases, sorted.
    #[test]
    fn collect_words_matches_definition() {
        let mut x = 0x51afd7ed558ccd1du64;
        let seq: Vec<u8> = (0..30000).map(|_| if rng(&mut x) % 300 == 0 { 14 } else { (rng(&mut x) % 4) as u8 }).collect();
        let q = Query::from_seqs(&[&seq[..20000], &seq[20000..]]);
        let mut segs = lookup_segments(&q, &[]);
        // split one segment, add a short one
        let (l, r) = segs[1];
        segs[1] = (l, l + 5000);
        segs.insert(2, (l + 5100, r));
        segs.push((segs.last().unwrap().1 + 0, segs.last().unwrap().1));
        let reference = |width: usize, min_seg: usize, key: &dyn Fn(usize) -> u64| {
            let mut out = Vec::new();
            for &(l, r) in &segs {
                if r < l || ((r - l + 1) as usize) < min_seg {
                    continue;
                }
                for st in l as usize..=(r as usize + 1).saturating_sub(width) {
                    if st + width <= r as usize + 1 && (st..st + width).all(|k| q.at(k) & AMBIGUOUS == 0) {
                        out.push(key(st) << 32 | st as u64);
                    }
                }
            }
            out.sort_unstable();
            out
        };
        for lut in [4usize, 8, 11, 12] {
            let mask = (1u64 << (2 * lut)) - 1;
            let want = reference(lut, 28, &|st| (st..st + lut).fold(0u64, |c, k| c << 2 | q.at(k) as u64) & mask);
            assert_eq!(collect_words(&q, &segs, lut, 28, 2 * lut, |w| w & mask, &mut Keep::default()), want, "lut {lut}");
        }
        for &(_, w, kind, pat) in TEMPLATES {
            let t = Template::get(w, pat.len(), kind).unwrap();
            let runs = t.runs();
            let want = reference(t.length, 0, &|st| t.used.iter().fold(0u64, |k, &u| k << 2 | q.at(st + u) as u64));
            let got = collect_words(&q, &segs, t.length, 0, 2 * w, |a| runs.iter().fold(0u64, |c, &(m, sh)| c | (a & m) >> sh),
                                    &mut Keep::default());
            assert_eq!(got, want, "{}", t.name);
        }
    }

    /// `word_at` reads `lut` bases from any offset, past-the-end bytes as 0.
    #[test]
    fn words() {
        // codes_at agrees with word_at, near the end of the buffer too
        let mut x = 0xdeadbeefcafef00du64;
        let packed: Vec<u8> = (0..300).map(|_| rng(&mut x) as u8).collect();
        for lut in [4usize, 7, 8, 11, 12] {
            for step in [1usize, 2, 4, 5, 17] {
                for from in [0usize, 3, 500, 1100] {
                    let n = ((1200 - lut - from) / step + 1).min(64);
                    let mut out = vec![0u32; n];
                    codes_at(&packed, from, step, lut, &mut out);
                    for (k, &c) in out.iter().enumerate() {
                        assert_eq!(c, word_at(&packed, from + k * step, lut), "lut {lut} step {step} from {from}");
                    }
                }
            }
        }
        let packed = [0b00_01_10_11u8, 0b11_10_01_00, 0b01_01_01_01];
        assert_eq!(word_at(&packed, 0, 4), 0b00_01_10_11);
        assert_eq!(word_at(&packed, 1, 4), 0b01_10_11_11);
        assert_eq!(word_at(&packed, 3, 8), 0b11_11_10_01_00_01_01_01);
        assert_eq!(word_at(&packed, 9, 4), 0b01_01_01_00);
    }

    /// The specialised discontiguous kernels (runs and pext keys, one and
    /// two templates) give the reference scan's hits in its order, over
    /// random subjects seeded with query pieces and odd range ends.
    #[test]
    fn disc_kernels_match_reference() {
        let mut x = 0x2545f4914f6cdd1du64;
        let mut rnd = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let qs: Vec<u8> = (0..1500).map(|_| (rnd() & 3) as u8).collect();
        let q = Query::from_seqs(&[&qs]);
        let segs: Vec<(i64, i64)> = q.contexts.iter().map(|c| (c.start as i64, (c.start + c.len) as i64 - 1)).collect();
        // subject: random with mutated query copies
        let mut sb: Vec<u8> = Vec::new();
        while sb.len() < 70000 {
            if rnd() % 3 == 0 {
                let st = (rnd() % 1400) as usize;
                for &b in &qs[st..st + 100] {
                    sb.push(if rnd() % 10 == 0 { (rnd() & 3) as u8 } else { b });
                }
            } else {
                for _ in 0..50 {
                    sb.push((rnd() & 3) as u8);
                }
            }
        }
        let packed: Vec<u8> = sb.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
        let n = sb.len();
        let mut kinds: Vec<Vec<Template>> = Vec::new();
        for &(_, w, kind, pat) in TEMPLATES {
            kinds.push(vec![Template::get(w, pat.len(), kind).unwrap()]);
            if kind == 0 {
                kinds.push(vec![Template::get(w, pat.len(), 0).unwrap(), Template::get(w, pat.len(), 1).unwrap()]);
            }
        }
        for ts in kinds {
            let ws = ts[0].used.len();
            let name = ts.iter().map(|t| t.name).collect::<Vec<_>>().join("+");
            let l = Lookup::discontiguous(&q, ws, ts, &segs);
            let w = l.window();
            for (r0, right) in [(0, n), (1, n - 1), (3, n - 2), (5, 5 + w), (7, 7 + w + 3), (2, n - 3)] {
                let r_end = right - w;
                let mut want = Vec::new();
                l.scan_discontiguous_ref(&packed, r0, r_end, right, &mut |a, b, c| want.push((a, b, c)));
                for &kern in DiscChoice::candidates() {
                    let mut got = Vec::new();
                    l.disc_run(kern, &packed, r0, r_end, right, &mut |a, b, c| got.push((a, b, c)));
                    assert!(want.len() > 0 || right - r0 < 100, "{name}: no hits to compare");
                    assert_eq!(got, want, "{name} kernel {kern} range {r0}..{right}");
                }
                // the measuring path: slices on alternating variants
                if DiscChoice::forced().is_none() {
                    let fresh = Lookup::discontiguous(&q, ws, l.plan.templates.clone(), &segs);
                    let mut got = Vec::new();
                    fresh.scan_discontiguous(&packed, r0, r_end, right, &mut |a, b, c| got.push((a, b, c)));
                    assert_eq!(got, want, "{name} measuring, range {r0}..{right}");
                }
            }
        }
    }

}
