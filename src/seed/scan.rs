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
fn estimate(segs: &[(i64, i64)]) -> (usize, usize) {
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
fn sort_words(words: &mut Vec<u64>, bits: usize) {
    if words.len() < 4096 || !words.is_sorted_by_key(|&w| w as u32) {
        words.sort_unstable();
        return;
    }
    let passes = bits.div_ceil(12).max(1);
    let digit = bits.div_ceil(passes);
    let mut tmp = crate::seed::sparse::huge_zeroed::<u64>(words.len());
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
}

/// The table's words, `key(window) << 32 | start` for every window
/// [`windows`] yields in a segment at least `min_seg` long, sorted (keys
/// of `bits` bits). Inside a rayon pool (a run's `-threads` pool) the
/// segments are cut into pieces collected in parallel and the words
/// sorted in parallel; the keys are unique, so the table is the same
/// either way. A piece emits the windows starting in its range, scanning
/// from `width - 1` positions before it.
fn collect_words(q: &Query, segs: &[(i64, i64)], width: usize, min_seg: usize, bits: usize,
                 key: impl Fn(u64) -> u64 + Sync) -> Vec<u64> {
    let segs: Vec<(usize, usize)> = segs
        .iter()
        .filter(|&&(l, r)| r >= l && ((r - l + 1) as usize) >= min_seg)
        .map(|&(l, r)| (l as usize, r as usize))
        .collect();
    let threads = if crate::seq::pool::join_ok() { rayon::current_num_threads() } else { 1 };
    if threads <= 1 {
        let mut words = Vec::with_capacity(segs.iter().map(|&(l, r)| r + 1 - l).sum());
        for &seg in &segs {
            windows(q, seg, seg, width, |st, w| words.push(key(w) << 32 | st as u64));
        }
        sort_words(&mut words, bits);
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

impl Lookup {
    /// `LookupTableWrapInit` for a contiguous blastn table over the lookup
    /// segments: table choice from the segments' estimate, words of each
    /// segment at least `word_size` long, the SmallNa overflow fallback,
    /// then the extender (`BlastChooseNaExtend`).
    pub fn contiguous(q: &Query, word_size: usize, segs: &[(i64, i64)]) -> Self {
        let (approx, max_q_off) = estimate(segs);
        let (mut table, lut) = seed::choose_lookup(word_size, approx, max_q_off);
        let mask = (1u64 << (2 * lut)) - 1;
        let words = collect_words(q, segs, lut, word_size, 2 * lut, |w| w & mask);
        if table == LutType::SmallNa {
            // s_BlastSmallNaLookupFinalize: 2 + Σ (n+1) over cells with n > 1
            let mut cells = 2;
            let mut i = 0;
            while i < words.len() {
                let n = words[i..].partition_point(|&x| x >> 32 == words[i] >> 32);
                if n > 1 {
                    cells += n + 1;
                }
                i += n;
            }
            if cells >= 32768 {
                table = LutType::Na;
            }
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
        let chains = Chains::new(&words, 2 * lut, table == LutType::Mb);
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
        let pq = (table != LutType::SmallNa && lut < word_size).then(|| seed::PackedQuery::new(q));
        // the packed copy: a quarter byte per base plus a never-match bit
        let qbytes = if pq.is_some() { q.buf.len() * 3 / 8 } else { q.buf.len() };
        let blocked = wants_blocks(chains.footprint(), qbytes);
        Lookup { plan, params, tables: vec![chains], blocked, pq }
    }

    /// The discontiguous megablast table (`s_FillDiscMBTable`): one or two
    /// templates, keyed by the used bases of each window with no ambiguous
    /// base anywhere in it (don't-care positions included), no segment
    /// length test, chains newest first.
    pub fn discontiguous(q: &Query, word_size: usize, templates: Vec<Template>, segs: &[(i64, i64)]) -> Self {
        let (approx, max_q_off) = estimate(segs);
        let len = templates[0].length;
        let mut tables = Vec::new();
        for t in &templates {
            let runs = t.runs();
            let words = collect_words(q, segs, len, 0, 2 * word_size,
                                      |w| runs.iter().fold(0u64, |c, &(m, sh)| c | (w & m) >> sh));
            tables.push(Chains::new(&words, 2 * word_size, true));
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
        Lookup { plan, params, tables, blocked: false, pq: None }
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
                for &qo in &t.offs[a as usize..b as usize] {
                    pf_q(qo as usize);
                }
            }
            // extensions and hits, in scan order
            for &(ps, a, b) in &chains[..m] {
                for &qo in &t.offs[a as usize..b as usize] {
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

    fn scan_discontiguous(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                          emit: &mut impl FnMut(u32, u32, u32)) {
        // a rolling window of the last `w` bases, newest in the low bits,
        // as BLAST's accumulator holds them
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
            assert_eq!(collect_words(&q, &segs, lut, 28, 2 * lut, |w| w & mask), want, "lut {lut}");
        }
        for &(_, w, kind, pat) in TEMPLATES {
            let t = Template::get(w, pat.len(), kind).unwrap();
            let runs = t.runs();
            let want = reference(t.length, 0, &|st| t.used.iter().fold(0u64, |k, &u| k << 2 | q.at(st + u) as u64));
            let got = collect_words(&q, &segs, t.length, 0, 2 * w, |a| runs.iter().fold(0u64, |c, &(m, sh)| c | (a & m) >> sh));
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
}
