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
    /// discontiguous kernel: (template index into TEMPLATES, two
    /// templates); unused for contiguous tables
    disc_kernel: (usize, bool),
    /// whether discontiguous keys use pext (decided on the first scan)
    disc_pext: std::sync::OnceLock<bool>,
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

/// Every `width`-long window inside a segment with no ambiguous base, as
/// (start, true); `min_seg`: segments shorter than this add nothing.
fn windows(q: &Query, segs: &[(i64, i64)], width: usize, min_seg: usize, mut f: impl FnMut(usize)) {
    for &(l, r) in segs {
        if r < l || ((r - l + 1) as usize) < min_seg {
            continue;
        }
        let mut clean = 0usize;
        for k in l as usize..=r as usize {
            if q.at(k) & AMBIGUOUS != 0 {
                clean = 0;
                continue;
            }
            clean += 1;
            if clean >= width {
                f(k + 1 - width);
            }
        }
    }
}

/// The table's words, `key(st) << 32 | st` for every start `st` that
/// `windows` yields, sorted. Inside a rayon pool (a run's `-threads` pool)
/// the segments are cut into pieces collected in parallel and the words
/// sorted in parallel; the keys are unique, so the table is the same either
/// way. A piece emits the windows starting in its range: it scans from
/// `width - 1` positions before (so the ambiguity run count is exact) to
/// `width - 1` past its end (so its last windows are complete).
fn collect_words(q: &Query, segs: &[(i64, i64)], width: usize, min_seg: usize,
                 key: impl Fn(usize) -> u64 + Sync) -> Vec<u64> {
    let piece = |l: usize, r: usize, from: usize, to: usize, out: &mut Vec<u64>| {
        // windows starting in from..=to (scanned from l, which is width - 1
        // before `from` or the segment start, to r, the last such window's
        // end or the segment end)
        let mut clean = 0usize;
        for k in l..=r {
            if q.at(k) & AMBIGUOUS != 0 {
                clean = 0;
                continue;
            }
            clean += 1;
            if clean >= width && k + 1 - width >= from && k + 1 - width <= to {
                let st = k + 1 - width;
                out.push(key(st) << 32 | st as u64);
            }
        }
    };
    let threads = if crate::seq::pool::join_ok() { rayon::current_num_threads() } else { 1 };
    if threads <= 1 {
        let mut words = Vec::new();
        windows(q, segs, width, min_seg, |st| words.push(key(st) << 32 | st as u64));
        words.sort_unstable();
        return words;
    }
    use rayon::prelude::*;
    let total: usize = segs.iter().filter(|&&(l, r)| r >= l).map(|&(l, r)| (r - l + 1) as usize).sum();
    let size = (total / (4 * threads)).max(1 << 16);
    let mut pieces: Vec<(usize, usize, usize, usize)> = Vec::new();
    for &(l, r) in segs {
        if r < l || ((r - l + 1) as usize) < min_seg {
            continue;
        }
        let (l, r) = (l as usize, r as usize);
        let mut a = l;
        while a <= r {
            let b = (a + size - 1).min(r);
            pieces.push((a.saturating_sub(width - 1).max(l), (b + width - 1).min(r), a, b));
            a = b + 1;
        }
    }
    let parts: Vec<Vec<u64>> = pieces
        .par_iter()
        .map(|&(scan_from, scan_to, from, to)| {
            let mut out = Vec::new();
            piece(scan_from, scan_to, from, to, &mut out);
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
        let words = collect_words(q, segs, lut, word_size, |st| {
            (st..st + lut).fold(0u64, |c, k| c << 2 | q.at(k) as u64) & mask
        });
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
        Lookup { plan, params, tables: vec![chains], disc_kernel: (0, false), disc_pext: Default::default() }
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
            let words = collect_words(q, segs, len, 0, |st| t.used.iter().fold(0u64, |k, &u| k << 2 | q.at(st + u) as u64));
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
        let ti = TEMPLATES.iter().position(|t| t.0 == plan.templates[0].name).expect("a known template");
        let two = plan.templates.len() == 2;
        if two {
            // the two-template kernels pair coding `k` with optimal `k + 6`
            assert!(ti < 6 && TEMPLATES[ti + 6].0 == plan.templates[1].name);
        }
        Lookup { plan, params, tables, disc_kernel: (ti, two), disc_pext: Default::default() }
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

    #[allow(clippy::too_many_arguments)]
    fn scan_contiguous(&self, q: &Query, cq: &CompressedQuery, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                       extender: Extender, emit: &mut impl FnMut(u32, u32, u32)) {
        let p = &self.params;
        let t = &self.tables[0];
        let lut = p.lut;
        let mut pos = r0;
        while pos <= r_end {
            let code = word_at(packed, pos, lut) as usize;
            if t.present(code) {
                for &qo in t.chain(code) {
                    let qo = qo as usize;
                    let word = match extender {
                        Extender::Direct => Some((qo, pos)),
                        Extender::Exact => seed::extend_exact(q, packed, s_range, qo, pos, p),
                        Extender::SmallOneByte => seed::extend_small_one_byte(q, cq, packed, s_range, qo, pos, p),
                        Extender::Small => seed::extend_small(q, cq, packed, s_range, qo, pos, p),
                    };
                    if let Some((qw, sw)) = word {
                        emit(qw as u32, sw as u32, s_range as u32);
                    }
                }
            }
            pos += p.step;
        }
    }

    /// The discontiguous scan (`s_MB_DiscWordScanSubject_*`): every
    /// position, template 0's key then template 1's, on a kernel
    /// specialised per template (compile-time masks), one packed byte per
    /// four positions. The key is built from (mask, shift) runs, or with
    /// BMI2 `pext` when [`Self::disc_pext`] measured it faster on this
    /// input (pext is microcoded on some CPUs). Same hits, same order.
    fn scan_discontiguous(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                          emit: &mut impl FnMut(u32, u32, u32)) {
        let pext = self.disc_pext(packed, r0, r_end);
        let (a, two) = self.disc_kernel;
        macro_rules! go { ($($k:literal)* ; $($c:literal)*) => { match (a, two) {
            $(($k, false) => disc::scan::<$k, $k, false>(self, pext, packed, r0, r_end, s_range, emit),)*
            // two templates: coding `k` with optimal `k + 6`
            $(($c, true) => disc::scan::<$c, { $c + 6 }, true>(self, pext, packed, r0, r_end, s_range, emit),)*
            _ => unreachable!("no discontiguous kernel {a}"),
        } } }
        go!(0 1 2 3 4 5 6 7 8 9 10 11; 0 1 2 3 4 5);
    }

    /// Whether this table's scans build keys with BMI2 `pext`: decided once
    /// per table by timing both key kernels over the first scan range's
    /// bases (no hits emitted). `BLAST_RS_DISC_PEXT=0|1` forces it.
    fn disc_pext(&self, packed: &[u8], r0: usize, r_end: usize) -> bool {
        *self.disc_pext.get_or_init(|| {
            if !disc::has_bmi2() {
                return false;
            }
            match std::env::var("BLAST_RS_DISC_PEXT").as_deref() {
                Ok("0") => return false,
                Ok("1") => return true,
                _ => {}
            }
            let (a, two) = self.disc_kernel;
            let n = r_end + 1 - r0;
            macro_rules! go { ($($k:literal)* ; $($c:literal)*) => { match (a, two) {
                $(($k, false) => disc::measure::<$k, $k, false>(self, packed, r0, n),)*
                $(($c, true) => disc::measure::<$c, { $c + 6 }, true>(self, packed, r0, n),)*
                _ => unreachable!(),
            } } }
            go!(0 1 2 3 4 5 6 7 8 9 10 11; 0 1 2 3 4 5)
        })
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

    /// The scan proper: positions `r0..=r_end` in order.
    #[inline(always)]
    fn body<const A: usize, const B: usize, const TWO: bool, const P: bool>(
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
    unsafe fn body_bmi2<const A: usize, const B: usize, const TWO: bool>(
        l: &Lookup, packed: &[u8], r0: usize, r_end: usize, s_range: usize, emit: &mut impl FnMut(u32, u32, u32)) {
        body::<A, B, TWO, true>(l, packed, r0, r_end, s_range, emit)
    }

    #[inline(always)]
    pub(super) fn scan<const A: usize, const B: usize, const TWO: bool>(
        l: &Lookup, pext: bool, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
        emit: &mut impl FnMut(u32, u32, u32)) {
        #[cfg(target_arch = "x86_64")]
        if pext {
            // SAFETY: `pext` is only set when the CPU has bmi2
            return unsafe { body_bmi2::<A, B, TWO>(l, packed, r0, r_end, s_range, emit) };
        }
        let _ = pext;
        body::<A, B, TWO, false>(l, packed, r0, r_end, s_range, emit)
    }

    /// Key building and presence tests alone (no hits emitted) over
    /// `n` positions from `r0`, as a count of present keys.
    #[inline(always)]
    fn keys_only<const A: usize, const B: usize, const TWO: bool, const P: bool>(
        l: &Lookup, packed: &[u8], r0: usize, n: usize) -> u64 {
        let mut c = 0u64;
        body::<A, B, TWO, P>(l, packed, r0, r0 + n - 1, 0, &mut |_, _, _| c += 1);
        c
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "bmi2")]
    unsafe fn keys_only_bmi2<const A: usize, const B: usize, const TWO: bool>(
        l: &Lookup, packed: &[u8], r0: usize, n: usize) -> u64 {
        keys_only::<A, B, TWO, true>(l, packed, r0, n)
    }

    /// In-run choice of the key builder: both kernels timed alternately
    /// on (up to) the first 64 Ki positions of the range, at least 64 Ki
    /// positions each per round, best of 3 rounds; pext when faster.
    #[inline(never)]
    pub(super) fn measure<const A: usize, const B: usize, const TWO: bool>(
        l: &Lookup, packed: &[u8], r0: usize, n: usize) -> bool {
        #[cfg(target_arch = "x86_64")]
        {
            use std::time::Instant;
            const SAMPLE: usize = 1 << 16;
            let n = n.min(SAMPLE);
            let reps = SAMPLE.div_ceil(n);
            let (mut best_s, mut best_p) = (u128::MAX, u128::MAX);
            let mut sink = 0u64;
            for _ in 0..3 {
                let t = Instant::now();
                for _ in 0..reps {
                    sink = sink.wrapping_add(keys_only::<A, B, TWO, false>(l, packed, r0, n));
                }
                best_s = best_s.min(t.elapsed().as_nanos());
                let t = Instant::now();
                for _ in 0..reps {
                    // SAFETY: only called after bmi2 detection
                    sink = sink.wrapping_add(unsafe { keys_only_bmi2::<A, B, TWO>(l, packed, r0, n) });
                }
                best_p = best_p.min(t.elapsed().as_nanos());
            }
            std::hint::black_box(sink);
            if std::env::var_os("BLAST_RS_DISC_PEXT_REPORT").is_some() {
                eprintln!("disc key kernel: runs {best_s} ns, pext {best_p} ns over {} positions", reps * n);
            }
            best_p < best_s
        }
        #[cfg(not(target_arch = "x86_64"))]
        {
            let _ = (l, packed, r0, n);
            false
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

    /// `word_at` reads `lut` bases from any offset, past-the-end bytes as 0.
    #[test]
    fn words() {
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
        while sb.len() < 12000 {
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
                let pexts: &[bool] = if disc::has_bmi2() { &[false, true] } else { &[false] };
                for &pext in pexts {
                    let (a, two) = l.disc_kernel;
                    let mut got = Vec::new();
                    let mut e = |a, b, c| got.push((a, b, c));
                    macro_rules! go { ($($k:literal)* ; $($c:literal)*) => { match (a, two) {
                        $(($k, false) => disc::scan::<$k, $k, false>(&l, pext, &packed, r0, r_end, right, &mut e),)*
                        $(($c, true) => disc::scan::<$c, { $c + 6 }, true>(&l, pext, &packed, r0, r_end, right, &mut e),)*
                        _ => unreachable!(),
                    } } }
                    go!(0 1 2 3 4 5 6 7 8 9 10 11; 0 1 2 3 4 5);
                    assert!(want.len() > 0 || right - r0 < 100, "{name}: no hits to compare");
                    assert_eq!(got, want, "{name} pext {pext} range {r0}..{right}");
                }
            }
        }
    }

}
