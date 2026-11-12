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
use crate::seed::{self, CompressedQuery, Extender, LutType, SeedParams};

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
}

/// Sparse CSR over the word codes: only codes with a non-empty chain have
/// a head, so building costs the query's words plus one bit per code.
/// `pv` has one bit per code, set when its chain is not empty (BLAST's PV
/// array, exact here; it keeps the probe in cache); `rank[w]` counts the
/// set bits before word `w` of `pv`, so a present code's head index is
/// `rank[w]` plus the set bits below it in its word, and its chain is
/// `offs[heads[i]..heads[i + 1]]`.
struct Chains {
    pv: Vec<u64>,
    rank: Vec<u32>,
    heads: Vec<u32>,
    offs: Vec<u32>,
}

impl Chains {
    /// From sorted `code << 32 | q_off` words over `bits`-bit codes: each
    /// chain's offsets ascending, or descending when `newest_first`.
    fn new(words: &[u64], bits: usize, newest_first: bool) -> Self {
        let n = 1usize << bits;
        let mut pv = vec![0u64; n.div_ceil(64)];
        let mut heads = Vec::new();
        let mut offs: Vec<u32> = words.iter().map(|&w| w as u32).collect();
        let mut i = 0;
        while i < words.len() {
            let code = (words[i] >> 32) as usize;
            let mut j = i + 1;
            while j < words.len() && (words[j] >> 32) as usize == code {
                j += 1;
            }
            pv[code >> 6] |= 1 << (code & 63);
            heads.push(i as u32);
            if newest_first {
                offs[i..j].reverse();
            }
            i = j;
        }
        heads.push(words.len() as u32);
        let mut rank = Vec::with_capacity(pv.len());
        let mut c = 0u32;
        for &x in &pv {
            rank.push(c);
            c += x.count_ones();
        }
        Chains { pv, rank, heads, offs }
    }

    #[inline(always)]
    fn present(&self, code: usize) -> bool {
        self.pv[code >> 6] >> (code & 63) & 1 != 0
    }

    /// The chain of a code `present` says is listed.
    #[inline(always)]
    fn chain(&self, code: usize) -> &[u32] {
        let w = code >> 6;
        let below = self.pv[w] & ((1u64 << (code & 63)) - 1);
        let i = self.rank[w] as usize + below.count_ones() as usize;
        &self.offs[self.heads[i] as usize..self.heads[i + 1] as usize]
    }

    /// Any code's chain (empty when not listed).
    fn get(&self, code: usize) -> &[u32] {
        if self.present(code) { self.chain(code) } else { &[] }
    }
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

/// `BLAST_ComplementMaskLocations` (docs/spec/query_layer.md §3.5): the lookup
/// segments `[left, right]` (q_off, inclusive) of each valid context, given
/// each query's masks (plus-strand coordinates, sorted, merged; applied to
/// both strands). A fully masked context gives the inverted `[e+1, e]`.
pub fn lookup_segments(q: &Query, masks: &[Vec<(u32, u32)>]) -> Vec<(i64, i64)> {
    let mut out = Vec::new();
    for (ci, c) in q.contexts.iter().enumerate() {
        if c.len == 0 {
            continue;
        }
        let (s, e) = (c.start as i64, (c.start + c.len) as i64 - 1);
        let list = masks.get(ci / 2).map(|m| m.as_slice()).unwrap_or(&[]);
        if list.is_empty() {
            out.push((s, e));
            continue;
        }
        let minus = ci % 2 == 1;
        let mapped: Vec<(i64, i64)> = if minus {
            list.iter().rev().map(|&(l, r)| (e - r as i64, e - l as i64)).collect()
        } else {
            list.iter().map(|&(l, r)| (s + l as i64, s + r as i64)).collect()
        };
        let (mut first, mut open, mut left) = (true, true, s);
        for (fs, fe) in mapped {
            if first {
                first = false;
                if fs > s {
                    left = s;
                } else {
                    left = fe + 1;
                    continue;
                }
            }
            out.push((left, fs - 1));
            if fe >= e {
                open = false;
                break;
            }
            left = fe + 1;
        }
        if open {
            out.push((left, e));
        }
    }
    out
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

impl Lookup {
    /// `LookupTableWrapInit` for a contiguous blastn table over the lookup
    /// segments: table choice from the segments' estimate, words of each
    /// segment at least `word_size` long, the SmallNa overflow fallback,
    /// then the extender (`BlastChooseNaExtend`).
    pub fn contiguous(q: &Query, word_size: usize, segs: &[(i64, i64)]) -> Self {
        let (approx, max_q_off) = estimate(segs);
        let (mut table, lut) = seed::choose_lookup(word_size, approx, max_q_off);
        let mut words = Vec::new();
        let mask = (1u64 << (2 * lut)) - 1;
        windows(q, segs, lut, word_size, |st| {
            let code = (st..st + lut).fold(0u64, |c, k| c << 2 | q.at(k) as u64) & mask;
            words.push(code << 32 | st as u64);
        });
        words.sort_unstable();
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
        Lookup { plan, params, tables: vec![chains] }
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
            let mut words = Vec::new();
            windows(q, segs, len, 0, |st| {
                let key = t.used.iter().fold(0u64, |k, &u| k << 2 | q.at(st + u) as u64);
                words.push(key << 32 | st as u64);
            });
            words.sort_unstable();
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
        Lookup { plan, params, tables }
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

    fn scan_discontiguous(&self, packed: &[u8], r0: usize, r_end: usize, s_range: usize,
                          emit: &mut impl FnMut(u32, u32, u32)) {
        // a rolling window of the last `w` bases, newest in the low bits,
        // as BLAST's accumulator holds them
        let w = self.window();
        let wmask = if 2 * w == 64 { u64::MAX } else { (1u64 << (2 * w)) - 1 };
        let runs: Vec<Vec<(u64, u32)>> = self.plan.templates.iter().map(|t| t.runs()).collect();
        let mut acc = 0u64;
        for i in r0..r0 + w - 1 {
            acc = acc << 2 | crate::packed::base_at(packed, i) as u64;
        }
        for pos in r0..=r_end {
            acc = (acc << 2 | crate::packed::base_at(packed, pos + w - 1) as u64) & wmask;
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
}
