//! Greedy gapped extension (megablast's default; `greedy_align.c` and
//! `BLAST_GreedyGappedAlignment` in `blast_gapalign.c`, BLAST 2.17),
//! score-only as the preliminary stage runs it. A literal scalar port:
//! docs/spec/gapped_extension.md §2 lists every rule kept here (the sentinel
//! writes, `>=` vs `>`, the clamps, the seed estimate).
//!
//! Sequences: the query context in blastna codes and the subject as bases
//! 0..3 (BLAST reads it packed; a database N is already its random
//! substitute). A query ambiguity code never equals a subject base, so it is
//! a full mismatch.

/// `kInvalidOffset`
const INVALID: i32 = -2;
/// `kInvalidDiag`
const INVALID_DIAG: i32 = 100_000_000;
/// `GREEDY_MAX_COST`: the starting `max_dist` (BLAST also caps it by the
/// database's longest sequence; output never depends on it, §2.6)
const MAX_DIST0: i32 = 1000;

/// `SGreedySeed`: the longest exact run one side found.
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub struct Seed {
    pub start_q: i32,
    pub start_s: i32,
    pub match_length: i32,
}

/// One side's subject: bytes (traceback's uncompressed subject, or a
/// decoded chunk), or the database's 2-bit packed bases (prelim), read
/// without decoding. Index `k` is base `k` of the side's slice. Static
/// dispatch: the byte form compiles to plain loads.
trait SSrc: Copy {
    fn len(&self) -> usize;
    fn at(&self, k: usize) -> u8;
    /// Bases `k..k + 8` as eight bytes, base `k` in the low byte.
    /// SAFETY: `k + 8 <= len` (the byte form reads unchecked).
    unsafe fn word(&self, k: usize) -> u64;
    /// The bases as bytes, when that is the form.
    fn bytes(&self) -> Option<&[u8]> {
        None
    }
    /// The bases packed, when that is the form.
    fn packed(&self) -> Option<PackedSide<'_>> {
        None
    }
}

impl SSrc for &[u8] {
    #[inline(always)]
    fn len(&self) -> usize {
        <[u8]>::len(self)
    }
    #[inline(always)]
    fn at(&self, k: usize) -> u8 {
        self[k]
    }
    #[inline(always)]
    unsafe fn word(&self, k: usize) -> u64 {
        unsafe { load8(self, k) }
    }
    fn bytes(&self) -> Option<&[u8]> {
        Some(self)
    }
}

/// Packed bases `off..off + len` of `p`.
#[derive(Clone, Copy)]
struct PackedSide<'a> {
    p: &'a [u8],
    off: usize,
    len: usize,
}

impl SSrc for PackedSide<'_> {
    #[inline(always)]
    fn len(&self) -> usize {
        self.len
    }
    #[inline(always)]
    fn at(&self, k: usize) -> u8 {
        crate::seq::packed::base_at(self.p, self.off + k)
    }
    #[inline(always)]
    unsafe fn word(&self, k: usize) -> u64 {
        crate::seq::packed::bytes8(self.p, self.off + k)
    }
    fn packed(&self) -> Option<PackedSide<'_>> {
        Some(*self)
    }
}

/// Bytes `at..at + 8` of `v`, little-endian, unchecked.
/// SAFETY: the caller keeps `at + 8 <= v.len()`.
#[inline(always)]
unsafe fn load8(v: &[u8], at: usize) -> u64 {
    debug_assert!(at + 8 <= v.len());
    u64::from_le(unsafe { std::ptr::read_unaligned(v.as_ptr().add(at) as *const u64) })
}

/// One side's sequences: forward (base i of `q`, j of `s`) or reverse
/// (counted back from the ends).
struct Side<'a, S: SSrc> {
    q: &'a [u8],
    s: S,
    rev: bool,
    /// the traceback's uncompressed subject (blastna with true codes):
    /// a query ambiguity code never matches (`seq1 < 4` in the rem == 4
    /// branch), so neither does a subject one
    uncompressed: bool,
}

impl<S: SSrc> Side<'_, S> {
    #[inline]
    fn len1(&self) -> i32 {
        self.q.len() as i32
    }
    #[inline]
    fn len2(&self) -> i32 {
        self.s.len() as i32
    }
    /// the SWAR mask of query ambiguity codes (traceback only)
    #[inline(always)]
    fn bad(&self) -> u64 {
        if self.uncompressed { 0xFCFC_FCFC_FCFC_FCFC } else { 0 }
    }
    /// `s_FindFirstMismatch` (compressed branch): the run of equal bases
    /// from (i, j). Eight bases per step (SWAR): `x = (q ^ s) | (q & 0xFC…)`
    /// is non-zero in the first byte where the bases differ or (traceback's
    /// uncompressed subject) the query base is an ambiguity code (≥ 4), so
    /// the run is the count of zero bytes before it, in step order: the low
    /// bytes first going forward, the high bytes first going back. Equal by
    /// construction to [`Side::run_bytes`] (unit test `swar_run`).
    #[inline(always)]
    fn run(&self, i: i32, j: i32) -> i32 {
        if i < 0 || j < 0 {
            return self.run_bytes(i, j);
        }
        let (l1, l2) = (self.q.len(), self.s.len());
        let (mut a, mut b) = (i as usize, j as usize);
        let bad = self.bad();
        // (the loop conditions keep every word inside both sequences)
        let word = load8;
        if self.rev {
            while a + 8 <= l1 && b + 8 <= l2 {
                let (qw, sw) = unsafe { (word(self.q, l1 - a - 8), self.s.word(l2 - b - 8)) };
                let x = (qw ^ sw) | (qw & bad);
                if x != 0 {
                    return (a + (x.leading_zeros() / 8) as usize) as i32 - i;
                }
                a += 8;
                b += 8;
            }
        } else {
            while a + 8 <= l1 && b + 8 <= l2 {
                let (qw, sw) = unsafe { (word(self.q, a), self.s.word(b)) };
                let x = (qw ^ sw) | (qw & bad);
                if x != 0 {
                    return (a + (x.trailing_zeros() / 8) as usize) as i32 - i;
                }
                a += 8;
                b += 8;
            }
        }
        (a as i32 - i) + self.run_bytes(a as i32, b as i32)
    }

    /// [`Side::run`] for the wavefront (`l1`, `l2` the lengths): the first
    /// eight bases compared inline, the rest (1.4% of runs) by `run`.
    #[inline(always)]
    fn run_at(&self, i: i32, j: i32, l1: usize, l2: usize) -> i32 {
        let (a, b) = (i as usize, j as usize);
        if i >= 0 && j >= 0 && a + 8 <= l1 && b + 8 <= l2 {
            // SAFETY: a + 8 <= l1, b + 8 <= l2
            let (qw, sw) = unsafe {
                if self.rev {
                    (load8(self.q, l1 - a - 8), self.s.word(l2 - b - 8))
                } else {
                    (load8(self.q, a), self.s.word(b))
                }
            };
            let x = (qw ^ sw) | (qw & self.bad());
            if x != 0 {
                let r = (if self.rev { x.leading_zeros() } else { x.trailing_zeros() } / 8) as i32;
                if crate::kstats::ON && !self.uncompressed {
                    crate::kstats::hist(crate::kstats::H::GreedyRun, r as u64);
                }
                return r;
            }
        }
        let r = self.run(i, j);
        if crate::kstats::ON && !self.uncompressed {
            crate::kstats::hist(crate::kstats::H::GreedyRun, r.max(0) as u64);
        }
        r
    }

    /// The byte-at-a-time run (BLAST's loop).
    fn run_bytes(&self, i: i32, j: i32) -> i32 {
        let (l1, l2) = (self.len1(), self.len2());
        let (mut a, mut b) = (i, j);
        let u = self.uncompressed;
        if self.rev {
            while a < l1 && b < l2 && {
                let c = self.q[(l1 - 1 - a) as usize];
                (!u || c < 4) && c == self.s.at((l2 - 1 - b) as usize)
            } {
                a += 1;
                b += 1;
            }
        } else {
            while a < l1 && b < l2 && {
                let c = self.q[a as usize];
                (!u || c < 4) && c == self.s.at(b as usize)
            } {
                a += 1;
                b += 1;
            }
        }
        a - i
    }
}

/// Result of one side: the return value (distance or score), extents and
/// the seed; `None` when not converged within `max_dist`. With traceback,
/// the prelim edit block (runs, merged when the operation repeats).
struct SideOut {
    value: i32,
    len1: i32,
    len2: i32,
    seed: Seed,
    edit: Vec<(u8, i32)>,
    /// diagonal cells the extension visited (its cost)
    cells: u64,
    /// the last distance run (non-affine)
    last_d: i32,
}

/// `GapPrelimEditBlockAdd`
fn edit_add(e: &mut Vec<(u8, i32)>, op: u8, n: i32) {
    if n == 0 {
        return;
    }
    match e.last_mut() {
        Some(l) if l.0 == op => l.1 += n,
        _ => e.push((op, n)),
    }
}

/// The distance rows (`last_seq2_off`): the prelim reuses two rows
/// (non-affine) or a ring of `max_penalty + 1` (affine); the traceback
/// keeps every row, over the diagonal range it covers. Only cells the
/// forward pass wrote are ever read, so the layouts give the same results.
trait Rows<T: Copy> {
    /// row `d` is about to be written for diagonals `lo..=hi`
    fn start(&mut self, d: i32, lo: i32, hi: i32);
    fn get(&self, d: i32, k: i32) -> T;
    fn set(&mut self, d: i32, k: i32, v: T);
}

/// Physical rows reused cyclically: row d is `d % n` (two for the
/// non-affine prelim, `max_penalty + 1` for the affine one).
struct Cyclic<T> {
    rows: Vec<Vec<T>>,
    /// `rows.len() - 1` when a power of two (`d & mask` = `d % len`)
    mask: usize,
}

impl<T: Copy> Cyclic<T> {
    fn new(n: usize, width: usize, blank: T) -> Self {
        Cyclic { rows: vec![vec![blank; width]; n], mask: if n.is_power_of_two() { n - 1 } else { 0 } }
    }
}

impl<T: Copy> Rows<T> for Cyclic<T> {
    fn start(&mut self, _: i32, _: i32, _: i32) {}
    #[inline]
    fn get(&self, d: i32, k: i32) -> T {
        let r = if self.mask != 0 { d as usize & self.mask } else { d as usize % self.rows.len() };
        self.rows[r][k as usize]
    }
    #[inline]
    fn set(&mut self, d: i32, k: i32, v: T) {
        let r = if self.mask != 0 { d as usize & self.mask } else { d as usize % self.rows.len() };
        self.rows[r][k as usize] = v;
    }
}

/// Every row kept (traceback): row d covers `lo - 3 ..= hi + 3`.
struct AllRows<T> {
    /// per row: (first k, start in `data`, length)
    rows: Vec<(i32, u32, u32)>,
    /// every row's cells, one arena
    data: Vec<T>,
    blank: T,
}

impl<T: Copy> AllRows<T> {
    fn new(blank: T) -> Self {
        AllRows { rows: Vec::new(), data: Vec::new(), blank }
    }
}

impl<T: Copy> Rows<T> for AllRows<T> {
    fn start(&mut self, d: i32, lo: i32, hi: i32) {
        let d = d as usize;
        if self.rows.len() <= d {
            self.rows.resize(d + 1, (0, 0, 0));
        }
        // an empty range (lo > hi) is never written or read
        let n = (hi - lo + 7).max(0) as usize;
        let st = self.data.len();
        self.data.resize(st + n, self.blank);
        self.rows[d] = (lo - 3, st as u32, n as u32);
    }
    #[inline]
    fn get(&self, d: i32, k: i32) -> T {
        let (off, st, n) = self.rows[d as usize];
        let i = k - off;
        if i < 0 || i as u32 >= n { self.blank } else { self.data[st as usize + i as usize] }
    }
    #[inline]
    fn set(&mut self, d: i32, k: i32, v: T) {
        let (off, st, n) = self.rows[d as usize];
        let i = k - off;
        debug_assert!(i >= 0 && (i as u32) < n, "greedy row write outside its range");
        if i >= 0 && (i as u32) < n {
            self.data[st as usize + i as usize] = v;
        }
    }
}

/// `BLAST_GreedyAlign` (non-affine; costs already doubled for odd rewards),
/// with its traceback when `tb`.
fn greedy_align<S: SSrc>(side: &Side<S>, xdrop: i32, match_cost: i32, mismatch_cost: i32, max_dist: i32, tb: bool)
                -> Option<SideOut> {
    if tb {
        SCRATCH.with_borrow_mut(|sc| sc.run(side, xdrop, match_cost, mismatch_cost, max_dist, true, best_tier()))
    } else {
        SCRATCH.with_borrow_mut(|sc| sc.run(side, xdrop, match_cost, mismatch_cost, max_dist, false, best_tier()))
    }
}

/// Where the row loop keeps its distance rows: raw cell pointers indexed
/// by diagonal. Every row is `INVALID` where the loop has not written it.
trait RowStore {
    /// row 0, holding diagonal `origin`
    fn first(&mut self, origin: i32) -> *mut i32;
    /// rows `d - 1` and `d`, row `d` about to be written for `tlo..=thi`;
    /// both readable and writable over `tlo - 2 ..= thi + 2 + LANES`
    fn rows(&mut self, d: i32, tlo: i32, thi: i32) -> (*mut i32, *mut i32);
}

/// Two rows reused (the prelim: row `d` at `(d & 1) * width`), fresh in
/// `origin ± (max_dist + 2)` plus the vector slack.
struct TwoRows {
    base: *mut i32,
    width: usize,
}

impl RowStore for TwoRows {
    #[inline(always)]
    fn first(&mut self, _: i32) -> *mut i32 {
        self.base
    }
    #[inline(always)]
    fn rows(&mut self, d: i32, _: i32, _: i32) -> (*mut i32, *mut i32) {
        // SAFETY: both rows lie in the allocation (TwoRows' constructor)
        unsafe {
            if d & 1 == 1 { (self.base, self.base.add(self.width)) } else { (self.base.add(self.width), self.base) }
        }
    }
}

/// Every row kept (the traceback), one arena: row `d` covers
/// `tlo - 3 ..= thi + 3 + LANES`, all `INVALID` when started. The arena
/// opens with `pad` unused cells so that every row's diagonal-indexed base
/// pointer lies inside it.
struct Arena {
    /// per row: (first diagonal, start in `data`, length)
    rows: Vec<(i32, u32, u32)>,
    data: Vec<i32>,
}

impl Arena {
    fn reset(&mut self, pad: usize) {
        self.rows.clear();
        self.data.clear();
        self.data.resize(pad, INVALID);
    }
    /// starts row `d` (`d` = the rows so far) over `lo - 3 ..= hi + 3 + LANES`
    fn start(&mut self, lo: i32, hi: i32) {
        let n = (hi - lo + 7).max(0) as usize + LANES;
        let st = self.data.len();
        self.data.resize(st + n, INVALID);
        // the padding keeps the row's diagonal 0 inside the arena
        assert!(st as i32 >= lo - 3);
        self.rows.push((lo - 3, st as u32, n as u32));
    }
    #[inline(always)]
    fn base(&mut self, d: i32) -> *mut i32 {
        let (off, st, _) = self.rows[d as usize];
        // SAFETY: st >= off (start's assert): the pointer is inside the arena
        unsafe { self.data.as_mut_ptr().add((st as i32 - off) as usize) }
    }
    /// cell (d, k), `INVALID` outside the row
    fn get(&self, d: i32, k: i32) -> i32 {
        let (off, st, n) = self.rows[d as usize];
        let i = k - off;
        if i < 0 || i as u32 >= n { INVALID } else { self.data[st as usize + i as usize] }
    }
}

impl RowStore for Arena {
    fn first(&mut self, origin: i32) -> *mut i32 {
        self.start(origin, origin);
        self.base(0)
    }
    #[inline(always)]
    fn rows(&mut self, d: i32, tlo: i32, thi: i32) -> (*mut i32, *mut i32) {
        self.start(tlo, thi);
        (self.base(d - 1), self.base(d))
    }
}

/// The greedy kernel's scratch, one per thread (megablast runs the prelim
/// ~10^5-10^6 times per query): the prelim's two rows of `width` cells,
/// `INVALID` between calls, the traceback's arena, and `max_score`.
struct GreedyScratch {
    two: Vec<i32>,
    width: usize,
    arena: Arena,
    max_score: Vec<i32>,
}

thread_local! {
    static SCRATCH: std::cell::RefCell<GreedyScratch> = const {
        std::cell::RefCell::new(GreedyScratch { two: Vec::new(), width: 0, arena: Arena { rows: Vec::new(), data: Vec::new() },
                                                max_score: Vec::new() })
    };
}

impl GreedyScratch {
    /// [`greedy_rows`] with the traceback when `tb` (on the arena), else
    /// on two fresh rows: a wider `max_dist` reallocates them; after the
    /// call, the band it can have written (`origin - (d + 2) ..= origin + d
    /// + 2 + LANES`, `d` the last distance) is reset. A byte subject runs
    /// on `tier`'s cells (identical results).
    #[allow(clippy::too_many_arguments)]
    fn run<S: SSrc>(&mut self, side: &Side<S>, xdrop: i32, match_cost: i32, mismatch_cost: i32, max_dist: i32, tb: bool,
                    tier: Tier) -> Option<SideOut> {
        let k = Kernel { xdrop, match_cost, mismatch_cost, max_dist };
        let origin = max_dist + 2;
        if tb {
            self.arena.reset((origin + max_dist + 8) as usize);
            let r = run_cells(side, &k, &mut self.arena, &mut self.max_score, tier);
            return r.map(|(mut out, best_diag)| {
                traceback_walk(&self.arena, &mut out, best_diag, origin);
                out
            });
        }
        let need = (2 * max_dist + 6) as usize + LANES;
        if self.width < need {
            self.width = need;
            self.two = vec![INVALID; 2 * need];
        }
        let w = self.width;
        let mut rows = TwoRows { base: self.two.as_mut_ptr(), width: w };
        let r = run_cells(side, &k, &mut rows, &mut self.max_score, tier);
        let last_d = r.as_ref().map_or(max_dist, |(o, _)| o.last_d);
        let band = (last_d + 2) as usize;
        let origin = origin as usize;
        let (lo, hi) = (origin - band, (origin + band + LANES).min(w - 1));
        self.two[lo..=hi].fill(INVALID);
        self.two[w + lo..=w + hi].fill(INVALID);
        r.map(|(o, _)| o)
    }
}

/// [`greedy_rows`] on `tier`'s vector cells (bytes or packed subjects),
/// or on the scalar cells.
fn run_cells<S: SSrc, R: RowStore>(side: &Side<S>, k: &Kernel, rows: &mut R, max_score: &mut Vec<i32>, tier: Tier)
                                   -> Option<(SideOut, i32)> {
    if tier != Tier::Scalar {
        if let Some(b) = side.s.bytes() {
            let bs = Side { q: side.q, s: b, rev: side.rev, uncompressed: side.uncompressed };
            return run_tier(&bs, k, rows, max_score, tier);
        }
        if let Some(p) = side.s.packed() {
            let ps = Side { q: side.q, s: p, rev: side.rev, uncompressed: side.uncompressed };
            return run_tier(&ps, k, rows, max_score, tier);
        }
    }
    greedy_rows::<S, Scalar, R>(side, k, rows, max_score)
}

/// [`greedy_rows`] on `tier`'s vector cells.
#[inline(always)]
fn run_tier<S: VSub, R: RowStore>(side: &Side<S>, k: &Kernel, rows: &mut R, max_score: &mut Vec<i32>, tier: Tier)
                                  -> Option<(SideOut, i32)> {
    // SAFETY: `tier` is one this CPU runs (`tiers`)
    unsafe {
        match tier {
            #[cfg(target_arch = "x86_64")]
            Tier::Sse41 => greedy_rows_sse41(side, k, rows, max_score),
            #[cfg(target_arch = "x86_64")]
            Tier::Avx2 => greedy_rows_avx2(side, k, rows, max_score),
            #[cfg(target_arch = "x86_64")]
            Tier::Avx512 => greedy_rows_avx512(side, k, rows, max_score),
            #[cfg(target_arch = "aarch64")]
            Tier::Neon => greedy_rows_neon(side, k, rows, max_score),
            Tier::Scalar => greedy_rows::<S, Scalar, R>(side, k, rows, max_score),
        }
    }
}

/// The traceback from the best point back to distance 0
/// (`s_GetNextNonAffineTback`), appended to `out.edit`.
fn traceback_walk(rows: &Arena, out: &mut SideOut, best_diag: i32, origin: i32) {
    let (mut d, mut diag, mut s2) = (out.value, best_diag, out.len2);
    while d > 0 {
        let (a, b, c) = (rows.get(d - 1, diag - 1), rows.get(d - 1, diag), rows.get(d - 1, diag + 1));
        let (new_diag, new_s2) = if a > b.max(c) {
            (diag - 1, a)
        } else if b > c {
            (diag, b)
        } else {
            (diag + 1, c)
        };
        if new_diag == diag {
            if s2 - new_s2 > 0 {
                edit_add(&mut out.edit, OP_SUB, s2 - new_s2);
            }
        } else if new_diag < diag {
            if s2 - new_s2 > 0 {
                edit_add(&mut out.edit, OP_SUB, s2 - new_s2);
            }
            edit_add(&mut out.edit, OP_INS, 1);
        } else {
            if s2 - new_s2 - 1 > 0 {
                edit_add(&mut out.edit, OP_SUB, s2 - new_s2 - 1);
            }
            edit_add(&mut out.edit, OP_DEL, 1);
        }
        d -= 1;
        diag = new_diag;
        s2 = new_s2;
    }
    edit_add(&mut out.edit, OP_SUB, rows.get(0, origin));
}

/// The non-affine greedy parameters (costs doubled for odd rewards).
struct Kernel {
    xdrop: i32,
    match_cost: i32,
    mismatch_cost: i32,
    max_dist: i32,
}

/// The ceiling of `x / h` for `h > 0` (BLAST's `ceil((double) x / h)`;
/// exact for every `i32`).
#[inline(always)]
fn ceil_div(x: i32, h: i32) -> i32 {
    let q = x / h;
    if x % h != 0 && x > 0 { q + 1 } else { q }
}

/// Diagonals per vector of the SIMD cell kernel (and the rows' slack for
/// its whole-vector loads and stores past a row's last diagonal).
const LANES: usize = 8;

/// The prelim kernel's state across one distance row's cells: the low and
/// high diagonal bounds, the sequence-end flags, the row's furthest point
/// (`i + j`, its `j` and diagonal), and the longest run (the seed).
struct RowSt {
    lo: i32,
    hi: i32,
    end1: bool,
    end2: bool,
    ext: i32,
    ext_j: i32,
    ext_k: i32,
    longest: i32,
    seed: Seed,
}

/// The cells of one distance row: diagonals `from..=to` of row `cur` from
/// row `prev`, `xs` the row's X-drop bound.
trait Cells<S: SSrc> {
    /// SAFETY: `prev` and `cur` readable / writable over
    /// `from - 1 ..= to + 1 + LANES`. Writes the [`sentinels`] into `prev`
    /// (by the row's end at the latest).
    unsafe fn cells(side: &Side<S>, st: &mut RowSt, prev: *mut i32, cur: *mut i32, from: i32, to: i32, xs: i32,
                    origin: i32);
}

/// BLAST's sentinels: diagonals `from - 1`, `from`, `to`, `to + 1` of the
/// previous row read as `INVALID` (written there before the row's cells).
#[inline(always)]
unsafe fn sentinels(prev: *mut i32, from: i32, to: i32) {
    unsafe {
        *prev.add((from - 1) as usize) = INVALID;
        *prev.add(from as usize) = INVALID;
        *prev.add(to as usize) = INVALID;
        *prev.add((to + 1) as usize) = INVALID;
    }
}

/// One cell at a time (BLAST's loop).
struct Scalar;

impl<S: SSrc> Cells<S> for Scalar {
    #[inline(always)]
    unsafe fn cells(side: &Side<S>, st: &mut RowSt, prev: *mut i32, cur: *mut i32, from: i32, to: i32, xs: i32,
                    origin: i32) {
        unsafe {
            sentinels(prev, from, to);
            cells_scalar(side, st, prev, cur, from, to, xs, origin)
        }
    }
}

/// [`Cells::cells`], one cell at a time.
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn cells_scalar<S: SSrc>(side: &Side<S>, st: &mut RowSt, prev: *const i32, cur: *mut i32, from: i32, to: i32,
                                xs: i32, origin: i32) {
    let (len1, len2) = (side.len1(), side.len2());
    let (l1u, l2u) = (len1 as usize, len2 as usize);
    for k in from..=to {
        let ku = k as usize;
        let (a, b, c) = unsafe { (*prev.add(ku + 1), *prev.add(ku), *prev.add(ku - 1)) };
        let mut j = (a.max(b) + 1).max(c);
        let mut i = j + k - origin;
        if j < 0 || i + j < xs {
            if k == st.lo {
                st.lo += 1;
            } else {
                unsafe { *cur.add(ku) = INVALID };
            }
            continue;
        }
        st.hi = k;
        let m = side.run_at(i, j, l1u, l2u);
        if m > st.longest {
            st.seed = Seed { start_q: i, start_s: j, match_length: m };
            st.longest = m;
        }
        i += m;
        j += m;
        unsafe { *cur.add(ku) = j };
        if i + j > st.ext {
            st.ext = i + j;
            st.ext_j = j;
            st.ext_k = k;
        }
        if j == len2 {
            st.lo = k + 1;
            st.end2 = true;
        }
        if i == len1 {
            st.hi = k - 1;
            st.end1 = true;
        }
    }
}

/// The cell kernel's tiers, all giving the same result: the scalar loop and
/// the vector kernel ([`cells_vec`]) on SSE4.1, AVX2, AVX-512 (F + BW) or
/// NEON, the widest the CPU has chosen once at run time ([`best_tier`]).
#[derive(Clone, Copy, PartialEq, Eq, Debug)]
pub(crate) enum Tier {
    Scalar,
    #[cfg(target_arch = "x86_64")]
    Sse41,
    #[cfg(target_arch = "x86_64")]
    Avx2,
    #[cfg(target_arch = "x86_64")]
    Avx512,
    #[cfg(target_arch = "aarch64")]
    Neon,
}

/// Every tier this CPU can run, scalar first (tests).
#[cfg_attr(not(test), allow(dead_code))]
pub(crate) fn tiers() -> Vec<Tier> {
    #[allow(unused_mut)]
    let mut v = vec![Tier::Scalar];
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("sse4.1") {
            v.push(Tier::Sse41);
        }
        if std::is_x86_feature_detected!("avx2") {
            v.push(Tier::Avx2);
        }
        if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
            v.push(Tier::Avx512);
        }
    }
    #[cfg(target_arch = "aarch64")]
    v.push(Tier::Neon);
    v
}

/// The widest tier this CPU runs (read once).
pub(crate) fn best_tier() -> Tier {
    static T: std::sync::OnceLock<Tier> = std::sync::OnceLock::new();
    *T.get_or_init(|| *tiers().last().unwrap())
}

/// One vector of `i32` lanes, a lane per diagonal. A mask has all bits set
/// in its true lanes and none in the others.
trait GVec: Copy {
    const N: usize;
    unsafe fn splat(x: i32) -> Self;
    unsafe fn iota() -> Self;
    /// lanes `0..n` read from `p` (`n <= N`); the others any value. Tiers
    /// up to [`LANES`] wide read whole vectors (the rows' slack).
    unsafe fn load(p: *const i32, n: usize) -> Self;
    /// lanes `0..n` written to `p`; tiers up to [`LANES`] wide write whole
    /// vectors (the rows' slack).
    unsafe fn store(self, p: *mut i32, n: usize);
    unsafe fn add(self, o: Self) -> Self;
    unsafe fn sub(self, o: Self) -> Self;
    unsafe fn max(self, o: Self) -> Self;
    /// mask of `self > o`
    unsafe fn gt(self, o: Self) -> Self;
    /// mask of `self == o`
    unsafe fn eq(self, o: Self) -> Self;
    unsafe fn and(self, o: Self) -> Self;
    unsafe fn or(self, o: Self) -> Self;
    /// `!self & o`
    unsafe fn andnot(self, o: Self) -> Self;
    /// per lane `m ? b : a` (`m` a mask)
    unsafe fn sel(m: Self, a: Self, b: Self) -> Self;
    /// a mask's lanes as bits, lane 0 lowest
    unsafe fn bits(self) -> u32;
    /// per lane where `m`: the four bytes at `base + idx` (little-endian),
    /// else 0
    unsafe fn gather4(base: *const u8, idx: Self, m: Self) -> Self;
    /// per lane where `m`: the four packed bases from base `off + idx` of
    /// `p` as bytes (0..=3, the first in the low byte, as [`GVec::gather4`]
    /// reads bytes), else 0.
    /// SAFETY: `((off + idx) >> 2) + 4 <= p.len()` in every lane of `m`
    #[inline(always)]
    unsafe fn gather_packed(p: *const u8, off: i32, idx: Self, m: Self) -> Self {
        unsafe {
            let (ia, ma) = (idx.arr(), m.arr());
            let mut o = [0i32; 16];
            for l in 0..Self::N {
                if ma[l] != 0 {
                    let g = (off + ia[l]) as usize;
                    let w = u16::from_be_bytes([*p.add(g >> 2), *p.add((g >> 2) + 1)]) as u32;
                    o[l] = expand4(((w << (2 * (g & 3))) >> 8) & 0xFF) as i32;
                }
            }
            Self::load(o.as_ptr(), Self::N)
        }
    }
    /// bytewise mask of `self == o`
    unsafe fn eq8(self, o: Self) -> Self;
    /// logical shifts within each lane
    unsafe fn shr8(self) -> Self;
    unsafe fn shr16(self) -> Self;
    unsafe fn shl8(self) -> Self;
    unsafe fn shl16(self) -> Self;
    /// the lanes (the first `N` of the array; the rest undefined but
    /// initialized memory is not needed: they are never read)
    #[inline(always)]
    unsafe fn arr(self) -> [i32; 16] {
        let mut a = std::mem::MaybeUninit::<[i32; 16]>::uninit();
        unsafe {
            // the lanes past N are zeroed only when N < 16 (cheap, rare)
            if Self::N < 16 {
                (a.as_mut_ptr() as *mut i32).add(Self::N).write_bytes(0, 16 - Self::N);
            }
            self.store_all(a.as_mut_ptr() as *mut i32);
            a.assume_init()
        }
    }
    /// lane `l`
    #[inline(always)]
    unsafe fn lane(self, l: u32) -> i32 {
        unsafe { self.arr()[l as usize] }
    }
    /// all `N` lanes to `p`
    unsafe fn store_all(self, p: *mut i32);
    /// the row's first vector with the sentinels: lane 0 of `b` and lanes
    /// 0, 1 of `c` set to `inv` (`lane0`, `lane01` their masks)
    #[inline(always)]
    unsafe fn edge(b: Self, c: Self, inv: Self, lane0: Self, lane01: Self) -> (Self, Self) {
        unsafe { (Self::sel(lane0, b, inv), Self::sel(lane01, c, inv)) }
    }
    /// the maximum and the first lane holding it
    #[inline(always)]
    unsafe fn hmax(self) -> (i32, u32) {
        let a = unsafe { self.arr() };
        let mut at = 0;
        for l in 1..Self::N {
            if a[l] > a[at] {
                at = l;
            }
        }
        (a[at], at as u32)
    }
}

/// One packed byte's four bases as four bytes, the first (high bits) in the
/// low byte.
#[inline(always)]
fn expand4(b: u32) -> u32 {
    ((b >> 6) & 3) | ((b >> 4) & 3) << 8 | ((b >> 2) & 3) << 16 | (b & 3) << 24
}

/// A subject the vector cells read: bytes or packed bases.
trait VSub: SSrc {
    /// per lane where `m`: bases `idx..idx + 4` as bytes, else 0
    /// SAFETY: those bases exist and `idx < self.kmax()`
    unsafe fn gather<V: GVec>(&self, idx: V, m: V) -> V;
    /// positions from which a gather may read whole words: `idx < kmax`
    fn kmax(&self) -> i32;
}

impl VSub for &[u8] {
    #[inline(always)]
    unsafe fn gather<V: GVec>(&self, idx: V, m: V) -> V {
        unsafe { V::gather4(self.as_ptr(), idx, m) }
    }
    #[inline(always)]
    fn kmax(&self) -> i32 {
        i32::MAX
    }
}

impl VSub for PackedSide<'_> {
    #[inline(always)]
    unsafe fn gather<V: GVec>(&self, idx: V, m: V) -> V {
        unsafe { V::gather_packed(self.p.as_ptr(), self.off as i32, idx, m) }
    }
    /// a gather reads the four bytes from base `off + idx`'s byte: those
    /// must lie in `p` (packed slices carry no padding)
    #[inline(always)]
    fn kmax(&self) -> i32 {
        (4 * self.p.len() as i64 - 12 - self.off as i64).clamp(i32::MIN as i64, i32::MAX as i64) as i32
    }
}

/// [`GVec::gather4`] by scalar loads (tiers without a gather).
#[inline(always)]
unsafe fn gather4_scalar<V: GVec>(base: *const u8, idx: V, m: V) -> V {
    unsafe {
        let (ia, ma) = (idx.arr(), m.arr());
        let mut o = [0i32; 16];
        for l in 0..V::N {
            if ma[l] != 0 {
                o[l] = std::ptr::read_unaligned(base.add(ia[l] as usize) as *const i32);
            }
        }
        V::load(o.as_ptr(), V::N)
    }
}

/// The vector cells for byte subjects (the prelim's decoded chunks, the
/// traceback's window), `V::N` diagonals at a time: the predecessors' max
/// and the X-drop test for all lanes, the first four bases of every passing
/// lane's run gathered and compared at once, a scalar run only for lanes
/// whose four bases all match, the bounds, seed and furthest point from
/// lane masks with BLAST's order (the first lane wins a tie, as the scalar
/// loop's strict `>` does). A vector with a passing lane within four bases
/// of a sequence end, or whose run reaches one, runs on [`cells_scalar`].
///
/// Equal to the scalar loop: the cells written are the same, except that a
/// failing cell on the low edge (which the scalar loop leaves unwritten) and
/// the lanes past `to` may get `INVALID`; neither is read before it is
/// rewritten (the next row reads `lo - 1 ..= hi + 1` of this one after
/// overwriting its edges with `INVALID`).
/// (`UNC`: the traceback's uncompressed sequences, `side.uncompressed`)
struct VecCells<V, const UNC: bool>(std::marker::PhantomData<V>);

impl<S: VSub, V: GVec, const UNC: bool> Cells<S> for VecCells<V, UNC> {
    #[inline(always)]
    unsafe fn cells(side: &Side<S>, st: &mut RowSt, prev: *mut i32, cur: *mut i32, from: i32, to: i32,
                    xs: i32, origin: i32) {
        unsafe { cells_vec::<V, UNC, S>(side, st, prev, cur, from, to, xs, origin) }
    }
}

// (no target_feature: always inlined into a tier's greedy_rows_*, which has
// it, so the intrinsics inline there)
#[inline(always)]
#[allow(clippy::too_many_arguments)]
unsafe fn cells_vec<V: GVec, const UNC: bool, S: VSub>(side: &Side<S>, st: &mut RowSt, prev: *mut i32,
                                                       cur: *mut i32, from: i32, to: i32, xs: i32, origin: i32) {
    let nl = V::N as i32;
    let (len1, len2) = (side.len1(), side.len2());
    let qp = side.q.as_ptr();
    let rev = side.rev;
    // the subject positions a whole-word gather may start from (`kmax`),
    // as bounds on j: forward the gather starts at j, back at len2 - 4 - j
    let km = side.s.kmax() as i64;
    let (jhi, jlo) = if rev {
        (len2 - 3, (len2 as i64 - 4 - km).clamp(-1, i32::MAX as i64) as i32)
    } else {
        ((len2 - 3).min(km.min(i32::MAX as i64) as i32), -1)
    };
    // SAFETY: the tier's features (the caller's target feature)
    unsafe {
        let (lane, one, neg1, inv, xs1) = (V::iota(), V::splat(1), V::splat(-1), V::splat(INVALID), V::splat(xs - 1));
        // a lane is fast when its first four bases lie inside both sequences
        let (ilim, jlim, qend, send) = (V::splat(len1 - 3), V::splat(jhi), V::splat(len1 - 4), V::splat(len2 - 4));
        let jlov = V::splat(jlo);
        let (bytes1, fc, low, z) = (V::splat(0x0101_0101), V::splat(0xFCFC_FCFCu32 as i32), V::splat(0xFF), V::splat(0));
        let (lane0, lane01) = (lane.eq(z), V::splat(2).gt(lane));
        let mut k0 = from;
        while k0 <= to {
            let n = (to - k0 + 1).min(nl);
            let p = prev.add(k0 as usize);
            let mut a = V::load(p.add(1), n as usize);
            let mut b = V::load(p, n as usize);
            let mut c = V::load(p.sub(1), n as usize);
            // the sentinels, applied here and stored at the row's end (a
            // load overlapping a scalar store in flight would wait for it)
            if k0 == from {
                (b, c) = V::edge(b, c, inv, lane0, lane01);
            }
            if to - k0 < nl {
                let t = V::splat(to - k0);
                let at = lane.eq(t);
                b = V::sel(at, b, inv);
                a = V::sel(at.or(lane.add(one).eq(t)), a, inv);
            }
            let j0 = a.max(b).add(one).max(c);
            let i0 = j0.add(V::splat(k0 - origin).add(lane));
            let sum = i0.add(j0);
            let inr = V::splat(n).gt(lane);
            let pass = inr.and(j0.gt(neg1).and(sum.gt(xs1)));
            let fast = i0.gt(neg1).and(ilim.gt(i0).and(jlim.gt(j0).and(j0.gt(jlov))));
            let slow = fast.andnot(pass);
            if slow.bits() != 0 {
                sentinels(prev, from, to);
                cells_scalar(side, st, prev, cur, k0, k0 + n - 1, xs, origin);
                k0 += nl;
                continue;
            }
            let pm = pass.bits();
            // the low edge advances over the failing cells it meets
            if st.lo == k0 {
                st.lo += (!pm & ((1u32 << n) - 1)).trailing_ones() as i32;
            }
            if pm == 0 {
                inv.store(cur.add(k0 as usize), n as usize);
                k0 += nl;
                continue;
            }
            // the first four bases of each passing lane's run, in step order
            // (low byte first forward, high byte first back)
            let (qi, si) = if rev { (qend.sub(i0), send.sub(j0)) } else { (i0, j0) };
            let qg = V::gather4(qp, qi, pass);
            let sg = side.s.gather(si, pass);
            let mut eq = qg.eq8(sg);
            if UNC {
                // the traceback: a query ambiguity code (>= 4) never matches
                eq = eq.and(qg.and(fc).eq8(z));
            }
            // prefix AND of the equal bytes in step order, then count them
            let pf = if rev {
                let e = eq.and(eq.shr8().or(V::splat(0xFF00_0000u32 as i32)));
                e.and(e.shr16().or(V::splat(0xFFFF_0000u32 as i32)))
            } else {
                let e = eq.and(eq.shl8().or(low));
                e.and(e.shl16().or(V::splat(0xFFFF)))
            };
            let cnt = pf.and(bytes1);
            let cnt = cnt.add(cnt.shr16());
            let cnt = cnt.add(cnt.shr8());
            let mut m = cnt.and(low).and(pass);
            let long = m.eq(V::splat(4)).bits();
            if long != 0 {
                // runs past four bases: the scalar run; a run reaching a
                // sequence end moves the bounds, so the vector goes scalar
                let (ia, ja, mut ma) = (i0.arr(), j0.arr(), m.arr());
                let mut ends = false;
                let mut bits = long;
                while bits != 0 {
                    let l = bits.trailing_zeros() as usize;
                    bits &= bits - 1;
                    let r = 4 + side.run(ia[l] + 4, ja[l] + 4);
                    ma[l] = r;
                    ends |= ia[l] + r == len1 || ja[l] + r == len2;
                }
                if ends {
                    sentinels(prev, from, to);
                    cells_scalar(side, st, prev, cur, k0, k0 + n - 1, xs, origin);
                    k0 += nl;
                    continue;
                }
                m = V::load(ma.as_ptr(), V::N);
            }
            let j = j0.add(m);
            V::sel(pass, inv, j).store(cur.add(k0 as usize), n as usize);
            st.hi = k0 + 31 - pm.leading_zeros() as i32;
            // the seed: the first lane with the longest run, if it beats the
            // longest so far (failing lanes hold 0, never above it)
            if m.gt(V::splat(st.longest)).bits() != 0 {
                let (hm, l) = m.hmax();
                st.longest = hm;
                st.seed = Seed { start_q: i0.lane(l), start_s: j0.lane(l), match_length: hm };
            }
            // the furthest point i + j: the first lane holding the maximum
            let v = V::sel(pass, V::splat(i32::MIN), sum.add(m.add(m)));
            let (hv, l) = v.hmax();
            if hv > st.ext {
                st.ext = hv;
                st.ext_j = j.lane(l);
                st.ext_k = k0 + l as i32;
            }
            k0 += nl;
        }
        sentinels(prev, from, to);
    }
}

/// A tier's `greedy_rows` entry: the vector cells under its target
/// features (the intrinsics inline here).
macro_rules! tier_rows {
    ($name:ident, $feat:literal, $v:ty) => {
        #[target_feature(enable = $feat)]
        unsafe fn $name<S: VSub, R: RowStore>(side: &Side<S>, k: &Kernel, rows: &mut R, max_score: &mut Vec<i32>)
                                              -> Option<(SideOut, i32)> {
            if side.uncompressed {
                greedy_rows::<S, VecCells<$v, true>, R>(side, k, rows, max_score)
            } else {
                greedy_rows::<S, VecCells<$v, false>, R>(side, k, rows, max_score)
            }
        }
    };
}

#[cfg(target_arch = "x86_64")]
mod x86v {
    use super::GVec;
    use std::arch::x86_64::*;

    #[derive(Clone, Copy)]
    pub(super) struct Sse41(__m128i);
    #[derive(Clone, Copy)]
    pub(super) struct Avx2(__m256i);
    #[derive(Clone, Copy)]
    pub(super) struct Avx512(__m512i);

    impl GVec for Sse41 {
        const N: usize = 4;
        #[inline(always)] unsafe fn splat(x: i32) -> Self { unsafe { Sse41(_mm_set1_epi32(x)) } }
        #[inline(always)] unsafe fn iota() -> Self { unsafe { Sse41(_mm_setr_epi32(0, 1, 2, 3)) } }
        #[inline(always)] unsafe fn load(p: *const i32, _: usize) -> Self { unsafe { Sse41(_mm_loadu_si128(p as *const __m128i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32, _: usize) { unsafe { _mm_storeu_si128(p as *mut __m128i, self.0) } }
        #[inline(always)] unsafe fn store_all(self, p: *mut i32) { unsafe { _mm_storeu_si128(p as *mut __m128i, self.0) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Sse41(_mm_add_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Sse41(_mm_sub_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Sse41(_mm_max_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Sse41(_mm_cmpgt_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Sse41(_mm_cmpeq_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn and(self, o: Self) -> Self { unsafe { Sse41(_mm_and_si128(self.0, o.0)) } }
        #[inline(always)] unsafe fn or(self, o: Self) -> Self { unsafe { Sse41(_mm_or_si128(self.0, o.0)) } }
        #[inline(always)] unsafe fn andnot(self, o: Self) -> Self { unsafe { Sse41(_mm_andnot_si128(self.0, o.0)) } }
        #[inline(always)] unsafe fn sel(m: Self, a: Self, b: Self) -> Self { unsafe { Sse41(_mm_blendv_epi8(a.0, b.0, m.0)) } }
        #[inline(always)] unsafe fn bits(self) -> u32 { unsafe { _mm_movemask_ps(_mm_castsi128_ps(self.0)) as u32 } }
        #[inline(always)] unsafe fn gather4(base: *const u8, idx: Self, m: Self) -> Self { unsafe { super::gather4_scalar(base, idx, m) } }
        #[inline(always)] unsafe fn eq8(self, o: Self) -> Self { unsafe { Sse41(_mm_cmpeq_epi8(self.0, o.0)) } }
        #[inline(always)] unsafe fn shr8(self) -> Self { unsafe { Sse41(_mm_srli_epi32::<8>(self.0)) } }
        #[inline(always)] unsafe fn shr16(self) -> Self { unsafe { Sse41(_mm_srli_epi32::<16>(self.0)) } }
        #[inline(always)] unsafe fn shl8(self) -> Self { unsafe { Sse41(_mm_slli_epi32::<8>(self.0)) } }
        #[inline(always)] unsafe fn shl16(self) -> Self { unsafe { Sse41(_mm_slli_epi32::<16>(self.0)) } }
    }

    impl GVec for Avx2 {
        const N: usize = 8;
        #[inline(always)] unsafe fn splat(x: i32) -> Self { unsafe { Avx2(_mm256_set1_epi32(x)) } }
        #[inline(always)] unsafe fn iota() -> Self { unsafe { Avx2(_mm256_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7)) } }
        #[inline(always)] unsafe fn load(p: *const i32, _: usize) -> Self { unsafe { Avx2(_mm256_loadu_si256(p as *const __m256i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32, _: usize) { unsafe { _mm256_storeu_si256(p as *mut __m256i, self.0) } }
        #[inline(always)] unsafe fn store_all(self, p: *mut i32) { unsafe { _mm256_storeu_si256(p as *mut __m256i, self.0) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx2(_mm256_add_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx2(_mm256_sub_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx2(_mm256_max_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Avx2(_mm256_cmpgt_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Avx2(_mm256_cmpeq_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn and(self, o: Self) -> Self { unsafe { Avx2(_mm256_and_si256(self.0, o.0)) } }
        #[inline(always)] unsafe fn or(self, o: Self) -> Self { unsafe { Avx2(_mm256_or_si256(self.0, o.0)) } }
        #[inline(always)] unsafe fn andnot(self, o: Self) -> Self { unsafe { Avx2(_mm256_andnot_si256(self.0, o.0)) } }
        #[inline(always)] unsafe fn sel(m: Self, a: Self, b: Self) -> Self { unsafe { Avx2(_mm256_blendv_epi8(a.0, b.0, m.0)) } }
        #[inline(always)] unsafe fn bits(self) -> u32 { unsafe { _mm256_movemask_ps(_mm256_castsi256_ps(self.0)) as u32 } }
        #[inline(always)]
        unsafe fn gather4(base: *const u8, idx: Self, m: Self) -> Self {
            unsafe { Avx2(_mm256_mask_i32gather_epi32::<1>(_mm256_setzero_si256(), base as *const i32, idx.0, m.0)) }
        }
        #[inline(always)]
        unsafe fn gather_packed(p: *const u8, off: i32, idx: Self, m: Self) -> Self {
            unsafe {
                let (b3, ff) = (_mm256_set1_epi32(3), _mm256_set1_epi32(0xFF));
                let g = _mm256_add_epi32(idx.0, _mm256_set1_epi32(off));
                let x = _mm256_mask_i32gather_epi32::<1>(_mm256_setzero_si256(), p as *const i32,
                                                         _mm256_srli_epi32::<2>(g), m.0);
                // the base's byte and the next, big-endian, shifted to its base
                let w = _mm256_or_si256(_mm256_slli_epi32::<8>(_mm256_and_si256(x, ff)),
                                        _mm256_and_si256(_mm256_srli_epi32::<8>(x), ff));
                let sh = _mm256_slli_epi32::<1>(_mm256_and_si256(g, b3));
                let b = _mm256_and_si256(_mm256_srli_epi32::<8>(_mm256_sllv_epi32(w, sh)), ff);
                let r = _mm256_or_si256(
                    _mm256_or_si256(_mm256_and_si256(_mm256_srli_epi32::<6>(b), b3),
                                    _mm256_slli_epi32::<8>(_mm256_and_si256(_mm256_srli_epi32::<4>(b), b3))),
                    _mm256_or_si256(_mm256_slli_epi32::<16>(_mm256_and_si256(_mm256_srli_epi32::<2>(b), b3)),
                                    _mm256_slli_epi32::<24>(_mm256_and_si256(b, b3))));
                Avx2(_mm256_and_si256(r, m.0))
            }
        }
        #[inline(always)] unsafe fn eq8(self, o: Self) -> Self { unsafe { Avx2(_mm256_cmpeq_epi8(self.0, o.0)) } }
        #[inline(always)] unsafe fn shr8(self) -> Self { unsafe { Avx2(_mm256_srli_epi32::<8>(self.0)) } }
        #[inline(always)] unsafe fn shr16(self) -> Self { unsafe { Avx2(_mm256_srli_epi32::<16>(self.0)) } }
        #[inline(always)] unsafe fn shl8(self) -> Self { unsafe { Avx2(_mm256_slli_epi32::<8>(self.0)) } }
        #[inline(always)] unsafe fn shl16(self) -> Self { unsafe { Avx2(_mm256_slli_epi32::<16>(self.0)) } }
        #[inline(always)]
        unsafe fn hmax(self) -> (i32, u32) {
            unsafe {
                let v = self.0;
                let m = _mm256_max_epi32(v, _mm256_permute2x128_si256::<1>(v, v));
                let m = _mm256_max_epi32(m, _mm256_shuffle_epi32::<0b01_00_11_10>(m));
                let m = _mm256_max_epi32(m, _mm256_shuffle_epi32::<0b10_11_00_01>(m));
                let at = _mm256_movemask_ps(_mm256_castsi256_ps(_mm256_cmpeq_epi32(v, m))) as u32;
                (_mm256_cvtsi256_si32(m), at.trailing_zeros())
            }
        }
        #[inline(always)]
        unsafe fn lane(self, l: u32) -> i32 {
            unsafe { _mm256_cvtsi256_si32(_mm256_permutevar8x32_epi32(self.0, _mm256_set1_epi32(l as i32))) }
        }
        #[inline(always)]
        unsafe fn edge(b: Self, c: Self, inv: Self, _: Self, _: Self) -> (Self, Self) {
            unsafe {
                (Avx2(_mm256_blend_epi32::<0b0000_0001>(b.0, inv.0)), Avx2(_mm256_blend_epi32::<0b0000_0011>(c.0, inv.0)))
            }
        }
    }

    impl Avx512 {
        #[inline(always)]
        unsafe fn k(self) -> __mmask16 {
            unsafe { _mm512_test_epi32_mask(self.0, self.0) }
        }
        #[inline(always)]
        unsafe fn from_k(k: __mmask16) -> Self {
            unsafe { Avx512(_mm512_maskz_mov_epi32(k, _mm512_set1_epi32(-1))) }
        }
        #[inline(always)]
        fn first(n: usize) -> __mmask16 {
            ((1u32 << n) - 1) as __mmask16
        }
    }

    impl GVec for Avx512 {
        const N: usize = 16;
        #[inline(always)] unsafe fn splat(x: i32) -> Self { unsafe { Avx512(_mm512_set1_epi32(x)) } }
        #[inline(always)]
        unsafe fn iota() -> Self {
            unsafe { Avx512(_mm512_setr_epi32(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15)) }
        }
        // masked to the lanes asked for: no read or write past the rows'
        // eight-diagonal slack
        #[inline(always)]
        unsafe fn load(p: *const i32, n: usize) -> Self { unsafe { Avx512(_mm512_maskz_loadu_epi32(Self::first(n), p)) } }
        #[inline(always)]
        unsafe fn store(self, p: *mut i32, n: usize) { unsafe { _mm512_mask_storeu_epi32(p, Self::first(n), self.0) } }
        #[inline(always)] unsafe fn store_all(self, p: *mut i32) { unsafe { _mm512_storeu_si512(p as *mut __m512i, self.0) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx512(_mm512_add_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx512(_mm512_sub_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx512(_mm512_max_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Self::from_k(_mm512_cmpgt_epi32_mask(self.0, o.0)) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Self::from_k(_mm512_cmpeq_epi32_mask(self.0, o.0)) } }
        #[inline(always)] unsafe fn and(self, o: Self) -> Self { unsafe { Avx512(_mm512_and_si512(self.0, o.0)) } }
        #[inline(always)] unsafe fn or(self, o: Self) -> Self { unsafe { Avx512(_mm512_or_si512(self.0, o.0)) } }
        #[inline(always)] unsafe fn andnot(self, o: Self) -> Self { unsafe { Avx512(_mm512_andnot_si512(self.0, o.0)) } }
        #[inline(always)] unsafe fn sel(m: Self, a: Self, b: Self) -> Self { unsafe { Avx512(_mm512_mask_blend_epi32(m.k(), a.0, b.0)) } }
        #[inline(always)] unsafe fn bits(self) -> u32 { unsafe { self.k() as u32 } }
        #[inline(always)]
        unsafe fn gather4(base: *const u8, idx: Self, m: Self) -> Self {
            unsafe { Avx512(_mm512_mask_i32gather_epi32::<1>(_mm512_setzero_si512(), m.k(), idx.0, base as *const i32)) }
        }
        #[inline(always)]
        unsafe fn gather_packed(p: *const u8, off: i32, idx: Self, m: Self) -> Self {
            unsafe {
                let (b3, ff) = (_mm512_set1_epi32(3), _mm512_set1_epi32(0xFF));
                let g = _mm512_add_epi32(idx.0, _mm512_set1_epi32(off));
                let x = _mm512_mask_i32gather_epi32::<1>(_mm512_setzero_si512(), m.k(), _mm512_srli_epi32::<2>(g),
                                                         p as *const i32);
                let w = _mm512_or_si512(_mm512_slli_epi32::<8>(_mm512_and_si512(x, ff)),
                                        _mm512_and_si512(_mm512_srli_epi32::<8>(x), ff));
                let sh = _mm512_slli_epi32::<1>(_mm512_and_si512(g, b3));
                let b = _mm512_and_si512(_mm512_srli_epi32::<8>(_mm512_sllv_epi32(w, sh)), ff);
                let r = _mm512_or_si512(
                    _mm512_or_si512(_mm512_and_si512(_mm512_srli_epi32::<6>(b), b3),
                                    _mm512_slli_epi32::<8>(_mm512_and_si512(_mm512_srli_epi32::<4>(b), b3))),
                    _mm512_or_si512(_mm512_slli_epi32::<16>(_mm512_and_si512(_mm512_srli_epi32::<2>(b), b3)),
                                    _mm512_slli_epi32::<24>(_mm512_and_si512(b, b3))));
                Avx512(_mm512_maskz_mov_epi32(m.k(), r))
            }
        }
        #[inline(always)]
        unsafe fn eq8(self, o: Self) -> Self { unsafe { Avx512(_mm512_movm_epi8(_mm512_cmpeq_epi8_mask(self.0, o.0))) } }
        #[inline(always)] unsafe fn shr8(self) -> Self { unsafe { Avx512(_mm512_srli_epi32::<8>(self.0)) } }
        #[inline(always)] unsafe fn shr16(self) -> Self { unsafe { Avx512(_mm512_srli_epi32::<16>(self.0)) } }
        #[inline(always)] unsafe fn shl8(self) -> Self { unsafe { Avx512(_mm512_slli_epi32::<8>(self.0)) } }
        #[inline(always)] unsafe fn shl16(self) -> Self { unsafe { Avx512(_mm512_slli_epi32::<16>(self.0)) } }
    }
}

#[cfg(target_arch = "aarch64")]
mod neonv {
    use super::GVec;
    use std::arch::aarch64::*;

    #[derive(Clone, Copy)]
    pub(super) struct Neon(int32x4_t);

    #[inline(always)]
    unsafe fn u(v: int32x4_t) -> uint32x4_t {
        unsafe { vreinterpretq_u32_s32(v) }
    }
    #[inline(always)]
    unsafe fn s(v: uint32x4_t) -> int32x4_t {
        unsafe { vreinterpretq_s32_u32(v) }
    }

    impl GVec for Neon {
        const N: usize = 4;
        #[inline(always)] unsafe fn splat(x: i32) -> Self { unsafe { Neon(vdupq_n_s32(x)) } }
        #[inline(always)] unsafe fn iota() -> Self { unsafe { Neon(vld1q_s32([0i32, 1, 2, 3].as_ptr())) } }
        #[inline(always)] unsafe fn load(p: *const i32, _: usize) -> Self { unsafe { Neon(vld1q_s32(p)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32, _: usize) { unsafe { vst1q_s32(p, self.0) } }
        #[inline(always)] unsafe fn store_all(self, p: *mut i32) { unsafe { vst1q_s32(p, self.0) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Neon(vaddq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Neon(vsubq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Neon(vmaxq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Neon(s(vcgtq_s32(self.0, o.0))) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Neon(s(vceqq_s32(self.0, o.0))) } }
        #[inline(always)] unsafe fn and(self, o: Self) -> Self { unsafe { Neon(vandq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn or(self, o: Self) -> Self { unsafe { Neon(vorrq_s32(self.0, o.0)) } }
        // vbic(a, b) = a & !b
        #[inline(always)] unsafe fn andnot(self, o: Self) -> Self { unsafe { Neon(vbicq_s32(o.0, self.0)) } }
        #[inline(always)] unsafe fn sel(m: Self, a: Self, b: Self) -> Self { unsafe { Neon(vbslq_s32(u(m.0), b.0, a.0)) } }
        #[inline(always)]
        unsafe fn bits(self) -> u32 {
            unsafe {
                let top = vshrq_n_u32::<31>(u(self.0));
                vaddvq_u32(vshlq_u32(top, vld1q_s32([0i32, 1, 2, 3].as_ptr())))
            }
        }
        #[inline(always)] unsafe fn gather4(base: *const u8, idx: Self, m: Self) -> Self { unsafe { super::gather4_scalar(base, idx, m) } }
        #[inline(always)]
        unsafe fn eq8(self, o: Self) -> Self {
            unsafe { Neon(vreinterpretq_s32_u8(vceqq_u8(vreinterpretq_u8_s32(self.0), vreinterpretq_u8_s32(o.0)))) }
        }
        #[inline(always)] unsafe fn shr8(self) -> Self { unsafe { Neon(s(vshrq_n_u32::<8>(u(self.0)))) } }
        #[inline(always)] unsafe fn shr16(self) -> Self { unsafe { Neon(s(vshrq_n_u32::<16>(u(self.0)))) } }
        #[inline(always)] unsafe fn shl8(self) -> Self { unsafe { Neon(s(vshlq_n_u32::<8>(u(self.0)))) } }
        #[inline(always)] unsafe fn shl16(self) -> Self { unsafe { Neon(s(vshlq_n_u32::<16>(u(self.0)))) } }
    }
}

#[cfg(target_arch = "x86_64")]
tier_rows!(greedy_rows_sse41, "sse4.1", x86v::Sse41);
#[cfg(target_arch = "x86_64")]
tier_rows!(greedy_rows_avx2, "avx2", x86v::Avx2);
#[cfg(target_arch = "x86_64")]
tier_rows!(greedy_rows_avx512, "avx512f,avx512bw", x86v::Avx512);
#[cfg(target_arch = "aarch64")]
tier_rows!(greedy_rows_neon, "neon", neonv::Neon);

/// `BLAST_GreedyAlign`'s distance loop (non-affine), the cells of each row
/// computed by `C` on rows from `R`, read and written unchecked: every
/// diagonal touched lies in `tlo - 2 ..= thi + 2 + LANES` of its row (the
/// stores guarantee it). Returns the side's result and the best point's
/// diagonal (for the traceback), `None` when not converged within
/// `max_dist`. `max_score` is scratch.
#[inline(always)]
fn greedy_rows<S: SSrc, C: Cells<S>, R: RowStore>(side: &Side<S>, k: &Kernel, rows: &mut R, max_score: &mut Vec<i32>)
                                                  -> Option<(SideOut, i32)> {
    let Kernel { xdrop, match_cost, mismatch_cost, max_dist } = *k;
    let origin = max_dist + 2;
    let (len1, len2) = (side.len1(), side.len2());
    let xdrop_offset = (xdrop + match_cost / 2) / (match_cost + mismatch_cost) + 1;
    let index = side.run(0, 0);
    let mut out = SideOut { value: 0, len1: index, len2: index, seed: Seed { start_q: 0, start_s: 0, match_length: index },
                            edit: Vec::new(), cells: 0, last_d: 0 };
    // SAFETY (all row accesses): inside the rows RowStore hands out
    unsafe { *rows.first(origin).add(origin as usize) = index };
    if index == len1 || index == len2 {
        return Some((out, origin));
    }
    // max_score[-xdrop_offset ..= max_dist]: the band below 0 reads as 0
    let xo = xdrop_offset as usize;
    // (entries from xo on are written before they are read)
    if max_score.len() < xo + max_dist as usize + 1 {
        max_score.resize(xo + max_dist as usize + 1, 0);
    }
    max_score[..xo].fill(0);
    let ms = |d: i32| (d + xdrop_offset) as usize;
    max_score[ms(0)] = index * match_cost;
    let mut st = RowSt { lo: origin - 1, hi: origin + 1, end1: false, end2: false, ext: 0, ext_j: 0, ext_k: 0,
                         longest: index, seed: out.seed };
    let (mut best_dist, mut best_diag) = (0, 0);
    let half = match_cost / 2;
    for d in 1..=max_dist {
        let (tlo, thi) = (st.lo, st.hi);
        let (prev, cur) = rows.rows(d, tlo, thi);
        let xs = ceil_div(max_score[ms(d - xdrop_offset)] + (match_cost + mismatch_cost) * d - xdrop, half);
        (st.ext, st.ext_j, st.ext_k) = (0, 0, 0);
        out.cells += (thi - tlo + 1) as u64;
        unsafe { C::cells(side, &mut st, prev, cur, tlo, thi, xs, origin) };
        let cur_score = st.ext * half - d * (match_cost + mismatch_cost);
        if cur_score >= max_score[ms(d - 1)] {
            max_score[ms(d)] = cur_score;
            best_dist = d;
            best_diag = st.ext_k;
            out.len2 = st.ext_j;
            out.len1 = st.ext_j + st.ext_k - origin;
        } else {
            max_score[ms(d)] = max_score[ms(d - 1)];
        }
        if st.lo > st.hi {
            out.last_d = d;
            out.value = best_dist;
            out.seed = st.seed;
            return Some((out, best_diag));
        }
        if !st.end2 {
            st.lo -= 1;
        }
        if !st.end1 {
            st.hi += 1;
        }
    }
    None
}

/// The literal loop over any [`Rows`] (the reference the kernels are
/// tested against).
#[cfg(test)]
#[allow(clippy::too_many_arguments)]
fn greedy_align_rows<S: SSrc>(side: &Side<S>, xdrop: i32, match_cost: i32, mismatch_cost: i32, max_dist: i32,
                     rows: &mut impl Rows<i32>, tb: bool, origin: i32) -> Option<SideOut> {
    let (len1, len2) = (side.len1(), side.len2());
    let xdrop_offset = (xdrop + match_cost / 2) / (match_cost + mismatch_cost) + 1;
    let index = side.run(0, 0);
    let mut out = SideOut { value: 0, len1: index, len2: index, seed: Seed { start_q: 0, start_s: 0, match_length: index },
                            edit: Vec::new(), cells: 0, last_d: 0 };
    let mut longest = index;
    if index == len1 || index == len2 {
        if tb {
            edit_add(&mut out.edit, OP_SUB, index);
        }
        return Some(out);
    }
    // max_score[-xdrop_offset ..= max_dist]
    let xo = xdrop_offset as usize;
    let mut max_score = vec![0i32; xo + max_dist as usize + 1];
    let ms = |d: i32| (d + xdrop_offset) as usize;
    rows.start(0, origin, origin);
    rows.set(0, origin, index);
    max_score[ms(0)] = index * match_cost;
    let (mut lo, mut hi) = (origin - 1, origin + 1);
    let (mut end1, mut end2) = (false, false);
    let (mut best_dist, mut best_diag) = (0, 0);
    let mut converged = false;
    for d in 1..=max_dist {
        for k in [lo - 1, lo, hi, hi + 1] {
            rows.set(d - 1, k, INVALID);
        }
        let mut xs = max_score[ms(d - xdrop_offset)] + (match_cost + mismatch_cost) * d - xdrop;
        xs = ceil_div(xs, match_cost / 2);
        let (mut ext, mut ext_j, mut ext_k) = (0, 0, 0);
        let (tlo, thi) = (lo, hi);
        rows.start(d, tlo, thi);
        for k in tlo..=thi {
            let (a, b, c) = (rows.get(d - 1, k + 1), rows.get(d - 1, k), rows.get(d - 1, k - 1));
            let mut j = a.max(b) + 1;
            j = j.max(c);
            let mut i = j + k - origin;
            if j < 0 || i + j < xs {
                if k == lo {
                    lo += 1;
                } else {
                    rows.set(d, k, INVALID);
                }
                continue;
            }
            hi = k;
            let m = side.run(i, j);
            if m > longest {
                out.seed = Seed { start_q: i, start_s: j, match_length: m };
                longest = m;
            }
            i += m;
            j += m;
            rows.set(d, k, j);
            if i + j > ext {
                ext = i + j;
                ext_j = j;
                ext_k = k;
            }
            if j == len2 {
                lo = k + 1;
                end2 = true;
            }
            if i == len1 {
                hi = k - 1;
                end1 = true;
            }
        }
        let cur_score = ext * (match_cost / 2) - d * (match_cost + mismatch_cost);
        if cur_score >= max_score[ms(d - 1)] {
            max_score[ms(d)] = cur_score;
            best_dist = d;
            best_diag = ext_k;
            out.len2 = ext_j;
            out.len1 = ext_j + ext_k - origin;
        } else {
            max_score[ms(d)] = max_score[ms(d - 1)];
        }
        if lo > hi {
            converged = true;
            break;
        }
        if !end2 {
            lo -= 1;
        }
        if !end1 {
            hi += 1;
        }
    }
    if !converged {
        return None;
    }
    out.value = best_dist;
    if tb {
        // the traceback, from the best point back to distance 0
        let (mut d, mut diag, mut s2) = (best_dist, best_diag, out.len2);
        while d > 0 {
            // s_GetNextNonAffineTback
            let (a, b, c) = (rows.get(d - 1, diag - 1), rows.get(d - 1, diag), rows.get(d - 1, diag + 1));
            let (new_diag, new_s2) = if a > b.max(c) {
                (diag - 1, a)
            } else if b > c {
                (diag, b)
            } else {
                (diag + 1, c)
            };
            if new_diag == diag {
                if s2 - new_s2 > 0 {
                    edit_add(&mut out.edit, OP_SUB, s2 - new_s2);
                }
            } else if new_diag < diag {
                if s2 - new_s2 > 0 {
                    edit_add(&mut out.edit, OP_SUB, s2 - new_s2);
                }
                edit_add(&mut out.edit, OP_INS, 1);
            } else {
                if s2 - new_s2 - 1 > 0 {
                    edit_add(&mut out.edit, OP_SUB, s2 - new_s2 - 1);
                }
                edit_add(&mut out.edit, OP_DEL, 1);
            }
            d -= 1;
            diag = new_diag;
            s2 = new_s2;
        }
        edit_add(&mut out.edit, OP_SUB, rows.get(0, origin));
    }
    Some(out)
}

use crate::extend::gapped::Sb;
use crate::seq::cmath::gcd;

/// `BLAST_Gdb3`
fn gdb3(a: &mut i32, b: &mut i32, c: &mut i32) -> i32 {
    let g = if *b == 0 { gcd(*a, *c) } else { gcd(*a, gcd(*b, *c)) };
    if g > 1 {
        *a /= g;
        *b /= g;
        *c /= g;
    }
    g
}

use crate::extend::edit::{OP_DEL, OP_INS, OP_SUB};

#[derive(Clone, Copy)]
struct Off3 {
    insert: i32,
    matched: i32,
    delete: i32,
}

/// `BLAST_AffineGreedyAlign` (delegates to [`greedy_align`] for 0/0 gaps),
/// with its traceback when `tb`. `mismatch` is positive.
#[allow(clippy::too_many_arguments)]
fn affine_greedy_align<S: SSrc>(side: &Side<S>, mut xdrop: i32, mut match_score: i32, mut mismatch: i32, mut gap_open: i32,
                       mut gap_extend: i32, max_dist: i32, tb: bool) -> Option<SideOut> {
    if match_score % 2 == 1 {
        match_score *= 2;
        mismatch *= 2;
        xdrop *= 2;
        gap_open *= 2;
        gap_extend *= 2;
    }
    if gap_open == 0 && gap_extend == 0 {
        return greedy_align(side, xdrop, match_score, mismatch, max_dist, tb);
    }
    let half = match_score / 2;
    let mut op = match_score + mismatch;
    let mut go = gap_open;
    let mut ge = gap_extend + half;
    let g = gdb3(&mut op, &mut go, &mut ge);
    let max_penalty = op.max(go + ge);
    let blank = Off3 { insert: INVALID, matched: INVALID, delete: INVALID };
    let a = AffineCosts { half, op, go, ge, g, max_penalty, xdrop, match_score };
    if tb {
        let mut rows = AllRows::new(blank);
        affine_rows(side, &a, max_dist, &mut rows, true)
    } else {
        let mut rows = Cyclic::new((max_penalty + 1) as usize, (2 * max_dist + 6) as usize, blank);
        affine_rows(side, &a, max_dist, &mut rows, false)
    }
}

/// The affine costs after the odd-reward doubling and `BLAST_Gdb3`.
struct AffineCosts {
    half: i32,
    op: i32,
    go: i32,
    ge: i32,
    g: i32,
    max_penalty: i32,
    xdrop: i32,
    match_score: i32,
}

fn affine_rows<S: SSrc>(side: &Side<S>, c: &AffineCosts, max_dist: i32, rows: &mut impl Rows<Off3>, tb: bool) -> Option<SideOut> {
    let (len1, len2) = (side.len1(), side.len2());
    let AffineCosts { half, op, go, ge, g, max_penalty, xdrop, match_score } = *c;
    let goe = go + ge;
    let scaled_max = max_dist * ge;
    let origin = max_dist + 2;
    let xdrop_offset = (xdrop + half) / g + 1;
    let index = side.run(0, 0);
    let mut out = SideOut { value: 0, len1: index, len2: index, seed: Seed { start_q: 0, start_s: 0, match_length: index },
                            edit: Vec::new(), cells: 0, last_d: 0 };
    let mut longest = index;
    if index == len1 || index == len2 {
        out.value = index * match_score;
        if tb {
            edit_add(&mut out.edit, OP_SUB, index);
        }
        return Some(out);
    }
    let xo = xdrop_offset as usize;
    let mut max_score = vec![0i32; xo + scaled_max as usize + 1];
    let ms = |d: i32| (d + xdrop_offset) as usize;
    // diag bounds for d in -max_penalty ..= scaled_max
    let mp = max_penalty as usize;
    let mut dlo = vec![INVALID_DIAG; mp + scaled_max as usize + 2];
    let mut dhi = vec![-INVALID_DIAG; mp + scaled_max as usize + 2];
    let db = |d: i32| (d + max_penalty) as usize;
    rows.start(0, origin, origin);
    rows.set(0, origin, Off3 { matched: index, insert: INVALID, delete: INVALID });
    max_score[ms(0)] = index * match_score;
    dlo[db(0)] = origin;
    dhi[db(0)] = origin;
    let (mut clo, mut chi) = (origin - 1, origin + 1);
    let (mut end1_diag, mut end2_diag) = (0, 0);
    let mut nonempty = 1;
    let (mut best_dist, mut best_diag) = (0, 0);
    let mut converged = false;
    let mut d = 1;
    while d <= scaled_max {
        let mut xs = max_score[ms(d - xdrop_offset)] + g * d - xdrop;
        xs = ceil_div(xs, half);
        if xs < 0 {
            xs = 0;
        }
        let (mut ext, mut ext_j, mut ext_k) = (0, 0, 0);
        let (tlo, thi) = (clo, chi);
        out.cells += (thi - tlo + 1).max(0) as u64;
        rows.start(d, tlo, thi);
        for k in tlo..=thi {
            let inb = |k: i32, e: i32| k <= dhi[db(e)] && k >= dlo[db(e)];
            // deletion: gap in seq1 from k+1
            let mut j = INVALID;
            if inb(k + 1, d - goe) {
                j = rows.get(d - goe, k + 1).matched;
            }
            if inb(k + 1, d - ge) && j < rows.get(d - ge, k + 1).delete {
                j = rows.get(d - ge, k + 1).delete;
            }
            let del = if j == INVALID { INVALID } else { j + 1 };
            // insertion: gap in seq2 from k-1
            let mut j = INVALID;
            if inb(k - 1, d - goe) {
                j = rows.get(d - goe, k - 1).matched;
            }
            if inb(k - 1, d - ge) && j < rows.get(d - ge, k - 1).insert {
                j = rows.get(d - ge, k - 1).insert;
            }
            let ins = j;
            let mut j = ins.max(del);
            if inb(k, d - op) {
                j = j.max(rows.get(d - op, k).matched + 1);
            }
            rows.set(d, k, Off3 { insert: ins, matched: INVALID, delete: del });
            let mut i = j + k - origin;
            if j < 0 || i + j < xs {
                if k == clo {
                    clo += 1;
                }
                // (the match offset stays invalid either way; BLAST leaves
                // it unwritten on the low edge, outside the stored bounds)
                continue;
            }
            chi = k;
            let m = side.run(i, j);
            if m > longest {
                out.seed = Seed { start_q: i, start_s: j, match_length: m };
                longest = m;
            }
            i += m;
            j += m;
            rows.set(d, k, Off3 { insert: ins, matched: j, delete: del });
            if i + j > ext {
                ext = i + j;
                ext_j = j;
                ext_k = k;
            }
            if i == len1 {
                chi = k;
                end1_diag = k - 1;
            }
            if j == len2 {
                clo = k;
                end2_diag = k + 1;
            }
        }
        let cur_score = ext * half - d * g;
        if cur_score > max_score[ms(d - 1)] {
            max_score[ms(d)] = cur_score;
            best_dist = d;
            best_diag = ext_k;
            out.len2 = ext_j;
            out.len1 = ext_j + ext_k - origin;
        } else {
            max_score[ms(d)] = max_score[ms(d - 1)];
        }
        if clo <= chi {
            nonempty += 1;
            dlo[db(d)] = clo;
            dhi[db(d)] = chi;
        } else {
            dlo[db(d)] = INVALID_DIAG;
            dhi[db(d)] = -INVALID_DIAG;
        }
        if dlo[db(d - max_penalty)] <= dhi[db(d - max_penalty)] {
            nonempty -= 1;
        }
        if nonempty == 0 {
            converged = true;
            break;
        }
        d += 1;
        if d > scaled_max {
            break;
        }
        clo = dlo[db(d - goe)].min(dlo[db(d - ge)]) - 1;
        clo = clo.min(dlo[db(d - op)]);
        if end2_diag > 0 {
            clo = clo.max(end2_diag);
        }
        chi = dhi[db(d - goe)].max(dhi[db(d - ge)]) + 1;
        chi = chi.max(dhi[db(d - op)]);
        if end1_diag > 0 {
            chi = chi.min(end1_diag);
        }
    }
    if !converged {
        return None;
    }
    out.value = max_score[ms(best_dist)];
    if tb {
        let inb = |k: i32, e: i32| e >= -max_penalty && k <= dhi[db(e)] && k >= dlo[db(e)];
        let (mut d, mut diag, mut s2) = (best_dist, best_diag, out.len2);
        let mut state = OP_SUB;
        while d > 0 {
            if state == OP_SUB {
                // s_GetNextAffineTbackFromMatch
                let cur = rows.get(d, diag);
                let mut next = None;
                if inb(diag, d - op) {
                    let n = rows.get(d - op, diag).matched;
                    if n >= cur.insert.max(cur.delete) {
                        d -= op;
                        next = Some((OP_SUB, n));
                    }
                }
                let (st, n) = next.unwrap_or(if cur.insert > cur.delete {
                    (OP_INS, cur.insert)
                } else {
                    (OP_DEL, cur.delete)
                });
                edit_add(&mut out.edit, OP_SUB, s2 - n);
                s2 = n;
                state = st;
            } else {
                // s_GetNextAffineTbackFromIndel
                edit_add(&mut out.edit, state, 1);
                let new_diag = if state == OP_INS { diag - 1 } else { diag + 1 };
                let last_d = d - ge;
                let n = if inb(new_diag, last_d) {
                    let r = rows.get(last_d, new_diag);
                    if state == OP_INS { r.insert } else { r.delete }
                } else {
                    INVALID
                };
                let last_d = d - goe;
                let was = state;
                if inb(new_diag, last_d) && n < rows.get(last_d, new_diag).matched {
                    d -= goe;
                    state = OP_SUB;
                } else {
                    d -= ge;
                }
                if was == OP_INS {
                    diag -= 1;
                } else {
                    diag += 1;
                    s2 -= 1;
                }
            }
        }
        edit_add(&mut out.edit, OP_SUB, rows.get(0, origin).matched);
    }
    Some(out)
}

/// The scoring a greedy extension uses (`BlastScoringParameters`):
/// `penalty` negative, as BLAST stores it.
#[derive(Clone, Copy, Debug)]
pub struct GreedyScoring {
    pub reward: i32,
    pub penalty: i32,
    pub gap_open: i32,
    pub gap_extend: i32,
}

/// The prelim greedy extension's result (`s_BlastGreedyGapAlignStructFill`):
/// score, box (half-open) and the seed estimate (the new gapped start).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct GreedyHit {
    pub score: i32,
    pub q_start: i32,
    pub q_stop: i32,
    pub s_start: i32,
    pub s_stop: i32,
    pub q_seed: i32,
    pub s_seed: i32,
    /// diagonal cells both sides visited (the extension's subject reads)
    pub cells: u64,
}

/// One side with BLAST's retry: on non-convergence, double `max_dist` and
/// run again (§2.1; the result does not depend on it).
fn side_retry<S: SSrc>(side: &Side<S>, x: i32, sc: &GreedyScoring, max_dist: &mut i32, tb: bool) -> SideOut {
    use crate::kstats::{bump, hist, C, H};
    loop {
        if let Some(o) = affine_greedy_align(side, x, sc.reward, -sc.penalty, sc.gap_open, sc.gap_extend, *max_dist, tb) {
            if crate::kstats::ON {
                let packed = side.s.bytes().is_none();
                if tb {
                    bump(C::GreedyTb, 1);
                    bump(C::GreedyTbCells, o.cells);
                    hist(H::GreedyDistTb, o.last_d as u64);
                } else {
                    bump(if packed { C::GreedyPrelimPacked } else { C::GreedyPrelimBytes }, 1);
                    bump(C::GreedyPrelimCells, o.cells);
                    bump(C::GreedyPrelimCellsPacked, if packed { o.cells } else { 0 });
                    hist(H::GreedyDistPrelim, o.last_d as u64);
                }
                bump(C::GreedyRows, o.last_d as u64);
                hist(H::GreedyBand, o.cells / (o.last_d.max(1) as u64));
            }
            return o;
        }
        bump(C::GreedyRetry, 1);
        *max_dist *= 2;
    }
}

/// `BLAST_GreedyGappedAlignment` (prelim: compressed subject, no traceback)
/// from (q_off, s_off): `query` is the context, `subject` the chunk's bases;
/// `x` the raw gapped X-drop (not min'd with the ungapped score).
pub fn greedy_gapped_alignment(query: &[u8], subject: Sb, sc: &GreedyScoring, x: i32, q_off: i32, s_off: i32)
                               -> GreedyHit {
    let at = s_off as usize;
    match subject {
        Sb::Bytes(b) => prelim_sides(query, &b[..at], &b[at..], sc, x, q_off, s_off),
        Sb::Packed(p, len) => prelim_sides(query, PackedSide { p, off: 0, len: at },
                                           PackedSide { p, off: at, len: len - at }, sc, x, q_off, s_off),
    }
}

/// [`greedy_gapped_alignment`] on the subject's two sides `..s_off` and
/// `s_off..`.
fn prelim_sides<S: SSrc>(query: &[u8], sl: S, sr: S, sc: &GreedyScoring, x: i32, q_off: i32, s_off: i32)
                         -> GreedyHit {
    let mut max_dist = MAX_DIST0;
    let right = Side { q: &query[q_off as usize..], s: sr, rev: false, uncompressed: false };
    let r = side_retry(&right, x, sc, &mut max_dist, false);
    let left = Side { q: &query[..q_off as usize], s: sl, rev: true, uncompressed: false };
    let l = side_retry(&left, x, sc, &mut max_dist, false);
    let mut score = r.value + l.value;
    let (q_ext_r, s_ext_r, q_ext_l, s_ext_l) = (r.len1, r.len2, l.len1, l.len2);
    if sc.gap_open == 0 && sc.gap_extend == 0 {
        score = (q_ext_r + s_ext_r + q_ext_l + s_ext_l) * sc.reward / 2 - score * (sc.reward - sc.penalty);
    } else if sc.reward % 2 == 1 {
        score /= 2;
    }
    // the seed estimate
    let (q_box_l, s_box_l, q_box_r, s_box_r) = (q_off - q_ext_l, s_off - s_ext_l, q_off + q_ext_r, s_off + s_ext_r);
    let (mut qsl, mut ssl) = (q_off - l.seed.start_q, s_off - l.seed.start_s);
    let (mut qsr, mut ssr) = (q_off + r.seed.start_q, s_off + r.seed.start_s);
    let (mut vl, mut vr) = (0, 0);
    if qsr < q_box_r && ssr < s_box_r {
        vr = (q_box_r - qsr).min(s_box_r - ssr).min(r.seed.match_length) / 2;
    } else {
        qsr = q_off;
        ssr = s_off;
    }
    if qsl > q_box_l && ssl > s_box_l {
        vl = (qsl - q_box_l).min(ssl - s_box_l).min(l.seed.match_length) / 2;
    } else {
        qsl = q_off;
        ssl = s_off;
    }
    let (q_seed, s_seed) = if vr > vl { (qsr + vr, ssr + vr) } else { (qsl - vl, ssl - vl) };
    GreedyHit { score, q_start: q_box_l, q_stop: q_box_r, s_start: s_box_l, s_stop: s_box_r, q_seed, s_seed,
                cells: r.cells + l.cells }
}

/// The greedy score from both sides (`BLAST_GreedyGappedAlignment`): the
/// non-affine distance converted to a score, or the doubled affine score
/// halved for an odd reward.
fn wrap_score(sc: &GreedyScoring, r: &SideOut, l: &SideOut) -> i32 {
    let score = r.value + l.value;
    if sc.gap_open == 0 && sc.gap_extend == 0 {
        (r.len1 + r.len2 + l.len1 + l.len2) * sc.reward / 2 - score * (sc.reward - sc.penalty)
    } else if sc.reward % 2 == 1 {
        score / 2
    } else {
        score
    }
}

/// `BLAST_GreedyGappedAlignment` with traceback (the traceback stage:
/// uncompressed subject, `do_traceback`): `query` is the context (blastna,
/// masked as the search sees it), `subject` the subject window
/// (`AdjustSubjectRange`) in blastna with its true codes. Returns the score,
/// the box and the edit script after `s_ReduceGaps`.
pub fn greedy_traceback(query: &[u8], subject: &[u8], sc: &GreedyScoring, x: i32, q_off: i32, s_off: i32)
                        -> crate::extend::edit::Aligned {
    let mut max_dist = MAX_DIST0;
    let right = Side { q: &query[q_off as usize..], s: &subject[s_off as usize..], rev: false, uncompressed: true };
    let r = side_retry(&right, x, sc, &mut max_dist, true);
    let left = Side { q: &query[..q_off as usize], s: &subject[..s_off as usize], rev: true, uncompressed: true };
    let l = side_retry(&left, x, sc, &mut max_dist, true);
    let score = wrap_score(sc, &r, &l);
    let (q_ext_r, s_ext_r, q_ext_l, s_ext_l) = (r.len1, r.len2, l.len1, l.len2);
    // Blast_PrelimEditBlockToGapEditScript(rev = left, fwd = right): the
    // left block as is, the right one reversed, the two runs at the seed
    // merged when they are the same operation
    // allocated at its final size: the script stays with its HSP until the
    // final prune, so growth slack would be held that long
    let fwd = &r.edit;
    let mut esp: Vec<(u8, i32)> = Vec::with_capacity(l.edit.len() + fwd.len());
    esp.extend_from_slice(&l.edit);
    if !fwd.is_empty() {
        let merge = !l.edit.is_empty() && fwd[fwd.len() - 1].0 == l.edit[l.edit.len() - 1].0;
        let mut i = fwd.len() as isize - 1;
        if merge {
            esp.last_mut().unwrap().1 += fwd[fwd.len() - 1].1;
            i -= 1;
        }
        while i >= 0 {
            esp.push(fwd[i as usize]);
            i -= 1;
        }
    }
    let (q0, s0) = (q_off - q_ext_l, s_off - s_ext_l);
    let (qf, sf) = (q_off + q_ext_r, s_off + s_ext_r);
    let qat = |i: i32| query.get(i as usize).copied().unwrap_or(15);
    let sat = |j: i32| subject.get(j as usize).copied().unwrap_or(15);
    reduce_gaps(&mut esp, &qat, &sat, q0, s0, qf, sf);
    crate::extend::edit::Aligned { score, q_start: q0, q_stop: qf, s_start: s0, s_stop: sf, edit: esp }
}

/// [`greedy_traceback`] without the traceback (kernel agenda T8
/// measurements, `kstats`): (score, q_start, q_stop, s_start, s_stop).
pub fn greedy_traceback_score(query: &[u8], subject: &[u8], sc: &GreedyScoring, x: i32, q_off: i32, s_off: i32)
                              -> (i32, i32, i32, i32, i32) {
    let mut max_dist = MAX_DIST0;
    let right = Side { q: &query[q_off as usize..], s: &subject[s_off as usize..], rev: false, uncompressed: true };
    let r = side_retry(&right, x, sc, &mut max_dist, false);
    let left = Side { q: &query[..q_off as usize], s: &subject[..s_off as usize], rev: true, uncompressed: true };
    let l = side_retry(&left, x, sc, &mut max_dist, false);
    (wrap_score(sc, &r, &l), q_off - l.len1, q_off + r.len1, s_off - l.len2, s_off + r.len2)
}

/// `s_UpdateEditScript`
fn update_edit_script(esp: &mut [(u8, i32)], pos: usize, bf: i32, af: i32) {
    let size = esp.len() as isize;
    if bf > 0 {
        let mut op = pos as isize;
        let (mut qd, mut sd) = (bf, bf);
        loop {
            op -= 1;
            if op < 0 {
                return;
            }
            match esp[op as usize].0 {
                OP_SUB => {
                    qd -= esp[op as usize].1;
                    sd -= esp[op as usize].1;
                }
                OP_INS => qd -= esp[op as usize].1,
                OP_DEL => sd -= esp[op as usize].1,
                _ => {}
            }
            if !(qd > 0 || sd > 0) {
                break;
            }
        }
        esp[op as usize].1 = -qd.max(sd);
        esp[op as usize].0 = OP_SUB;
        op += 1;
        while op < pos as isize - 1 {
            esp[op as usize].1 = 0;
            op += 1;
        }
        esp[pos].1 += bf;
        qd -= sd;
        esp[pos - 1].0 = if qd > 0 { OP_DEL } else { OP_INS };
        esp[pos - 1].1 = if qd > 0 { qd } else { -qd };
    }
    if af > 0 {
        let mut op = pos as isize;
        let (mut qd, mut sd) = (af, af);
        loop {
            op += 1;
            if op >= size {
                return;
            }
            match esp[op as usize].0 {
                OP_SUB => {
                    qd -= esp[op as usize].1;
                    sd -= esp[op as usize].1;
                }
                OP_INS => qd -= esp[op as usize].1,
                OP_DEL => sd -= esp[op as usize].1,
                _ => {}
            }
            if !(qd > 0 || sd > 0) {
                break;
            }
        }
        esp[op as usize].1 = -qd.max(sd);
        esp[op as usize].0 = OP_SUB;
        op -= 1;
        while op > pos as isize + 1 {
            esp[op as usize].1 = 0;
            op -= 1;
        }
        esp[pos].1 += af;
        qd -= sd;
        esp[pos + 1].0 = if qd > 0 { OP_DEL } else { OP_INS };
        esp[pos + 1].1 = if qd > 0 { qd } else { -qd };
    }
}

/// `s_RebuildEditScript`
fn rebuild_edit_script(esp: &mut Vec<(u8, i32)>) {
    let mut j: isize = -1;
    for i in 0..esp.len() {
        if esp[i].1 == 0 {
            continue;
        }
        if j >= 0 && esp[i].0 == esp[j as usize].0 {
            esp[j as usize].1 += esp[i].1;
        } else if j == -1 || esp[i].0 == OP_SUB || esp[j as usize].0 == OP_SUB {
            j += 1;
            esp[j as usize] = esp[i];
        } else {
            let ju = j as usize;
            let d = esp[ju].1 - esp[i].1;
            if d > 0 {
                esp[ju - 1].1 += esp[i].1;
                esp[ju].1 = d;
            } else if d < 0 {
                if j == 0 && i as isize - j > 0 {
                    esp[ju].0 = OP_SUB;
                    j += 1;
                } else {
                    esp[ju - 1].1 += esp[ju].1;
                }
                let ju = j as usize;
                esp[ju].1 = -d;
                esp[ju].0 = esp[i].0;
            } else {
                esp[ju - 1].1 += esp[ju].1;
                j -= 1;
            }
        }
    }
    esp.truncate((j + 1) as usize);
}

/// `s_ReduceGaps`: positions are indexes into the context (query) and the
/// subject window; (q0, s0) the alignment's start, (qf, sf) its end.
fn reduce_gaps(esp: &mut Vec<(u8, i32)>, qat: &impl Fn(i32) -> u8, sat: &impl Fn(i32) -> u8, q0: i32, s0: i32,
               qf: i32, sf: i32) {
    let (mut q1, mut s1) = (q0, s0);
    let mut i = 0;
    while i < esp.len() {
        let (op, num) = esp[i];
        if num == 0 {
            i += 1;
            continue;
        }
        if op == OP_SUB {
            if num >= 12 {
                let mut nm1 = 1;
                if i > 0 {
                    while q1 - nm1 >= q0 && qat(q1 - nm1) == sat(s1 - nm1) {
                        nm1 += 1;
                    }
                }
                q1 += num;
                s1 += num;
                let mut nm2 = 0;
                if i < esp.len() - 1 {
                    // while ((q1+1<qf) && (s1+1<sf) && (*(q1++) == *(s1++))) ++nm2;
                    while q1 + 1 < qf && s1 + 1 < sf && {
                        let eq = qat(q1) == sat(s1);
                        q1 += 1;
                        s1 += 1;
                        eq
                    } {
                        nm2 += 1;
                    }
                }
                if nm1 > 1 || nm2 > 0 {
                    update_edit_script(esp, i, nm1 - 1, nm2);
                }
                q1 -= 1;
                s1 -= 1;
            } else {
                q1 += num;
                s1 += num;
            }
        } else if op == OP_INS {
            q1 += num;
        } else {
            s1 += num;
        }
        i += 1;
    }
    rebuild_edit_script(esp);
    let (mut q, mut s) = (q0, s0);
    for i in 0..esp.len() {
        if esp[i].0 == OP_SUB {
            q += esp[i].1;
            s += esp[i].1;
            continue;
        }
        if i > 1 && esp[i].0 != esp[i - 2].0 && esp[i - 2].1 > 0 {
            let d = esp[i].1 + esp[i - 1].1 + esp[i - 2].1;
            if d == 3 {
                esp[i - 2].1 = 0;
                esp[i - 1].1 = 2;
                esp[i].1 = 0;
                if esp[i].0 == OP_INS {
                    q += 1;
                } else {
                    s += 1;
                }
            } else if d < 12 {
                let (mut nm1, mut nm2) = (0, 0);
                let d = esp[i].1.min(esp[i - 2].1);
                q -= esp[i - 1].1;
                s -= esp[i - 1].1;
                let (mut qq1, mut ss1) = (q, s);
                if esp[i].0 == OP_INS {
                    s -= d;
                } else {
                    q -= d;
                }
                for _ in 0..esp[i - 1].1 {
                    if qat(qq1) == sat(ss1) {
                        nm1 += 1;
                    }
                    if qat(q) == sat(s) {
                        nm2 += 1;
                    }
                    qq1 += 1;
                    ss1 += 1;
                    q += 1;
                    s += 1;
                }
                for _ in 0..d {
                    if qat(q) == sat(s) {
                        nm2 += 1;
                    }
                    q += 1;
                    s += 1;
                }
                if nm2 >= nm1 - d {
                    esp[i - 2].1 -= d;
                    esp[i - 1].1 += d;
                    esp[i].1 -= d;
                } else {
                    q = qq1;
                    s = ss1;
                }
            }
        }
        if esp[i].0 == OP_INS {
            q += esp[i].1;
        } else {
            s += esp[i].1;
        }
    }
    rebuild_edit_script(esp);
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Random sequence pairs: the subject a mutated copy of the query
    /// (substitutions, insertions, deletions at `rate` per mille), with a
    /// random tail.
    fn pair(next: &mut impl FnMut() -> u64, n: usize, rate: u64) -> (Vec<u8>, Vec<u8>) {
        let q: Vec<u8> = (0..n).map(|_| (next() % 4) as u8).collect();
        let mut s = Vec::with_capacity(n + 16);
        let mut k = 0;
        while k < q.len() {
            match if next() % 1000 < rate { next() % 3 } else { 3 } {
                0 => s.push((next() % 4) as u8),
                1 => s.push(q[k]),
                2 => {
                    s.push(q[k]);
                    s.push((next() % 4) as u8);
                }
                _ => s.push(q[k]),
            }
            if next() % 1000 >= rate / 3 {
                k += 1;
            } else {
                k += 2;
            }
        }
        let tail = (next() % 40) as usize;
        s.extend((0..tail).map(|_| (next() % 4) as u8));
        // a few query ambiguity codes (never equal to a subject base)
        let mut q = q;
        for _ in 0..(next() % 3) {
            let k = (next() as usize) % q.len();
            q[k] = 4 + (next() % 11) as u8;
        }
        (q, s)
    }

    fn same_side(a: &Option<SideOut>, b: &Option<SideOut>) -> bool {
        match (a, b) {
            (None, None) => true,
            (Some(a), Some(b)) => (a.value, a.len1, a.len2, a.seed) == (b.value, b.len1, b.len2, b.seed),
            _ => false,
        }
    }

    /// The flat prelim kernel equals the generic loop on two cyclic rows,
    /// with reused (reset) scratch, on bytes and packed subjects, both
    /// directions, including non-convergence at a small `max_dist`.
    #[test]
    fn prelim_kernel_matches_generic() {
        let mut x: u64 = 0x2545_f491_4f6c_dd1d;
        let mut next = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for t in 0..20000 {
            let n = (next() % 600) as usize + 1;
            let rate = [5, 30, 80, 200, 600][t % 5];
            let (q, s) = pair(&mut next, n, rate);
            let mut p = vec![0u8; s.len().div_ceil(4) + 4];
            for (k, &c) in s.iter().enumerate() {
                p[k / 4] |= c << (6 - 2 * (k % 4));
            }
            let packed = PackedSide { p: &p, off: 0, len: s.len() };
            let (xdrop, mc, mm) = [(20, 2, 4), (40, 2, 6), (60, 4, 4), (10, 2, 3)][t % 4];
            let max_dist = if t % 7 == 0 { 3 + (t % 13) as i32 } else { MAX_DIST0 };
            for rev in [false, true] {
                let bytes = Side { q: &q, s: &s[..], rev, uncompressed: false };
                let pk = Side { q: &q, s: packed, rev, uncompressed: false };
                let mut cy = Cyclic::new(2, (2 * max_dist + 6) as usize, INVALID);
                let want = greedy_align_rows(&bytes, xdrop, mc, mm, max_dist, &mut cy, false, max_dist + 2);
                let got = greedy_align(&bytes, xdrop, mc, mm, max_dist, false);
                assert!(same_side(&want, &got), "bytes t {t} rev {rev}");
                for tier in tiers() {
                    let got = SCRATCH.with_borrow_mut(|sc| sc.run(&bytes, xdrop, mc, mm, max_dist, false, tier));
                    assert!(same_side(&want, &got), "bytes {tier:?} t {t} rev {rev}");
                }
                let got = greedy_align(&pk, xdrop, mc, mm, max_dist, false);
                assert!(same_side(&want, &got), "packed t {t} rev {rev}");
                // every tier on packed bases, padded and exactly sized (the
                // gathers' word-read limit), from a nonzero base offset too
                let exact = &p[..s.len().div_ceil(4)];
                for tier in tiers() {
                    for pp in [&p[..], exact] {
                        let side = Side { q: &q, s: PackedSide { p: pp, off: 0, len: s.len() }, rev, uncompressed: false };
                        let got = SCRATCH.with_borrow_mut(|sc| sc.run(&side, xdrop, mc, mm, max_dist, false, tier));
                        assert!(same_side(&want, &got), "packed {tier:?} t {t} rev {rev} exact {}", pp.len() == exact.len());
                    }
                    if s.len() > 5 {
                        let o = (t % 5) + 1;
                        let sub = Side { q: &q, s: &s[o..], rev, uncompressed: false };
                        let mut cy = Cyclic::new(2, (2 * max_dist + 6) as usize, INVALID);
                        let want_o = greedy_align_rows(&sub, xdrop, mc, mm, max_dist, &mut cy, false, max_dist + 2);
                        let side = Side { q: &q, s: PackedSide { p: exact, off: o, len: s.len() - o }, rev, uncompressed: false };
                        let got = SCRATCH.with_borrow_mut(|sc| sc.run(&side, xdrop, mc, mm, max_dist, false, tier));
                        assert!(same_side(&want_o, &got), "packed off {o} {tier:?} t {t} rev {rev}");
                    }
                }
                // the traceback (uncompressed: subject ambiguity codes too)
                let mut su = s.clone();
                if t % 3 == 0 && !su.is_empty() {
                    let k = (next() as usize) % su.len();
                    su[k] = 14;
                }
                let tbs = Side { q: &q, s: &su[..], rev, uncompressed: true };
                let mut all = AllRows::new(INVALID);
                let want = greedy_align_rows(&tbs, xdrop, mc, mm, max_dist, &mut all, true, max_dist + 2);
                for tier in tiers() {
                    let got = SCRATCH.with_borrow_mut(|sc| sc.run(&tbs, xdrop, mc, mm, max_dist, true, tier));
                    assert!(same_side(&want, &got), "tb t {t} rev {rev} {tier:?}");
                    assert_eq!(want.as_ref().map(|o| o.edit.clone()), got.map(|o| o.edit), "tb edit t {t} rev {rev}");
                }
            }
        }
    }

    /// The SWAR run equals the byte loop, both directions, compressed and
    /// uncompressed (ambiguity codes), from every start.
    #[test]
    fn swar_run() {
        let mut x: u64 = 0x9e37_79b9_7f4a_7c15;
        let mut next = || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        for _ in 0..300 {
            let n1 = (next() % 70) as usize;
            let n2 = (next() % 70) as usize;
            let q: Vec<u8> = (0..n1).map(|_| (next() % 4) as u8).collect();
            // the subject mostly copies the query, with mutations and codes
            let s: Vec<u8> = (0..n2)
                .map(|k| match next() % 20 {
                    0 => (next() % 16) as u8,
                    1 => (next() % 4) as u8,
                    _ => *q.get(k).unwrap_or(&0),
                })
                .collect();
            let mut q2 = q.clone();
            if !q2.is_empty() && next() % 3 == 0 {
                let k = (next() as usize) % q2.len();
                q2[k] = 4 + (next() % 11) as u8;
            }
            for rev in [false, true] {
                for uncompressed in [false, true] {
                    let side = Side { q: &q2, s: &s[..], rev, uncompressed };
                    for i in 0..=n1 as i32 {
                        for j in 0..=n2 as i32 {
                            assert_eq!(side.run(i, j), side.run_bytes(i, j), "rev {rev} unc {uncompressed} i {i} j {j}");
                        }
                    }
                }
            }
            // the packed subject (prelim: bases 0..=3) at every phase, with
            // and without bytes after it, equals its bytes
            let s4: Vec<u8> = s.iter().map(|&c| c & 3).collect();
            for phase in 0..4usize {
                let mut all: Vec<u8> = (0..phase).map(|_| (next() % 4) as u8).collect();
                all.extend_from_slice(&s4);
                let tail = (next() % 9) as usize;
                all.extend((0..tail).map(|_| (next() % 4) as u8));
                let mut p = vec![0u8; all.len().div_ceil(4)];
                for (k, &c) in all.iter().enumerate() {
                    p[k / 4] |= c << (6 - 2 * (k % 4));
                }
                let packed = PackedSide { p: &p, off: phase, len: n2 };
                for rev in [false, true] {
                    let bytes = Side { q: &q2, s: &s4[..], rev, uncompressed: false };
                    let side = Side { q: &q2, s: packed, rev, uncompressed: false };
                    for i in 0..=n1 as i32 {
                        for j in 0..=n2 as i32 {
                            assert_eq!(side.run(i, j), bytes.run_bytes(i, j), "packed rev {rev} phase {phase} i {i} j {j}");
                        }
                    }
                }
            }
        }
    }
}
