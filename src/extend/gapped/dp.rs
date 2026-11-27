//! X-drop gapped DP, ported from `s_BlastAlignPackedNucl` and
//! `s_BlastDynProgNtGappedAlignment`. Has the literal recurrence, an x86-64
//! assembly row loop, and `DpTask` to hand DPs to the SIMD lanes.

#![allow(unused_imports)]
use super::*;
use crate::query::Query;
use std::cmp::Ordering;

pub(crate) const MININT: i32 = i32::MIN / 2;

#[derive(Clone, Copy, Default)]
#[repr(C)]
pub(crate) struct Cell {
    best: i32,
    best_gap: i32,
}

/// Reusable DP memory, plus counters kept when `STATS` is set.
#[derive(Default)]
pub struct Workspace {
    cells: Vec<Cell>,
    pub stats: DpStats,
    /// Greedy prelim totals (cells visited, extensions), used to decide
    /// when to decode a packed subject in `run_subject_s`.
    pub greedy_cells: (u64, u64),
    /// Greedy prelim's decoded subject chunk, reused between subjects.
    pub greedy_dec: Vec<u8>,
}

/// Per-DP counters, filled only when `STATS` is set.
#[derive(Default)]
pub struct DpStats {
    /// (rows, cells, widest row, row of the best score) per `align` call.
    pub runs: Vec<(u32, u32, u32, u32)>,
    /// Each row's band as (first_b - a, b_size - a), `runs[k].0` rows per
    /// run. Only `align_asm` fills this.
    pub bands: Vec<(i32, i32)>,
    /// Rows computed, and rows that could not improve the best score
    /// (previous row max plus the best match score <= best). `align` only.
    pub rows: u64,
    pub no_gain_rows: u64,
}

/// Initial row buffer size, in cells.
pub(crate) const CELLS_INIT: usize = 4096;

/// Grows the row buffer to hold index `k`, doubling up to `cap`.
#[cold]
pub(crate) fn grow_cells(cells: &mut Vec<Cell>, k: usize, cap: usize) {
    let len = (cells.len() * 2).max(k + 1).min(cap);
    cells.resize(len, Cell::default());
}

/// Literal port of `s_BlastAlignPackedNucl`. X-drop DP from a corner over
/// `n` query letters b(0..=n), b(n) being a sentinel, and `m` subject
/// letters a(1..=m). Returns (best score, b letters, a letters).
#[inline(always)]
pub(crate) fn align<const STATS: bool>(ws: &mut Workspace, dp: &[[i32; 16]; 16], n: i32, m: i32, b: impl Fn(i32) -> u8,
         a: impl Fn(i32) -> u8, gap_open: i32, gap_extend: i32, x_dropoff: i32) -> (i32, i32, i32) {
    let goe = gap_open + gap_extend;
    let x = x_dropoff.max(goe);
    if n <= 0 || m <= 0 {
        return (0, 0, 0);
    }
    // Grow the row buffer with the band, not to the query length, since a
    // query can be tens of Mb long.
    let cap = n as usize + 2;
    if ws.cells.len() < cap.min(CELLS_INIT) {
        ws.cells.resize(cap.min(CELLS_INIT), Cell::default());
    }
    let (mut rows, mut cells, mut widest) = (0u32, 0u32, 0u32);
    let mut sa = &mut ws.cells[..];
    let (mut a_off, mut b_off) = (0, 0);
    let mut score = -goe;
    sa[0] = Cell { best: 0, best_gap: -goe };
    let mut i = 1;
    while i <= n {
        if score < -x {
            break;
        }
        if i as usize >= sa.len() {
            grow_cells(&mut ws.cells, i as usize, cap);
            sa = &mut ws.cells[..];
        }
        sa[i as usize] = Cell { best: score, best_gap: score - goe };
        score -= gap_extend;
        i += 1;
    }
    let mut b_size = i;
    let mut best_score = 0;
    let mut first_b = 0;
    let maxpos = if STATS { dp[..4].iter().flat_map(|r| r[..4].iter()).copied().max().unwrap_or(0).max(0) } else { 0 };
    let mut prev_rmax = 0i32;
    for a_index in 1..=m {
        let mut rmax = MININT;
        if STATS {
            ws.stats.rows += 1;
            if prev_rmax + maxpos <= best_score {
                ws.stats.no_gain_rows += 1;
            }
        }
        let row = &dp[a(a_index) as usize];
        let mut score = MININT;
        let mut score_gap_row = MININT;
        let mut last_b = first_b;
        if STATS {
            rows += 1;
            cells += (b_size - first_b) as u32;
            widest = widest.max((b_size - first_b) as u32);
        }
        for b_index in first_b..b_size {
            let c = sa[b_index as usize];
            let mut score_gap_col = c.best_gap;
            let next_score = c.best + row[b(b_index) as usize];
            if score < score_gap_col {
                score = score_gap_col;
            }
            if score < score_gap_row {
                score = score_gap_row;
            }
            if best_score - score > x {
                if b_index == first_b {
                    first_b += 1;
                } else {
                    sa[b_index as usize].best = MININT;
                }
            } else {
                last_b = b_index;
                if STATS {
                    rmax = rmax.max(score);
                }
                if score > best_score {
                    best_score = score;
                    a_off = a_index;
                    b_off = b_index;
                }
                score_gap_row -= gap_extend;
                score_gap_col -= gap_extend;
                sa[b_index as usize] = Cell { best: score, best_gap: (score - goe).max(score_gap_col) };
                score_gap_row = (score - goe).max(score_gap_row);
            }
            score = next_score;
        }
        if STATS {
            prev_rmax = rmax;
        }
        if first_b == b_size {
            break;
        }
        if last_b < b_size - 1 {
            b_size = last_b + 1;
        } else {
            while score_gap_row >= best_score - x && b_size <= n {
                if b_size as usize >= sa.len() {
                    grow_cells(&mut ws.cells, b_size as usize, cap);
                    sa = &mut ws.cells[..];
                }
                sa[b_size as usize] = Cell { best: score_gap_row, best_gap: score_gap_row - goe };
                score_gap_row -= gap_extend;
                b_size += 1;
            }
        }
        if b_size <= n {
            if b_size as usize >= sa.len() {
                grow_cells(&mut ws.cells, b_size as usize, cap);
                sa = &mut ws.cells[..];
            }
            sa[b_size as usize] = Cell { best: MININT, best_gap: MININT };
            b_size += 1;
        }
    }
    if STATS {
        ws.stats.runs.push((rows, cells, widest, a_off as u32));
    }
    (best_score, b_off, a_off)
}

/// Letter source for a DP. Kernels are monomorphised per source type, so
/// there is no per-letter dispatch.
pub trait SrcAt: Copy + std::fmt::Debug {
    /// # Safety
    /// The source must be valid for `i`, as built by `DpTask::pair*`.
    unsafe fn at(&self, i: isize) -> u8;

    /// Calls `f(i, at(i))` for `i` in `from..to`, in order.
    ///
    /// # Safety
    /// As [`SrcAt::at`] for every `i` in the range.
    #[inline(always)]
    unsafe fn each(&self, from: i32, to: i32, mut f: impl FnMut(i32, u8)) {
        for i in from..to {
            f(i, unsafe { self.at(i as isize) });
        }
    }
}

/// One letter per byte, `b(i) = *p.offset(i * step)`.
#[derive(Clone, Copy, Debug)]
pub struct QSrc {
    pub p: *const u8,
    pub step: isize,
}

impl SrcAt for QSrc {
    #[inline(always)]
    unsafe fn at(&self, i: isize) -> u8 {
        unsafe { *self.p.offset(i * self.step) }
    }
}

/// Packed 2-bit database subject read in place. `b(i)` is base
/// `pos + i * step`.
#[derive(Clone, Copy, Debug)]
pub struct PackedSrc {
    pub p: *const u8,
    pub pos: isize,
    pub step: isize,
}

impl SrcAt for PackedSrc {
    #[inline(always)]
    unsafe fn at(&self, i: isize) -> u8 {
        let k = self.pos + i * self.step;
        unsafe { (*self.p.offset(k >> 2) >> (6 - 2 * (k & 3))) & 3 }
    }

    /// Loads each packed byte once for all of its bases.
    #[inline(always)]
    unsafe fn each(&self, from: i32, to: i32, mut f: impl FnMut(i32, u8)) {
        let mut i = from;
        let mut k = self.pos + from as isize * self.step;
        if self.step > 0 {
            while i < to {
                let byte = unsafe { *self.p.offset(k >> 2) } as u32;
                let start = (k & 3) as i32;
                let n = (4 - start).min(to - i);
                for j in 0..n {
                    f(i + j, ((byte >> (6 - 2 * (start + j))) & 3) as u8);
                }
                i += n;
                k += n as isize;
            }
        } else {
            while i < to {
                let byte = unsafe { *self.p.offset(k >> 2) } as u32;
                let start = (k & 3) as i32;
                let n = (start + 1).min(to - i);
                for j in 0..n {
                    f(i + j, ((byte >> (6 - 2 * (start - j))) & 3) as u8);
                }
                i += n;
                k -= n as isize;
            }
        }
    }
}

/// Subject as one base per byte, or 2-bit packed as stored in the database
/// (`len` bases starting at the first byte's high bits).
#[derive(Clone, Copy, Debug)]
pub enum Sb<'a> {
    Bytes(&'a [u8]),
    Packed(&'a [u8], usize),
}

impl<'a> Sb<'a> {
    #[inline(always)]
    pub fn len(&self) -> usize {
        match *self {
            Sb::Bytes(b) => b.len(),
            Sb::Packed(_, n) => n,
        }
    }

    #[inline(always)]
    pub fn is_empty(&self) -> bool {
        self.len() == 0
    }

    #[inline(always)]
    pub fn at(&self, i: usize) -> u8 {
        match *self {
            Sb::Bytes(b) => b[i],
            Sb::Packed(p, _) => (p[i >> 2] >> (6 - 2 * (i & 3))) & 3,
        }
    }
}

/// Query source starting at buffer index `start`, stepping +1 or -1.
pub(crate) fn qsrc(q: &Query, start: usize, step: isize) -> QSrc {
    QSrc { p: q.buf.as_ptr().wrapping_add(start), step }
}

/// One half of a gapped extension, as data. Reads query b(i) = q.at(i) for
/// i in 0..=n and subject a(j) = s.at(j) for j in 1..=m. `x` is the X-drop
/// before it is raised to gap_open + gap_extend.
#[derive(Clone, Copy, Debug)]
pub struct DpTask<S: SrcAt = QSrc> {
    pub n: i32,
    pub m: i32,
    pub x: i32,
    pub q: QSrc,
    pub s: S,
}

/// Builds `dyn_prog`'s left and right DPs and their shared start (ql, sl).
/// The right one is `None` when skipped. `src(pos, step)` makes the
/// subject source.
#[allow(clippy::too_many_arguments)]
fn pair_with<S: SrcAt>(gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32, s_len: i32, q_off: i32, s_off: i32,
                       ungapped_score: i32, src: impl Fn(isize, isize) -> S) -> (DpTask<S>, Option<DpTask<S>>, i32, i32) {
    let x = gp.x_dropoff.min(ungapped_score);
    let adj = 4 - s_off % 4;
    let (mut ql, mut sl) = (q_off + adj, s_off + adj);
    if ql > q_len || sl > s_len {
        ql -= 4;
        sl -= 4;
    }
    let base = ctx_start + 1;
    assert!((base + q_len as usize + 1 <= q.buf.len()) && (0..=s_len).contains(&sl) && (0..=q_len).contains(&ql));
    let lb = base + ql as usize;
    // SAFETY: the assert keeps b(i), i in 0..=n, inside the query and a(j),
    // j in 1..=m, inside the subject when the sources are used later.
    let left = DpTask { n: ql, m: sl, x, q: qsrc(q, lb - 1, -1), s: src(sl as isize, -1) };
    let right = (ql < q_len && sl < s_len).then(|| DpTask {
        n: q_len - ql, m: s_len - sl, x, q: qsrc(q, lb, 1), s: src(sl as isize - 1, 1),
    });
    (left, right, ql, sl)
}

impl DpTask {
    /// Left and right DPs of `dyn_prog` and their shared start (ql, sl).
    /// The right one is `None` when skipped.
    pub fn pair(gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32, sb: &[u8], q_off: i32, s_off: i32,
                ungapped_score: i32) -> (DpTask, Option<DpTask>, i32, i32) {
        let p = sb.as_ptr();
        pair_with(gp, q, ctx_start, q_len, sb.len() as i32, q_off, s_off, ungapped_score,
                  |pos, step| QSrc { p: p.wrapping_offset(pos), step })
    }
}

impl DpTask<PackedSrc> {
    /// [`DpTask::pair`] on a 2-bit packed subject of `s_len` bases.
    #[allow(clippy::too_many_arguments)]
    pub fn pair_packed(gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32, packed: &[u8], s_len: usize,
                       q_off: i32, s_off: i32, ungapped_score: i32)
                       -> (DpTask<PackedSrc>, Option<DpTask<PackedSrc>>, i32, i32) {
        debug_assert!(packed.len() * 4 >= s_len);
        let p = packed.as_ptr();
        pair_with(gp, q, ctx_start, q_len, s_len as i32, q_off, s_off, ungapped_score,
                  |pos, step| PackedSrc { p, pos, step })
    }
}

impl<S: SrcAt> DpTask<S> {
    /// Runs the task on the reference `align`. Returns (best score, b
    /// letters, a letters).
    ///
    /// # Safety
    /// The task's pointers must be valid as described on `DpTask`.
    pub unsafe fn run_ref(&self, ws: &mut Workspace, gp: &GappedParams) -> (i32, i32, i32) {
        let (q, s) = (self.q, self.s);
        align::<false>(ws, &gp.dp, self.n, self.m, |i| unsafe { q.at(i as isize) },
                       |j| unsafe { s.at(j as isize) }, gp.gap_open, gp.gap_extend, self.x)
    }
}

/// `s_BlastDynProgNtGappedAlignment` for one context, on the reference
/// `align`. `ctx_start` is the context's start in `q.buf`; `q_off`/`s_off`
/// are in context and subject coordinates. Returns (score, q_start, q_stop,
/// s_start, s_stop).
pub fn dyn_prog_ref<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32,
                sb: &[u8], q_off: i32, s_off: i32, ungapped_score: i32) -> (i32, i32, i32, i32, i32) {
    dyn_prog_ref_s::<STATS>(ws, gp, q, ctx_start, q_len, Sb::Bytes(sb), q_off, s_off, ungapped_score)
}

/// [`dyn_prog_ref`] for packed or byte subjects.
#[allow(clippy::too_many_arguments)]
pub fn dyn_prog_ref_s<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, ctx_start: usize,
                                         q_len: i32, sb: Sb, q_off: i32, s_off: i32, ungapped_score: i32)
                                         -> (i32, i32, i32, i32, i32) {
    let x = gp.x_dropoff.min(ungapped_score);
    let s_len = sb.len() as i32;
    let adj = 4 - s_off % 4;
    let (mut ql, mut sl) = (q_off + adj, s_off + adj);
    if ql > q_len || sl > s_len {
        ql -= 4;
        sl -= 4;
    }
    // Context letter k is q.buf[ctx_start + 1 + k]; k = -1 and k = q_len are
    // sentinels.
    let base = ctx_start as i32 + 1;
    let coder = q.coder((base + ql) as usize);
    let (left, qb, sbl) = align::<STATS>(ws, &gp.dp, ql, sl,
                                |i| coder.get((base + ql - 1 - i) as usize),
                                |j| sb.at((sl - j) as usize),
                                gp.gap_open, gp.gap_extend, x);
    let (q_start, s_start) = (ql - qb, sl - sbl);
    let (right, q_stop, s_stop) = if ql < q_len && sl < s_len {
        let (r, qf, sf) = align::<STATS>(ws, &gp.dp, q_len - ql, s_len - sl,
                                |i| coder.get((base + ql + i) as usize),
                                |j| sb.at((sl + j - 1) as usize),
                                gp.gap_open, gp.gap_extend, x);
        (r, ql + qf, sl + sf)
    } else {
        (0, ql, sl)
    };
    (left + right, q_start, q_stop, s_start, s_stop)
}

/// Per-row values the assembly loop accesses through one pointer, since
/// the loop uses every general register except rbx/rbp/rsp.
#[cfg(target_arch = "x86_64")]
#[repr(C)]
pub(crate) struct RowCtl {
    x: i32,
    gap_extend: i32,
    goe: i32,
    first_b: i32,
    /// Column of the row's last strict improvement of the best score, or -1.
    best_b: i32,
}

/// One row of `align`'s inner loop in x86-64 assembly, modelled on GCC's
/// code for BLAST's loop. The four maxima use cmov because their outcome is
/// data-dependent; only the rare X-drop failure and new best branch.
/// `$step` is `add` for a forward query walk, `sub` for backward. Integer
/// arithmetic wraps, as in GCC's code.
#[cfg(target_arch = "x86_64")]
macro_rules! row_asm {
    ($step:literal, $sa:expr, $q:expr, $row:expr, $ctl:expr, $i:expr, $b_size:expr, $grow:expr, $best:expr, $last:expr) => {
        unsafe { std::arch::asm!(
            "2:",
            "mov {gcol:e}, dword ptr [{sa} + {i}*8 + 4]",
            "movzx {t:e}, byte ptr [{q}]",
            concat!($step, " {q}, 1"),
            "mov {next:e}, dword ptr [{row} + {t}*4]",
            "add {next:e}, dword ptr [{sa} + {i}*8]",
            "cmp {score:e}, {gcol:e}",
            "cmovl {score:e}, {gcol:e}",
            "cmp {score:e}, {grow:e}",
            "cmovl {score:e}, {grow:e}",
            "mov {t:e}, {best:e}",
            "sub {t:e}, {score:e}",
            "cmp {t:e}, dword ptr [{ctl}]",
            "jg 4f",
            "mov {last:e}, {i:e}",
            "cmp {score:e}, {best:e}",
            "jle 3f",
            "mov {best:e}, {score:e}",
            "mov dword ptr [{ctl} + 16], {i:e}",
            "3:",
            "sub {grow:e}, dword ptr [{ctl} + 4]",
            "sub {gcol:e}, dword ptr [{ctl} + 4]",
            "mov {t:e}, {score:e}",
            "sub {t:e}, dword ptr [{ctl} + 8]",
            "cmp {gcol:e}, {t:e}",
            "cmovl {gcol:e}, {t:e}",
            "mov dword ptr [{sa} + {i}*8], {score:e}",
            "mov dword ptr [{sa} + {i}*8 + 4], {gcol:e}",
            "cmp {grow:e}, {t:e}",
            "cmovl {grow:e}, {t:e}",
            "jmp 5f",
            "4:",
            "cmp {i:e}, dword ptr [{ctl} + 12]",
            "jne 6f",
            "inc dword ptr [{ctl} + 12]",
            "jmp 5f",
            "6:",
            "mov dword ptr [{sa} + {i}*8], -1073741824",
            "5:",
            "mov {score:e}, {next:e}",
            "inc {i}",
            "cmp {i}, {b_size}",
            "jl 2b",
            sa = in(reg) $sa,
            row = in(reg) $row,
            ctl = in(reg) $ctl,
            b_size = in(reg) $b_size,
            q = inout(reg) $q => _,
            i = inout(reg) $i => _,
            score = inout(reg) MININT => _,
            grow = inout(reg) $grow,
            best = inout(reg) $best,
            last = inout(reg) $last,
            gcol = out(reg) _,
            next = out(reg) _,
            t = out(reg) _,
            options(nostack),
        ) }
    };
}

/// `align` with the inner loop in assembly. The query is read from `b0`
/// forwards, or backwards when `REV`. Results match `align`
/// (tests/gapped_random.rs).
///
/// # Safety
/// b(i) must be readable at `b0 ± i` for i in 0..=n.
#[cfg(target_arch = "x86_64")]
#[inline(always)]
pub(crate) unsafe fn align_asm<const STATS: bool, const REV: bool>(ws: &mut Workspace, dp: &[[i32; 16]; 16], n: i32, m: i32,
                                                        b0: *const u8, a: impl Fn(i32) -> u8, gap_open: i32,
                                                        gap_extend: i32, x_dropoff: i32) -> (i32, i32, i32) {
    let goe = gap_open + gap_extend;
    let x = x_dropoff.max(goe);
    if n <= 0 || m <= 0 {
        return (0, 0, 0);
    }
    // Grow the row buffer with the band, not to the query length, since a
    // query can be tens of Mb long.
    let cap = n as usize + 2;
    if ws.cells.len() < cap.min(CELLS_INIT) {
        ws.cells.resize(cap.min(CELLS_INIT), Cell::default());
    }
    let (mut rows, mut cells, mut widest) = (0u32, 0u32, 0u32);
    let mut sa = &mut ws.cells[..];
    let (mut a_off, mut b_off) = (0, 0);
    let mut score = -goe;
    sa[0] = Cell { best: 0, best_gap: -goe };
    let mut i = 1;
    while i <= n {
        if score < -x {
            break;
        }
        if i as usize >= sa.len() {
            grow_cells(&mut ws.cells, i as usize, cap);
            sa = &mut ws.cells[..];
        }
        sa[i as usize] = Cell { best: score, best_gap: score - goe };
        score -= gap_extend;
        i += 1;
    }
    let mut b_size = i;
    let mut best_score = 0;
    let mut ctl = RowCtl { x, gap_extend, goe, first_b: 0, best_b: -1 };
    for a_index in 1..=m {
        let row = dp[a(a_index) as usize].as_ptr();
        let first_b = ctl.first_b;
        debug_assert!(first_b < b_size && b_size as usize <= sa.len());
        if STATS {
            ws.stats.bands.push((first_b - a_index, b_size - a_index));
            rows += 1;
            cells += (b_size - first_b) as u32;
            widest = widest.max((b_size - first_b) as u32);
        }
        let mut score_gap_row = MININT;
        let mut last_b = first_b;
        ctl.best_b = -1;
        let q = if REV { b0.wrapping_sub(first_b as usize) } else { b0.wrapping_add(first_b as usize) };
        let (sp, cp) = (sa.as_mut_ptr(), &mut ctl as *mut RowCtl);
        let (mut i64_, bs) = (first_b as i64, b_size as i64);
        let (mut grow, mut best, mut last) = (score_gap_row as i64, best_score as i64, last_b as i64);
        if REV {
            row_asm!("sub", sp, q, row, cp, i64_, bs, grow, best, last);
        } else {
            row_asm!("add", sp, q, row, cp, i64_, bs, grow, best, last);
        }
        let _ = &mut i64_;
        (score_gap_row, best_score, last_b) = (grow as i32, best as i32, last as i32);
        if ctl.best_b >= 0 {
            a_off = a_index;
            b_off = ctl.best_b;
        }
        if ctl.first_b == b_size {
            break;
        }
        if last_b < b_size - 1 {
            b_size = last_b + 1;
        } else {
            while score_gap_row >= best_score - x && b_size <= n {
                if b_size as usize >= sa.len() {
                    grow_cells(&mut ws.cells, b_size as usize, cap);
                    sa = &mut ws.cells[..];
                }
                sa[b_size as usize] = Cell { best: score_gap_row, best_gap: score_gap_row - goe };
                score_gap_row -= gap_extend;
                b_size += 1;
            }
        }
        if b_size <= n {
            if b_size as usize >= sa.len() {
                grow_cells(&mut ws.cells, b_size as usize, cap);
                sa = &mut ws.cells[..];
            }
            sa[b_size as usize] = Cell { best: MININT, best_gap: MININT };
            b_size += 1;
        }
    }
    if STATS {
        ws.stats.runs.push((rows, cells, widest, a_off as u32));
    }
    (best_score, b_off, a_off)
}

/// `dyn_prog_ref` using the assembly row loop on x86-64.
pub fn dyn_prog<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32,
                                   sb: &[u8], q_off: i32, s_off: i32, ungapped_score: i32) -> (i32, i32, i32, i32, i32) {
    dyn_prog_s::<STATS>(ws, gp, q, ctx_start, q_len, Sb::Bytes(sb), q_off, s_off, ungapped_score)
}

/// [`dyn_prog`] for packed or byte subjects.
#[allow(clippy::too_many_arguments)]
pub fn dyn_prog_s<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32,
                                     sb: Sb, q_off: i32, s_off: i32, ungapped_score: i32) -> (i32, i32, i32, i32, i32) {
    #[cfg(not(target_arch = "x86_64"))]
    return dyn_prog_ref_s::<STATS>(ws, gp, q, ctx_start, q_len, sb, q_off, s_off, ungapped_score);
    #[cfg(target_arch = "x86_64")]
    {
        let x = gp.x_dropoff.min(ungapped_score);
        let s_len = sb.len() as i32;
        let adj = 4 - s_off % 4;
        let (mut ql, mut sl) = (q_off + adj, s_off + adj);
        if ql > q_len || sl > s_len {
            ql -= 4;
            sl -= 4;
        }
        // Context letter k is q.buf[base + k]. The left DP reads k = ql - 1
        // down to the sentinel at -1, the right one k = ql up to the
        // sentinel at q_len.
        let base = ctx_start + 1;
        assert!(base + q_len as usize + 1 <= q.buf.len() && (0..=s_len).contains(&sl) && (0..=q_len).contains(&ql));
        let lb = base + ql as usize;
        // SAFETY: the assert keeps b0 ± i within q.buf.
        let (left, qb, sbl) = unsafe {
            align_asm::<STATS, true>(ws, &gp.dp, ql, sl, q.buf.as_ptr().add(lb - 1), |j| sb.at((sl - j) as usize),
                                     gp.gap_open, gp.gap_extend, x)
        };
        let (q_start, s_start) = (ql - qb, sl - sbl);
        let (right, q_stop, s_stop) = if ql < q_len && sl < s_len {
            let (r, qf, sf) = unsafe {
                align_asm::<STATS, false>(ws, &gp.dp, q_len - ql, s_len - sl, q.buf.as_ptr().add(lb),
                                          |j| sb.at((sl + j - 1) as usize), gp.gap_open, gp.gap_extend, x)
            };
            (r, ql + qf, sl + sf)
        } else {
            (0, ql, sl)
        };
        (left + right, q_start, q_stop, s_start, s_stop)
    }
}
