//! The X-drop gapped DP (`s_BlastAlignPackedNucl`, `s_BlastDynProgNtGappedAlignment`): the literal
//! recurrence, the assembly row loop, and the DP as data (`DpTask`) for the lanes.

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
    /// greedy prelim, measured in this run: (diagonal cells visited,
    /// extensions), for the decode rule (`run_subject_s`)
    pub greedy_cells: (u64, u64),
    /// greedy prelim: the decoded subject chunk, reused
    pub greedy_dec: Vec<u8>,
}

/// Per-DP counters (only with `STATS`): one entry per `align` call.
#[derive(Default)]
pub struct DpStats {
    /// (rows, cells, widest row, row of the best score)
    pub runs: Vec<(u32, u32, u32, u32)>,
    /// every row's band in diagonal coordinates, (first_b - a, b_size - a),
    /// runs in order (`runs[k].0` rows each; `align_asm` only)
    pub bands: Vec<(i32, i32)>,
    /// rows computed, and rows that could not hold a new best (the previous
    /// row's maximum plus the largest match score is at most the best so
    /// far); `align` only
    pub rows: u64,
    pub no_gain_rows: u64,
}

/// The DP row buffer's first size (cells).
pub(crate) const CELLS_INIT: usize = 4096;

/// Grow the row buffer to hold index `k` (doubling, at most `cap`).
#[cold]
pub(crate) fn grow_cells(cells: &mut Vec<Cell>, k: usize, cap: usize) {
    let len = (cells.len() * 2).max(k + 1).min(cap);
    cells.resize(len, Cell::default());
}

/// `s_BlastAlignPackedNucl`, ported literally: X-drop DP from a corner, `n` letters of B
/// (query, `b(i)` for i in 0..=n, n being a sentinel) and `m` of A (subject,
/// `a(j)` for j in 1..=m). Returns (best score, b letters, a letters).
#[inline(always)]
pub(crate) fn align<const STATS: bool>(ws: &mut Workspace, dp: &[[i32; 16]; 16], n: i32, m: i32, b: impl Fn(i32) -> u8,
         a: impl Fn(i32) -> u8, gap_open: i32, gap_extend: i32, x_dropoff: i32) -> (i32, i32, i32) {
    let goe = gap_open + gap_extend;
    let x = x_dropoff.max(goe);
    if n <= 0 || m <= 0 {
        return (0, 0, 0);
    }
    // the row buffer grows with the band, not to the whole query (a
    // whole-sequence query can be tens of Mb long)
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

/// A sequence source a DP reads letter by letter: `at(i)` for its indexes.
/// Each kernel is compiled for one source type (no per-letter dispatch).
pub trait SrcAt: Copy + std::fmt::Debug {
    /// Letter `i`.
    ///
    /// # Safety
    /// The source must be valid for `i`, as built by `DpTask::pair*`.
    unsafe fn at(&self, i: isize) -> u8;

    /// `f(i, at(i))` for `i` in `from..to`, in order.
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

/// A sequence read from bytes (the gapped stage's query, B; traceback's
/// query, A, and subject, B): `b(i) = *p.offset(i * step)`.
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

/// A database subject read without decoding: `b(i)` = base
/// `pos + i * step` of the 2-bit packed bytes at `p`.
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

    /// Consecutive letters: each packed byte loaded once for its bases,
    /// one loop per walk direction.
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

/// A subject as the gapped stage reads it: one base per byte, or the 2-bit
/// packed bytes as the database stores them (`len` bases from the first
/// byte's high bits).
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

    /// Base `i` (`i < len`).
    #[inline(always)]
    pub fn at(&self, i: usize) -> u8 {
        match *self {
            Sb::Bytes(b) => b[i],
            Sb::Packed(p, _) => (p[i >> 2] >> (6 - 2 * (i & 3))) & 3,
        }
    }
}

/// The query source of a DP starting at buffer index `start` and stepping
/// by `step` (+1 right, -1 left).
pub(crate) fn qsrc(q: &Query, start: usize, step: isize) -> QSrc {
    QSrc { p: q.buf.as_ptr().wrapping_add(start), step }
}

/// One X-drop DP (one half of a gapped extension) as data: B (query) is
/// read as `b(i) = q.at(i)` for i in 0..=n, A (subject) as
/// `a(j) = s.at(j)` for j in 1..=m; `x` is the X-drop before
/// the gap_open + gap_extend floor. `S` is the subject's source type.
#[derive(Clone, Copy, Debug)]
pub struct DpTask<S: SrcAt = QSrc> {
    pub n: i32,
    pub m: i32,
    pub x: i32,
    pub q: QSrc,
    pub s: S,
}

/// `dyn_prog`'s two DPs from start point (q_off, s_off): the left and right
/// tasks (the right one `None` when it is skipped) and the start (ql, sl);
/// `src(pos, step)` is the subject source reading base `pos + j * step`.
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
    // SAFETY (of the sources' later use): by the assert, b(i) stays in
    // the query for i in 0..=n and a(j) in the subject for j in 1..=m
    let left = DpTask { n: ql, m: sl, x, q: qsrc(q, lb - 1, -1), s: src(sl as isize, -1) };
    let right = (ql < q_len && sl < s_len).then(|| DpTask {
        n: q_len - ql, m: s_len - sl, x, q: qsrc(q, lb, 1), s: src(sl as isize - 1, 1),
    });
    (left, right, ql, sl)
}

impl DpTask {
    /// The left and right DPs of `dyn_prog` (the right one `None` when it
    /// is skipped), and the start point (ql, sl) they share.
    pub fn pair(gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32, sb: &[u8], q_off: i32, s_off: i32,
                ungapped_score: i32) -> (DpTask, Option<DpTask>, i32, i32) {
        let p = sb.as_ptr();
        pair_with(gp, q, ctx_start, q_len, sb.len() as i32, q_off, s_off, ungapped_score,
                  |pos, step| QSrc { p: p.wrapping_offset(pos), step })
    }
}

impl DpTask<PackedSrc> {
    /// [`DpTask::pair`] on `s_len` 2-bit packed subject bases.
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
    /// The task on the literal `align`: (best score, b letters, a letters).
    ///
    /// # Safety
    /// The task's pointers must be valid as described on `DpTask`.
    pub unsafe fn run_ref(&self, ws: &mut Workspace, gp: &GappedParams) -> (i32, i32, i32) {
        let (q, s) = (self.q, self.s);
        align::<false>(ws, &gp.dp, self.n, self.m, |i| unsafe { q.at(i as isize) },
                       |j| unsafe { s.at(j as isize) }, gp.gap_open, gp.gap_extend, self.x)
    }
}

/// `s_BlastDynProgNtGappedAlignment` for one context, on the literal
/// `align` (the reference for `dyn_prog`): `ctx` is the context's
/// start in `q.buf` coordinates (q_off), `q_off`/`s_off` the start point in
/// context/subject coordinates. Returns (score, q_start, q_stop, s_start, s_stop).
pub fn dyn_prog_ref<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32,
                sb: &[u8], q_off: i32, s_off: i32, ungapped_score: i32) -> (i32, i32, i32, i32, i32) {
    dyn_prog_ref_s::<STATS>(ws, gp, q, ctx_start, q_len, Sb::Bytes(sb), q_off, s_off, ungapped_score)
}

/// [`dyn_prog_ref`] on either subject form.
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
    // B[k] of the context is q.buf[ctx_start + 1 + k]; k = -1 and k = q_len
    // are the sentinels around it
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

/// Per-row values the assembly row loop reads and writes through one
/// pointer (the loop needs every general register but rbx/rbp/rsp).
#[cfg(target_arch = "x86_64")]
#[repr(C)]
pub(crate) struct RowCtl {
    x: i32,
    gap_extend: i32,
    goe: i32,
    first_b: i32,
    /// column of the row's last strict improvement of the best score, or -1
    best_b: i32,
}

/// One row of `align`'s inner loop in x86-64 assembly, shaped like GCC's
/// code for BLAST's loop: conditional moves for the four maxima (their
/// outcome is data-dependent), branches only for the X-drop failure and a
/// new best (both rare, so predictable). `$step` is `add` (query forward)
/// or `sub` (backward). Integer arithmetic wraps, as GCC's does.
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

/// `align` with its inner loop in assembly (`row_asm!`); B is read from
/// `b0` (the address of b(0)) forwards, or backwards when `REV`.
/// Identical results to `align` (`tests/gapped_random.rs`).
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
    // the row buffer grows with the band, not to the whole query (a
    // whole-sequence query can be tens of Mb long)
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

/// `dyn_prog_ref` with the assembly row loop on x86-64 (elsewhere the same
/// function).
pub fn dyn_prog<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32,
                                   sb: &[u8], q_off: i32, s_off: i32, ungapped_score: i32) -> (i32, i32, i32, i32, i32) {
    dyn_prog_s::<STATS>(ws, gp, q, ctx_start, q_len, Sb::Bytes(sb), q_off, s_off, ungapped_score)
}

/// [`dyn_prog`] on either subject form (one subject read per DP row).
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
        // context base k is q.buf[base + k]; the left DP reads k = ql - 1
        // down to -1 (the sentinel before), the right one k = ql up to
        // q_len (the sentinel after)
        let base = ctx_start + 1;
        assert!(base + q_len as usize + 1 <= q.buf.len() && (0..=s_len).contains(&sl) && (0..=q_len).contains(&ql));
        let lb = base + ql as usize;
        // SAFETY: by the assert, both b0 ± i stay within q.buf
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
