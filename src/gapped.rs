//! Exact-mode preliminary gapped stage: `BLAST_GetGappedScore` as rmblastn
//! runs it (`blast_gapalign.c`, `blast_itree.c`, `blast_extend.c`; BLAST
//! 2.17 with the RMBlast patch): dynamic programming, score only, no greedy.
//!
//! Per subject, over the saved ungapped extensions (initial HSPs):
//! 1. Sort them (`score_compare_match`): score descending, then s_start
//!    ascending, length descending, q_start ascending.
//! 2. In that order, skip an initial HSP if the interval tree holds a gapped
//!    HSP of the same query strand that contains it: tree score >= its
//!    ungapped score, both of its endpoints inside the tree HSP's query and
//!    subject ranges (inclusive), and (min_diag_separation 50) its start or
//!    end within 50 diagonals of the tree HSP's.
//! 3. Otherwise align from its seed (q_off, s_off), moved 3 bases right
//!    when the ungapped alignment reaches 8 or more past s_off, then rounded
//!    up to the next multiple of 4 on the subject (4 more if already one, 4
//!    back if that passes an end): an X-drop DP to the left and one to the
//!    right (`s_BlastAlignPackedNucl`). The X-drop is the smaller of
//!    `-xdrop_gap` and the ungapped score, but at least gap_open +
//!    gap_extend. The DP scores with `matrix[subject][query]`, the
//!    transpose of what the ungapped extension reads.
//! 4. Keep the result if it reaches the cutoff (`min_raw_gapped_score`),
//!    and add it to the tree unless it shares its start or its end with a
//!    better HSP already there; worse ones sharing one are unlinked from the
//!    tree (not from the list). The tree is ported node for node, since its
//!    unlinking has a quirk (see `midpoint_has_endpoint`).
//!
//! The output is the HSP list in save order, before
//! `Blast_HSPListPurgeHSPsWithCommonEndpoints`.

use crate::query::Query;
use crate::ungapped::Extension;
use std::cmp::Ordering;

/// Gapped-stage parameters: raw scores, as rmblastn uses them
/// (`matrix_only_scoring`).
pub struct GappedParams {
    /// BLAST's matrix, read here as `dp[s][q]` (the ungapped stage reads
    /// the same array as `m[q][s]`)
    pub dp: [[i32; 16]; 16],
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `-xdrop_gap`
    pub x_dropoff: i32,
    /// per context: `min_raw_gapped_score`
    pub cutoff: Vec<i32>,
    pub min_diag_separation: i32,
    /// greedy extension (megablast's prelim `eGreedyScoreOnly`) with this
    /// scoring instead of DP
    pub greedy: Option<crate::greedy::GreedyScoring>,
}

impl GappedParams {
    /// From BLAST's matrix (the ungapped stage's `m`) and the call's options.
    pub fn new(m: &[[i32; 16]; 16], gap_open: i32, gap_extend: i32, xdrop_gap: i32,
               min_raw_gapped_score: i32, contexts: usize) -> Self {
        GappedParams { dp: *m, gap_open, gap_extend, x_dropoff: xdrop_gap,
                       cutoff: vec![min_raw_gapped_score; contexts], min_diag_separation: 50, greedy: None }
    }
}

/// An initial HSP: a saved ungapped extension, concatenated-query offsets.
#[derive(Clone, Copy, Debug)]
pub struct InitHsp {
    pub q_off: i32,
    pub s_off: i32,
    pub q_start: i32,
    pub s_start: i32,
    pub length: i32,
    pub score: i32,
}

impl From<&Extension> for InitHsp {
    fn from(e: &Extension) -> Self {
        InitHsp { q_off: e.q_off, s_off: e.s_off, q_start: e.q_start, s_start: e.s_start,
                  length: e.length, score: e.score }
    }
}

/// `score_compare_match`
pub fn compare_init(a: &InitHsp, b: &InitHsp) -> Ordering {
    b.score.cmp(&a.score)
        .then(a.s_start.cmp(&b.s_start))
        .then(b.length.cmp(&a.length))
        .then(a.q_start.cmp(&b.q_start))
}

/// A gapped HSP, context coordinates (`BlastHSP` fields the stage sets).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Hsp {
    pub context: i32,
    pub score: i32,
    pub q_off: i32,
    pub q_end: i32,
    pub s_off: i32,
    pub s_end: i32,
    pub q_gapped_start: i32,
    pub s_gapped_start: i32,
}

/// A gapped extension performed, as the RMB_DIGEST try hash sees it.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Try {
    pub index: i32,
    pub context: i32,
    pub q_off: i32,
    pub s_off: i32,
    pub score: i32,
    pub q_start: i32,
    pub q_stop: i32,
    pub s_start: i32,
    pub s_stop: i32,
    pub saved: bool,
}

const MININT: i32 = i32::MIN / 2;

#[derive(Clone, Copy, Default)]
#[repr(C)]
struct Cell {
    best: i32,
    best_gap: i32,
}

/// Reusable DP memory, plus counters kept when `STATS` is set.
#[derive(Default)]
pub struct Workspace {
    cells: Vec<Cell>,
    pub stats: DpStats,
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
const CELLS_INIT: usize = 4096;

/// Grow the row buffer to hold index `k` (doubling, at most `cap`).
#[cold]
fn grow_cells(cells: &mut Vec<Cell>, k: usize, cap: usize) {
    let len = (cells.len() * 2).max(k + 1).min(cap);
    cells.resize(len, Cell::default());
}

/// `s_BlastAlignPackedNucl`, ported literally: X-drop DP from a corner, `n` letters of B
/// (query, `b(i)` for i in 0..=n, n being a sentinel) and `m` of A (subject,
/// `a(j)` for j in 1..=m). Returns (best score, b letters, a letters).
#[inline(always)]
fn align<const STATS: bool>(ws: &mut Workspace, dp: &[[i32; 16]; 16], n: i32, m: i32, b: impl Fn(i32) -> u8,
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

/// Where a DP reads a sequence (the gapped stage's query, B; traceback's
/// query, A, and subject, B): bytes, or a packed query decoded on the fly
/// (`Query::code` layout).
#[derive(Clone, Copy, Debug)]
pub enum QSrc {
    /// `b(i) = *p.offset(i * step)`
    Bytes { p: *const u8, step: isize },
    /// `b(i) = query.code(origin + i * step)`; buffer indexes in
    /// [clean_lo, clean_hi) hold no ambiguity code (decoded from the 2-bit
    /// data alone); `len` is the sequence's length
    Packed { seq: *const crate::packed::PackedSeq, len: isize, origin: isize, step: isize, clean_lo: isize, clean_hi: isize },
}

impl QSrc {
    /// The query code `b(i)`.
    ///
    /// # Safety
    /// The source must be valid as built by `DpTask::pair`.
    #[inline(always)]
    pub unsafe fn at(&self, i: isize) -> u8 {
        unsafe {
            match *self {
                QSrc::Bytes { p, step } => *p.offset(i * step),
                QSrc::Packed { seq, len, origin, step, clean_lo, clean_hi } => {
                    let p = origin + i * step;
                    if p >= clean_lo && p < clean_hi {
                        // plus context at 1..=len, minus at len+2..=2len+1
                        if p <= len {
                            (*seq).base2_at((p - 1) as usize)
                        } else {
                            3 - (*seq).base2_at((len - 1 - (p - len - 2)) as usize)
                        }
                    } else {
                        packed_code(&*seq, p)
                    }
                }
            }
        }
    }
}

/// `Query::code` for a packed sequence (sentinels, runs).
#[cold]
fn packed_code(seq: &crate::packed::PackedSeq, p: isize) -> u8 {
    let len = seq.len() as isize;
    if p <= 0 || p == len + 1 || p >= 2 * len + 2 {
        crate::query::SENTINEL
    } else if p <= len {
        seq.code((p - 1) as usize)
    } else {
        crate::query::BLASTNA_COMPLEMENT[seq.code((len - 1 - (p - len - 2)) as usize) as usize]
    }
}

/// The query source of a DP starting at buffer index `start` and stepping
/// by `step` (+1 right, -1 left).
pub(crate) fn qsrc(q: &Query, start: usize, step: isize) -> QSrc {
    match &q.packed {
        None => QSrc::Bytes { p: q.buf.as_ptr().wrapping_add(start), step },
        Some(seq) => {
            let len = seq.len() as isize;
            let p = start as isize;
            // the clean stretch around the start, in buffer indexes
            let (clean_lo, clean_hi) = if p >= 1 && p <= len {
                let (lo, hi) = seq.clean_around((p - 1) as usize);
                (lo as isize + 1, hi as isize + 1)
            } else if p >= len + 2 && p <= 2 * len + 1 {
                let (lo, hi) = seq.clean_around((len - 1 - (p - len - 2)) as usize);
                // plus [lo, hi) is minus [len - hi, len - lo)
                (len + 2 + len - hi as isize, len + 2 + len - lo as isize)
            } else {
                (0, 0)
            };
            QSrc::Packed { seq: &**seq, len, origin: p, step, clean_lo, clean_hi }
        }
    }
}

/// One X-drop DP (one half of a gapped extension) as data: B (query) is
/// read as `b(i) = q.at(i)` for i in 0..=n, A (subject) as
/// `a(j) = s.at(j)` for j in 1..=m; `x` is the X-drop before
/// the gap_open + gap_extend floor.
#[derive(Clone, Copy, Debug)]
pub struct DpTask {
    pub n: i32,
    pub m: i32,
    pub x: i32,
    pub q: QSrc,
    pub s: QSrc,
}

impl DpTask {
    /// The left and right DPs of `dyn_prog` (the right one `None` when it
    /// is skipped), and the start point (ql, sl) they share.
    pub fn pair(gp: &GappedParams, q: &Query, ctx_start: usize, q_len: i32, sb: &[u8], q_off: i32, s_off: i32,
                ungapped_score: i32) -> (DpTask, Option<DpTask>, i32, i32) {
        let x = gp.x_dropoff.min(ungapped_score);
        let s_len = sb.len() as i32;
        let adj = 4 - s_off % 4;
        let (mut ql, mut sl) = (q_off + adj, s_off + adj);
        if ql > q_len || sl > s_len {
            ql -= 4;
            sl -= 4;
        }
        let base = ctx_start + 1;
        assert!((q.packed.is_some() || base + q_len as usize + 1 <= q.buf.len())
                && (0..=s_len).contains(&sl) && (0..=q_len).contains(&ql));
        let lb = base + ql as usize;
        let sp = sb.as_ptr();
        // SAFETY (of the sources' later use): by the assert, b(i) stays in
        // the query for i in 0..=n and a(j) in sb for j in 1..=m
        let left = DpTask { n: ql, m: sl, x, q: qsrc(q, lb - 1, -1),
                            s: QSrc::Bytes { p: sp.wrapping_add(sl as usize), step: -1 } };
        let right = (ql < q_len && sl < s_len).then(|| DpTask {
            n: q_len - ql, m: s_len - sl, x, q: qsrc(q, lb, 1),
            s: QSrc::Bytes { p: sp.wrapping_add(sl as usize).wrapping_sub(1), step: 1 },
        });
        (left, right, ql, sl)
    }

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
                                |j| sb[(sl - j) as usize],
                                gp.gap_open, gp.gap_extend, x);
    let (q_start, s_start) = (ql - qb, sl - sbl);
    let (right, q_stop, s_stop) = if ql < q_len && sl < s_len {
        let (r, qf, sf) = align::<STATS>(ws, &gp.dp, q_len - ql, s_len - sl,
                                |i| coder.get((base + ql + i) as usize),
                                |j| sb[(sl + j - 1) as usize],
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
struct RowCtl {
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
unsafe fn align_asm<const STATS: bool, const REV: bool>(ws: &mut Workspace, dp: &[[i32; 16]; 16], n: i32, m: i32,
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
    #[cfg(not(target_arch = "x86_64"))]
    return dyn_prog_ref::<STATS>(ws, gp, q, ctx_start, q_len, sb, q_off, s_off, ungapped_score);
    #[cfg(target_arch = "x86_64")]
    {
        // the assembly loop reads query bytes; a packed query decodes per base
        if q.packed.is_some() {
            return dyn_prog_ref::<STATS>(ws, gp, q, ctx_start, q_len, sb, q_off, s_off, ungapped_score);
        }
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
            align_asm::<STATS, true>(ws, &gp.dp, ql, sl, q.buf.as_ptr().add(lb - 1), |j| sb[(sl - j) as usize],
                                     gp.gap_open, gp.gap_extend, x)
        };
        let (q_start, s_start) = (ql - qb, sl - sbl);
        let (right, q_stop, s_stop) = if ql < q_len && sl < s_len {
            let (r, qf, sf) = unsafe {
                align_asm::<STATS, false>(ws, &gp.dp, q_len - ql, s_len - sl, q.buf.as_ptr().add(lb),
                                          |j| sb[(sl + j - 1) as usize], gp.gap_open, gp.gap_extend, x)
            };
            (r, ql + qf, sl + sf)
        } else {
            (0, ql, sl)
        };
        (left + right, q_start, q_stop, s_start, s_stop)
    }
}

// ---- after the gapped stage (blast_engine.c, blast_hits.c) ----

/// `s_QueryOffsetCompareHSPs`: context, query start, subject start, then
/// score descending, query end descending, subject end descending.
fn cmp_start(a: &Hsp, b: &Hsp) -> Ordering {
    a.context.cmp(&b.context)
        .then(a.q_off.cmp(&b.q_off))
        .then(a.s_off.cmp(&b.s_off))
        .then(b.score.cmp(&a.score))
        .then(b.q_end.cmp(&a.q_end))
        .then(b.s_end.cmp(&a.s_end))
}

/// `s_QueryEndCompareHSPs`: context, query end, subject end, then score
/// descending, query start descending, subject start descending.
fn cmp_end(a: &Hsp, b: &Hsp) -> Ordering {
    a.context.cmp(&b.context)
        .then(a.q_end.cmp(&b.q_end))
        .then(a.s_end.cmp(&b.s_end))
        .then(b.score.cmp(&a.score))
        .then(b.q_off.cmp(&a.q_off))
        .then(b.s_off.cmp(&a.s_off))
}

/// `ScoreCompareHSPs`: score descending, subject start, subject end
/// descending, query start, query end descending.
pub fn cmp_score(a: &Hsp, b: &Hsp) -> Ordering {
    b.score.cmp(&a.score)
        .then(a.s_off.cmp(&b.s_off))
        .then(b.s_end.cmp(&a.s_end))
        .then(a.q_off.cmp(&b.q_off))
        .then(b.q_end.cmp(&a.q_end))
}

/// `Blast_HSPListPurgeHSPsWithCommonEndpoints` with `purge` set (as the
/// preliminary stage calls it for blastn): of HSPs sharing a start
/// (context, query and subject offsets), keep the first in `cmp_start`
/// order; then likewise for ends. BLAST sorts with glibc's `qsort`, a
/// stable merge sort (glibc 2.35), so ties keep list order; `sort_by` is
/// stable too.
pub fn purge_common_endpoints(hsps: &mut Vec<Hsp>) {
    hsps.sort_by(cmp_start);
    hsps.dedup_by(|b, a| a.context == b.context && a.q_off == b.q_off && a.s_off == b.s_off);
    hsps.sort_by(cmp_end);
    hsps.dedup_by(|b, a| a.context == b.context && a.q_end == b.q_end && a.s_end == b.s_end);
}

/// What a subject's gapped HSP list goes through before the HSP stream
/// (`s_BlastSearchEngineOneContext`, `s_BlastSearchEngineCore`): the
/// common-endpoint purge, the score sort, and (rmblastn's
/// `matrix_only_scoring`) `Blast_HSPListReapByRawScore` at the hit-saving
/// cutoff, `min_raw_gapped_score`.
pub fn finish_prelim(hsps: &mut Vec<Hsp>, cutoff: i32) {
    purge_common_endpoints(hsps);
    hsps.sort_by(cmp_score);
    hsps.retain(|h| h.score >= cutoff);
}

// ---- the interval tree (blast_itree.c), node for node ----

#[derive(Clone, Copy)]
struct Node {
    leftend: i32,
    rightend: i32,
    /// for leaves: the query strand offset of the HSP
    leftptr: i32,
    midptr: i32,
    rightptr: i32,
    /// index into the HSP list, for leaves
    hsp: Option<u32>,
}

pub(crate) struct Tree {
    nodes: Vec<Node>,
    s_min: i32,
    s_max: i32,
}

const EMPTY: Node = Node { leftend: 0, rightend: 0, leftptr: 0, midptr: 0, rightptr: 0, hsp: None };

#[derive(Clone, Copy, PartialEq, Eq)]
enum Dir { Left, Right }

fn mid(n: &Node) -> i64 {
    (n.leftend as i64 + n.rightend as i64) / 2
}

/// `CONTAINED_IN_HSP`
#[inline]
fn contained(a: i32, b: i32, c: i32, d: i32, e: i32, f: i32) -> bool {
    a <= c && b >= c && d <= f && e >= f
}

/// `MB_HSP_CLOSE`
#[inline]
fn close(q1: i32, s1: i32, q2: i32, s2: i32, c: i32) -> bool {
    ((q1 - s1) - (q2 - s2)).abs() < c
}

/// `s_HSPIsContained`
fn is_contained(inh: &Hsp, in_q: i32, t: &Hsp, t_q: i32, sep: i32) -> bool {
    if in_q != t_q {
        return false;
    }
    if inh.score <= t.score
        && contained(t.q_off, t.q_end, inh.q_off, t.s_off, t.s_end, inh.s_off)
        && contained(t.q_off, t.q_end, inh.q_end, t.s_off, t.s_end, inh.s_end)
    {
        if sep == 0 {
            return true;
        }
        if close(t.q_off, t.s_off, inh.q_off, inh.s_off, sep) || close(t.q_end, t.s_end, inh.q_end, inh.s_end, sep) {
            return true;
        }
    }
    false
}

/// What `s_HSPsHaveCommonEndpoint` keeps.
#[derive(PartialEq, Eq)]
enum Keep { None, In, Tree }

fn common_endpoint(inh: &Hsp, in_q: i32, t: &Hsp, t_q: i32, which: Dir) -> Keep {
    if in_q != t_q {
        return Keep::None;
    }
    let matched = match which {
        Dir::Left => inh.q_off == t.q_off && inh.s_off == t.s_off,
        Dir::Right => inh.q_end == t.q_end && inh.s_end == t.s_end,
    };
    if !matched {
        return Keep::None;
    }
    if inh.score > t.score {
        return Keep::In;
    }
    if inh.score < t.score {
        return Keep::Tree;
    }
    let (iq, tq) = (inh.q_end - inh.q_off, t.q_end - t.q_off);
    if iq > tq {
        return Keep::Tree;
    }
    if iq < tq {
        return Keep::In;
    }
    let (is, ts) = (inh.s_end - inh.s_off, t.s_end - t.s_off);
    if is > ts {
        return Keep::Tree;
    }
    if is < ts {
        return Keep::In;
    }
    Keep::Tree
}

impl Tree {
    pub(crate) fn new(q_end: i32, s_end: i32) -> Self {
        Tree { nodes: vec![Node { leftend: 0, rightend: q_end, ..EMPTY }], s_min: 0, s_max: s_end }
    }

    /// `s_IntervalNodeInit` with a parent
    fn child(&mut self, parent: usize, dir: Dir) -> usize {
        let p = self.nodes[parent];
        let midpt = mid(&p) as i32;
        let n = match dir {
            Dir::Left => Node { leftend: p.leftend, rightend: midpt, ..EMPTY },
            Dir::Right => Node { leftend: midpt + 1, rightend: p.rightend, ..EMPTY },
        };
        self.nodes.push(n);
        self.nodes.len() - 1
    }

    fn root(&mut self, start: i32, end: i32) -> usize {
        self.nodes.push(Node { leftend: start, rightend: end, ..EMPTY });
        self.nodes.len() - 1
    }

    /// `BlastIntervalTreeContainsHSP`
    pub(crate) fn contains(&self, hsps: &[Hsp], h: &Hsp, q_start: i32, sep: i32) -> bool {
        let (rs, re) = (q_start + h.q_off, q_start + h.q_end);
        let mut node = 0usize;
        while self.nodes[node].hsp.is_none() {
            let n = &self.nodes[node];
            if n.midptr > 0 && self.midpoint_contains(hsps, n.midptr as usize, h, q_start, sep) {
                return true;
            }
            let m = mid(n);
            let next = if (re as i64) < m { n.leftptr } else if (rs as i64) > m { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            node = next as usize;
        }
        let n = &self.nodes[node];
        is_contained(h, q_start, &hsps[n.hsp.unwrap() as usize], n.leftptr, sep)
    }

    /// `s_MidpointTreeContainsHSP`
    fn midpoint_contains(&self, hsps: &[Hsp], root: usize, h: &Hsp, q_start: i32, sep: i32) -> bool {
        let (rs, re) = (h.s_off, h.s_end);
        let mut node = root;
        while self.nodes[node].hsp.is_none() {
            let n = &self.nodes[node];
            let mut t = n.midptr;
            while t != 0 {
                let tn = &self.nodes[t as usize];
                if is_contained(h, q_start, &hsps[tn.hsp.unwrap() as usize], tn.leftptr, sep) {
                    return true;
                }
                t = tn.midptr;
            }
            let m = mid(n);
            let next = if (re as i64) < m { n.leftptr } else if (rs as i64) > m { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            node = next as usize;
        }
        let n = &self.nodes[node];
        is_contained(h, q_start, &hsps[n.hsp.unwrap() as usize], n.leftptr, sep)
    }

    /// `s_MidpointTreeHasHSPEndpoint`. Its list walk keeps `list_node` on a
    /// node it just unlinked, so of two consecutive worse HSPs in a
    /// midpoint list only the first is unlinked; kept as is.
    fn midpoint_has_endpoint(&mut self, hsps: &[Hsp], root: usize, h: &Hsp, q_start: i32, which: Dir) -> bool {
        let target = match which { Dir::Left => h.s_off, Dir::Right => h.s_end } as i64;
        let mut root_node = root;
        loop {
            let mut t = self.nodes[root_node].midptr;
            let mut list_node = root_node;
            let mut next_node = t as usize;
            while t != 0 {
                let nn = self.nodes[next_node];
                let keep = common_endpoint(h, q_start, &hsps[nn.hsp.unwrap() as usize], nn.leftptr, which);
                t = nn.midptr;
                if keep == Keep::Tree {
                    return true;
                } else if keep == Keep::In {
                    self.nodes[list_node].midptr = t;
                }
                list_node = next_node;
                next_node = t as usize;
            }
            let n = self.nodes[root_node];
            let midpt = mid(&n);
            let next = if target < midpt { n.leftptr } else if target > midpt { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            let nn = self.nodes[next as usize];
            if let Some(hi) = nn.hsp {
                match common_endpoint(h, q_start, &hsps[hi as usize], nn.leftptr, which) {
                    Keep::Tree => return true,
                    Keep::In => {
                        if target < midpt {
                            self.nodes[root_node].leftptr = 0;
                        } else if target > midpt {
                            self.nodes[root_node].rightptr = 0;
                        }
                        return false;
                    }
                    Keep::None => return false,
                }
            }
            root_node = next as usize;
        }
    }

    /// `s_IntervalTreeHasHSPEndpoint`
    fn has_endpoint(&mut self, hsps: &[Hsp], h: &Hsp, q_start: i32, which: Dir) -> bool {
        let target = (q_start + match which { Dir::Left => h.q_off, Dir::Right => h.q_end }) as i64;
        let mut root_node = 0usize;
        loop {
            let mp = self.nodes[root_node].midptr;
            if mp != 0 && self.midpoint_has_endpoint(hsps, mp as usize, h, q_start, which) {
                return true;
            }
            let n = self.nodes[root_node];
            let midpt = mid(&n);
            let next = if target < midpt { n.leftptr } else if target > midpt { n.rightptr } else { 0 };
            if next == 0 {
                return false;
            }
            let nn = self.nodes[next as usize];
            if let Some(hi) = nn.hsp {
                match common_endpoint(h, q_start, &hsps[hi as usize], nn.leftptr, which) {
                    Keep::Tree => return true,
                    Keep::In => {
                        if target < midpt {
                            self.nodes[root_node].leftptr = 0;
                        } else if target > midpt {
                            self.nodes[root_node].rightptr = 0;
                        }
                        return false;
                    }
                    Keep::None => return false,
                }
            }
            root_node = next as usize;
        }
    }

    /// `BlastIntervalTreeAddHSP` with `eQueryAndSubject`; `hi` indexes `hsps`.
    pub(crate) fn add(&mut self, hsps: &[Hsp], hi: usize, q_start: i32) {
        let h = &hsps[hi];
        if self.has_endpoint(hsps, h, q_start, Dir::Left) || self.has_endpoint(hsps, h, q_start, Dir::Right) {
            return;
        }
        let (mut rs, mut re) = (q_start + h.q_off, q_start + h.q_end);
        let mut subject_range = false;
        self.nodes.push(Node { leftptr: q_start, midptr: 0, hsp: Some(hi as u32), ..EMPTY });
        let new = self.nodes.len() - 1;
        let mut root = 0usize;
        loop {
            let middle = mid(&self.nodes[root]);
            let (which, old);
            if (re as i64) < middle {
                if self.nodes[root].leftptr == 0 {
                    self.nodes[root].leftptr = new as i32;
                    return;
                }
                old = self.nodes[root].leftptr as usize;
                if self.nodes[old].hsp.is_none() {
                    root = old;
                    continue;
                }
                which = Dir::Left;
            } else if (rs as i64) > middle {
                if self.nodes[root].rightptr == 0 {
                    self.nodes[root].rightptr = new as i32;
                    return;
                }
                old = self.nodes[root].rightptr as usize;
                if self.nodes[old].hsp.is_none() {
                    root = old;
                    continue;
                }
                which = Dir::Right;
            } else {
                if subject_range {
                    self.nodes[new].midptr = self.nodes[root].midptr;
                    self.nodes[root].midptr = new as i32;
                    return;
                }
                subject_range = true;
                if self.nodes[root].midptr == 0 {
                    let r = self.root(self.s_min, self.s_max);
                    self.nodes[root].midptr = r as i32;
                }
                root = self.nodes[root].midptr as usize;
                (rs, re) = (h.s_off, h.s_end);
                continue;
            }
            // two leaves in one subtree: split
            let m = self.child(root, which);
            match which {
                Dir::Left => self.nodes[root].leftptr = m as i32,
                Dir::Right => self.nodes[root].rightptr = m as i32,
            }
            let on = self.nodes[old];
            let oh = &hsps[on.hsp.unwrap() as usize];
            let (ors, ore) = if subject_range { (oh.s_off, oh.s_end) } else { (on.leftptr + oh.q_off, on.leftptr + oh.q_end) };
            root = m;
            let middle = mid(&self.nodes[root]);
            if (ore as i64) < middle {
                self.nodes[m].leftptr = old as i32;
            } else if (ors as i64) > middle {
                self.nodes[m].rightptr = old as i32;
            } else if subject_range {
                self.nodes[m].midptr = old as i32;
            } else {
                let m2 = self.root(self.s_min, self.s_max);
                self.nodes[m].midptr = m2 as i32;
                let middle2 = mid(&self.nodes[m2]);
                if (oh.s_end as i64) < middle2 {
                    self.nodes[m2].leftptr = old as i32;
                } else if (oh.s_off as i64) > middle2 {
                    self.nodes[m2].rightptr = old as i32;
                } else {
                    self.nodes[m2].midptr = old as i32;
                }
            }
        }
    }
}

/// Where an initial HSP's gapped extension starts: its context, the
/// context's start and length, its ungapped alignment as a context HSP (for
/// the tree), and the start point (q_off moved into the context, both moved
/// 3 bases right when the ungapped alignment reaches 8 past s_off).
struct Start {
    context: usize,
    cs: i32,
    clen: i32,
    tmp: Hsp,
    q_off: i32,
    s_off: i32,
}

fn start_of(q: &Query, ih: &InitHsp, greedy: bool) -> Start {
    let context = q.contexts.partition_point(|c| c.start as i32 <= ih.q_off) - 1;
    let cs = q.contexts[context].start as i32;
    let clen = q.contexts[context].len as i32;
    let (mut q_off, mut s_off) = (ih.q_off - cs, ih.s_off);
    let q_start = ih.q_start - cs;
    let tmp = Hsp { context: context as i32, score: ih.score, q_off: q_start, q_end: q_start + ih.length,
                    s_off: ih.s_start, s_end: ih.s_start + ih.length, q_gapped_start: 0, s_gapped_start: 0 };
    if greedy {
        // greedy starts at the middle of the ungapped alignment
        q_off = q_start + ih.length / 2;
        s_off = ih.s_start + ih.length / 2;
    } else if tmp.s_end >= s_off + 8 {
        s_off += 3;
        q_off += 3;
    }
    Start { context, cs, clen, tmp, q_off, s_off }
}

/// `BLAST_GetUngappedHSPList`: each initial HSP (sorted by
/// `compare_init`) as an HSP in its context (`BSearchContextInfo` on the
/// seed offset), the seed as its gapped start; stably sorted by score.
pub fn ungapped_hsps(q: &Query, inits: &[InitHsp]) -> Vec<Hsp> {
    let mut out: Vec<Hsp> = inits
        .iter()
        .map(|ih| {
            let context = q.contexts.partition_point(|c| c.start as i32 <= ih.q_off) - 1;
            let cs = q.contexts[context].start as i32;
            let q_start = ih.q_start - cs;
            Hsp { context: context as i32, score: ih.score, q_off: q_start, q_end: q_start + ih.length,
                  s_off: ih.s_start, s_end: ih.s_start + ih.length, q_gapped_start: ih.q_off - cs,
                  s_gapped_start: ih.s_off }
        })
        .collect();
    out.sort_by(cmp_score);
    out
}

/// The tree logic of `BLAST_GetGappedScore` over one subject's sorted
/// initial HSPs, resumable: `next` skips the initial HSPs an earlier HSP
/// contains and returns the next one to extend; `record` takes that
/// extension's result. Drivers may interleave many subjects' replays (the
/// wave scheduler), since each depends only on its own subject's HSPs.
struct Replay {
    tree: Tree,
    hsps: Vec<Hsp>,
    tries: Vec<Try>,
    at: usize,
    greedy: bool,
}

impl Replay {
    fn new(gp: &GappedParams, q: &Query, s_len: usize) -> Self {
        let qlen = q.blast_len() as i32;
        Replay { tree: Tree::new(qlen + 1, s_len as i32 + 1), hsps: Vec::new(), tries: Vec::new(), at: 0,
                 greedy: gp.greedy.is_some() }
    }

    /// The next initial HSP to extend (index, start), or None when done.
    fn next(&mut self, gp: &GappedParams, q: &Query, inits: &[InitHsp]) -> Option<(usize, Start)> {
        while self.at < inits.len() {
            let index = self.at;
            self.at += 1;
            let st = start_of(q, &inits[index], self.greedy);
            if !self.tree.contains(&self.hsps, &st.tmp, st.cs, gp.min_diag_separation) {
                return Some((index, st));
            }
        }
        None
    }

    /// The extension of `next`'s initial HSP: (score, q_start, q_stop,
    /// s_start, s_stop) and the start the try records and the HSP keeps as
    /// `gapped_start` (DP: the start; greedy: the aligner's seed estimate).
    fn record(&mut self, gp: &GappedParams, index: usize, st: &Start, ext: (i32, i32, i32, i32, i32),
              start: (i32, i32)) {
        let ((score, qs, qe, ss, se), (q_off, s_off)) = (ext, start);
        let context = st.context;
        let saved = score >= gp.cutoff[context];
        self.tries.push(Try { index: index as i32, context: context as i32, q_off, s_off, score,
                              q_start: qs, q_stop: qe, s_start: ss, s_stop: se, saved });
        if saved {
            self.hsps.push(Hsp { context: context as i32, score, q_off: qs, q_end: qe, s_off: ss, s_end: se,
                                 q_gapped_start: q_off, s_gapped_start: s_off });
            self.tree.add(&self.hsps, self.hsps.len() - 1, st.cs);
        }
    }

    fn finish(self) -> (Vec<Try>, Vec<Hsp>) {
        (self.tries, self.hsps)
    }
}

/// The tree logic over sorted initial HSPs in one go, each gapped
/// extension's result from `dp(index, start)` (see `Replay::record`).
fn replay(gp: &GappedParams, q: &Query, s_len: usize, inits: &[InitHsp],
          mut dp: impl FnMut(usize, &Start) -> ((i32, i32, i32, i32, i32), (i32, i32))) -> (Vec<Try>, Vec<Hsp>) {
    let mut r = Replay::new(gp, q, s_len);
    while let Some((index, st)) = r.next(gp, q, inits) {
        let (ext, start) = dp(index, &st);
        r.record(gp, index, &st, ext, start);
    }
    r.finish()
}

/// The gapped stage for one subject: `inits` are its saved ungapped
/// extensions in save order (sorted here). Returns the extensions performed
/// and the HSP list.
pub fn run_subject<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, sb: &[u8],
                                      inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    inits.sort_by(compare_init);
    if let Some(sc) = gp.greedy {
        return replay(gp, q, sb.len(), inits, |_, st| {
            let ctx = &q.buf[st.cs as usize + 1..(st.cs + st.clen) as usize + 1];
            let h = crate::greedy::greedy_gapped_alignment(ctx, sb, &sc, gp.x_dropoff, st.q_off, st.s_off);
            ((h.score, h.q_start, h.q_stop, h.s_start, h.s_stop), (h.q_seed, h.s_seed))
        });
    }
    replay(gp, q, sb.len(), inits, |_, st| {
        (dyn_prog::<STATS>(ws, gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score),
         (st.q_off, st.s_off))
    })
}

/// How far (query positions) a gapped extension from a seed on a subject of
/// `s_len` bases can reach on either side: the subject's length, plus the
/// most query bases gaps can add, since a cell is only explored while its
/// score is within the X-drop of the best (each subject base can earn at
/// most the largest match score; each inserted query base costs at least
/// gap_extend).
pub fn reach(gp: &GappedParams, s_len: usize) -> i64 {
    let maxpos = gp.dp[..4].iter().flat_map(|r| r[..4].iter()).copied().max().unwrap_or(0).max(1) as i64;
    let ge = gp.gap_extend.max(1) as i64;
    let s = s_len as i64 + 1;
    s + (s * maxpos + gp.x_dropoff.max(gp.gap_open + gp.gap_extend) as i64) / ge + 8
}

/// Experiment counter: groups formed by `run_subject_grouped`.
pub static GROUPS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// Initial HSPs (sorted) split into groups whose possible extents don't
/// overlap on the query; each group's members in sorted order.
pub fn groups(gp: &GappedParams, s_len: usize, inits: &[InitHsp]) -> Vec<Vec<usize>> {
    let r = reach(gp, s_len);
    // components over query intervals (concatenated coordinates)
    let mut order: Vec<usize> = (0..inits.len()).collect();
    order.sort_by_key(|&i| inits[i].q_start);
    let mut group = vec![0usize; inits.len()];
    let (mut g, mut hi) = (0usize, i64::MIN);
    for (k, &i) in order.iter().enumerate() {
        let (lo, top) = (inits[i].q_start as i64 - r, (inits[i].q_start + inits[i].length) as i64 + r);
        if k > 0 && lo > hi {
            g += 1;
        }
        hi = if k == 0 || lo > hi { top } else { hi.max(top) };
        group[i] = g;
    }
    let mut members: Vec<Vec<usize>> = vec![Vec::new(); if inits.is_empty() { 0 } else { g + 1 }];
    for i in 0..inits.len() {
        members[group[i]].push(i); // keeps sorted (BLAST) order within a group
    }
    members
}

/// Experiment: `run_subject` with the initial HSPs split into groups that
/// can't interact (their possible extents, `reach` around each ungapped
/// alignment, don't overlap on the query), each group replayed on its own
/// tree over the whole query range, and the results merged back into
/// BLAST's order. Should equal `run_subject` exactly.
pub fn run_subject_grouped(ws: &mut Workspace, gp: &GappedParams, q: &Query, sb: &[u8],
                           inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    inits.sort_by(compare_init);
    let members = groups(gp, sb.len(), inits);
    GROUPS.fetch_add(members.len() as u64, std::sync::atomic::Ordering::Relaxed);
    // (global init index, try, hsp)
    let mut tries: Vec<Try> = Vec::new();
    let mut kept: Vec<(i32, Hsp)> = Vec::new();
    for m in &members {
        let sub: Vec<InitHsp> = m.iter().map(|&i| inits[i]).collect();
        let (t, h) = replay(gp, q, sb.len(), &sub, |_, st| {
            (dyn_prog::<false>(ws, gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score),
             (st.q_off, st.s_off))
        });
        let mut hi = 0;
        for mut x in t {
            x.index = m[x.index as usize] as i32;
            if x.saved {
                kept.push((x.index, h[hi]));
                hi += 1;
            }
            tries.push(x);
        }
    }
    tries.sort_by_key(|t| t.index);
    kept.sort_by_key(|k| k.0);
    (tries, kept.into_iter().map(|k| k.1).collect())
}

/// `run_subject` on the reference DP (`dyn_prog_ref`), for measurements.
pub fn run_subject_ref<const STATS: bool>(ws: &mut Workspace, gp: &GappedParams, q: &Query, sb: &[u8],
                                          inits: &mut [InitHsp]) -> (Vec<Try>, Vec<Hsp>) {
    inits.sort_by(compare_init);
    replay(gp, q, sb.len(), inits, |_, st| {
        (dyn_prog_ref::<STATS>(ws, gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score),
         (st.q_off, st.s_off))
    })
}

/// The gapped stage for many subjects at once, with every initial HSP's DPs
/// run up front in SIMD lanes (`gapped_simd`); the tree logic then replays
/// per subject. About 1% of initial HSPs end up skipped by the tree, so
/// that much DP work is wasted. `subjects` pairs each subject's bases with
/// its initial HSPs (sorted here); results are in the same order.
pub fn run_subjects_simd(eng: &mut crate::gapped_simd::Engine, ws: &mut Workspace, gp: &GappedParams, q: &Query,
                         subjects: &mut [(&[u8], Vec<InitHsp>)]) -> Vec<(Vec<Try>, Vec<Hsp>)> {
    // every DP: (left task index, right task index or usize::MAX, ql, sl)
    let mut tasks = Vec::new();
    let mut slots = Vec::new();
    for (sb, inits) in subjects.iter_mut() {
        inits.sort_by(compare_init);
        for ih in inits.iter() {
            let st = start_of(q, ih, false);
            let (l, r, ql, sl) = DpTask::pair(gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score);
            let li = tasks.len();
            tasks.push(l);
            let ri = r.map_or(usize::MAX, |r| {
                tasks.push(r);
                tasks.len() - 1
            });
            slots.push((li, ri, ql, sl));
        }
    }
    let mut res = vec![(0, 0, 0); tasks.len()];
    crate::gapped_simd::run(eng, ws, gp, &tasks, &mut res);
    let mut out = Vec::with_capacity(subjects.len());
    let mut at = 0;
    for (sb, inits) in subjects.iter() {
        let slots = &slots[at..at + inits.len()];
        at += inits.len();
        out.push(replay(gp, q, sb.len(), inits, |index, st| {
            let (li, ri, ql, sl) = slots[index];
            let (left, qb, sbl) = res[li];
            let (right, q_stop, s_stop) = if ri == usize::MAX {
                (0, ql, sl)
            } else {
                let (r, qf, sf) = res[ri];
                (r, ql + qf, sl + sf)
            };
            ((left + right, ql - qb, q_stop, sl - sbl, s_stop), (st.q_off, st.s_off))
        }));
    }
    out
}

/// Wave scheduler counters: (rounds, rounds on lanes, extensions on
/// lanes, extensions on the scalar DP, initial HSPs skipped by the tree).
pub static WAVE_COUNTS: [std::sync::atomic::AtomicU64; 5] = [const { std::sync::atomic::AtomicU64::new(0) }; 5];

/// With `BLAST_RS_COUNTS` set, the wave scheduler's counters on stderr
/// (the path each round took).
pub fn report_wave_counts() {
    if std::env::var_os("BLAST_RS_COUNTS").is_none() {
        return;
    }
    let c: Vec<u64> = WAVE_COUNTS.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
    eprintln!("waves: {} rounds ({} on lanes), extensions {} on lanes + {} scalar, {} initial HSPs skipped",
              c[0], c[1], c[2], c[3], c[4]);
    let t: Vec<u64> = crate::traceback::TB_WAVE_COUNTS.iter().map(|x| x.load(std::sync::atomic::Ordering::Relaxed)).collect();
    eprintln!("traceback waves: {} rounds ({} on lanes), alignments {} on lanes + {} scalar", t[0], t[1], t[2], t[3]);
}

/// The gapped stage for many subjects at once (DP tasks only), in waves:
/// each round takes every subject's next initial HSP not contained in an
/// HSP it already has (`Replay::next`), runs those extensions together,
/// and records them. No DP is run that BLAST would skip. A round whose
/// tasks fill at least one SIMD register runs in lanes (`gapped_simd`),
/// a smaller one on the scalar DP; both are identical, so the choice (by
/// the CPU's lane count only) never changes the output. `subjects` pairs
/// each subject's bases with its initial HSPs (sorted here); results are
/// in the same order.
pub fn run_subjects_waves(eng: &mut crate::gapped_simd::Engine, ws: &mut Workspace, gp: &GappedParams, q: &Query,
                          subjects: &mut [(&[u8], Vec<InitHsp>)]) -> Vec<(Vec<Try>, Vec<Hsp>)> {
    use std::sync::atomic::Ordering::Relaxed;
    debug_assert!(gp.greedy.is_none());
    let lanes = crate::gapped_simd::lane_count(gp);
    let mut reps: Vec<Replay> = subjects
        .iter_mut()
        .map(|(sb, inits)| {
            inits.sort_by(compare_init);
            Replay::new(gp, q, sb.len())
        })
        .collect();
    // (subject, initial HSP index, start)
    let mut pending: Vec<(usize, usize, Start)> = Vec::new();
    for (k, r) in reps.iter_mut().enumerate() {
        if let Some((i, st)) = r.next(gp, q, &subjects[k].1) {
            pending.push((k, i, st));
        }
    }
    let mut tasks: Vec<DpTask> = Vec::new();
    let mut slots: Vec<(usize, usize, i32, i32)> = Vec::new();
    let mut res: Vec<(i32, i32, i32)> = Vec::new();
    let mut exts: Vec<(i32, i32, i32, i32, i32)> = Vec::new();
    let (mut rounds, mut lane_rounds, mut lane_exts, mut scalar_exts) = (0u64, 0u64, 0u64, 0u64);
    while !pending.is_empty() {
        rounds += 1;
        tasks.clear();
        slots.clear();
        exts.clear();
        for (k, _, st) in &pending {
            let sb = subjects[*k].0;
            let (l, r, ql, sl) = DpTask::pair(gp, q, st.cs as usize, st.clen, sb, st.q_off, st.s_off, st.tmp.score);
            let li = tasks.len();
            tasks.push(l);
            let ri = r.map_or(usize::MAX, |r| {
                tasks.push(r);
                tasks.len() - 1
            });
            slots.push((li, ri, ql, sl));
        }
        if tasks.len() >= lanes && lanes > 1 {
            lane_rounds += 1;
            lane_exts += pending.len() as u64;
            res.clear();
            res.resize(tasks.len(), (0, 0, 0));
            crate::gapped_simd::run(eng, ws, gp, &tasks, &mut res);
            for &(li, ri, ql, sl) in &slots {
                let (left, qb, sbl) = res[li];
                let (right, q_stop, s_stop) = if ri == usize::MAX {
                    (0, ql, sl)
                } else {
                    let (r, qf, sf) = res[ri];
                    (r, ql + qf, sl + sf)
                };
                exts.push((left + right, ql - qb, q_stop, sl - sbl, s_stop));
            }
        } else {
            scalar_exts += pending.len() as u64;
            for (k, _, st) in &pending {
                exts.push(dyn_prog::<false>(ws, gp, q, st.cs as usize, st.clen, subjects[*k].0, st.q_off, st.s_off,
                                            st.tmp.score));
            }
        }
        let mut next = Vec::with_capacity(pending.len());
        for ((k, i, st), ext) in pending.drain(..).zip(exts.iter()) {
            reps[k].record(gp, i, &st, *ext, (st.q_off, st.s_off));
            if let Some((i2, st2)) = reps[k].next(gp, q, &subjects[k].1) {
                next.push((k, i2, st2));
            }
        }
        pending = next;
    }
    let total: u64 = subjects.iter().map(|s| s.1.len() as u64).sum();
    WAVE_COUNTS[0].fetch_add(rounds, Relaxed);
    WAVE_COUNTS[1].fetch_add(lane_rounds, Relaxed);
    WAVE_COUNTS[2].fetch_add(lane_exts, Relaxed);
    WAVE_COUNTS[3].fetch_add(scalar_exts, Relaxed);
    WAVE_COUNTS[4].fetch_add(total - lane_exts - scalar_exts, Relaxed);
    reps.into_iter().map(Replay::finish).collect()
}

// ---- subject chunks: Blast_HSPListsMerge (subject split) ----

/// `s_BlastMergeTwoHSPs` (no traceback yet): fold `b` into `a` when an end
/// of `b` lies in `a`'s box (subject frames are always equal here).
fn merge_two(a: &mut Hsp, b: &Hsp, allow_gap: bool) -> bool {
    if !allow_gap && (a.s_off - b.s_off - a.q_off + b.q_off) != 0 {
        return false;
    }
    let inside = |q: i32, s: i32| a.q_off <= q && a.q_end >= q && a.s_off <= s && a.s_end >= s;
    if !(inside(b.q_off, b.s_off) || inside(b.q_end, b.s_end)) {
        return false;
    }
    let density = (a.score + b.score) as f64 * 1.0 / ((a.q_end - a.q_off) + (b.q_end - b.q_off)) as f64;
    a.q_off = a.q_off.min(b.q_off);
    a.s_off = a.s_off.min(b.s_off);
    a.q_end = a.q_end.max(b.q_end);
    a.s_end = a.s_end.max(b.s_end);
    if b.score > a.score {
        a.q_gapped_start = b.q_gapped_start;
        a.s_gapped_start = b.s_gapped_start;
        a.score = b.score;
    }
    a.score = ((density * (a.q_end - a.q_off) as f64) as i32).max(a.score);
    true
}

/// What carries an [`Hsp`] through the list merges: the bare HSP, or the
/// engine's HSP with its preliminary e-value (which a merge leaves as is).
pub trait HspCarrier {
    fn hsp(&self) -> &Hsp;
    fn hsp_mut(&mut self) -> &mut Hsp;
}

impl HspCarrier for Hsp {
    fn hsp(&self) -> &Hsp {
        self
    }
    fn hsp_mut(&mut self) -> &mut Hsp {
        self
    }
}

/// Which sequence was split (`Blast_HSPListsMerge`'s `contexts_per_query`).
#[derive(Clone, Copy, Debug)]
pub enum Split {
    /// a subject chunk starting at `split`; `overlap` 0 for the first chunk,
    /// else 100
    Subject { split: i32, overlap: i32 },
    /// a query chunk: per strand (`context % 2`) the split point, −1 when
    /// that strand has none; the chunk overlap
    Query { sp: [i32; 2], overlap: i32 },
}

/// `Blast_HSPListsMerge` with `hsp_num_max` unlimited: HSPs in the overlap
/// strip are moved to the front of both lists (swap partition, not
/// stable), pairs of one context whose end and start diagonals are within
/// 10 are merged into the old HSP (`s_BlastMergeTwoHSPs`), the surviving
/// new HSPs appended, and the list re-sorted by score when unsorted.
///
/// A split query's strip depends on the strand: old plus HSPs ending past
/// the split point, old minus ones starting before split + overlap, and the
/// reverse for the new list; on the minus strand the new HSP's end diagonal
/// meets the old one's start diagonal.
pub fn merge_hsp_lists<T: HspCarrier>(combined: &mut Option<Vec<T>>, mut new: Vec<T>, split: Split,
                                      allow_gap: bool) {
    if new.is_empty() {
        return;
    }
    let Some(comb) = combined.as_mut() else {
        *combined = Some(new);
        return;
    };
    let (old_in, new_in): (Box<dyn Fn(&Hsp) -> bool>, Box<dyn Fn(&Hsp) -> bool>) = match split {
        Split::Subject { split, overlap } => {
            (Box::new(move |h| h.s_end > split), Box::new(move |h| h.s_off < split + overlap))
        }
        Split::Query { sp, overlap } => (
            Box::new(move |h| {
                let p = sp[(h.context % 2) as usize];
                p >= 0 && if h.context % 2 == 0 { h.q_end > p } else { h.q_off < p + overlap }
            }),
            Box::new(move |h| {
                let p = sp[(h.context % 2) as usize];
                p >= 0 && if h.context % 2 == 1 { h.q_end > p } else { h.q_off < p + overlap }
            }),
        ),
    };
    let mut n1 = 0;
    for i in 0..comb.len() {
        if old_in(comb[i].hsp()) {
            comb.swap(n1, i);
            n1 += 1;
        }
    }
    let mut n2 = 0;
    for i in 0..new.len() {
        if new_in(new[i].hsp()) {
            new.swap(n2, i);
            n2 += 1;
        }
    }
    if n1 > 0 && n2 > 0 {
        let minus_swaps = matches!(split, Split::Query { .. });
        let mut alive = vec![true; new.len()];
        for i in 0..n1 {
            for j in 0..n2 {
                let (a, b) = (*comb[i].hsp(), *new[j].hsp());
                if !alive[j] || a.context != b.context {
                    continue;
                }
                let (end_diag, start_diag) = if minus_swaps && a.context % 2 == 1 {
                    (b.q_end - b.s_end, a.q_off - a.s_off)
                } else {
                    (a.q_end - a.s_end, b.q_off - b.s_off)
                };
                if (end_diag - start_diag).abs() < 10 && merge_two(comb[i].hsp_mut(), &b, allow_gap) {
                    alive[j] = false;
                }
            }
        }
        let mut k = alive.iter();
        new.retain(|_| *k.next().unwrap());
    }
    append_hsp_lists(comb, new);
}

/// `s_BlastHSPListsCombineByScore` with everything kept (as
/// `Blast_HSPListAppend` and the merge end): append, then a stable score
/// sort when unsorted.
pub fn append_hsp_lists<T: HspCarrier>(comb: &mut Vec<T>, new: Vec<T>) {
    comb.extend(new);
    if comb.windows(2).any(|w| cmp_score(w[0].hsp(), w[1].hsp()) == Ordering::Greater) {
        comb.sort_by(|a, b| cmp_score(a.hsp(), b.hsp()));
    }
}

/// A subject chunk's HSP list (already purged, sorted, and shifted to
/// subject coordinates) merged into the running list: [`merge_hsp_lists`]
/// for a split subject.
pub fn merge_subject_chunk(combined: &mut Option<Vec<Hsp>>, new: Vec<Hsp>, split: i32, overlap: i32,
                           allow_gap: bool) {
    merge_hsp_lists(combined, new, Split::Subject { split, overlap }, allow_gap);
}
