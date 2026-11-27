//! Many gapped X-drop DPs at once, one per SIMD lane. Each lane runs the
//! scalar recurrence of `s_BlastAlignPackedNucl` (`gapped::align`) for its
//! own DP, so the results match the scalar code.
//!
//! Layout. Each sweep advances every lane by one row (one subject base).
//! Cell (row a, column b) lives at diagonal index `i = b - a + c`, with `c`
//! chosen per lane so the bands overlap. Memory is interleaved
//! `[i][lane]`, so a sweep walks the union of the bands with contiguous
//! loads and stores. Row a reads the previous row's cell b at `i + 1` and
//! writes it at `i`, in place. A cell the row does not rewrite (BLAST keeps
//! a failing cell's best_gap) is copied over from `i + 1`.
//!
//! Scores. Cell (a, b) scores `dp[s][q(b)]`, s being the row's subject base.
//! Each lane streams the 4 candidate scores per column at `p = b + k`, with
//! `k` chosen so that `p = i + t` at sweep t, and picks its row's plane
//! with masks. Subject bases are streamed the same way. This avoids
//! gathers and needs only add, sub, max, compare and blend.
//!
//! Both buffers are power-of-two rings, so only the width of the union of
//! bands matters. Positions are periodically shifted back toward 0 by a
//! multiple of the ring sizes. A lane that strays from the group is
//! re-centred, and a DP whose band gets too wide for the ring is finished
//! by the scalar code.
//!
//! Widths. The per-cell loop runs on i32 lanes, or on saturating i16 lanes
//! when the scores allow. Row ends always run on i32. The i16 loop gives
//! the same results as i32 because:
//! - A live value (one that can pass the X-drop test, or a gap from such a
//!   cell) lies in [best - x - goe, best + maxpos]. A DP runs in i16 only if
//!   x + max(goe, maxpos) < 32767, and is handed to the scalar DP once best
//!   exceeds 32767 - maxpos - 1, so live values never saturate.
//! - Any other value is below best - x in both widths. Saturation pins it at
//!   -32768, only a match score is ever added to it, and -32768 + maxpos is
//!   still below best - x. Such a cell fails in both widths and stores
//!   MININT, so it is only ever read through a max with live values.
//! - BLAST's sentinel column score (-2^30) only reaches column n + 1, which
//!   no DP computes.
//!
//! Traceback. `run_tb` runs traceback's `ALIGN_EX` DPs on the same engine,
//! with the query as rows and the subject as columns. Each cell also yields
//! ALIGN_EX's script byte, stored per sweep interleaved `[i][lane]`. A
//! finished lane walks back from its best cell over its bytes, and blocks
//! no active lane can still read are freed. The score planes cover A/C/G/T
//! rows only, so a row on an ambiguity code sends its DP to the scalar code.

use crate::extend::gapped::{DpTask, GappedParams, QSrc, SrcAt, Workspace};
use crate::extend::edit::{OP_DEL, OP_INS, OP_SUB, Prelim, SCRIPT_EXTEND_GAP_A, SCRIPT_EXTEND_GAP_B};

const MININT: i32 = i32::MIN / 2;
/// best_i before a row's first improvement. REBASE keeps real positions
/// far from it.
const NO_POS: i32 = -32768;
/// Cells per lane, a power-of-two ring over i. Traceback uses twice this
/// for its larger X-drop. The score stream ring is twice as long. A lane's
/// band, plus one cell past its end, may be up to W/2 - 8 wide, which keeps
/// the union of bands below the ring size.
const W: usize = 256;
/// Re-centre a lane when its band centre is this far from the group's.
const RECENTER: i32 = 8;
/// Subject-base stream ring size, in sweeps.
const SR: usize = 32;
/// Query columns and subject rows streamed ahead per top-up.
const AHEAD: i32 = 16;
/// Shift positions back once the group centre is this far from 0.
const REBASE: i32 = 4096;

/// Cell or stream element, i32 or i16. Conversion to i16 clamps.
pub trait Elem: Copy + Default {
    fn from_i32(v: i32) -> Self;
    fn to_i32(self) -> i32;
    /// The engine's (best, gap, score stream, subject stream) buffers.
    fn bufs(e: &mut Engine) -> (&mut Vec<Self>, &mut Vec<Self>, &mut Vec<Self>, &mut Vec<Self>);
}

impl Elem for i32 {
    #[inline(always)]
    fn from_i32(v: i32) -> Self {
        v
    }
    #[inline(always)]
    fn to_i32(self) -> i32 {
        self
    }
    fn bufs(e: &mut Engine) -> (&mut Vec<i32>, &mut Vec<i32>, &mut Vec<i32>, &mut Vec<i32>) {
        (&mut e.b32, &mut e.g32, &mut e.st32, &mut e.sb32)
    }
}

impl Elem for i16 {
    #[inline(always)]
    fn from_i32(v: i32) -> Self {
        v.clamp(i16::MIN as i32, i16::MAX as i32) as i16
    }
    #[inline(always)]
    fn to_i32(self) -> i32 {
        self as i32
    }
    fn bufs(e: &mut Engine) -> (&mut Vec<i16>, &mut Vec<i16>, &mut Vec<i16>, &mut Vec<i16>) {
        (&mut e.b16, &mut e.g16, &mut e.st16, &mut e.sb16)
    }
}

/// Vector operations the per-cell loop needs. On i16 lanes, add and sub
/// saturate.
pub trait Lanes: Copy {
    type E: Elem;
    type M: Copy;
    const N: usize;
    /// Clamped to the element type.
    unsafe fn splat(v: i32) -> Self;
    unsafe fn load(p: *const Self::E) -> Self;
    unsafe fn store(self, p: *mut Self::E);
    /// Loads N i32 values, clamped to the element type.
    unsafe fn from_i32s(p: *const i32) -> Self;
    unsafe fn to_i32s(self, p: *mut i32);
    unsafe fn add(self, o: Self) -> Self;
    unsafe fn sub(self, o: Self) -> Self;
    unsafe fn max(self, o: Self) -> Self;
    unsafe fn gt(self, o: Self) -> Self::M;
    unsafe fn eq(self, o: Self) -> Self::M;
    unsafe fn ge(self, o: Self) -> Self::M;
    unsafe fn and(a: Self::M, b: Self::M) -> Self::M;
    /// a & !b.
    unsafe fn andnot(a: Self::M, b: Self::M) -> Self::M;
    /// m ? b : a, per lane.
    unsafe fn blend(m: Self::M, a: Self, b: Self) -> Self;
    unsafe fn inc_mask(self, m: Self::M) -> Self;
    unsafe fn and_bits(self, bits: i32) -> Self::M;
    unsafe fn sel(m: Self::M, v: Self) -> Self;
    /// Stores N bytes; values must be in 0..=127.
    unsafe fn store_bytes(self, p: *mut u8);
}

/// i32 lanes with the extra operations the row ends need.
pub trait RowLanes: Lanes<E = i32> {
    unsafe fn or(a: Self::M, b: Self::M) -> Self::M;
    /// Bit L is set when lane L of the mask is.
    unsafe fn bits(m: Self::M) -> u32;
    /// Arithmetic shift right by 1.
    unsafe fn half(self) -> Self;
}

/// Two i32 vectors used as one, for the row ends of an i16 loop.
#[derive(Clone, Copy)]
pub struct Double<V>(V, V);

impl<V: RowLanes> Lanes for Double<V> {
    type E = i32;
    type M = (V::M, V::M);
    const N: usize = 2 * V::N;
    #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Double(V::splat(v), V::splat(v)) } }
    #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Double(V::load(p), V::load(p.add(V::N))) } }
    #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { self.0.store(p); self.1.store(p.add(V::N)) } }
    #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self { unsafe { Self::load(p) } }
    #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) { unsafe { self.store(p) } }
    #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Double(self.0.add(o.0), self.1.add(o.1)) } }
    #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Double(self.0.sub(o.0), self.1.sub(o.1)) } }
    #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Double(self.0.max(o.0), self.1.max(o.1)) } }
    #[inline(always)] unsafe fn gt(self, o: Self) -> Self::M { unsafe { (self.0.gt(o.0), self.1.gt(o.1)) } }
    #[inline(always)] unsafe fn eq(self, o: Self) -> Self::M { unsafe { (self.0.eq(o.0), self.1.eq(o.1)) } }
    #[inline(always)] unsafe fn ge(self, o: Self) -> Self::M { unsafe { (self.0.ge(o.0), self.1.ge(o.1)) } }
    #[inline(always)] unsafe fn and(a: Self::M, b: Self::M) -> Self::M { unsafe { (V::and(a.0, b.0), V::and(a.1, b.1)) } }
    #[inline(always)] unsafe fn andnot(a: Self::M, b: Self::M) -> Self::M { unsafe { (V::andnot(a.0, b.0), V::andnot(a.1, b.1)) } }
    #[inline(always)] unsafe fn blend(m: Self::M, a: Self, b: Self) -> Self { unsafe { Double(V::blend(m.0, a.0, b.0), V::blend(m.1, a.1, b.1)) } }
    #[inline(always)] unsafe fn inc_mask(self, m: Self::M) -> Self { unsafe { Double(self.0.inc_mask(m.0), self.1.inc_mask(m.1)) } }
    #[inline(always)] unsafe fn and_bits(self, bits: i32) -> Self::M { unsafe { (self.0.and_bits(bits), self.1.and_bits(bits)) } }
    #[inline(always)] unsafe fn sel(m: Self::M, v: Self) -> Self { unsafe { Double(V::sel(m.0, v.0), V::sel(m.1, v.1)) } }
    #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { self.0.store_bytes(p); self.1.store_bytes(p.add(V::N)) } }
}

impl<V: RowLanes> RowLanes for Double<V> {
    #[inline(always)] unsafe fn or(a: Self::M, b: Self::M) -> Self::M { unsafe { (V::or(a.0, b.0), V::or(a.1, b.1)) } }
    #[inline(always)] unsafe fn bits(m: Self::M) -> u32 { unsafe { V::bits(m.0) | V::bits(m.1) << V::N } }
    #[inline(always)] unsafe fn half(self) -> Self { unsafe { Double(self.0.half(), self.1.half()) } }
}

/// Per-lane state for the row ends. Values the sweep reads as vectors live
/// in separate per-lane arrays.
#[derive(Clone, Copy)]
struct Lane {
    task: usize,
    active: bool,
    /// Cell (a, b) is at i = b - a + c, its column's scores at p = b + k.
    c: i32,
    k: i32,
}

/// Buffers kept between calls.
#[derive(Default)]
pub struct Engine {
    b32: Vec<i32>,
    g32: Vec<i32>,
    st32: Vec<i32>,
    sb32: Vec<i32>,
    b16: Vec<i16>,
    g16: Vec<i16>,
    st16: Vec<i16>,
    sb16: Vec<i16>,
    /// Traceback script bytes per sweep, interleaved `[i][lane]`, and per lane
    /// the global index of each row's column 0, so cell (a, b) is at
    /// `rows[a - 1] + b * lanes`.
    tr: Vec<u8>,
    tr_rows: Vec<Vec<i64>>,
    /// Per-round results and edit scripts for `traceback::list::traceback_waves`,
    /// reused across rounds and calls. 36 bytes per DP of the largest round;
    /// freed when a call's largest round uses under a quarter of it.
    pub(crate) tb_out: Vec<(i32, i32, i32)>,
    pub(crate) tb_edits: Vec<crate::extend::edit::Prelim>,
    /// (vector steps, sweeps, re-centrings, evictions). Only counted with
    /// the `kstats` feature.
    pub counts: (u64, u64, u64, u64),
}

/// Whether the scoring allows the i16 loop. `run_lanes` also checks x per
/// DP and moves DPs whose best grows too large to the scalar DP.
pub fn fits_i16(gp: &GappedParams) -> bool {
    let goe = gp.gap_open + gp.gap_extend;
    goe < 8192 && maxpos(gp) < 8192
}

/// Largest match score, at least 0.
fn maxpos(gp: &GappedParams) -> i32 {
    gp.dp[..4].iter().flat_map(|r| r[..15].iter()).copied().max().unwrap_or(0).max(0)
}

/// Per backend, the gapped-stage entry `run_*`, which evicts to the
/// reference DP, and the traceback entry `tb_*`, which fills `edits` and
/// evicts to `fallback`.
macro_rules! backends {
    ($($feat:literal: $run:ident, $tb:ident = $r:ty, $k:ty;)*) => {$(
        #[target_feature(enable = $feat)]
        pub unsafe fn $run<S: SrcAt>(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask<S>],
                                     out: &mut [(i32, i32, i32)]) {
            unsafe { run_lanes::<$r, $k, false, S>(eng, gp, tasks, out, &mut [], &mut |tk, _| tk.run_ref(ws, gp)) }
        }

        #[target_feature(enable = $feat)]
        pub unsafe fn $tb(eng: &mut Engine, gp: &GappedParams, tasks: &[DpTask], out: &mut [(i32, i32, i32)],
                          edits: &mut [Prelim],
                          fallback: &mut impl FnMut(&DpTask, Option<&mut Prelim>) -> (i32, i32, i32)) {
            unsafe { run_lanes::<$r, $k, true, QSrc>(eng, gp, tasks, out, edits, fallback) }
        }
    )*};
}

/// Runs `tasks` and writes (best score, b letters, a letters) to `out`,
/// using the widest SIMD available, or the scalar DP if there is none.
pub fn run<S: SrcAt>(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask<S>],
                     out: &mut [(i32, i32, i32)]) {
    assert_eq!(tasks.len(), out.len());
    let narrow = fits_i16(gp);
    // SAFETY: each backend runs only when its features are detected, and the
    // task pointers are valid per DpTask's contract.
    unsafe {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
                return if narrow { x86::run_avx512_16(eng, ws, gp, tasks, out) } else { x86::run_avx512(eng, ws, gp, tasks, out) };
            }
            if std::is_x86_feature_detected!("avx2") {
                return if narrow { x86::run_avx2_16(eng, ws, gp, tasks, out) } else { x86::run_avx2(eng, ws, gp, tasks, out) };
            }
            if std::is_x86_feature_detected!("sse4.1") {
                return if narrow { x86::run_sse41_16(eng, ws, gp, tasks, out) } else { x86::run_sse41(eng, ws, gp, tasks, out) };
            }
        }
        #[cfg(target_arch = "aarch64")]
        {
            return if narrow { neon::run_neon_16(eng, ws, gp, tasks, out) } else { neon::run_neon(eng, ws, gp, tasks, out) };
        }
        #[allow(unreachable_code)]
        for (t, o) in tasks.iter().zip(out.iter_mut()) {
            *o = t.run_ref(ws, gp);
        }
    }
}

/// Traceback DPs (`ALIGN_EX`). Like `run`, but `gp.dp` is read as
/// `m[a][b]` with rows from `tasks[k].s` and columns from `tasks[k].q`,
/// and each DP's traceback is appended to the empty `edits[k]`. DPs the
/// lanes cannot finish (ambiguity code, band too wide, score too large for
/// i16) go to `fallback`, which must produce both score and edits.
pub fn run_tb(eng: &mut Engine, gp: &GappedParams, tasks: &[DpTask], out: &mut [(i32, i32, i32)], edits: &mut [Prelim],
              fallback: &mut impl FnMut(&DpTask, Option<&mut Prelim>) -> (i32, i32, i32)) {
    assert!(tasks.len() == out.len() && tasks.len() == edits.len());
    let narrow = fits_i16(gp);
    // SAFETY: as in `run`.
    unsafe {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
                return if narrow { x86::tb_avx512_16(eng, gp, tasks, out, edits, fallback) }
                       else { x86::tb_avx512(eng, gp, tasks, out, edits, fallback) };
            }
            if std::is_x86_feature_detected!("avx2") {
                return if narrow { x86::tb_avx2_16(eng, gp, tasks, out, edits, fallback) }
                       else { x86::tb_avx2(eng, gp, tasks, out, edits, fallback) };
            }
            if std::is_x86_feature_detected!("sse4.1") {
                return if narrow { x86::tb_sse41_16(eng, gp, tasks, out, edits, fallback) }
                       else { x86::tb_sse41(eng, gp, tasks, out, edits, fallback) };
            }
        }
        #[cfg(target_arch = "aarch64")]
        {
            return if narrow { neon::tb_neon_16(eng, gp, tasks, out, edits, fallback) }
                   else { neon::tb_neon(eng, gp, tasks, out, edits, fallback) };
        }
    }
    #[allow(unreachable_code)]
    for ((t, o), ed) in tasks.iter().zip(out.iter_mut()).zip(edits.iter_mut()) {
        *o = fallback(t, Some(ed));
    }
}

/// DPs per register in `run`'s per-cell loop on this CPU, 1 without SIMD.
pub fn lane_count(gp: &GappedParams) -> usize {
    let narrow = fits_i16(gp);
    #[cfg(target_arch = "x86_64")]
    {
        let n = if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
            16
        } else if std::is_x86_feature_detected!("avx2") {
            8
        } else if std::is_x86_feature_detected!("sse4.1") {
            4
        } else {
            return 1;
        };
        return if narrow { 2 * n } else { n };
    }
    #[cfg(target_arch = "aarch64")]
    {
        return if narrow { 8 } else { 4 };
    }
    #[allow(unreachable_code)]
    {
        let _ = narrow;
        1
    }
}

/// Name of the backend `run` uses for i16-capable parameters.
pub fn backend() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
            return "avx512 (i16)";
        }
        if std::is_x86_feature_detected!("avx2") {
            return "avx2 (i16)";
        }
        if std::is_x86_feature_detected!("sse4.1") {
            return "sse4.1 (i16)";
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        return "neon (i16)";
    }
    #[allow(unreachable_code)]
    "scalar"
}

/// Counting code compiles away unless the `kstats` feature is on.
pub const COUNTING: bool = cfg!(feature = "kstats");

/// Calls `f` for each set bit, lowest first.
#[inline(always)]
fn each_bit(mut bits: u32, mut f: impl FnMut(usize)) {
    while bits != 0 {
        f(bits.trailing_zeros() as usize);
        bits &= bits - 1;
    }
}

/// The engine. The per-cell loop runs on `K` lanes and the row ends on `R`
/// (i32) lanes, with the same lane count.
#[inline(always)]
unsafe fn run_lanes<R: RowLanes, K: Lanes, const TB: bool, S: SrcAt>(
    eng: &mut Engine, gp: &GappedParams, tasks: &[DpTask<S>], out: &mut [(i32, i32, i32)], edits: &mut [Prelim],
    fallback: &mut impl FnMut(&DpTask<S>, Option<&mut Prelim>) -> (i32, i32, i32)) {
    // SAFETY: cell and stream indexes are masked to the ring sizes, and task
    // pointers are valid per DpTask's contract.
    unsafe {
    assert_eq!(R::N, K::N);
    assert!(!TB || edits.len() == tasks.len());
    let n_l = K::N;
    // Traceback has a larger X-drop, so wider bands.
    let wsz = if TB { 2 * W } else { W };
    let ssz = 2 * wsz;
    let max_band = wsz as i32 / 2 - 8;
    let ri = |i: i32| (i as u32 as usize) & (wsz - 1);
    let rp = |p: i32| (p as u32 as usize) & (ssz - 1);
    let mut tr = std::mem::take(&mut eng.tr);
    let mut tr_rows = std::mem::take(&mut eng.tr_rows);
    tr.clear();
    tr_rows.resize_with(n_l, Vec::new);
    tr_rows.iter_mut().for_each(Vec::clear);
    let mut tr_dropped = 0i64;
    let mut tr_start = vec![0i64; n_l];
    let mut amb_a = vec![0i32; n_l];
    let full = if n_l == 32 { u32::MAX } else { (1u32 << n_l) - 1 };
    let (ge, goe) = (gp.gap_extend, gp.gap_open + gp.gap_extend);
    // i16 limits on a DP's X-drop on entry and on its best score.
    let narrow = size_of::<K::E>() == 2;
    let mp = maxpos(gp);
    let (x_lim, best_lim) = if narrow { (32766 - goe.max(mp), 32766 - mp) } else { (i32::MAX, i32::MAX) };
    let e = K::E::from_i32;
    {
        let (b, g, st, sb) = K::E::bufs(eng);
        b.clear();
        b.resize(wsz * n_l, e(MININT));
        g.clear();
        g.resize(wsz * n_l, e(MININT));
        st.clear();
        st.resize(ssz * 4 * n_l, e(0));
        sb.clear();
        sb.resize(SR * n_l, e(0));
    }
    let (b, g, st, sb) = K::E::bufs(eng);
    let (mb, mg, st, sr) = (b.as_mut_ptr(), g.as_mut_ptr(), st.as_mut_ptr(), sb.as_mut_ptr());
    let dp = &gp.dp;
    let idle = Lane { task: 0, active: false, c: 0, k: 0 };
    let mut lanes = vec![idle; n_l];
    // Per-lane arrays, loaded as vectors in the sweep and row end. The band
    // is [lo, hi) in i, (MAX, MIN) when idle. off = a - c, so column = i + off.
    // nlim = n - off, so b_size <= n becomes hi <= nlim. ml = m - a rows left.
    // aoff/boff is the best cell. act is -1 when active. filled and srow
    // count the query columns and subject rows streamed so far.
    let arr = || vec![0i32; n_l];
    let (mut lo_a, mut hi_a) = (vec![i32::MAX; n_l], vec![i32::MIN; n_l]);
    let (mut x_a, mut best_a, mut a_a, mut off_a, mut nlim_a, mut ml_a) = (arr(), arr(), arr(), arr(), arr(), arr());
    let (mut aoff_a, mut boff_a, mut act_a, mut filled_a, mut srow_a) = (arr(), arr(), arr(), arr(), arr());
    // Sweep outputs: row-best position, last passing cell, gap row, first_b.
    let (mut bi_a, mut last_a, mut grow_a, mut first_a) = (arr(), arr(), arr(), arr());
    let (mut t1, mut t2) = (arr(), arr());
    let mut next = 0usize;
    let (mut t, mut g) = (0i32, 0i32);
    let (mut steps, mut sweeps, mut recenters, mut evictions) = (0u64, 0u64, 0u64, 0u64);

    let cell = |i: i32, l: usize| ri(i) * n_l + l;
    // Streams query columns [from, to) of lane li into the score stream.
    let fill = |tk: &DpTask<S>, k: i32, li: usize, from: i32, to: i32| {
        for b in from..to {
            let code = tk.q.at(b as isize) as usize;
            let p = rp(b + k) * 4 * n_l + li;
            *st.add(p) = e(dp[0][code]);
            *st.add(p + n_l) = e(dp[1][code]);
            *st.add(p + 2 * n_l) = e(dp[2][code]);
            *st.add(p + 3 * n_l) = e(dp[3][code]);
        }
    };
    // Streams subject rows [from, to) of lane li. Row `a` runs at sweep `ta`.
    let fill_rows = |tk: &DpTask<S>, li: usize, a: i32, ta: i32, from: i32, to: i32| {
        tk.s.each(from, to, |r, c| {
            *sr.add(((ta + r - a) as usize & (SR - 1)) * n_l + li) = e(c as i32);
        });
    };

    loop {
        // Refill idle lanes, placed at the group's mean band centre.
        let mut act_bits = full & !lanes.iter().enumerate().fold(0u32, |b, (li, l)| b | ((!l.active as u32) << li));
        if act_bits != full && next < tasks.len() {
            let (mut sum, mut cnt) = (0i64, 0i64);
            each_bit(act_bits, |li| {
                sum += ((lo_a[li] + hi_a[li]) >> 1) as i64;
                cnt += 1;
            });
            for li in 0..n_l {
                while !lanes[li].active && next < tasks.len() {
                    let (ti, tk) = (next, tasks[next]);
                    next += 1;
                    if tk.n <= 0 || tk.m <= 0 {
                        out[ti] = (0, 0, 0);
                        continue;
                    }
                    let x = tk.x.max(goe);
                    // Row 0's b_size, as in align.
                    let mut b_size = 1;
                    let mut sc = -goe;
                    while b_size <= tk.n && sc >= -x {
                        sc -= ge;
                        b_size += 1;
                    }
                    if b_size + 1 > max_band || x > x_lim {
                        out[ti] = fallback(&tk, edits.get_mut(ti));
                        if COUNTING { evictions += 1; }
                        continue;
                    }
                    let gc = if cnt > 0 { (sum / cnt) as i32 } else { g };
                    let c = gc - ((b_size - 2) >> 1);
                    *mb.add(cell(c, li)) = e(0);
                    *mg.add(cell(c, li)) = e(-goe);
                    let mut sc = -goe;
                    for b in 1..b_size {
                        *mb.add(cell(b + c, li)) = e(sc);
                        *mg.add(cell(b + c, li)) = e(sc - goe);
                        sc -= ge;
                    }
                    let k = c + t - 1;
                    let filled = (b_size + AHEAD).min(tk.n + 1);
                    fill(&tk, k, li, 0, filled);
                    let srow = (1 + AHEAD).min(tk.m);
                    fill_rows(&tk, li, 1, t, 1, srow + 1);
                    let (lo, hi) = (c - 1, b_size - 1 + c);
                    (lo_a[li], hi_a[li], x_a[li], best_a[li], filled_a[li], srow_a[li]) = (lo, hi, x, 0, filled, srow);
                    (a_a[li], off_a[li], nlim_a[li], ml_a[li], aoff_a[li], boff_a[li], act_a[li]) =
                        (1, 1 - c, tk.n - (1 - c), tk.m - 1, 0, 0, -1);
                    sum += ((lo + hi) >> 1) as i64;
                    cnt += 1;
                    lanes[li] = Lane { task: ti, active: true, c, k };
                    act_bits |= 1 << li;
                }
            }
        }
        if act_bits == 0 {
            break;
        }
        // Free script blocks no active lane can still read.
        if TB {
            let mut lo = tr_dropped + tr.len() as i64;
            each_bit(act_bits, |li| {
                if !tr_rows[li].is_empty() {
                    lo = lo.min(tr_start[li]);
                }
            });
            let k = (lo - tr_dropped) as usize;
            if k >= 1 << 16 && 2 * k >= tr.len() {
                tr.drain(..k);
                tr_dropped = lo;
            }
        }

        // Keep positions small. Shifting by a multiple of the ring size
        // leaves every ring slot where it is.
        if g.abs() > REBASE {
            let d = g.div_euclid(ssz as i32) * ssz as i32;
            each_bit(act_bits, |li| {
                lo_a[li] -= d;
                hi_a[li] -= d;
                off_a[li] += d;
                nlim_a[li] -= d;
                lanes[li].c -= d;
                lanes[li].k -= d;
            });
            g -= d;
        }

        // The sweep computes row a of every active lane. Idle bands are empty.
        let (mut imin, mut imax) = (i32::MAX, i32::MIN);
        for li in 0..n_l {
            imin = imin.min(lo_a[li]);
            imax = imax.max(hi_a[li]);
        }
        // Traceback: allocate this sweep's script block, record each lane's
        // row in it, and flag rows on an ambiguity code for eviction.
        let blk = tr.len();
        let mut tp = std::ptr::null_mut::<u8>();
        if TB {
            tr.resize(blk + (imax - imin) as usize * n_l, 0);
            tp = tr.as_mut_ptr().add(blk);
            let slot = (t as usize & (SR - 1)) * n_l;
            each_bit(act_bits, |li| {
                let g0 = tr_dropped + blk as i64;
                if tr_rows[li].is_empty() {
                    tr_start[li] = g0;
                }
                tr_rows[li].push(g0 + li as i64 - (off_a[li] as i64 + imin as i64) * n_l as i64);
                amb_a[li] = if (*sr.add(slot + li)).to_i32() >= 4 { -1 } else { 0 };
            });
        }
        let lo_v = K::from_i32s(lo_a.as_ptr());
        let hi_v = K::from_i32s(hi_a.as_ptr());
        let x_v = K::from_i32s(x_a.as_ptr());
        let s_v = K::load(sr.add((t as usize & (SR - 1)) * n_l));
        // Score plane s = 2 * bit1 + bit0 of the row's subject base.
        let bit0 = s_v.and_bits(1);
        let bit1 = s_v.and_bits(2);
        let (ge_v, goe_v, minint, one) = (K::splat(ge), K::splat(goe), K::splat(MININT), K::splat(1));
        let (k3, k_ea, k_eb) = (K::splat(OP_SUB as i32), K::splat(SCRIPT_EXTEND_GAP_A as i32),
                                K::splat(SCRIPT_EXTEND_GAP_B as i32));
        let mut best = K::from_i32s(best_a.as_ptr());
        let mut score = minint;
        let mut grow = minint;
        let mut last = lo_v;
        let mut locur = lo_v;
        let mut best_i = K::splat(NO_POS);
        let mut iv = K::splat(imin);
        for i in imin..imax {
            let act = K::and(iv.ge(lo_v), hi_v.gt(iv));
            let pp = st.add(rp(i + t) * 4 * n_l);
            let sc = K::blend(bit1, K::blend(bit0, K::load(pp), K::load(pp.add(n_l))),
                              K::blend(bit0, K::load(pp.add(2 * n_l)), K::load(pp.add(3 * n_l))));
            let (up, up1) = (ri(i) * n_l, ri(i + 1) * n_l);
            let cb = K::load(mb.add(up1));
            let cg = K::load(mg.add(up1));
            let nxt = cb.add(sc);
            // Lanes outside their band keep `score` unchanged.
            let cell_sc = score.max(cg).max(grow);
            let fail = best.sub(cell_sc).gt(x_v);
            let pass = K::andnot(act, fail);
            let actfail = K::and(act, fail);
            locur = locur.inc_mask(K::and(actfail, iv.eq(locur)));
            let newbest = K::and(pass, cell_sc.gt(best));
            best = K::blend(newbest, best, cell_sc);
            best_i = K::blend(newbest, best_i, iv);
            last = K::blend(pass, last, iv);
            let open = cell_sc.sub(goe_v);
            let (grm, cgm) = (grow.sub(ge_v), cg.sub(ge_v));
            if TB {
                // ALIGN_EX's script byte. Ties go to substitution, then gap
                // in B, then gap in A. Passing cells also record which gaps
                // continue by extension. This holds in i16 as well, since the
                // walk only reads passing cells and those compare live values.
                let to_b = cg.gt(score);
                let to_a = grow.gt(score.max(cg));
                K::sel(K::andnot(act, to_a), k3.add(K::sel(to_b, k3)))
                    .add(K::sel(K::andnot(pass, open.gt(cgm)), k_eb))
                    .add(K::sel(K::andnot(pass, open.gt(grm)), k_ea))
                    .store_bytes(tp.add((i - imin) as usize * n_l));
            }
            grow = K::blend(pass, grow, grm.max(open));
            let gc2 = cgm.max(open);
            // A passing cell stores its score and gap. A failing one stores
            // MININT and keeps its previous gap, read from i + 1 because the
            // column moved (BLAST keeps best_gap). Cells outside the band may
            // get anything, since no later row reads them.
            K::blend(pass, minint, cell_sc).store(mb.add(up));
            K::blend(pass, cg, gc2).store(mg.add(up));
            score = K::blend(act, score, nxt);
            iv = iv.add(one);
        }
        if COUNTING {
            steps += (imax - imin) as u64;
            sweeps += 1;
        }
        best.to_i32s(best_a.as_mut_ptr());
        best_i.to_i32s(bi_a.as_mut_ptr());
        last.to_i32s(last_a.as_mut_ptr());
        grow.to_i32s(grow_a.as_mut_ptr());
        locur.to_i32s(first_a.as_mut_ptr());

        // Row ends for all lanes at once, as in align, on i32.
        let zero = R::splat(0);
        let one = R::splat(1);
        let act = zero.gt(R::load(act_a.as_ptr()));
        let hi_v = R::load(hi_a.as_ptr());
        let x_v = R::load(x_a.as_ptr());
        let best = R::load(best_a.as_ptr());
        let best_i = R::load(bi_a.as_ptr());
        let last = R::load(last_a.as_ptr());
        let locur = R::load(first_a.as_ptr());
        let mut a_v = R::load(a_a.as_ptr());
        let mut off_v = R::load(off_a.as_ptr());
        let mut nlim_v = R::load(nlim_a.as_ptr());
        let mut ml_v = R::load(ml_a.as_ptr());
        let improved = R::andnot(act, best_i.eq(R::splat(NO_POS)));
        R::blend(improved, R::load(aoff_a.as_ptr()), a_v).store(aoff_a.as_mut_ptr());
        R::blend(improved, R::load(boff_a.as_ptr()), best_i.add(off_v)).store(boff_a.as_mut_ptr());
        let done0 = R::and(act, locur.eq(hi_v));
        // Traceback rows on an ambiguity code are evicted.
        let amb = R::and(act, zero.gt(if TB { R::load(amb_a.as_ptr()) } else { zero }));
        let live = if TB { R::andnot(act, R::or(done0, amb)) } else { R::andnot(act, done0) };
        let shrink = R::and(live, hi_v.sub(one).gt(last));
        let mut hi = R::blend(shrink, hi_v, last.add(one));
        // Extend while the gap row stays within the X-drop.
        let ext0 = R::andnot(live, shrink);
        let lim = best.sub(x_v);
        let maxb = R::splat(max_band);
        let mut gr = R::load(grow_a.as_ptr());
        let mut ext = ext0;
        loop {
            let m = R::and(ext, R::and(gr.ge(lim), R::and(nlim_v.ge(hi), maxb.ge(hi.add(one).sub(locur)))));
            let bits = R::bits(m);
            if bits == 0 {
                break;
            }
            hi.store(t1.as_mut_ptr());
            gr.store(t2.as_mut_ptr());
            each_bit(bits, |li| {
                *mb.add(cell(t1[li], li)) = e(t2[li]);
                *mg.add(cell(t1[li], li)) = e(t2[li] - goe);
            });
            gr = R::blend(m, gr, gr.sub(R::splat(ge)));
            hi = R::blend(m, hi, hi.add(one));
            ext = m;
        }
        // Finish in scalar if the band limit, not the X-drop, stopped the
        // extension, or the best score is too large for i16.
        let mut evict0 = R::or(R::and(ext0, R::and(gr.ge(lim), nlim_v.ge(hi))),
                               R::and(live, best.gt(R::splat(best_lim))));
        if TB {
            evict0 = R::or(evict0, amb);
        }
        let adv = R::andnot(live, evict0);
        let app = R::and(adv, nlim_v.ge(hi));
        hi.store(t1.as_mut_ptr());
        each_bit(R::bits(app), |li| {
            *mb.add(cell(t1[li], li)) = e(MININT);
            *mg.add(cell(t1[li], li)) = e(MININT);
        });
        hi = R::blend(app, hi, hi.add(one));
        if TB {
            // Cover the cells the row end appended too. Their script byte is
            // 0, a gap in A.
            hi.store(t1.as_mut_ptr());
            let top = t1.iter().copied().max().unwrap().max(imax);
            if top > imax {
                tr.resize(blk + (top - imin) as usize * n_l, 0);
            }
        }
        // Next row: a + 1, one position left.
        a_v = R::blend(adv, a_v, a_v.add(one));
        ml_v = R::blend(adv, ml_v, ml_v.sub(one));
        off_v = R::blend(adv, off_v, off_v.add(one));
        nlim_v = R::blend(adv, nlim_v, nlim_v.sub(one));
        let mut lo_n = locur.sub(one);
        let mut hi_n = hi.sub(one);
        let done = R::or(done0, R::and(adv, zero.gt(ml_v)));
        let evict = R::or(evict0, R::and(R::andnot(adv, done), hi_n.add(one).sub(lo_n).gt(maxb)));
        let fin = R::or(done, evict);
        let cont = R::andnot(act, fin);
        // Group centre of the continuing lanes, then strays and top-ups.
        let cen = lo_n.add(hi_n).half();
        R::blend(cont, zero, cen).store(t1.as_mut_ptr());
        let cont_bits = R::bits(cont);
        if cont_bits != 0 {
            g = (t1.iter().map(|&v| v as i64).sum::<i64>() / cont_bits.count_ones() as i64) as i32;
        }
        let gv = R::splat(g);
        let rv = R::splat(RECENTER);
        let stray = R::and(cont, R::or(cen.sub(gv).gt(rv), gv.sub(cen).gt(rv)));
        lo_n = R::blend(cont, R::splat(i32::MAX), lo_n);
        hi_n = R::blend(cont, R::splat(i32::MIN), hi_n);
        a_v.store(a_a.as_mut_ptr());
        ml_v.store(ml_a.as_mut_ptr());
        off_v.store(off_a.as_mut_ptr());
        nlim_v.store(nlim_a.as_mut_ptr());
        lo_n.store(lo_a.as_mut_ptr());
        hi_n.store(hi_a.as_mut_ptr());
        let ev_bits = R::bits(evict);
        each_bit(R::bits(fin), |li| {
            let l = &mut lanes[li];
            out[l.task] = if ev_bits >> li & 1 != 0 {
                if COUNTING { evictions += 1; }
                fallback(&tasks[l.task], edits.get_mut(l.task))
            } else {
                if TB {
                    walk(&tr, tr_dropped, &tr_rows[li], n_l, aoff_a[li], boff_a[li], &mut edits[l.task]);
                }
                (best_a[li], boff_a[li], aoff_a[li])
            };
            if TB {
                tr_rows[li].clear();
                amb_a[li] = 0;
            }
            l.active = false;
            act_a[li] = 0;
        });
        each_bit(R::bits(stray), |li| {
            // Move the cells the next row reads, [lo + 1, hi + 1).
            let l = &mut lanes[li];
            let (lo, hi) = (lo_a[li], hi_a[li]);
            let d = g - ((lo + hi) >> 1);
            let mv = |i: i32| {
                *mb.add(cell(i + d, li)) = *mb.add(cell(i, li));
                *mg.add(cell(i + d, li)) = *mg.add(cell(i, li));
            };
            if d > 0 {
                for i in (lo + 1..hi + 1).rev() { mv(i); }
            } else {
                for i in lo + 1..hi + 1 { mv(i); }
            }
            l.c += d;
            l.k += d;
            lo_a[li] += d;
            hi_a[li] += d;
            off_a[li] -= d;
            nlim_a[li] += d;
            filled_a[li] = lo_a[li] + off_a[li]; // refill from the band start
            if COUNTING { recenters += 1; }
        });
        // Top up the query and subject streams where they run short.
        let hi_v2 = R::load(hi_a.as_ptr());
        let off_v2 = R::load(off_a.as_ptr());
        let need_q = R::and(cont, hi_v2.add(off_v2).gt(R::load(filled_a.as_ptr())));
        let need_s = R::and(cont, a_v.gt(R::load(srow_a.as_ptr())));
        each_bit(R::bits(need_q), |li| {
            let l = &lanes[li];
            let tk = &tasks[l.task];
            let to = (hi_a[li] + off_a[li] + AHEAD).min(tk.n + 1);
            fill(tk, l.k, li, filled_a[li], to);
            filled_a[li] = to;
        });
        each_bit(R::bits(need_s), |li| {
            let l = &lanes[li];
            let tk = &tasks[l.task];
            let to = (a_a[li] + AHEAD).min(tk.m);
            fill_rows(tk, li, a_a[li], t + 1, srow_a[li] + 1, to + 1);
            srow_a[li] = to;
        });
        t += 1;
    }
    if COUNTING {
        eng.counts = (eng.counts.0 + steps, eng.counts.1 + sweeps, eng.counts.2 + recenters, eng.counts.3 + evictions);
    }
    eng.tr = tr;
    eng.tr_rows = tr_rows;
    }
}

/// ALIGN_EX's traceback from the best cell (a, b) to the corner over one
/// lane's script bytes. Row 0 is all gaps in A.
fn walk(tr: &[u8], dropped: i64, rows: &[i64], n_l: usize, a: i32, b: i32, edit: &mut Prelim) {
    let (mut ai, mut bi) = (a, b);
    let mut script = OP_SUB;
    while ai > 0 || bi > 0 {
        let next = if ai == 0 { 0 } else { tr[(rows[ai as usize - 1] + bi as i64 * n_l as i64 - dropped) as usize] };
        script = match script {
            OP_DEL => if next & SCRIPT_EXTEND_GAP_A != 0 { OP_DEL } else { next & 7 },
            OP_INS => if next & SCRIPT_EXTEND_GAP_B != 0 { OP_INS } else { next & 7 },
            _ => next & 7,
        };
        match script {
            OP_DEL => bi -= 1,
            OP_INS => ai -= 1,
            _ => {
                ai -= 1;
                bi -= 1;
            }
        }
        edit.add(script);
    }
}

#[cfg(target_arch = "x86_64")]
pub mod x86 {
    use super::*;
    use std::arch::x86_64::*;

    /// i32 lanes
    #[derive(Clone, Copy)]
    pub struct Sse41(__m128i);
    #[derive(Clone, Copy)]
    pub struct Avx2(__m256i);
    #[derive(Clone, Copy)]
    pub struct Avx512(__m512i);
    /// saturating i16 lanes
    #[derive(Clone, Copy)]
    pub struct Sse41W(__m128i);
    #[derive(Clone, Copy)]
    pub struct Avx2W(__m256i);
    #[derive(Clone, Copy)]
    pub struct Avx512W(__m512i);

    /// i16 lanes to and from i32 arrays via a small buffer.
    macro_rules! narrow_io {
        ($n:expr) => {
            #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self {
                unsafe {
                    let mut b = [0i16; $n];
                    for (j, v) in b.iter_mut().enumerate() { *v = i16::from_i32(*p.add(j)); }
                    Self::load(b.as_ptr())
                }
            }
            #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) {
                unsafe {
                    let mut b = [0i16; $n];
                    self.store(b.as_mut_ptr());
                    for (j, v) in b.iter().enumerate() { *p.add(j) = *v as i32; }
                }
            }
        };
    }

    impl Lanes for Sse41 {
        type E = i32;
        type M = __m128i;
        const N: usize = 4;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Sse41(_mm_set1_epi32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Sse41(_mm_loadu_si128(p as *const __m128i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { _mm_storeu_si128(p as *mut __m128i, self.0) } }
        #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self { unsafe { Self::load(p) } }
        #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) { unsafe { self.store(p) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Sse41(_mm_add_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Sse41(_mm_sub_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Sse41(_mm_max_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> __m128i { unsafe { _mm_cmpgt_epi32(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> __m128i { unsafe { _mm_cmpeq_epi32(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> __m128i { unsafe { _mm_cmpeq_epi32(_mm_max_epi32(self.0, o.0), self.0) } }
        #[inline(always)] unsafe fn and(a: __m128i, b: __m128i) -> __m128i { unsafe { _mm_and_si128(a, b) } }
        #[inline(always)] unsafe fn andnot(a: __m128i, b: __m128i) -> __m128i { unsafe { _mm_andnot_si128(b, a) } }
        #[inline(always)] unsafe fn blend(m: __m128i, a: Self, b: Self) -> Self { unsafe { Sse41(_mm_blendv_epi8(a.0, b.0, m)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: __m128i) -> Self { unsafe { Sse41(_mm_sub_epi32(self.0, m)) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __m128i { unsafe { let b = _mm_set1_epi32(bits); _mm_cmpeq_epi32(_mm_and_si128(self.0, b), b) } }
        #[inline(always)] unsafe fn sel(m: __m128i, v: Self) -> Self { unsafe { Sse41(_mm_and_si128(m, v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { let w = _mm_packs_epi32(self.0, self.0); (p as *mut i32).write_unaligned(_mm_cvtsi128_si32(_mm_packus_epi16(w, w))) } }
    }
    impl RowLanes for Sse41 {
        #[inline(always)] unsafe fn or(a: __m128i, b: __m128i) -> __m128i { unsafe { _mm_or_si128(a, b) } }
        #[inline(always)] unsafe fn bits(m: __m128i) -> u32 { unsafe { _mm_movemask_ps(_mm_castsi128_ps(m)) as u32 } }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Sse41(_mm_srai_epi32(self.0, 1)) } }
    }

    impl Lanes for Avx2 {
        type E = i32;
        type M = __m256i;
        const N: usize = 8;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Avx2(_mm256_set1_epi32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Avx2(_mm256_loadu_si256(p as *const __m256i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { _mm256_storeu_si256(p as *mut __m256i, self.0) } }
        #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self { unsafe { Self::load(p) } }
        #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) { unsafe { self.store(p) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx2(_mm256_add_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx2(_mm256_sub_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx2(_mm256_max_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> __m256i { unsafe { _mm256_cmpgt_epi32(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> __m256i { unsafe { _mm256_cmpeq_epi32(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> __m256i { unsafe { _mm256_cmpeq_epi32(_mm256_max_epi32(self.0, o.0), self.0) } }
        #[inline(always)] unsafe fn and(a: __m256i, b: __m256i) -> __m256i { unsafe { _mm256_and_si256(a, b) } }
        #[inline(always)] unsafe fn andnot(a: __m256i, b: __m256i) -> __m256i { unsafe { _mm256_andnot_si256(b, a) } }
        #[inline(always)] unsafe fn blend(m: __m256i, a: Self, b: Self) -> Self { unsafe { Avx2(_mm256_blendv_epi8(a.0, b.0, m)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: __m256i) -> Self { unsafe { Avx2(_mm256_sub_epi32(self.0, m)) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __m256i { unsafe { let b = _mm256_set1_epi32(bits); _mm256_cmpeq_epi32(_mm256_and_si256(self.0, b), b) } }
        #[inline(always)] unsafe fn sel(m: __m256i, v: Self) -> Self { unsafe { Avx2(_mm256_and_si256(m, v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { let w = _mm_packs_epi32(_mm256_castsi256_si128(self.0), _mm256_extracti128_si256::<1>(self.0)); _mm_storel_epi64(p as *mut __m128i, _mm_packus_epi16(w, w)) } }
    }
    impl RowLanes for Avx2 {
        #[inline(always)] unsafe fn or(a: __m256i, b: __m256i) -> __m256i { unsafe { _mm256_or_si256(a, b) } }
        #[inline(always)] unsafe fn bits(m: __m256i) -> u32 { unsafe { _mm256_movemask_ps(_mm256_castsi256_ps(m)) as u32 } }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Avx2(_mm256_srai_epi32(self.0, 1)) } }
    }

    impl Lanes for Avx512 {
        type E = i32;
        type M = __mmask16;
        const N: usize = 16;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Avx512(_mm512_set1_epi32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Avx512(_mm512_loadu_si512(p as *const _)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { _mm512_storeu_si512(p as *mut _, self.0) } }
        #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self { unsafe { Self::load(p) } }
        #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) { unsafe { self.store(p) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx512(_mm512_add_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx512(_mm512_sub_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx512(_mm512_max_epi32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> __mmask16 { unsafe { _mm512_cmpgt_epi32_mask(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> __mmask16 { unsafe { _mm512_cmpeq_epi32_mask(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> __mmask16 { unsafe { _mm512_cmpge_epi32_mask(self.0, o.0) } }
        #[inline(always)] unsafe fn and(a: __mmask16, b: __mmask16) -> __mmask16 { a & b }
        #[inline(always)] unsafe fn andnot(a: __mmask16, b: __mmask16) -> __mmask16 { a & !b }
        #[inline(always)] unsafe fn blend(m: __mmask16, a: Self, b: Self) -> Self { unsafe { Avx512(_mm512_mask_blend_epi32(m, a.0, b.0)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: __mmask16) -> Self { unsafe { Avx512(_mm512_mask_add_epi32(self.0, m, self.0, _mm512_set1_epi32(1))) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __mmask16 { unsafe { _mm512_test_epi32_mask(self.0, _mm512_set1_epi32(bits)) } }
        #[inline(always)] unsafe fn sel(m: __mmask16, v: Self) -> Self { unsafe { Avx512(_mm512_maskz_mov_epi32(m, v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { _mm_storeu_si128(p as *mut __m128i, _mm512_cvtepi32_epi8(self.0)) } }
    }
    impl RowLanes for Avx512 {
        #[inline(always)] unsafe fn or(a: __mmask16, b: __mmask16) -> __mmask16 { a | b }
        #[inline(always)] unsafe fn bits(m: __mmask16) -> u32 { m as u32 }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Avx512(_mm512_srai_epi32(self.0, 1)) } }
    }

    impl Lanes for Sse41W {
        type E = i16;
        type M = __m128i;
        const N: usize = 8;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Sse41W(_mm_set1_epi16(i16::from_i32(v))) } }
        #[inline(always)] unsafe fn load(p: *const i16) -> Self { unsafe { Sse41W(_mm_loadu_si128(p as *const __m128i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i16) { unsafe { _mm_storeu_si128(p as *mut __m128i, self.0) } }
        narrow_io!(8);
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Sse41W(_mm_adds_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Sse41W(_mm_subs_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Sse41W(_mm_max_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> __m128i { unsafe { _mm_cmpgt_epi16(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> __m128i { unsafe { _mm_cmpeq_epi16(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> __m128i { unsafe { _mm_cmpeq_epi16(_mm_max_epi16(self.0, o.0), self.0) } }
        #[inline(always)] unsafe fn and(a: __m128i, b: __m128i) -> __m128i { unsafe { _mm_and_si128(a, b) } }
        #[inline(always)] unsafe fn andnot(a: __m128i, b: __m128i) -> __m128i { unsafe { _mm_andnot_si128(b, a) } }
        #[inline(always)] unsafe fn blend(m: __m128i, a: Self, b: Self) -> Self { unsafe { Sse41W(_mm_blendv_epi8(a.0, b.0, m)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: __m128i) -> Self { unsafe { Sse41W(_mm_sub_epi16(self.0, m)) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __m128i { unsafe { let b = _mm_set1_epi16(bits as i16); _mm_cmpeq_epi16(_mm_and_si128(self.0, b), b) } }
        #[inline(always)] unsafe fn sel(m: __m128i, v: Self) -> Self { unsafe { Sse41W(_mm_and_si128(m, v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { _mm_storel_epi64(p as *mut __m128i, _mm_packus_epi16(self.0, self.0)) } }
    }

    impl Lanes for Avx2W {
        type E = i16;
        type M = __m256i;
        const N: usize = 16;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Avx2W(_mm256_set1_epi16(i16::from_i32(v))) } }
        #[inline(always)] unsafe fn load(p: *const i16) -> Self { unsafe { Avx2W(_mm256_loadu_si256(p as *const __m256i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i16) { unsafe { _mm256_storeu_si256(p as *mut __m256i, self.0) } }
        narrow_io!(16);
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx2W(_mm256_adds_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx2W(_mm256_subs_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx2W(_mm256_max_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> __m256i { unsafe { _mm256_cmpgt_epi16(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> __m256i { unsafe { _mm256_cmpeq_epi16(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> __m256i { unsafe { _mm256_cmpeq_epi16(_mm256_max_epi16(self.0, o.0), self.0) } }
        #[inline(always)] unsafe fn and(a: __m256i, b: __m256i) -> __m256i { unsafe { _mm256_and_si256(a, b) } }
        #[inline(always)] unsafe fn andnot(a: __m256i, b: __m256i) -> __m256i { unsafe { _mm256_andnot_si256(b, a) } }
        #[inline(always)] unsafe fn blend(m: __m256i, a: Self, b: Self) -> Self { unsafe { Avx2W(_mm256_blendv_epi8(a.0, b.0, m)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: __m256i) -> Self { unsafe { Avx2W(_mm256_sub_epi16(self.0, m)) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __m256i { unsafe { let b = _mm256_set1_epi16(bits as i16); _mm256_cmpeq_epi16(_mm256_and_si256(self.0, b), b) } }
        #[inline(always)] unsafe fn sel(m: __m256i, v: Self) -> Self { unsafe { Avx2W(_mm256_and_si256(m, v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { _mm_storeu_si128(p as *mut __m128i, _mm_packus_epi16(_mm256_castsi256_si128(self.0), _mm256_extracti128_si256::<1>(self.0))) } }
    }

    impl Lanes for Avx512W {
        type E = i16;
        type M = __mmask32;
        const N: usize = 32;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Avx512W(_mm512_set1_epi16(i16::from_i32(v))) } }
        #[inline(always)] unsafe fn load(p: *const i16) -> Self { unsafe { Avx512W(_mm512_loadu_si512(p as *const _)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i16) { unsafe { _mm512_storeu_si512(p as *mut _, self.0) } }
        narrow_io!(32);
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx512W(_mm512_adds_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx512W(_mm512_subs_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx512W(_mm512_max_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> __mmask32 { unsafe { _mm512_cmpgt_epi16_mask(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> __mmask32 { unsafe { _mm512_cmpeq_epi16_mask(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> __mmask32 { unsafe { _mm512_cmpge_epi16_mask(self.0, o.0) } }
        #[inline(always)] unsafe fn and(a: __mmask32, b: __mmask32) -> __mmask32 { a & b }
        #[inline(always)] unsafe fn andnot(a: __mmask32, b: __mmask32) -> __mmask32 { a & !b }
        #[inline(always)] unsafe fn blend(m: __mmask32, a: Self, b: Self) -> Self { unsafe { Avx512W(_mm512_mask_blend_epi16(m, a.0, b.0)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: __mmask32) -> Self { unsafe { Avx512W(_mm512_mask_add_epi16(self.0, m, self.0, _mm512_set1_epi16(1))) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __mmask32 { unsafe { _mm512_test_epi16_mask(self.0, _mm512_set1_epi16(bits as i16)) } }
        #[inline(always)] unsafe fn sel(m: __mmask32, v: Self) -> Self { unsafe { Avx512W(_mm512_maskz_mov_epi16(m, v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { _mm256_storeu_si256(p as *mut __m256i, _mm512_cvtepi16_epi8(self.0)) } }
    }

    backends! {
        "sse4.1": run_sse41, tb_sse41 = Sse41, Sse41;
        "sse4.1": run_sse41_16, tb_sse41_16 = Double<Sse41>, Sse41W;
        "avx2": run_avx2, tb_avx2 = Avx2, Avx2;
        "avx2": run_avx2_16, tb_avx2_16 = Double<Avx2>, Avx2W;
        "avx512f": run_avx512, tb_avx512 = Avx512, Avx512;
        "avx512f,avx512bw": run_avx512_16, tb_avx512_16 = Double<Avx512>, Avx512W;
    }
}

#[cfg(target_arch = "aarch64")]
pub mod neon {
    use super::*;
    use std::arch::aarch64::*;

    /// i32 lanes
    #[derive(Clone, Copy)]
    pub struct Neon(int32x4_t);
    /// saturating i16 lanes
    #[derive(Clone, Copy)]
    pub struct NeonW(int16x8_t);

    impl Lanes for Neon {
        type E = i32;
        type M = uint32x4_t;
        const N: usize = 4;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Neon(vdupq_n_s32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Neon(vld1q_s32(p)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { vst1q_s32(p, self.0) } }
        #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self { unsafe { Self::load(p) } }
        #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) { unsafe { self.store(p) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Neon(vaddq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Neon(vsubq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Neon(vmaxq_s32(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> uint32x4_t { unsafe { vcgtq_s32(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> uint32x4_t { unsafe { vceqq_s32(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> uint32x4_t { unsafe { vcgeq_s32(self.0, o.0) } }
        #[inline(always)] unsafe fn and(a: uint32x4_t, b: uint32x4_t) -> uint32x4_t { unsafe { vandq_u32(a, b) } }
        #[inline(always)] unsafe fn andnot(a: uint32x4_t, b: uint32x4_t) -> uint32x4_t { unsafe { vbicq_u32(a, b) } }
        #[inline(always)] unsafe fn blend(m: uint32x4_t, a: Self, b: Self) -> Self { unsafe { Neon(vbslq_s32(m, b.0, a.0)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: uint32x4_t) -> Self { unsafe { Neon(vsubq_s32(self.0, vreinterpretq_s32_u32(m))) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> uint32x4_t { unsafe { vtstq_s32(self.0, vdupq_n_s32(bits)) } }
        #[inline(always)] unsafe fn sel(m: uint32x4_t, v: Self) -> Self { unsafe { Neon(vandq_s32(vreinterpretq_s32_u32(m), v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { let h = vmovn_s32(self.0); vst1_lane_u32::<0>(p as *mut u32, vreinterpret_u32_s8(vmovn_s16(vcombine_s16(h, h)))) } }
    }
    impl RowLanes for Neon {
        #[inline(always)] unsafe fn or(a: uint32x4_t, b: uint32x4_t) -> uint32x4_t { unsafe { vorrq_u32(a, b) } }
        #[inline(always)] unsafe fn bits(m: uint32x4_t) -> u32 {
            unsafe { vaddvq_u32(vandq_u32(m, vld1q_u32([1u32, 2, 4, 8].as_ptr()))) }
        }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Neon(vshrq_n_s32(self.0, 1)) } }
    }

    impl Lanes for NeonW {
        type E = i16;
        type M = uint16x8_t;
        const N: usize = 8;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { NeonW(vdupq_n_s16(i16::from_i32(v))) } }
        #[inline(always)] unsafe fn load(p: *const i16) -> Self { unsafe { NeonW(vld1q_s16(p)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i16) { unsafe { vst1q_s16(p, self.0) } }
        #[inline(always)] unsafe fn from_i32s(p: *const i32) -> Self {
            unsafe { NeonW(vcombine_s16(vqmovn_s32(vld1q_s32(p)), vqmovn_s32(vld1q_s32(p.add(4))))) }
        }
        #[inline(always)] unsafe fn to_i32s(self, p: *mut i32) {
            unsafe {
                vst1q_s32(p, vmovl_s16(vget_low_s16(self.0)));
                vst1q_s32(p.add(4), vmovl_s16(vget_high_s16(self.0)));
            }
        }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { NeonW(vqaddq_s16(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { NeonW(vqsubq_s16(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { NeonW(vmaxq_s16(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> uint16x8_t { unsafe { vcgtq_s16(self.0, o.0) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> uint16x8_t { unsafe { vceqq_s16(self.0, o.0) } }
        #[inline(always)] unsafe fn ge(self, o: Self) -> uint16x8_t { unsafe { vcgeq_s16(self.0, o.0) } }
        #[inline(always)] unsafe fn and(a: uint16x8_t, b: uint16x8_t) -> uint16x8_t { unsafe { vandq_u16(a, b) } }
        #[inline(always)] unsafe fn andnot(a: uint16x8_t, b: uint16x8_t) -> uint16x8_t { unsafe { vbicq_u16(a, b) } }
        #[inline(always)] unsafe fn blend(m: uint16x8_t, a: Self, b: Self) -> Self { unsafe { NeonW(vbslq_s16(m, b.0, a.0)) } }
        #[inline(always)] unsafe fn inc_mask(self, m: uint16x8_t) -> Self { unsafe { NeonW(vsubq_s16(self.0, vreinterpretq_s16_u16(m))) } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> uint16x8_t { unsafe { vtstq_s16(self.0, vdupq_n_s16(bits as i16)) } }
        #[inline(always)] unsafe fn sel(m: uint16x8_t, v: Self) -> Self { unsafe { NeonW(vandq_s16(vreinterpretq_s16_u16(m), v.0)) } }
        #[inline(always)] unsafe fn store_bytes(self, p: *mut u8) { unsafe { vst1_s8(p as *mut i8, vmovn_s16(self.0)) } }
    }

    backends! {
        "neon": run_neon, tb_neon = Neon, Neon;
        "neon": run_neon_16, tb_neon_16 = Double<Neon>, NeonW;
    }
}
