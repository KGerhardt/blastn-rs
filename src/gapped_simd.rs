//! Many gapped X-drop DPs at once, one per SIMD lane, each lane running
//! exactly the scalar recurrence of `s_BlastAlignPackedNucl` (`gapped::align`)
//! for its own DP, so results are identical by construction.
//!
//! Layout. Every sweep advances each lane by one row (one subject base). A
//! lane's cells are indexed by diagonal: cell (row a, column b) lives at
//! `i = b - a + c`, with `c` chosen per lane so the lanes' bands overlap.
//! Memory is interleaved `[i][lane]`, so a sweep steps `i` over the union of
//! the lanes' bands with contiguous vector loads and stores. Row a reads its
//! previous row's cell b at `i + 1` and writes cell b at `i`, in place; a
//! cell the row does not rewrite (BLAST keeps a failing cell's best_gap)
//! is carried over from `i + 1`, since its column moved.
//!
//! Scores. The match score of cell (a, b) is `dp[s][q(b)]`, with s the
//! row's subject base (0..=3) and q(b) the column's query code. Each lane
//! keeps a stream of the 4 candidate scores per column at `p = b + k`, with
//! `k` chosen so that `p = i + t` at sweep t for every lane; a lane picks
//! its row's plane with masks. So every access is contiguous: no gathers,
//! and only operations every SIMD ISA has (add, sub, max, compare, blend).
//!
//! Both buffers are rings (positions taken modulo a power of two), so the
//! group can drift freely; only the width of the lanes' union matters.
//! Lanes whose band strays from the group's are shifted back (their cells
//! moved); a DP whose band gets too wide for the ring is finished by the
//! scalar code instead.

use crate::gapped::{DpTask, GappedParams, Workspace};

const MININT: i32 = i32::MIN / 2;
/// cells per lane: a ring over i (a power of two)
const W: usize = 256;
/// the widest band a lane may have (its cells and the one past its end);
/// the union of the lanes' bands then stays below W
const MAX_BAND: i32 = W as i32 / 2 - 8;
/// a lane is re-centred when its band centre strays this far from the group's
const RECENTER: i32 = 8;
/// stream positions: a ring over p (a power of two, at least W)
const S: usize = 2 * W;
/// subject-base stream: a ring over sweeps (a power of two)
const SR: usize = 32;
/// query columns and subject rows streamed ahead, per top-up
const AHEAD: i32 = 16;

/// ring positions
#[inline(always)]
fn ri(i: i32) -> usize {
    (i as u32 as usize) & (W - 1)
}
#[inline(always)]
fn rp(p: i32) -> usize {
    (p as u32 as usize) & (S - 1)
}

/// A vector of i32 lanes and its comparison masks.
pub trait Lanes: Copy {
    type M: Copy;
    const N: usize;
    unsafe fn splat(v: i32) -> Self;
    unsafe fn load(p: *const i32) -> Self;
    unsafe fn store(self, p: *mut i32);
    unsafe fn add(self, o: Self) -> Self;
    unsafe fn sub(self, o: Self) -> Self;
    unsafe fn max(self, o: Self) -> Self;
    /// self > o
    unsafe fn gt(self, o: Self) -> Self::M;
    unsafe fn eq(self, o: Self) -> Self::M;
    /// self >= o
    unsafe fn ge(self, o: Self) -> Self::M;
    unsafe fn and(a: Self::M, b: Self::M) -> Self::M;
    /// a & !b
    unsafe fn andnot(a: Self::M, b: Self::M) -> Self::M;
    /// m ? b : a, per lane
    unsafe fn blend(m: Self::M, a: Self, b: Self) -> Self;
    /// self + 1 where m is set
    unsafe fn inc_mask(self, m: Self::M) -> Self;
    /// (self & bits) != 0, per lane
    unsafe fn and_bits(self, bits: i32) -> Self::M;
    unsafe fn or(a: Self::M, b: Self::M) -> Self::M;
    /// bit L set when lane L of the mask is
    unsafe fn bits(m: Self::M) -> u32;
    /// self >> 1 (arithmetic)
    unsafe fn half(self) -> Self;
}

/// Per-lane state the row ends need; the values the sweep reads as vectors
/// (band, X-drop, best score, subject base) live in per-lane arrays.
#[derive(Clone, Copy)]
struct Lane {
    task: usize,
    active: bool,
    /// cell (a, b) is at i = b - a + c; its column's scores at p = b + k
    c: i32,
    k: i32,
    tk: DpTask,
}

/// Buffers, kept between calls.
#[derive(Default)]
pub struct Engine {
    best: Vec<i32>,
    gap: Vec<i32>,
    stream: Vec<i32>,
    sbase: Vec<i32>,
    /// counters: (vector steps, sweeps, re-centrings, evictions)
    pub counts: (u64, u64, u64, u64),
}

/// Run `tasks`, writing `(best score, b letters, a letters)` for each into
/// `out`, with the widest SIMD this CPU has (the scalar DP elsewhere).
pub fn run(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask], out: &mut [(i32, i32, i32)]) {
    assert_eq!(tasks.len(), out.len());
    // SAFETY: each backend runs only when its features are present; the
    // tasks' pointers are valid by DpTask's contract
    unsafe {
        #[cfg(target_arch = "x86_64")]
        {
            if std::is_x86_feature_detected!("avx512f") {
                return x86::run_avx512(eng, ws, gp, tasks, out);
            }
            if std::is_x86_feature_detected!("avx2") {
                return x86::run_avx2(eng, ws, gp, tasks, out);
            }
            if std::is_x86_feature_detected!("sse4.1") {
                return x86::run_sse41(eng, ws, gp, tasks, out);
            }
        }
        #[cfg(target_arch = "aarch64")]
        {
            return neon::run_neon(eng, ws, gp, tasks, out);
        }
        #[allow(unreachable_code)]
        for (t, o) in tasks.iter().zip(out.iter_mut()) {
            *o = t.run_ref(ws, gp);
        }
    }
}

/// Which backend `run` uses here.
pub fn backend() -> &'static str {
    #[cfg(target_arch = "x86_64")]
    {
        if std::is_x86_feature_detected!("avx512f") {
            return "avx512";
        }
        if std::is_x86_feature_detected!("avx2") {
            return "avx2";
        }
        if std::is_x86_feature_detected!("sse4.1") {
            return "sse4.1";
        }
    }
    #[cfg(target_arch = "aarch64")]
    {
        return "neon";
    }
    #[allow(unreachable_code)]
    "scalar"
}

/// Set bits of a lane mask, lowest first.
#[inline(always)]
fn each_bit(mut bits: u32, mut f: impl FnMut(usize)) {
    while bits != 0 {
        f(bits.trailing_zeros() as usize);
        bits &= bits - 1;
    }
}

/// The engine for one lane type.
#[inline(always)]
unsafe fn run_lanes<V: Lanes>(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask],
                              out: &mut [(i32, i32, i32)]) {
    // SAFETY: cell and stream indexes are ring positions (masked to the
    // buffer sizes); task pointers are valid by DpTask's contract
    unsafe {
    let n_l = V::N;
    let full = if n_l == 32 { u32::MAX } else { (1u32 << n_l) - 1 };
    let (ge, goe) = (gp.gap_extend, gp.gap_open + gp.gap_extend);
    eng.best.clear();
    eng.best.resize(W * n_l, MININT);
    eng.gap.clear();
    eng.gap.resize(W * n_l, MININT);
    eng.stream.clear();
    eng.stream.resize(S * 4 * n_l, 0);
    eng.sbase.clear();
    eng.sbase.resize(SR * n_l, 0);
    let (mb, mg, st, sr) = (eng.best.as_mut_ptr(), eng.gap.as_mut_ptr(), eng.stream.as_mut_ptr(), eng.sbase.as_mut_ptr());
    let dp = &gp.dp;
    let idle = Lane { task: 0, active: false, c: 0, k: 0,
                      tk: DpTask { n: 0, m: 0, x: 0, q: std::ptr::null(), q_step: 0, s: std::ptr::null(), s_step: 0 } };
    let mut lanes = vec![idle; n_l];
    // Per-lane arrays (vectors in the sweep and row end): the row's band
    // [lo, hi) in i ((MAX, MIN) when idle), X-drop, best, row a, off = a - c
    // (column = i + off), nlim = n - off (b_size <= n is hi <= nlim), rows
    // left m - a, the best cell's row and column, active (-1) or not (0),
    // query columns streamed (below), subject rows streamed (up to)
    let arr = || vec![0i32; n_l];
    let (mut lo_a, mut hi_a) = (vec![i32::MAX; n_l], vec![i32::MIN; n_l]);
    let (mut x_a, mut best_a, mut a_a, mut off_a, mut nlim_a, mut ml_a) = (arr(), arr(), arr(), arr(), arr(), arr());
    let (mut aoff_a, mut boff_a, mut act_a, mut filled_a, mut srow_a) = (arr(), arr(), arr(), arr(), arr());
    let (mut t1, mut t2) = (arr(), arr());
    let mut next = 0usize;
    let (mut t, mut g) = (0i32, 0i32);
    let (mut steps, mut sweeps, mut recenters, mut evictions) = (0u64, 0u64, 0u64, 0u64);

    let cell = |i: i32, l: usize| ri(i) * n_l + l;
    // query columns [from, to) of lane li into the score stream
    let fill = |tk: &DpTask, k: i32, li: usize, from: i32, to: i32| {
        for b in from..to {
            let code = *tk.q.offset(b as isize * tk.q_step) as usize;
            let p = rp(b + k) * 4 * n_l + li;
            *st.add(p) = dp[0][code];
            *st.add(p + n_l) = dp[1][code];
            *st.add(p + 2 * n_l) = dp[2][code];
            *st.add(p + 3 * n_l) = dp[3][code];
        }
    };
    // subject rows [from, to) of lane li into the base stream; row `a` is
    // computed at sweep `ta`
    let fill_rows = |tk: &DpTask, li: usize, a: i32, ta: i32, from: i32, to: i32| {
        for r in from..to {
            *sr.add(((ta + r - a) as usize & (SR - 1)) * n_l + li) = *tk.s.offset(r as isize * tk.s_step) as i32;
        }
    };

    loop {
        // refill idle lanes (placed at the group's mean band centre)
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
                    // row 0: b_size as in align
                    let mut b_size = 1;
                    let mut sc = -goe;
                    while b_size <= tk.n && sc >= -x {
                        sc -= ge;
                        b_size += 1;
                    }
                    if b_size + 1 > MAX_BAND {
                        out[ti] = tk.run_ref(ws, gp);
                        evictions += 1;
                        continue;
                    }
                    let gc = if cnt > 0 { (sum / cnt) as i32 } else { g };
                    let c = gc - ((b_size - 2) >> 1);
                    *mb.add(cell(c, li)) = 0;
                    *mg.add(cell(c, li)) = -goe;
                    let mut sc = -goe;
                    for b in 1..b_size {
                        *mb.add(cell(b + c, li)) = sc;
                        *mg.add(cell(b + c, li)) = sc - goe;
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
                    lanes[li] = Lane { task: ti, active: true, c, k, tk };
                    act_bits |= 1 << li;
                }
            }
        }
        if act_bits == 0 {
            break;
        }

        // the sweep: row a of every active lane (idle lanes' bands are empty)
        let (mut imin, mut imax) = (i32::MAX, i32::MIN);
        for li in 0..n_l {
            imin = imin.min(lo_a[li]);
            imax = imax.max(hi_a[li]);
        }
        let lo_v = V::load(lo_a.as_ptr());
        let hi_v = V::load(hi_a.as_ptr());
        let x_v = V::load(x_a.as_ptr());
        let s_v = V::load(sr.add((t as usize & (SR - 1)) * n_l));
        // plane s = 2 * bit1 + bit0 of the row's subject base
        let bit0 = s_v.and_bits(1);
        let bit1 = s_v.and_bits(2);
        let (ge_v, goe_v, minint, one) = (V::splat(ge), V::splat(goe), V::splat(MININT), V::splat(1));
        let mut best = V::load(best_a.as_ptr());
        let mut score = minint;
        let mut grow = minint;
        let mut last = lo_v;
        let mut locur = lo_v;
        let mut best_i = V::splat(i32::MIN);
        let mut iv = V::splat(imin);
        for i in imin..imax {
            let act = V::and(iv.ge(lo_v), hi_v.gt(iv));
            let pp = st.add(rp(i + t) * 4 * n_l);
            let sc = V::blend(bit1, V::blend(bit0, V::load(pp), V::load(pp.add(n_l))),
                              V::blend(bit0, V::load(pp.add(2 * n_l)), V::load(pp.add(3 * n_l))));
            let (up, up1) = (ri(i) * n_l, ri(i + 1) * n_l);
            let cb = V::load(mb.add(up1));
            let cg = V::load(mg.add(up1));
            let nxt = cb.add(sc);
            // the cell's score; lanes outside their band keep `score` as is
            let cell_sc = score.max(cg).max(grow);
            let fail = best.sub(cell_sc).gt(x_v);
            let pass = V::andnot(act, fail);
            let actfail = V::and(act, fail);
            locur = locur.inc_mask(V::and(actfail, iv.eq(locur)));
            let newbest = V::and(pass, cell_sc.gt(best));
            best = V::blend(newbest, best, cell_sc);
            best_i = V::blend(newbest, best_i, iv);
            last = V::blend(pass, last, iv);
            let open = cell_sc.sub(goe_v);
            grow = V::blend(pass, grow, grow.sub(ge_v).max(open));
            let gc2 = cg.sub(ge_v).max(open);
            // Cells: a passing cell gets its score and gap; a failing one
            // MININT and its column's previous gap (BLAST keeps best_gap;
            // the column moved, so it comes from i + 1). A first-cell
            // failure BLAST leaves as is, and cells outside a lane's band
            // get anything: no later row reads either (a row reads only
            // what the previous row wrote or its row end appended).
            V::blend(pass, minint, cell_sc).store(mb.add(up));
            V::blend(pass, cg, gc2).store(mg.add(up));
            score = V::blend(act, score, nxt);
            iv = iv.add(one);
        }
        steps += (imax - imin) as u64;
        sweeps += 1;

        // row ends, all lanes at once (as in align)
        let zero = V::splat(0);
        let act = zero.gt(V::load(act_a.as_ptr()));
        let mut a_v = V::load(a_a.as_ptr());
        let mut off_v = V::load(off_a.as_ptr());
        let mut nlim_v = V::load(nlim_a.as_ptr());
        let mut ml_v = V::load(ml_a.as_ptr());
        let improved = V::andnot(act, best_i.eq(V::splat(i32::MIN)));
        V::blend(improved, V::load(aoff_a.as_ptr()), a_v).store(aoff_a.as_mut_ptr());
        V::blend(improved, V::load(boff_a.as_ptr()), best_i.add(off_v)).store(boff_a.as_mut_ptr());
        best.store(best_a.as_mut_ptr());
        let done0 = V::and(act, locur.eq(hi_v));
        let live = V::andnot(act, done0);
        let shrink = V::and(live, hi_v.sub(one).gt(last));
        let mut hi = V::blend(shrink, hi_v, last.add(one));
        // extend while the gap row stays within the X-drop
        let ext0 = V::andnot(live, shrink);
        let lim = best.sub(x_v);
        let maxb = V::splat(MAX_BAND);
        let mut gr = grow;
        let mut ext = ext0;
        loop {
            let m = V::and(ext, V::and(gr.ge(lim), V::and(nlim_v.ge(hi), maxb.ge(hi.add(one).sub(locur)))));
            let bits = V::bits(m);
            if bits == 0 {
                break;
            }
            hi.store(t1.as_mut_ptr());
            gr.store(t2.as_mut_ptr());
            each_bit(bits, |li| {
                *mb.add(cell(t1[li], li)) = t2[li];
                *mg.add(cell(t1[li], li)) = t2[li] - goe;
            });
            gr = V::blend(m, gr, gr.sub(ge_v));
            hi = V::blend(m, hi, hi.add(one));
            ext = m;
        }
        // stopped by the band limit rather than the X-drop: finish in scalar
        let evict0 = V::and(ext0, V::and(gr.ge(lim), nlim_v.ge(hi)));
        let adv = V::andnot(live, evict0);
        let app = V::and(adv, nlim_v.ge(hi));
        hi.store(t1.as_mut_ptr());
        each_bit(V::bits(app), |li| {
            *mb.add(cell(t1[li], li)) = MININT;
            *mg.add(cell(t1[li], li)) = MININT;
        });
        hi = V::blend(app, hi, hi.add(one));
        // the next row: a + 1, one position left
        a_v = V::blend(adv, a_v, a_v.add(one));
        ml_v = V::blend(adv, ml_v, ml_v.sub(one));
        off_v = V::blend(adv, off_v, off_v.add(one));
        nlim_v = V::blend(adv, nlim_v, nlim_v.sub(one));
        let mut lo_n = locur.sub(one);
        let mut hi_n = hi.sub(one);
        let done = V::or(done0, V::and(adv, zero.gt(ml_v)));
        let evict = V::or(evict0, V::and(V::andnot(adv, done), hi_n.add(one).sub(lo_n).gt(maxb)));
        let fin = V::or(done, evict);
        let cont = V::andnot(act, fin);
        // group centre of the continuing lanes; strays and stream top-ups
        let cen = lo_n.add(hi_n).half();
        V::blend(cont, zero, cen).store(t1.as_mut_ptr());
        let cont_bits = V::bits(cont);
        if cont_bits != 0 {
            g = (t1.iter().map(|&v| v as i64).sum::<i64>() / cont_bits.count_ones() as i64) as i32;
        }
        let gv = V::splat(g);
        let rv = V::splat(RECENTER);
        let stray = V::and(cont, V::or(cen.sub(gv).gt(rv), gv.sub(cen).gt(rv)));
        lo_n = V::blend(cont, V::splat(i32::MAX), lo_n);
        hi_n = V::blend(cont, V::splat(i32::MIN), hi_n);
        a_v.store(a_a.as_mut_ptr());
        ml_v.store(ml_a.as_mut_ptr());
        off_v.store(off_a.as_mut_ptr());
        nlim_v.store(nlim_a.as_mut_ptr());
        lo_n.store(lo_a.as_mut_ptr());
        hi_n.store(hi_a.as_mut_ptr());
        let ev_bits = V::bits(evict);
        each_bit(V::bits(fin), |li| {
            let l = &mut lanes[li];
            out[l.task] = if ev_bits >> li & 1 != 0 {
                evictions += 1;
                l.tk.run_ref(ws, gp)
            } else {
                (best_a[li], boff_a[li], aoff_a[li])
            };
            l.active = false;
            act_a[li] = 0;
        });
        each_bit(V::bits(stray), |li| {
            // move the cells the next row reads, [lo + 1, hi + 1)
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
            filled_a[li] = lo_a[li] + off_a[li]; // refill from the band's first column
            recenters += 1;
        });
        // top up the query and subject streams where they run short
        let hi_v2 = V::load(hi_a.as_ptr());
        let off_v2 = V::load(off_a.as_ptr());
        let need_q = V::and(cont, hi_v2.add(off_v2).gt(V::load(filled_a.as_ptr())));
        let need_s = V::and(cont, a_v.gt(V::load(srow_a.as_ptr())));
        each_bit(V::bits(need_q), |li| {
            let l = &lanes[li];
            let to = (hi_a[li] + off_a[li] + AHEAD).min(l.tk.n + 1);
            fill(&l.tk, l.k, li, filled_a[li], to);
            filled_a[li] = to;
        });
        each_bit(V::bits(need_s), |li| {
            let l = &lanes[li];
            let to = (a_a[li] + AHEAD).min(l.tk.m);
            fill_rows(&l.tk, li, a_a[li], t + 1, srow_a[li] + 1, to + 1);
            srow_a[li] = to;
        });
        t += 1;
    }
    eng.counts = (eng.counts.0 + steps, eng.counts.1 + sweeps, eng.counts.2 + recenters, eng.counts.3 + evictions);
    }
}

#[cfg(target_arch = "x86_64")]
pub mod x86 {
    use super::*;
    use std::arch::x86_64::*;

    #[derive(Clone, Copy)]
    pub struct Sse41(__m128i);
    #[derive(Clone, Copy)]
    pub struct Avx2(__m256i);
    #[derive(Clone, Copy)]
    pub struct Avx512(__m512i);

    impl Lanes for Sse41 {
        type M = __m128i;
        const N: usize = 4;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Sse41(_mm_set1_epi32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Sse41(_mm_loadu_si128(p as *const __m128i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { _mm_storeu_si128(p as *mut __m128i, self.0) } }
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
        #[inline(always)] unsafe fn or(a: __m128i, b: __m128i) -> __m128i { unsafe { _mm_or_si128(a, b) } }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Sse41(_mm_srai_epi32(self.0, 1)) } }
        #[inline(always)] unsafe fn bits(m: __m128i) -> u32 { unsafe { _mm_movemask_ps(_mm_castsi128_ps(m)) as u32 } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __m128i { unsafe { let b = _mm_set1_epi32(bits); _mm_cmpeq_epi32(_mm_and_si128(self.0, b), b) } }
    }

    impl Lanes for Avx2 {
        type M = __m256i;
        const N: usize = 8;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Avx2(_mm256_set1_epi32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Avx2(_mm256_loadu_si256(p as *const __m256i)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { _mm256_storeu_si256(p as *mut __m256i, self.0) } }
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
        #[inline(always)] unsafe fn or(a: __m256i, b: __m256i) -> __m256i { unsafe { _mm256_or_si256(a, b) } }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Avx2(_mm256_srai_epi32(self.0, 1)) } }
        #[inline(always)] unsafe fn bits(m: __m256i) -> u32 { unsafe { _mm256_movemask_ps(_mm256_castsi256_ps(m)) as u32 } }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __m256i { unsafe { let b = _mm256_set1_epi32(bits); _mm256_cmpeq_epi32(_mm256_and_si256(self.0, b), b) } }
    }

    impl Lanes for Avx512 {
        type M = __mmask16;
        const N: usize = 16;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Avx512(_mm512_set1_epi32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Avx512(_mm512_loadu_si512(p as *const _)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { _mm512_storeu_si512(p as *mut _, self.0) } }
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
        #[inline(always)] unsafe fn or(a: __mmask16, b: __mmask16) -> __mmask16 { a | b }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Avx512(_mm512_srai_epi32(self.0, 1)) } }
        #[inline(always)] unsafe fn bits(m: __mmask16) -> u32 { m as u32 }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> __mmask16 { unsafe { _mm512_test_epi32_mask(self.0, _mm512_set1_epi32(bits)) } }
    }

    #[target_feature(enable = "sse4.1")]
    pub unsafe fn run_sse41(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask],
                            out: &mut [(i32, i32, i32)]) {
        unsafe { run_lanes::<Sse41>(eng, ws, gp, tasks, out) }
    }

    #[target_feature(enable = "avx2")]
    pub unsafe fn run_avx2(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask],
                           out: &mut [(i32, i32, i32)]) {
        unsafe { run_lanes::<Avx2>(eng, ws, gp, tasks, out) }
    }

    #[target_feature(enable = "avx512f")]
    pub unsafe fn run_avx512(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask],
                             out: &mut [(i32, i32, i32)]) {
        unsafe { run_lanes::<Avx512>(eng, ws, gp, tasks, out) }
    }
}

#[cfg(target_arch = "aarch64")]
pub mod neon {
    use super::*;
    use std::arch::aarch64::*;

    #[derive(Clone, Copy)]
    pub struct Neon(int32x4_t);

    impl Lanes for Neon {
        type M = uint32x4_t;
        const N: usize = 4;
        #[inline(always)] unsafe fn splat(v: i32) -> Self { unsafe { Neon(vdupq_n_s32(v)) } }
        #[inline(always)] unsafe fn load(p: *const i32) -> Self { unsafe { Neon(vld1q_s32(p)) } }
        #[inline(always)] unsafe fn store(self, p: *mut i32) { unsafe { vst1q_s32(p, self.0) } }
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
        #[inline(always)] unsafe fn or(a: uint32x4_t, b: uint32x4_t) -> uint32x4_t { unsafe { vorrq_u32(a, b) } }
        #[inline(always)] unsafe fn half(self) -> Self { unsafe { Neon(vshrq_n_s32(self.0, 1)) } }
        #[inline(always)] unsafe fn bits(m: uint32x4_t) -> u32 {
            unsafe { vaddvq_u32(vandq_u32(m, vld1q_u32([1u32, 2, 4, 8].as_ptr()))) }
        }
        #[inline(always)] unsafe fn and_bits(self, bits: i32) -> uint32x4_t { unsafe { vtstq_s32(self.0, vdupq_n_s32(bits)) } }
    }

    #[target_feature(enable = "neon")]
    pub unsafe fn run_neon(eng: &mut Engine, ws: &mut Workspace, gp: &GappedParams, tasks: &[DpTask],
                           out: &mut [(i32, i32, i32)]) {
        unsafe { run_lanes::<Neon>(eng, ws, gp, tasks, out) }
    }
}
