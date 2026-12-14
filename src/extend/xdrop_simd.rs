//! SIMD version of `s_NuclUngappedExtendExact`, processing 16 steps of one
//! extension at a time with the same result as the scalar kernel. Written
//! once over the `B16` trait with SSE4.1, AVX2 and NEON backends chosen at
//! runtime. On x86 the SSE4.1 form (two 128-bit halves) is preferred because
//! it avoids AVX2's cross-lane shuffles and was faster in our tests. AVX-512
//! would not help, since most extensions end in their first block or two.
//!
//! The serial loop keeps `score` (best total) and `sum` (change since the
//! last improvement). Step k improves when the running total `P_k` strictly
//! exceeds the best so far `B_{k-1}`, and stops when `P_k - B_{k-1} <
//! threshold`. Over a block of 16 steps this becomes prefix sums, prefix
//! maxima with the carried best, a one-step shift, a compare and the first
//! set bit of the mask. The HSP end is the first step reaching the final
//! best.
//!
//! Scores are 16-bit. A batch qualifies when every matrix entry fits in
//! [-127, 127] or is a wall, meaning it is below minus the largest X-drop
//! and so always stops the walk at that step. Walls are stored as -128 and
//! scored as -32768 with saturating arithmetic. Lanes before the first wall
//! are exact and lanes from it on stay below -30000, so saturation never
//! changes a decision. X-drops over 30000 use the scalar kernel.
//!
//! The right pass's threshold is `X` until its first improvement, then
//! `max(X, -(total score))` (BLAST's `X_current`).

/// kstats counters: left quiet, left fast stop, left exact, right quiet,
/// right fast stop, right exact, extensions.
#[cfg(feature = "kstats")]
pub static KSTATS: [std::sync::atomic::AtomicU64; 7] = [const { std::sync::atomic::AtomicU64::new(0) }; 7];

#[inline(always)]
fn kstat(_i: usize) {
    #[cfg(feature = "kstats")]
    KSTATS[_i].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

/// Bytes of sentinel padding around the query codes.
const QPAD: usize = 32;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Kernel {
    Avx2,
    Sse41,
    Neon,
}

impl Kernel {
    /// Backends this CPU supports, preferred first.
    pub fn available() -> Vec<Kernel> {
        #[allow(unused_mut)]
        let mut v = Vec::new();
        #[cfg(target_arch = "x86_64")]
        {
            if is_x86_feature_detected!("sse4.1") && is_x86_feature_detected!("ssse3") {
                v.push(Kernel::Sse41);
            }
            if is_x86_feature_detected!("avx2") {
                v.push(Kernel::Avx2);
            }
        }
        #[cfg(target_arch = "aarch64")]
        v.push(Kernel::Neon);
        v
    }
}

/// Per-batch data for the SIMD kernel.
pub struct SimdQuery {
    kernel: Kernel,
    /// Query blastna codes with QPAD sentinels on both sides. q_off k is
    /// `codes[QPAD + k + 1]`.
    codes: Vec<u8>,
    /// Per subject base, the scores of the 16 query codes as i8 (-128 is a
    /// wall).
    tables: [[i8; 16]; 4],
    /// A/C/G/T scores by pair code `q * 4 + s`, if none is a wall.
    pair: Option<[i8; 16]>,
    qlen: usize,
    max_x: i32,
    /// Prefix sums of the query's same-base scores, present when every
    /// same-base score is positive. Used to skip the exact-match run around
    /// a seed in `extend_blocks`.
    self_sum: Option<Vec<i32>>,
    /// Plain match/mismatch scoring on A/C/G/T: the match score and the
    /// prefix tables of the pre-check ([`Self::settle_lean`]). None
    /// otherwise.
    settle: Option<(i32, Box<SettleTables>)>,
    /// The lean pre-check's data, when `settle` is present.
    lean: Option<Lean>,
}

/// Per query position k: bases before the next sentinel to the left
/// (bits 0..6) and from k on to the right (bits 6..12), each capped at 63,
/// which no reader tells apart from more; and bit 12 when an ambiguity
/// code (4..=14) is within 33 positions. Two bytes keep the table small
/// enough to stay in cache.
#[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
pub struct Lean {
    pos: Vec<u16>,
    /// Per 16-step window after the run: the lowest score reached if the
    /// window never rises above its start, else i8::MAX. `fast_l` has
    /// step 1 in bit 15, `fast_r` in bit 0.
    fast_l: Box<[i8]>,
    fast_r: Box<[i8]>,
    /// Tables with the first step in bit 7 of the byte (for the left side).
    msb: Box<SettleTables>,
}

/// For `len` 1..=8 steps and a match mask (bit i set: step i+1 matches),
/// the steps' total, maximum prefix and minimum prefix as i8s in a u32.
type SettleTables = [[u32; 256]; 9];

fn settle_tables(r: i32, p: i32) -> Option<SettleTables> {
    settle_tables_order(r, p, false)
}

fn settle_tables_order(r: i32, p: i32, msb_first: bool) -> Option<SettleTables> {
    if 8 * r.max(-p) > 127 {
        return None;
    }
    let mut t = [[0u32; 256]; 9];
    // len 0: no steps (total 0, max -128, min 127), neutral when combined
    for e in t[0].iter_mut() {
        *e = (0x80u32 << 8) | (127u32 << 16);
    }
    for (len, row) in t.iter_mut().enumerate().skip(1) {
        for (mask, e) in row.iter_mut().enumerate() {
            let (mut acc, mut mx, mut mn) = (0i32, i32::MIN, i32::MAX);
            for k in 0..len {
                let bit = if msb_first { 7 - k } else { k };
                acc += if mask >> bit & 1 == 1 { r } else { p };
                mx = mx.max(acc);
                mn = mn.min(acc);
            }
            *e = (acc as i8 as u8 as u32) | (mx as i8 as u8 as u32) << 8 | (mn as i8 as u8 as u32) << 16;
        }
    }
    Some(t)
}

impl SimdQuery {
    /// Uses the best backend. None if there is none or the matrix or
    /// X-drops do not qualify.
    pub fn new(buf: &[u8], qlen: usize, m: &[[i32; 16]; 16], x_dropoffs: &[i32]) -> Option<Self> {
        Self::new_with(*Kernel::available().first()?, buf, qlen, m, x_dropoffs)
    }

    /// `kernel` must be in `Kernel::available()`.
    pub fn new_with(kernel: Kernel, buf: &[u8], qlen: usize, m: &[[i32; 16]; 16], x_dropoffs: &[i32]) -> Option<Self> {
        Self::new_in(kernel, buf, qlen, m, x_dropoffs, &mut crate::seq::keep::Keep::default())
    }

    /// [`Self::new_with`] using buffers from `keep`. [`Self::recycle`]
    /// returns them.
    pub fn new_in(kernel: Kernel, buf: &[u8], qlen: usize, m: &[[i32; 16]; 16], x_dropoffs: &[i32],
                  keep: &mut crate::seq::keep::Keep) -> Option<Self> {
        assert!(Kernel::available().contains(&kernel), "{kernel:?} is not available on this CPU");
        let max_x = x_dropoffs.iter().copied().max().unwrap_or(0);
        if max_x > 30000 || max_x < 0 {
            return None;
        }
        let mut tables = [[0i8; 16]; 4];
        for (s, t) in tables.iter_mut().enumerate() {
            for c in 0..16 {
                let v = m[c][s];
                t[c] = if (-127..=127).contains(&v) {
                    v as i8
                } else if v < -max_x {
                    -128
                } else {
                    return None;
                };
            }
        }
        let mut pair = [0i8; 16];
        for q in 0..4 {
            for (s, t) in tables.iter().enumerate() {
                pair[q * 4 + s] = t[q];
            }
        }
        let pair = pair.iter().all(|&v| v != -128).then_some(pair);
        let mut codes = keep.take(buf.len() + 2 * QPAD, Vec::with_capacity);
        codes.resize(QPAD, 15);
        codes.extend_from_slice(buf);
        codes.resize(codes.len() + QPAD, 15);
        let self_sum = (0..4).all(|b| m[b][b] > 0).then(|| {
            let mut acc = 0i32;
            let mut v = keep.take(qlen + 1, Vec::with_capacity);
            v.push(0);
            for &c in &buf[1..=qlen] {
                // Runs never include ambiguity codes or sentinels.
                acc += if c < 4 { m[c as usize][c as usize] } else { 0 };
                v.push(acc);
            }
            v
        });
        // Plain scoring: one positive match score and one negative
        // mismatch score among A/C/G/T.
        let settle = (|| {
            let r = m[0][0];
            let p = m[0][1];
            // Code 15 (the sentinel between contexts) must be a wall.
            if r <= 0 || p >= 0 || self_sum.is_none() || tables.iter().any(|t| t[15] != -128) {
                return None;
            }
            for a in 0..4 {
                for b in 0..4 {
                    if m[a][b] != if a == b { r } else { p } {
                        return None;
                    }
                }
            }
            settle_tables(r, p).map(|t| (r, Box::new(t)))
        })();
        let lean = settle.as_ref().and_then(|_| {
            let msb = settle_tables_order(m[0][0], m[0][1], true)?;
            let n = qlen;
            let code = |k: usize| codes[QPAD + 1 + k];
            let mut pos = vec![0u16; n];
            let mut run = 0u16;
            for (k, e) in pos.iter_mut().enumerate() {
                *e = run.min(63);
                run = if code(k) == 15 { 0 } else { run + 1 };
            }
            let mut run = 0u16;
            for k in (0..n).rev() {
                run = if code(k) == 15 { 0 } else { run + 1 };
                pos[k] |= run.min(63) << 6;
            }
            // ambiguity within [k-33, k+33)
            let amb: Vec<bool> = (0..n).map(|k| (4..=14).contains(&code(k))).collect();
            let mut pref = vec![0u32; n + 1];
            for k in 0..n {
                pref[k + 1] = pref[k] + amb[k] as u32;
            }
            for (k, e) in pos.iter_mut().enumerate() {
                let (a, b) = (k.saturating_sub(33), (k + 33).min(n));
                if pref[b] > pref[a] {
                    *e |= 1 << 12;
                }
            }
            let (r, p) = (m[0][0], m[0][1]);
            let window = |lsb: bool| -> Box<[i8]> {
                (0..1u32 << 16)
                    .map(|b| {
                        let (mut acc, mut mx, mut mn) = (0i32, 0i32, 0i32);
                        for k in 0..16 {
                            let bit = if lsb { k } else { 15 - k };
                            acc += if b >> bit & 1 == 1 { r } else { p };
                            mx = mx.max(acc);
                            mn = mn.min(acc);
                        }
                        if mx > 0 { i8::MAX } else { mn.max(-127) as i8 }
                    })
                    .collect()
            };
            Some(Lean { pos, msb: Box::new(msb), fast_l: window(false), fast_r: window(true) })
        });
        Some(SimdQuery { kernel, codes, tables, pair, qlen, max_x, self_sum, settle, lean })
    }

    /// Returns the query copies to `keep`.
    pub fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        keep.give(self.codes);
        if let Some(v) = self.self_sum {
            keep.give(v);
        }
    }

    pub fn max_x(&self) -> i32 {
        self.max_x
    }

    pub fn kernel(&self) -> Kernel {
        self.kernel
    }

    /// Same as `ungapped::extend_profile`. `bases` is the padded unpacked
    /// library buffer and `s0` the index of this subject's first base.
    #[inline]
    pub fn extend(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        debug_assert!(s0 >= 16 && s0 + s_len + 16 <= bases.len());
        // SAFETY: the kernel was checked against this CPU, and all loads
        // stay within the QPAD and packed::PAD padding checked above.
        unsafe {
            match self.kernel {
                #[cfg(target_arch = "x86_64")]
                Kernel::Avx2 => x86::extend_avx2::<false>(self, bases, s0, s_len, q_off, s_off, x),
                #[cfg(target_arch = "x86_64")]
                Kernel::Sse41 => x86::extend_sse41::<false>(self, bases, s0, s_len, q_off, s_off, x),
                #[cfg(target_arch = "aarch64")]
                Kernel::Neon => neon::extend_neon::<false>(self, bases, s0, s_len, q_off, s_off, x),
                #[allow(unreachable_patterns)]
                k => unreachable!("{k:?} on this architecture"),
            }
        }
    }
}

impl SimdQuery {
    /// [`SimdQuery::extend`] on 2-bit packed subject bases, which have no
    /// padding.
    #[inline]
    pub fn extend_packed(&self, packed: &[u8], s_len: usize, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        unsafe {
            match self.kernel {
                #[cfg(target_arch = "x86_64")]
                Kernel::Avx2 => x86::extend_avx2::<true>(self, packed, 0, s_len, q_off, s_off, x),
                #[cfg(target_arch = "x86_64")]
                Kernel::Sse41 => x86::extend_sse41::<true>(self, packed, 0, s_len, q_off, s_off, x),
                #[cfg(target_arch = "aarch64")]
                Kernel::Neon => neon::extend_neon::<true>(self, packed, 0, s_len, q_off, s_off, x),
                #[allow(unreachable_patterns)]
                k => unreachable!("{k:?}: no SIMD kernel"),
            }
        }
    }
}

/// 16 i16 steps in one or two registers, plus the byte vectors they come
/// from. Masks have all bits of a lane set.
pub trait B16: Copy {
    type Bytes: Copy;
    unsafe fn load_bytes(p: *const u8) -> Self::Bytes;
    unsafe fn rev_bytes(b: Self::Bytes) -> Self::Bytes;
    /// Unpacks 16 bases from a 32-bit window, base 0 in bits 31:30, one per
    /// byte. `expand_rev` returns them reversed.
    unsafe fn expand(x: u32) -> Self::Bytes;
    unsafe fn expand_rev(x: u32) -> Self::Bytes;
    /// Bit j is set when byte j of a and b are equal.
    unsafe fn eq_bytes(a: Self::Bytes, b: Self::Bytes) -> u32;
    /// i8 scores of 16 steps by table lookup per subject base. -128 is a
    /// wall.
    unsafe fn lookup(t: &[Self::Bytes; 4], qc: Self::Bytes, sc: Self::Bytes) -> Self::Bytes;
    /// Whether every query code is A/C/G/T.
    unsafe fn all_acgt(qc: Self::Bytes) -> bool;
    /// i8 scores of 16 A/C/G/T steps from one table indexed by `q * 4 + s`.
    unsafe fn lookup_pair(t: Self::Bytes, qc: Self::Bytes, sc: Self::Bytes) -> Self::Bytes;
    /// Whether any byte is a wall (-128).
    unsafe fn has_wall(r: Self::Bytes) -> bool;
    unsafe fn widen(r: Self::Bytes) -> Self;
    /// Widens to i16 with walls as -32768.
    unsafe fn widen_walls(r: Self::Bytes) -> Self;
    /// Sets lanes from `n` on to 0, which neither improves nor stops.
    unsafe fn keep_first(self, n: usize) -> Self;
    unsafe fn splat(v: i16) -> Self;
    /// Wrapping.
    unsafe fn add(self, o: Self) -> Self;
    unsafe fn sub(self, o: Self) -> Self;
    /// Saturating.
    unsafe fn subs(self, o: Self) -> Self;
    unsafe fn max(self, o: Self) -> Self;
    unsafe fn gt(self, o: Self) -> Self;
    unsafe fn eq(self, o: Self) -> Self;
    /// m ? b : a, per lane.
    unsafe fn blend(m: Self, a: Self, b: Self) -> Self;
    /// Saturating prefix sums over the 16 lanes.
    unsafe fn prefix_sum(self) -> Self;
    /// Prefix maxima, including 0. Callers max with a carried best >= 0.
    unsafe fn prefix_max(self) -> Self;
    /// Shifts by one lane; lane 0 gets 0.
    unsafe fn shift_one(self) -> Self;
    unsafe fn hmin(self) -> i32;
    unsafe fn hmax(self) -> i32;
    /// Lane 15.
    unsafe fn last(self) -> i32;
    unsafe fn lanes(self) -> [i16; 16];
    /// Bit j is set when lane j of the mask is.
    unsafe fn bits(m: Self) -> u32;
}

/// Scores of 16 steps, walls as -32768 and steps from `n` on as 0. Walls
/// only come from sentinels and ambiguity codes, so all-A/C/G/T blocks skip
/// the wall fix-up.
#[inline(always)]
unsafe fn score<B: B16>(t: &[B::Bytes; 4], tp: Option<B::Bytes>, qc: B::Bytes, sc: B::Bytes, n: usize) -> B {
    unsafe {
        // All A/C/G/T: one lookup by pair code and no walls.
        if let Some(tp) = tp {
            if B::all_acgt(qc) {
                let v = B::widen(B::lookup_pair(tp, qc, sc));
                return if n < 16 { v.keep_first(n) } else { v };
            }
        }
        let r = B::lookup(t, qc, sc);
        let v = if B::has_wall(r) { B::widen_walls(r) } else { B::widen(r) };
        if n < 16 { v.keep_first(n) } else { v }
    }
}


#[cfg(target_arch = "x86_64")]
/// A side's block summary from `n` steps of `bits` (first step in bit 0
/// for `lsb`, else bit 15), with neutral entries for missing lengths.
#[inline(always)]
fn lean_block(t: &SettleTables, bits: u32, n: usize, msb: bool) -> (i32, i32) {
    let lo = n.min(8);
    let hi = n - lo;
    let (b1, b2) = if msb { (bits >> 8, bits) } else { (bits, bits >> 8) };
    let e = |len: usize, b: u32| {
        let v = t[len.min(8)][(b & 0xFF) as usize];
        (v as u8 as i8 as i32, (v >> 8) as u8 as i8 as i32, (v >> 16) as u8 as i8 as i32)
    };
    let (t1, m1, n1) = e(lo, b1);
    let (_, m2, n2) = e(hi, b2);
    (m1.max(t1 + m2), n1.min(t1 + n2))
}

impl SimdQuery {
    /// The pre-check: when the exact extension from (`q_off`, `s_off`)
    /// gains nothing on either side beyond the seed's exact-match run, that
    /// result (q_start, s_start, length, score), as the kernel would give
    /// it; None when it may gain or the case is not covered, and the caller
    /// runs the kernel. With plain match/mismatch scoring only. Sentinel
    /// and ambiguity positions are precomputed per query position.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    pub fn settle_lean(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32)
                       -> Option<(i32, i32, i32, i32)> {
        if let Some(v) = self.settle_fast(bases, s0, s_len, q_off, s_off, x) {
            return Some(v);
        }
        self.settle_slow(bases, s0, s_len, q_off, s_off, x)
    }

    /// The pre-check is x86_64 only: elsewhere every extension runs the
    /// kernel.
    #[cfg(not(target_arch = "x86_64"))]
    #[inline(always)]
    pub fn settle_lean(&self, _bases: &[u8], _s0: usize, _s_len: usize, _q_off: usize, _s_off: usize, _x: i32)
                       -> Option<(i32, i32, i32, i32)> {
        None
    }

    #[cfg(not(target_arch = "x86_64"))]
    #[inline(always)]
    pub fn settles_below(&self, _bases: &[u8], _s0: usize, _s_len: usize, _q_off: usize, _s_off: usize, _x: i32,
                         _cutoff: i32) -> bool {
        false
    }

    /// Whether the fast path settles the extension below `cutoff`: an
    /// unkept extension, so a seed that adds no output.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    pub fn settles_below(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32, cutoff: i32)
                         -> bool {
        self.settle_fast(bases, s0, s_len, q_off, s_off, x).is_some_and(|v| v.3 < cutoff)
    }

    /// The pre-check's fast path: no ambiguity within 33 bases either side
    /// and the subject not within 32 bases of its ends.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    fn settle_fast(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32)
                   -> Option<(i32, i32, i32, i32)> {
        use std::arch::x86_64::*;
        let (Some((r, _)), Some(lean)) = (&self.settle, &self.lean) else { return None };
        let r = *r;
        let info = *lean.pos.get(q_off)? as u32;
        if info >> 12 == 0 && s_off >= 32 && s_off + 32 <= s_len {
            // Fast path: no ambiguity within 33 bases either side. Steps
            // past the nearest wall count as mismatches: they cannot raise
            // a side's maximum, so a window that settles this way settles
            // the same at the wall, and one that does not goes the slow way.
            // SAFETY: within the QPAD and packed::PAD padding.
            unsafe {
                let qp = self.codes.as_ptr().add(QPAD + 1 + q_off);
                let sp = bases.as_ptr().add(s0 + s_off);
                let eq = |d: isize| {
                    let qv = _mm_loadu_si128(qp.offset(d) as *const __m128i);
                    let sv = _mm_loadu_si128(sp.offset(d) as *const __m128i);
                    _mm_movemask_epi8(_mm_cmpeq_epi8(qv, sv)) as u32
                };
                let (lroom, rroom) = (info & 63, (info >> 6) & 63);
                let keep_l = if lroom >= 32 { u32::MAX } else { !(u32::MAX >> lroom) };
                let keep_r = if rroom >= 32 { u32::MAX } else { (1u32 << rroom) - 1 };
                let ml = (eq(-16) << 16 | eq(-32)) & keep_l;
                let mr = (eq(0) | eq(16) << 16) & keep_r;
                let run_l = (!ml).leading_zeros();
                let run_r = (!mr).trailing_zeros();
                if run_l <= 16 && run_r <= 16 {
                    let vl = *lean.fast_l.get_unchecked(((ml << run_l) >> 16) as usize) as i32;
                    let vr = *lean.fast_r.get_unchecked(((mr >> run_r) & 0xFFFF) as usize) as i32;
                    let run = (run_l + run_r) as i32;
                    let xs = -x;
                    let thr = xs.max(-(r * run));
                    if vl < xs && vr < thr {
                        return Some(((q_off as u32 - run_l) as i32, s_off as i32 - run_l as i32, run, r * run));
                    }
                }
            }
        }
        None
    }

    /// The pre-check's general path, for what the fast path leaves.
    #[cfg(target_arch = "x86_64")]
    #[inline(always)]
    fn settle_slow(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32)
                   -> Option<(i32, i32, i32, i32)> {
        use std::arch::x86_64::*;
        let (Some((r, t)), Some(lean)) = (&self.settle, &self.lean) else { return None };
        let r = *r;
        let info = *lean.pos.get(q_off)? as u32;
        if info >> 12 & 1 != 0 || s_off < 16 || s_off + 16 > s_len {
            return None;
        }
        unsafe {
            let xs = -x;
            let qp = self.codes.as_ptr().add(QPAD + 1 + q_off);
            let sp = bases.as_ptr().add(s0 + s_off);
            let eq = |d: isize| {
                let qv = _mm_loadu_si128(qp.offset(d) as *const __m128i);
                let sv = _mm_loadu_si128(sp.offset(d) as *const __m128i);
                _mm_movemask_epi8(_mm_cmpeq_epi8(qv, sv)) as u32
            };
            // Left: bit 31 is step 1 (position q_off-1).
            let ml = eq(-16) << 16 | eq(-32);
            let nl = s_off.min(q_off);
            let lroom = (info & 63) as usize;
            let run_l = ((!ml).leading_zeros() as usize).min(nl);
            let in_l = run_l <= 16 || run_l == nl;
            let n0 = (nl - run_l).min(16);
            let wl = lroom.saturating_sub(run_l);
            let walled = wl < n0;
            let n = n0.min(wl);
            let bits = (ml << run_l.min(16)) >> 16 & (0xFFFFu32 << (16 - n)) & 0xFFFF;
            let (mx, mn) = lean_block(&lean.msb, bits, n, true);
            let mn = if walled { i32::MIN } else { mn };
            let ok_l = in_l & ((n0 == 0) | ((mx <= 0) & (mn < xs)));
            let score_left = r * run_l as i32;
            // Right: bit 0 is step 1 (position q_off).
            let mr = eq(0) | eq(16) << 16;
            let nr = (self.qlen - q_off).min(s_len - s_off);
            let rroom = ((info >> 6) & 63) as usize;
            let run_r = ((!mr).trailing_zeros() as usize).min(nr);
            let in_r = run_r <= 16 || run_r == nr;
            let n0 = (nr - run_r).min(16);
            let wr = rroom.saturating_sub(run_r);
            let walled = wr < n0;
            let n = n0.min(wr);
            let bits = (mr >> run_r.min(16)) & ((1u32 << n) - 1);
            let (mx, mn) = lean_block(t, bits, n, false);
            let mn = if walled { i32::MIN } else { mn };
            let bc = r * run_r as i32;
            let thr = if bc > 0 { xs.max(-(score_left + bc)) } else { xs };
            let ok_r = in_r & ((n0 == 0) | ((mx <= 0) & (mn < thr)));
            if ok_l & ok_r {
                let run = run_l + run_r;
                Some(((q_off - run_l) as i32, s_off as i32 - run_l as i32, run as i32, r * run as i32))
            } else {
                None
            }
        }
    }
}


/// Bases pos..pos+16 of packed bytes `p` as a u32, base `pos` in bits
/// 31:30. Bytes outside 0..nb read as 0.
#[inline(always)]
unsafe fn window32(p: *const u8, nb: usize, pos: isize) -> u32 {
    let b = pos >> 2;
    let w = if b >= 0 && b as usize + 8 <= nb {
        unsafe { u64::from_be(std::ptr::read_unaligned(p.offset(b) as *const u64)) }
    } else {
        let mut w = 0u64;
        for k in 0..8isize {
            let i = b + k;
            let v = if i >= 0 && (i as usize) < nb { unsafe { *p.offset(i) } } else { 0 };
            w = w << 8 | v as u64;
        }
        w
    };
    ((w << (2 * (pos & 3))) >> 32) as u32
}

/// The subject's 16 bases from `pos`.
#[inline(always)]
unsafe fn s_fwd<B: B16, const PK: bool>(sp: *const u8, nb: usize, pos: isize) -> B::Bytes {
    unsafe { if PK { B::expand(window32(sp, nb, pos)) } else { B::load_bytes(sp.offset(pos)) } }
}

/// The subject's 16 bases before `end`, reversed.
#[inline(always)]
unsafe fn s_rev<B: B16, const PK: bool>(sp: *const u8, nb: usize, end: isize) -> B::Bytes {
    unsafe { if PK { B::expand_rev(window32(sp, nb, end - 16)) } else { B::rev_bytes(B::load_bytes(sp.offset(end - 16))) } }
}

/// Length of the exact-match run forward from `q[0]` / `s[0]`, at most `n`.
/// Codes above 3 never equal a 2-bit base.
#[inline(always)]
unsafe fn run_fwd<B: B16, const PK: bool>(q: *const u8, sp: *const u8, nb: usize, s: isize, n: usize) -> usize {
    let mut r = 0;
    while r < n {
        let ne = unsafe { !B::eq_bytes(B::load_bytes(q.add(r)), s_fwd::<B, PK>(sp, nb, s + r as isize)) } & 0xFFFF;
        if ne != 0 {
            return (r + ne.trailing_zeros() as usize).min(n);
        }
        r += 16;
    }
    n
}

/// Length of the exact-match run backward from `q[-1]` / `s[-1]`, at most `n`.
#[inline(always)]
unsafe fn run_back<B: B16, const PK: bool>(q: *const u8, sp: *const u8, nb: usize, s: isize, n: usize) -> usize {
    let mut r = 0;
    while r < n {
        // Bit 15 is the position just before those already checked.
        let ne = unsafe { !B::eq_bytes(B::load_bytes(q.sub(r + 16)), s_fwd::<B, PK>(sp, nb, s - r as isize - 16)) } & 0xFFFF;
        if ne != 0 {
            return (r + (ne << 16).leading_zeros() as usize).min(n);
        }
        r += 16;
    }
    n
}

/// A block's total, maximum prefix and minimum prefix, relative to its
/// start. A wall saturates the prefixes low, so the block is never quiet.
#[inline(always)]
unsafe fn summary<B: B16>(v: B) -> (i32, i32, i32) {
    unsafe {
        let p = v.prefix_sum();
        (p.last(), p.hmax(), p.hmin())
    }
}

struct Block {
    /// First lane that stops, or 16.
    stop: usize,
    /// Best total before the stop or block end, relative to the block start.
    best_rel: i32,
    /// First lane reaching `best_rel`, when it beats the carried best.
    first_best: usize,
    /// Total after the block, relative to its start.
    last_p: i32,
}

enum Threshold {
    Const(i32),
    /// max(xs, -(base + b_prev)) once `b_prev > improved_above`, else xs.
    Right { xs: i32, base: i32, improved_above: i32 },
}

/// A block with constant threshold `thr`. `bc_rel` is the carried best
/// relative to the block start, in 0..=X-drop.
#[inline(always)]
unsafe fn block<B: B16>(v: B, bc_rel: i32, thr: B, n: usize) -> Block {
    unsafe {
        let p = v.prefix_sum();
        let bcv = B::splat(bc_rel as i16);
        let b = p.prefix_max().max(bcv);
        let b_prev = b.shift_one().max(bcv);
        let stop_mask = thr.gt(p.subs(b_prev));
        finish(p, b, b_prev, stop_mask, bc_rel, n)
    }
}

#[inline(always)]
unsafe fn block_right<B: B16>(v: B, bc_rel: i32, thr: Threshold, n: usize) -> Block {
    unsafe {
        match thr {
            Threshold::Const(xs) => block(v, bc_rel, B::splat(xs as i16), n),
            Threshold::Right { xs, base, improved_above } => {
                let p = v.prefix_sum();
                let bcv = B::splat(bc_rel as i16);
                let b = p.prefix_max().max(bcv);
                let b_prev = b.shift_one().max(bcv);
                let xv = B::splat(xs as i16);
                // Total before the step is base + b_prev, which fits in i16 here.
                let total = B::splat(base as i16).add(b_prev);
                let t_imp = xv.max(B::splat(0).sub(total));
                let improved = b_prev.gt(B::splat(improved_above as i16));
                let thr = B::blend(improved, xv, t_imp);
                let stop_mask = thr.gt(p.subs(b_prev));
                finish(p, b, b_prev, stop_mask, bc_rel, n)
            }
        }
    }
}

#[inline(always)]
unsafe fn finish<B: B16>(p: B, b: B, b_prev: B, stop_mask: B, bc_rel: i32, n: usize) -> Block {
    unsafe {
        let valid = (1u32 << n) - 1;
        let bits = B::bits(stop_mask) & valid;
        let (stop, best_rel, last_p) = if bits == 0 && n == 16 {
            // Common case: a full block that does not stop.
            (16, b.last(), p.last())
        } else {
            let stop = if bits == 0 { 16 } else { bits.trailing_zeros() as usize };
            let last = n - 1;
            let best_rel = if stop < 16 { b_prev.lanes()[stop] as i32 } else { b.lanes()[last] as i32 };
            (stop, best_rel, p.lanes()[last] as i32)
        };
        let mut first_best = 0;
        if best_rel > bc_rel {
            // First step reaching the best, before the stop.
            let lim = stop.min(n);
            let eq = B::bits(p.eq(B::splat(best_rel as i16))) & ((1u32 << lim) - 1);
            first_best = eq.trailing_zeros() as usize;
        }
        Block { stop, best_rel, first_best, last_p }
    }
}

/// Both passes of one extension, over blocks of 16 steps.
#[inline(always)]
unsafe fn extend_blocks<B: B16, const PK: bool>(sq: &SimdQuery, bases: &[u8], s0: usize, s_len: usize, q_off: usize,
                                s_off: usize, x: i32) -> (i32, i32, i32, i32) {
    unsafe {
        let xs = -x;
        let t = sq.tables.map(|t| B::load_bytes(t.as_ptr() as *const u8));
        let tp = sq.pair.as_ref().map(|p| B::load_bytes(p.as_ptr() as *const u8));
        let qp = sq.codes.as_ptr().add(QPAD + 1); // q_off k at qp[k]
        // For bytes, s0 is the first base's index; for packed it is 0.
        let sp = bases.as_ptr().add(s0);
        let nb = bases.len() - s0;

        kstat(6);
        // Exact-match run around the seed. When every same-base score is
        // positive, each step of the run improves, so neither pass can stop
        // inside it. Add its score from the prefix sums in one step.
        let nl = s_off.min(q_off);
        let nr = (sq.qlen - q_off).min(s_len - s_off);
        let (run_left, run_right) = match &sq.self_sum {
            Some(_) => (run_back::<B, PK>(qp.add(q_off), sp, nb, s_off as isize, nl),
                        run_fwd::<B, PK>(qp.add(q_off), sp, nb, s_off as isize, nr)),
            None => (0, 0),
        };
        let run_score = |a: usize, b: usize| sq.self_sum.as_ref().map_or(0, |v| v[b] - v[a]);

        // Left pass: steps k = 1..=nl, query q_off-k, subject s_off-k.
        crate::kstats::hist(crate::kstats::H::XRun, (run_left + run_right) as u64);
        let mut nbl = 0u64;
        let left_run = run_score(q_off - run_left, q_off);
        let (mut pc, mut bc) = (left_run, left_run); // total and best before the block
        let mut beg_step = run_left; // step of the last improvement (0: none)
        let mut k0 = run_left;
        while k0 < nl {
            let n = (nl - k0).min(16);
            nbl += 1;
            let qc = B::rev_bytes(B::load_bytes(qp.offset(q_off as isize - k0 as isize - 16)));
            let sc = s_rev::<B, PK>(sp, nb, s_off as isize - k0 as isize);
            let v = score::<B>(&t, tp, qc, sc, n);
            // Fast path. If nothing in the block can improve (sum + max
            // prefix <= 0), the best and threshold stay fixed. Then the
            // block is either quiet and its total is added, or the pass
            // stops in it with the best unchanged.
            let (tot, pmax, pmin) = summary(v);
            let sum = pc - bc;
            if sum + pmax <= 0 {
                if sum + pmin >= xs {
                    kstat(0);
                    pc += tot;
                    k0 += 16;
                    continue;
                }
                kstat(1);
                break;
            }
            kstat(2);
            let blk = block(v, bc - pc, B::splat(xs as i16), n);
            if blk.best_rel > bc - pc {
                beg_step = k0 + blk.first_best + 1;
                bc = pc + blk.best_rel;
            }
            if blk.stop < n {
                break;
            }
            pc += blk.last_p;
            k0 += 16;
        }
        crate::kstats::hist(crate::kstats::H::XBlocksL, nbl);
        let mut nbr = 0u64;
        let score_left = bc;
        let q_start = (q_off - beg_step) as i32;
        let s_start = s_off as i32 - beg_step as i32;

        // Right pass: steps i = 0..nr, query q_off+i, subject s_off+i.
        let right_run = run_score(q_off, q_off + run_right);
        let (mut pc, mut bc) = (right_run, right_run);
        let mut end_step = run_right;
        let mut k0 = run_right;
        while k0 < nr {
            let n = (nr - k0).min(16);
            nbr += 1;
            let v = score::<B>(&t, tp, B::load_bytes(qp.add(q_off + k0)), s_fwd::<B, PK>(sp, nb, (s_off + k0) as isize), n);
            // Fast path as in the left pass. Without improvement the
            // threshold is fixed: X before the first improvement, else
            // max(X, -(left + best)).
            let (tot, pmax, pmin) = summary(v);
            let sum = pc - bc;
            if sum + pmax <= 0 {
                let thr = if bc > 0 { xs.max(-(score_left + bc)) } else { xs };
                if sum + pmin >= thr {
                    kstat(3);
                    pc += tot;
                    k0 += 16;
                    continue;
                }
                kstat(4);
                break;
            }
            kstat(5);
            // Per-step threshold. Once left + best reaches the X-drop it is
            // X from then on, and the per-lane form would not fit in 16 bits.
            let thr = if score_left + bc >= -xs {
                Threshold::Const(xs)
            } else {
                Threshold::Right { xs, base: score_left + pc, improved_above: -pc }
            };
            let blk = block_right(v, bc - pc, thr, n);
            if blk.best_rel > bc - pc {
                end_step = k0 + blk.first_best + 1;
                bc = pc + blk.best_rel;
            }
            if blk.stop < n {
                break;
            }
            pc += blk.last_p;
            k0 += 16;
        }
        crate::kstats::hist(crate::kstats::H::XBlocksR, nbr);
        let score = score_left + bc;
        (q_start, s_start, (q_off + end_step) as i32 - q_start, score)
    }
}

#[cfg(target_arch = "x86_64")]
mod x86 {
    use super::*;
    use std::arch::x86_64::*;

    /// 16 lanes in one AVX2 register
    #[derive(Clone, Copy)]
    pub struct Avx2(__m256i);
    /// 16 lanes in two SSE registers (lanes 0-7, 8-15)
    #[derive(Clone, Copy)]
    pub struct Sse41(__m128i, __m128i);

    #[inline(always)]
    unsafe fn rev128(b: __m128i) -> __m128i {
        unsafe { _mm_shuffle_epi8(b, _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0)) }
    }

    /// The i8 scores of 16 steps: `t[s][qc]` for each step's subject base s.
    #[inline(always)]
    unsafe fn lookup128(t: &[__m128i; 4], qc: __m128i, sc: __m128i) -> __m128i {
        unsafe {
            let one = _mm_set1_epi8(1);
            let two = _mm_set1_epi8(2);
            let b1 = _mm_cmpeq_epi8(_mm_and_si128(sc, one), one);
            let b2 = _mm_cmpeq_epi8(_mm_and_si128(sc, two), two);
            let lo = _mm_blendv_epi8(_mm_shuffle_epi8(t[0], qc), _mm_shuffle_epi8(t[1], qc), b1);
            let hi = _mm_blendv_epi8(_mm_shuffle_epi8(t[2], qc), _mm_shuffle_epi8(t[3], qc), b1);
            _mm_blendv_epi8(lo, hi, b2)
        }
    }

    #[inline(always)]
    unsafe fn expand128(x: u32, rev: bool) -> __m128i {
        unsafe {
            let v = _mm_cvtsi32_si128(x as i32);
            let (bcm, a, b) = if rev {
                (_mm_setr_epi8(0,0,0,0,1,1,1,1,2,2,2,2,3,3,3,3),
                 _mm_setr_epi8(0,0,0x03,0x0c,0,0,0x03,0x0c,0,0,0x03,0x0c,0,0,0x03,0x0c),
                 _mm_setr_epi8(0x03,0x0c,0,0,0x03,0x0c,0,0,0x03,0x0c,0,0,0x03,0x0c,0,0))
            } else {
                (_mm_setr_epi8(3,3,3,3,2,2,2,2,1,1,1,1,0,0,0,0),
                 _mm_setr_epi8(0x0c,0x03,0,0,0x0c,0x03,0,0,0x0c,0x03,0,0,0x0c,0x03,0,0),
                 _mm_setr_epi8(0,0,0x0c,0x03,0,0,0x0c,0x03,0,0,0x0c,0x03,0,0,0x0c,0x03))
            };
            let bc = _mm_shuffle_epi8(v, bcm);
            let hi = _mm_and_si128(_mm_srli_epi16(bc, 4), _mm_set1_epi8(0x0f));
            let idx = _mm_or_si128(_mm_and_si128(hi, a), _mm_and_si128(bc, b));
            _mm_shuffle_epi8(_mm_setr_epi8(0,1,2,3,1,0,0,0,2,0,0,0,3,0,0,0), idx)
        }
    }

    #[inline(always)]
    unsafe fn has_wall128(r: __m128i) -> bool {
        unsafe { _mm_movemask_epi8(_mm_cmpeq_epi8(r, _mm_set1_epi8(-128))) != 0 }
    }

    /// signed horizontal min of 8 i16 lanes
    #[inline(always)]
    unsafe fn hmin128(m: __m128i) -> i32 {
        unsafe {
            let bias = _mm_set1_epi16(i16::MIN);
            (_mm_extract_epi16::<0>(_mm_minpos_epu16(_mm_xor_si128(m, bias))) as u16 ^ 0x8000) as i16 as i32
        }
    }

    impl B16 for Avx2 {
        type Bytes = __m128i;
        #[inline(always)] unsafe fn load_bytes(p: *const u8) -> __m128i { unsafe { _mm_loadu_si128(p as *const __m128i) } }
        #[inline(always)] unsafe fn rev_bytes(b: __m128i) -> __m128i { unsafe { rev128(b) } }
        #[inline(always)] unsafe fn expand(x: u32) -> __m128i { unsafe { expand128(x, false) } }
        #[inline(always)] unsafe fn expand_rev(x: u32) -> __m128i { unsafe { expand128(x, true) } }
        #[inline(always)] unsafe fn eq_bytes(a: __m128i, b: __m128i) -> u32 { unsafe { _mm_movemask_epi8(_mm_cmpeq_epi8(a, b)) as u32 } }
        #[inline(always)] unsafe fn lookup(t: &[__m128i; 4], qc: __m128i, sc: __m128i) -> __m128i { unsafe { lookup128(t, qc, sc) } }
        #[inline(always)] unsafe fn all_acgt(qc: __m128i) -> bool { unsafe { _mm_testz_si128(qc, _mm_set1_epi8(0xFCu8 as i8)) != 0 } }
        #[inline(always)] unsafe fn lookup_pair(t: __m128i, qc: __m128i, sc: __m128i) -> __m128i {
            // codes are below 4, so the 16-bit shift can't carry across bytes
            unsafe { _mm_shuffle_epi8(t, _mm_or_si128(_mm_slli_epi16(qc, 2), sc)) }
        }
        #[inline(always)] unsafe fn has_wall(r: __m128i) -> bool { unsafe { has_wall128(r) } }
        #[inline(always)] unsafe fn widen(r: __m128i) -> Self { unsafe { Avx2(_mm256_cvtepi8_epi16(r)) } }
        #[inline(always)] unsafe fn widen_walls(r: __m128i) -> Self {
            unsafe {
                let v = _mm256_cvtepi8_epi16(r);
                Avx2(_mm256_blendv_epi8(v, _mm256_set1_epi16(i16::MIN), _mm256_cmpeq_epi16(v, _mm256_set1_epi16(-128))))
            }
        }
        #[inline(always)] unsafe fn keep_first(self, n: usize) -> Self {
            unsafe {
                let lanes = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
                Avx2(_mm256_and_si256(self.0, _mm256_cmpgt_epi16(_mm256_set1_epi16(n as i16), lanes)))
            }
        }
        #[inline(always)] unsafe fn splat(v: i16) -> Self { unsafe { Avx2(_mm256_set1_epi16(v)) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Avx2(_mm256_add_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Avx2(_mm256_sub_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn subs(self, o: Self) -> Self { unsafe { Avx2(_mm256_subs_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Avx2(_mm256_max_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Avx2(_mm256_cmpgt_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Avx2(_mm256_cmpeq_epi16(self.0, o.0)) } }
        #[inline(always)] unsafe fn blend(m: Self, a: Self, b: Self) -> Self { unsafe { Avx2(_mm256_blendv_epi8(a.0, b.0, m.0)) } }
        #[inline(always)] unsafe fn prefix_sum(self) -> Self {
            unsafe {
                let x = self.0;
                let x = _mm256_adds_epi16(x, _mm256_slli_si256(x, 2));
                let x = _mm256_adds_epi16(x, _mm256_slli_si256(x, 4));
                let x = _mm256_adds_epi16(x, _mm256_slli_si256(x, 8));
                Avx2(_mm256_adds_epi16(x, carry_low_last(x)))
            }
        }
        #[inline(always)] unsafe fn prefix_max(self) -> Self {
            unsafe {
                let x = self.0;
                let x = _mm256_max_epi16(x, _mm256_slli_si256(x, 2));
                let x = _mm256_max_epi16(x, _mm256_slli_si256(x, 4));
                let x = _mm256_max_epi16(x, _mm256_slli_si256(x, 8));
                Avx2(_mm256_max_epi16(x, carry_low_last(x)))
            }
        }
        #[inline(always)] unsafe fn shift_one(self) -> Self {
            unsafe { Avx2(_mm256_alignr_epi8(self.0, _mm256_permute2x128_si256(self.0, self.0, 0x08), 14)) }
        }
        #[inline(always)] unsafe fn hmin(self) -> i32 {
            unsafe { hmin128(_mm_min_epi16(_mm256_castsi256_si128(self.0), _mm256_extracti128_si256::<1>(self.0))) }
        }
        #[inline(always)] unsafe fn hmax(self) -> i32 {
            // max via bitwise not, which reverses signed order without overflow
            unsafe { !Avx2(_mm256_xor_si256(self.0, _mm256_set1_epi16(-1))).hmin() }
        }
        #[inline(always)] unsafe fn last(self) -> i32 { unsafe { _mm256_extract_epi16::<15>(self.0) as i16 as i32 } }
        #[inline(always)] unsafe fn lanes(self) -> [i16; 16] {
            unsafe {
                let mut a = [0i16; 16];
                _mm256_storeu_si256(a.as_mut_ptr() as *mut __m256i, self.0);
                a
            }
        }
        #[inline(always)] unsafe fn bits(m: Self) -> u32 {
            unsafe {
                let packed = _mm_packs_epi16(_mm256_castsi256_si128(m.0), _mm256_extracti128_si256::<1>(m.0));
                _mm_movemask_epi8(packed) as u32
            }
        }
    }

    /// Word 7 (last of the low half) broadcast into the high half; zeros below.
    #[inline(always)]
    unsafe fn carry_low_last(x: __m256i) -> __m256i {
        unsafe {
            let w = _mm256_unpackhi_epi64(_mm256_shufflehi_epi16(x, 0xFF), _mm256_shufflehi_epi16(x, 0xFF));
            _mm256_permute2x128_si256(w, w, 0x08)
        }
    }

    impl B16 for Sse41 {
        type Bytes = __m128i;
        #[inline(always)] unsafe fn load_bytes(p: *const u8) -> __m128i { unsafe { _mm_loadu_si128(p as *const __m128i) } }
        #[inline(always)] unsafe fn rev_bytes(b: __m128i) -> __m128i { unsafe { rev128(b) } }
        #[inline(always)] unsafe fn expand(x: u32) -> __m128i { unsafe { expand128(x, false) } }
        #[inline(always)] unsafe fn expand_rev(x: u32) -> __m128i { unsafe { expand128(x, true) } }
        #[inline(always)] unsafe fn eq_bytes(a: __m128i, b: __m128i) -> u32 { unsafe { _mm_movemask_epi8(_mm_cmpeq_epi8(a, b)) as u32 } }
        #[inline(always)] unsafe fn lookup(t: &[__m128i; 4], qc: __m128i, sc: __m128i) -> __m128i { unsafe { lookup128(t, qc, sc) } }
        #[inline(always)] unsafe fn all_acgt(qc: __m128i) -> bool { unsafe { _mm_testz_si128(qc, _mm_set1_epi8(0xFCu8 as i8)) != 0 } }
        #[inline(always)] unsafe fn lookup_pair(t: __m128i, qc: __m128i, sc: __m128i) -> __m128i {
            // codes are below 4, so the 16-bit shift can't carry across bytes
            unsafe { _mm_shuffle_epi8(t, _mm_or_si128(_mm_slli_epi16(qc, 2), sc)) }
        }
        #[inline(always)] unsafe fn has_wall(r: __m128i) -> bool { unsafe { has_wall128(r) } }
        #[inline(always)] unsafe fn widen(r: __m128i) -> Self {
            unsafe { Sse41(_mm_cvtepi8_epi16(r), _mm_cvtepi8_epi16(_mm_srli_si128(r, 8))) }
        }
        #[inline(always)] unsafe fn widen_walls(r: __m128i) -> Self {
            unsafe {
                let Sse41(lo, hi) = Self::widen(r);
                let (wall, min) = (_mm_set1_epi16(-128), _mm_set1_epi16(i16::MIN));
                Sse41(_mm_blendv_epi8(lo, min, _mm_cmpeq_epi16(lo, wall)), _mm_blendv_epi8(hi, min, _mm_cmpeq_epi16(hi, wall)))
            }
        }
        #[inline(always)] unsafe fn keep_first(self, n: usize) -> Self {
            unsafe {
                let nv = _mm_set1_epi16(n as i16);
                let l0 = _mm_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7);
                let l1 = _mm_setr_epi16(8, 9, 10, 11, 12, 13, 14, 15);
                Sse41(_mm_and_si128(self.0, _mm_cmpgt_epi16(nv, l0)), _mm_and_si128(self.1, _mm_cmpgt_epi16(nv, l1)))
            }
        }
        #[inline(always)] unsafe fn splat(v: i16) -> Self { unsafe { let x = _mm_set1_epi16(v); Sse41(x, x) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Sse41(_mm_add_epi16(self.0, o.0), _mm_add_epi16(self.1, o.1)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Sse41(_mm_sub_epi16(self.0, o.0), _mm_sub_epi16(self.1, o.1)) } }
        #[inline(always)] unsafe fn subs(self, o: Self) -> Self { unsafe { Sse41(_mm_subs_epi16(self.0, o.0), _mm_subs_epi16(self.1, o.1)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Sse41(_mm_max_epi16(self.0, o.0), _mm_max_epi16(self.1, o.1)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Sse41(_mm_cmpgt_epi16(self.0, o.0), _mm_cmpgt_epi16(self.1, o.1)) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Sse41(_mm_cmpeq_epi16(self.0, o.0), _mm_cmpeq_epi16(self.1, o.1)) } }
        #[inline(always)] unsafe fn blend(m: Self, a: Self, b: Self) -> Self {
            unsafe { Sse41(_mm_blendv_epi8(a.0, b.0, m.0), _mm_blendv_epi8(a.1, b.1, m.1)) }
        }
        #[inline(always)] unsafe fn prefix_sum(self) -> Self {
            unsafe {
                let ps = |x: __m128i| {
                    let x = _mm_adds_epi16(x, _mm_slli_si128(x, 2));
                    let x = _mm_adds_epi16(x, _mm_slli_si128(x, 4));
                    _mm_adds_epi16(x, _mm_slli_si128(x, 8))
                };
                let (lo, hi) = (ps(self.0), ps(self.1));
                Sse41(lo, _mm_adds_epi16(hi, _mm_shuffle_epi32(_mm_shufflehi_epi16(lo, 0xFF), 0xFF)))
            }
        }
        #[inline(always)] unsafe fn prefix_max(self) -> Self {
            unsafe {
                let pm = |x: __m128i| {
                    let x = _mm_max_epi16(x, _mm_slli_si128(x, 2));
                    let x = _mm_max_epi16(x, _mm_slli_si128(x, 4));
                    _mm_max_epi16(x, _mm_slli_si128(x, 8))
                };
                let (lo, hi) = (pm(self.0), pm(self.1));
                Sse41(lo, _mm_max_epi16(hi, _mm_shuffle_epi32(_mm_shufflehi_epi16(lo, 0xFF), 0xFF)))
            }
        }
        #[inline(always)] unsafe fn shift_one(self) -> Self {
            unsafe { Sse41(_mm_slli_si128(self.0, 2), _mm_alignr_epi8(self.1, self.0, 14)) }
        }
        #[inline(always)] unsafe fn hmin(self) -> i32 { unsafe { hmin128(_mm_min_epi16(self.0, self.1)) } }
        #[inline(always)] unsafe fn hmax(self) -> i32 {
            unsafe {
                let ones = _mm_set1_epi16(-1);
                !hmin128(_mm_min_epi16(_mm_xor_si128(self.0, ones), _mm_xor_si128(self.1, ones)))
            }
        }
        #[inline(always)] unsafe fn last(self) -> i32 { unsafe { _mm_extract_epi16::<7>(self.1) as i16 as i32 } }
        #[inline(always)] unsafe fn lanes(self) -> [i16; 16] {
            unsafe {
                let mut a = [0i16; 16];
                _mm_storeu_si128(a.as_mut_ptr() as *mut __m128i, self.0);
                _mm_storeu_si128(a.as_mut_ptr().add(8) as *mut __m128i, self.1);
                a
            }
        }
        #[inline(always)] unsafe fn bits(m: Self) -> u32 { unsafe { _mm_movemask_epi8(_mm_packs_epi16(m.0, m.1)) as u32 } }
    }

    #[target_feature(enable = "avx2")]
    pub(super) unsafe fn extend_avx2<const PK: bool>(sq: &SimdQuery, bases: &[u8], s0: usize, s_len: usize, q_off: usize,
                                     s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        unsafe { extend_blocks::<Avx2, PK>(sq, bases, s0, s_len, q_off, s_off, x) }
    }

    #[target_feature(enable = "sse4.1,ssse3")]
    pub(super) unsafe fn extend_sse41<const PK: bool>(sq: &SimdQuery, bases: &[u8], s0: usize, s_len: usize, q_off: usize,
                                      s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        unsafe { extend_blocks::<Sse41, PK>(sq, bases, s0, s_len, q_off, s_off, x) }
    }
}

#[cfg(target_arch = "aarch64")]
mod neon {
    use super::*;
    use std::arch::aarch64::*;

    /// 16 lanes in two NEON registers (lanes 0-7, 8-15)
    #[derive(Clone, Copy)]
    pub struct Neon(int16x8_t, int16x8_t);

    const W8: [u8; 8] = [1, 2, 4, 8, 16, 32, 64, 128];
    const W16: [u16; 8] = [1, 2, 4, 8, 16, 32, 64, 128];

    #[inline(always)]
    unsafe fn m(x: int16x8_t) -> uint16x8_t {
        unsafe { vreinterpretq_u16_s16(x) }
    }
    #[inline(always)]
    unsafe fn s(x: uint16x8_t) -> int16x8_t {
        unsafe { vreinterpretq_s16_u16(x) }
    }

    impl B16 for Neon {
        type Bytes = uint8x16_t;
        #[inline(always)] unsafe fn load_bytes(p: *const u8) -> uint8x16_t { unsafe { vld1q_u8(p) } }
        #[inline(always)] unsafe fn expand(x: u32) -> uint8x16_t {
            let a: [u8; 16] = std::array::from_fn(|k| ((x >> (30 - 2 * k)) & 3) as u8);
            unsafe { vld1q_u8(a.as_ptr()) }
        }
        #[inline(always)] unsafe fn expand_rev(x: u32) -> uint8x16_t {
            let a: [u8; 16] = std::array::from_fn(|k| ((x >> (2 * k)) & 3) as u8);
            unsafe { vld1q_u8(a.as_ptr()) }
        }
        #[inline(always)] unsafe fn rev_bytes(b: uint8x16_t) -> uint8x16_t {
            unsafe { vqtbl1q_u8(b, vld1q_u8([15u8, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0].as_ptr())) }
        }
        #[inline(always)] unsafe fn eq_bytes(a: uint8x16_t, b: uint8x16_t) -> u32 {
            unsafe {
                let eq = vceqq_u8(a, b);
                let w = vld1_u8(W8.as_ptr());
                let lo = vaddv_u8(vand_u8(vget_low_u8(eq), w)) as u32;
                let hi = vaddv_u8(vand_u8(vget_high_u8(eq), w)) as u32;
                lo | hi << 8
            }
        }
        #[inline(always)] unsafe fn all_acgt(qc: uint8x16_t) -> bool { unsafe { vmaxvq_u8(qc) < 4 } }
        #[inline(always)] unsafe fn lookup_pair(t: uint8x16_t, qc: uint8x16_t, sc: uint8x16_t) -> uint8x16_t {
            unsafe { vqtbl1q_u8(t, vorrq_u8(vshlq_n_u8::<2>(qc), sc)) }
        }
        #[inline(always)] unsafe fn lookup(t: &[uint8x16_t; 4], qc: uint8x16_t, sc: uint8x16_t) -> uint8x16_t {
            unsafe {
                let b1 = vtstq_u8(sc, vdupq_n_u8(1));
                let b2 = vtstq_u8(sc, vdupq_n_u8(2));
                let lo = vbslq_u8(b1, vqtbl1q_u8(t[1], qc), vqtbl1q_u8(t[0], qc));
                let hi = vbslq_u8(b1, vqtbl1q_u8(t[3], qc), vqtbl1q_u8(t[2], qc));
                vbslq_u8(b2, hi, lo)
            }
        }
        #[inline(always)] unsafe fn has_wall(r: uint8x16_t) -> bool { unsafe { vmaxvq_u8(vceqq_u8(r, vdupq_n_u8(0x80))) != 0 } }
        #[inline(always)] unsafe fn widen(r: uint8x16_t) -> Self {
            unsafe {
                let r = vreinterpretq_s8_u8(r);
                Neon(vmovl_s8(vget_low_s8(r)), vmovl_s8(vget_high_s8(r)))
            }
        }
        #[inline(always)] unsafe fn widen_walls(r: uint8x16_t) -> Self {
            unsafe {
                let Neon(l, h) = Self::widen(r);
                let (wall, min) = (vdupq_n_s16(-128), vdupq_n_s16(i16::MIN));
                Neon(vbslq_s16(vceqq_s16(l, wall), min, l), vbslq_s16(vceqq_s16(h, wall), min, h))
            }
        }
        #[inline(always)] unsafe fn keep_first(self, n: usize) -> Self {
            unsafe {
                let nv = vdupq_n_s16(n as i16);
                let l0 = vld1q_s16([0i16, 1, 2, 3, 4, 5, 6, 7].as_ptr());
                let l1 = vld1q_s16([8i16, 9, 10, 11, 12, 13, 14, 15].as_ptr());
                Neon(vandq_s16(self.0, s(vcgtq_s16(nv, l0))), vandq_s16(self.1, s(vcgtq_s16(nv, l1))))
            }
        }
        #[inline(always)] unsafe fn splat(v: i16) -> Self { unsafe { let x = vdupq_n_s16(v); Neon(x, x) } }
        #[inline(always)] unsafe fn add(self, o: Self) -> Self { unsafe { Neon(vaddq_s16(self.0, o.0), vaddq_s16(self.1, o.1)) } }
        #[inline(always)] unsafe fn sub(self, o: Self) -> Self { unsafe { Neon(vsubq_s16(self.0, o.0), vsubq_s16(self.1, o.1)) } }
        #[inline(always)] unsafe fn subs(self, o: Self) -> Self { unsafe { Neon(vqsubq_s16(self.0, o.0), vqsubq_s16(self.1, o.1)) } }
        #[inline(always)] unsafe fn max(self, o: Self) -> Self { unsafe { Neon(vmaxq_s16(self.0, o.0), vmaxq_s16(self.1, o.1)) } }
        #[inline(always)] unsafe fn gt(self, o: Self) -> Self { unsafe { Neon(s(vcgtq_s16(self.0, o.0)), s(vcgtq_s16(self.1, o.1))) } }
        #[inline(always)] unsafe fn eq(self, o: Self) -> Self { unsafe { Neon(s(vceqq_s16(self.0, o.0)), s(vceqq_s16(self.1, o.1))) } }
        #[inline(always)] unsafe fn blend(mk: Self, a: Self, b: Self) -> Self {
            unsafe { Neon(vbslq_s16(m(mk.0), b.0, a.0), vbslq_s16(m(mk.1), b.1, a.1)) }
        }
        #[inline(always)] unsafe fn prefix_sum(self) -> Self {
            unsafe {
                let z = vdupq_n_s16(0);
                let ps = |x: int16x8_t| {
                    let x = vqaddq_s16(x, vextq_s16::<7>(z, x));
                    let x = vqaddq_s16(x, vextq_s16::<6>(z, x));
                    vqaddq_s16(x, vextq_s16::<4>(z, x))
                };
                let (lo, hi) = (ps(self.0), ps(self.1));
                Neon(lo, vqaddq_s16(hi, vdupq_laneq_s16::<7>(lo)))
            }
        }
        #[inline(always)] unsafe fn prefix_max(self) -> Self {
            unsafe {
                let z = vdupq_n_s16(0);
                let pm = |x: int16x8_t| {
                    let x = vmaxq_s16(x, vextq_s16::<7>(z, x));
                    let x = vmaxq_s16(x, vextq_s16::<6>(z, x));
                    vmaxq_s16(x, vextq_s16::<4>(z, x))
                };
                let (lo, hi) = (pm(self.0), pm(self.1));
                Neon(lo, vmaxq_s16(hi, vdupq_laneq_s16::<7>(lo)))
            }
        }
        #[inline(always)] unsafe fn shift_one(self) -> Self {
            unsafe { Neon(vextq_s16::<7>(vdupq_n_s16(0), self.0), vextq_s16::<7>(self.0, self.1)) }
        }
        #[inline(always)] unsafe fn hmin(self) -> i32 { unsafe { vminvq_s16(vminq_s16(self.0, self.1)) as i32 } }
        #[inline(always)] unsafe fn hmax(self) -> i32 { unsafe { vmaxvq_s16(vmaxq_s16(self.0, self.1)) as i32 } }
        #[inline(always)] unsafe fn last(self) -> i32 { unsafe { vgetq_lane_s16::<7>(self.1) as i32 } }
        #[inline(always)] unsafe fn lanes(self) -> [i16; 16] {
            unsafe {
                let mut a = [0i16; 16];
                vst1q_s16(a.as_mut_ptr(), self.0);
                vst1q_s16(a.as_mut_ptr().add(8), self.1);
                a
            }
        }
        #[inline(always)] unsafe fn bits(mk: Self) -> u32 {
            unsafe {
                let w = vld1q_u16(W16.as_ptr());
                let lo = vaddvq_u16(vandq_u16(m(mk.0), w)) as u32;
                let hi = vaddvq_u16(vandq_u16(m(mk.1), w)) as u32;
                lo | hi << 8
            }
        }
    }

    #[target_feature(enable = "neon")]
    pub(super) unsafe fn extend_neon<const PK: bool>(sq: &SimdQuery, bases: &[u8], s0: usize, s_len: usize,
                                                     q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        unsafe { extend_blocks::<Neon, PK>(sq, bases, s0, s_len, q_off, s_off, x) }
    }
}
