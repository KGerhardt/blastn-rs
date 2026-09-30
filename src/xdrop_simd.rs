//! AVX2 version of `s_NuclUngappedExtendExact`, 16 steps of one extension at a
//! time, with the same result as the scalar kernel.
//!
//! The serial loop keeps `score` (best total) and `sum` (change since the
//! last improvement): step k improves when the running total `P_k` exceeds
//! the best so far `B_{k-1}` (strictly; ties don't move the end), and stops
//! when `P_k - B_{k-1} < threshold`. Over a block of 16 steps that is:
//! prefix sums `p`, prefix maxima `b` (with the carried best), `b` shifted
//! by one step, a compare, and the first set bit of the mask. The HSP end is
//! the first step that reaches the final best.
//!
//! Scores are 16-bit. A batch qualifies when every matrix entry either fits
//! in [-127, 127] or is a *wall*: below minus the largest X-drop, so that
//! scoring it stops the walk on that step whatever came before (with
//! `sum <= 0` before any step, `sum + m < X`). Walls are stored as -128 and
//! scored as -32768 with saturating arithmetic: a wall stops the walk at
//! its own step, and before the first wall only real scores are summed, so
//! saturation never changes a decision. X-drops over 30000 (where the
//! carried best might not fit) fall back to the scalar kernel.
//!
//! The right pass's threshold is `X` until its first improvement, then
//! `max(X, -(total score))` (BLAST's `X_current`).

#[cfg(target_arch = "x86_64")]
use std::arch::x86_64::*;

/// Block path counters (feature `kstats`): [left quiet, left fast stop, left
/// exact, right quiet, right fast stop, right exact, extensions].
#[cfg(feature = "kstats")]
pub static KSTATS: [std::sync::atomic::AtomicU64; 7] = [const { std::sync::atomic::AtomicU64::new(0) }; 7];

#[inline(always)]
fn kstat(_i: usize) {
    #[cfg(feature = "kstats")]
    KSTATS[_i].fetch_add(1, std::sync::atomic::Ordering::Relaxed);
}

/// Bytes of padding (sentinel codes) around the query codes.
const QPAD: usize = 32;

/// Per-batch data for the AVX2 kernel.
pub struct SimdQuery {
    /// the query buffer's blastna codes with QPAD sentinels on both sides;
    /// q_off k is `codes[QPAD + k + 1]`
    codes: Vec<u8>,
    /// per subject base, the 16 query codes' scores as i8 (-128 = wall)
    tables: [[i8; 16]; 4],
    qlen: usize,
    max_x: i32,
    /// when every same-base score (A:A .. T:T) is positive: `self_sum[k]` is
    /// the sum of the query's same-base scores over q_off 0..k, used to jump
    /// the exact-match run around a seed (see `extend_avx2`)
    self_sum: Option<Vec<i32>>,
}

impl SimdQuery {
    /// None when this CPU lacks AVX2 or the matrix/X-drops don't qualify.
    pub fn new(buf: &[u8], qlen: usize, m: &[[i32; 16]; 16], x_dropoffs: &[i32]) -> Option<Self> {
        if !cpu_has_avx2() {
            return None;
        }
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
        let mut codes = vec![15u8; QPAD];
        codes.extend_from_slice(buf);
        codes.resize(codes.len() + QPAD, 15);
        let self_sum = (0..4).all(|b| m[b][b] > 0).then(|| {
            let mut acc = 0i32;
            let mut v = Vec::with_capacity(qlen + 1);
            v.push(0);
            for &c in &buf[1..=qlen] {
                // runs never include ambiguity codes or sentinels
                acc += if c < 4 { m[c as usize][c as usize] } else { 0 };
                v.push(acc);
            }
            v
        });
        Some(SimdQuery { codes, tables, qlen, max_x, self_sum })
    }

    pub fn max_x(&self) -> i32 {
        self.max_x
    }

    /// Same as `ungapped::extend_profile`. `bases` is the padded unpacked
    /// library buffer and `s0` the index of this subject's first base.
    #[inline]
    pub fn extend(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        // SAFETY: constructed only when AVX2 is present; all loads stay
        // within the QPAD / blastdb::PAD padding (checked by debug asserts)
        #[cfg(target_arch = "x86_64")]
        return unsafe { self.extend_avx2(bases, s0, s_len, q_off, s_off, x) };
        #[cfg(not(target_arch = "x86_64"))]
        unreachable!("SimdQuery is only built on x86-64 with AVX2 ({bases:p} {s0} {s_len} {q_off} {s_off} {x})")
    }

    #[cfg(target_arch = "x86_64")]
    #[target_feature(enable = "avx2")]
    unsafe fn extend_avx2(&self, bases: &[u8], s0: usize, s_len: usize, q_off: usize, s_off: usize, x: i32) -> (i32, i32, i32, i32) {
        unsafe {
            debug_assert!(s0 >= 16 && s0 + s_len + 16 <= bases.len());
            let xs = -x;
            let t = self.tables.map(|t| _mm_loadu_si128(t.as_ptr() as *const __m128i));
            let rev = _mm_setr_epi8(15, 14, 13, 12, 11, 10, 9, 8, 7, 6, 5, 4, 3, 2, 1, 0);
            let qp = self.codes.as_ptr().add(QPAD + 1); // q_off k at qp[k]
            let sp = bases.as_ptr().add(s0);
            let load = |p: *const u8| _mm_loadu_si128(p as *const __m128i);

            kstat(6);
            // Exact-match run around the seed: where the query base (A/C/G/T)
            // equals the subject base and every same-base score is positive,
            // each step improves, so neither pass can stop inside the run and
            // both endpoints reach its edges. Apply it in one step (its score
            // from the query's same-base prefix sums) and walk on from there.
            let nl = s_off.min(q_off);
            let nr = (self.qlen - q_off).min(s_len - s_off);
            let (run_left, run_right) = match &self.self_sum {
                Some(_) => (run_back(qp.add(q_off), sp.add(s_off), nl), run_fwd(qp.add(q_off), sp.add(s_off), nr)),
                None => (0, 0),
            };
            let run_score = |a: usize, b: usize| self.self_sum.as_ref().map_or(0, |v| v[b] - v[a]);

            // ---- left pass: steps k = 1..=nl, query q_off-k, subject s_off-k
            let left_run = run_score(q_off - run_left, q_off);
            let (mut pc, mut bc) = (left_run, left_run); // total and best before the block
            let mut beg_step = run_left; // step of the last improvement (0: none)
            let mut k0 = run_left;
            while k0 < nl {
                let n = (nl - k0).min(16);
                let qc = _mm_shuffle_epi8(load(qp.offset(q_off as isize - k0 as isize - 16)), rev);
                let sc = _mm_shuffle_epi8(load(sp.offset(s_off as isize - k0 as isize - 16)), rev);
                let v = score16(&t, qc, sc, n);
                // Fast path: when nothing in the block can improve (sum + max
                // prefix <= 0), the best and the threshold stay fixed, so the
                // block is either quiet (sum + min prefix >= X: add its total)
                // or the pass stops in it with the best unchanged. The summary
                // doesn't depend on the carried state. Steps past the end
                // score 0, which leaves the prefix extremes alone.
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
                let blk = block(v, bc - pc, _mm256_set1_epi16(xs as i16), n);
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
            let score_left = bc;
            let q_start = (q_off - beg_step) as i32;
            let s_start = s_off as i32 - beg_step as i32;

            // ---- right pass: steps i = 0..nr, query q_off+i, subject s_off+i
            let right_run = run_score(q_off, q_off + run_right);
            let (mut pc, mut bc) = (right_run, right_run);
            let mut end_step = run_right;
            let mut k0 = run_right;
            while k0 < nr {
                let n = (nr - k0).min(16);
                let v = score16(&t, load(qp.add(q_off + k0)), load(sp.add(s_off + k0)), n);
                // fast path as in the left pass; with no improvement in the
                // block the threshold is fixed: X before the pass's first
                // improvement, else max(X, -(left + best))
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
                // threshold per step: X before the pass's first improvement,
                // then max(X, -(left + best)). Once left + best reaches the
                // X-drop it is X either way (the total only grows), and the
                // per-lane form below would not fit in 16 bits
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
            let score = score_left + bc;
            (q_start, s_start, (q_off + end_step) as i32 - q_start, score)
        }
    }
}

/// Scores of 16 steps from their query codes and subject bases (in step
/// order), by table lookup per subject base. Walls (-128) become -32768;
/// steps from `n` on score 0 (no improvement, never a stop).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn score16(t: &[__m128i; 4], qc: __m128i, sc: __m128i, n: usize) -> __m256i {
    let one = _mm_set1_epi8(1);
    let two = _mm_set1_epi8(2);
    let b1 = _mm_cmpeq_epi8(_mm_and_si128(sc, one), one);
    let b2 = _mm_cmpeq_epi8(_mm_and_si128(sc, two), two);
    let lo = _mm_blendv_epi8(_mm_shuffle_epi8(t[0], qc), _mm_shuffle_epi8(t[1], qc), b1);
    let hi = _mm_blendv_epi8(_mm_shuffle_epi8(t[2], qc), _mm_shuffle_epi8(t[3], qc), b1);
    let v = _mm256_cvtepi8_epi16(_mm_blendv_epi8(lo, hi, b2));
    let v = _mm256_blendv_epi8(v, _mm256_set1_epi16(i16::MIN), _mm256_cmpeq_epi16(v, _mm256_set1_epi16(-128)));
    let lanes = _mm256_setr_epi16(0, 1, 2, 3, 4, 5, 6, 7, 8, 9, 10, 11, 12, 13, 14, 15);
    _mm256_and_si256(v, _mm256_cmpgt_epi16(_mm256_set1_epi16(n as i16), lanes))
}

/// Length of the exact-match run forward from `q[0]` / `s[0]`, at most `n`:
/// steps where the query code equals the subject base (codes above 3, i.e.
/// ambiguity codes and sentinels, never equal a 2-bit base).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn run_fwd(q: *const u8, s: *const u8, n: usize) -> usize {
    let mut r = 0;
    while r < n {
        let (a, b) = unsafe { (_mm_loadu_si128(q.add(r) as *const __m128i), _mm_loadu_si128(s.add(r) as *const __m128i)) };
        let ne = !(_mm_movemask_epi8(_mm_cmpeq_epi8(a, b)) as u32) & 0xFFFF;
        if ne != 0 {
            return (r + ne.trailing_zeros() as usize).min(n);
        }
        r += 16;
    }
    n
}

/// Length of the exact-match run backward from `q[-1]` / `s[-1]`, at most `n`.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn run_back(q: *const u8, s: *const u8, n: usize) -> usize {
    let mut r = 0;
    while r < n {
        let (a, b) = unsafe {
            (_mm_loadu_si128(q.sub(r + 16) as *const __m128i), _mm_loadu_si128(s.sub(r + 16) as *const __m128i))
        };
        // bit 15 is the position just before the ones already checked
        let ne = !(_mm_movemask_epi8(_mm_cmpeq_epi8(a, b)) as u32) & 0xFFFF;
        if ne != 0 {
            return (r + (ne << 16).leading_zeros() as usize).min(n);
        }
        r += 16;
    }
    n
}

/// A block's total, maximum prefix and minimum prefix (over its 16 steps,
/// relative to its start). With a wall the prefixes saturate low, so the
/// block is never quiet.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn summary(v: __m256i) -> (i32, i32, i32) {
    let p = unsafe { prefix_sum(v) };
    let tot = _mm256_extract_epi16::<15>(p) as i16 as i32;
    // horizontal signed min: fold halves, bias to unsigned order, minpos
    let hmin = |x: __m256i| {
        let m = _mm_min_epi16(_mm256_castsi256_si128(x), _mm256_extracti128_si256::<1>(x));
        let bias = _mm_set1_epi16(i16::MIN);
        (_mm_extract_epi16::<0>(_mm_minpos_epu16(_mm_xor_si128(m, bias))) as u16 ^ 0x8000) as i16 as i32
    };
    // max via bitwise not, which reverses signed order without overflow
    let ones = _mm256_set1_epi16(-1);
    let pmax = !hmin(_mm256_xor_si256(p, ones));
    (tot, pmax, hmin(p))
}

struct Block {
    /// first step (lane) that stops, or 16
    stop: usize,
    /// best total before the stop (or at the block's end), relative to the
    /// block's starting total
    best_rel: i32,
    /// first lane reaching `best_rel`, when it beats the carried best
    first_best: usize,
    /// total after the block, relative to its start
    last_p: i32,
}

enum Threshold {
    Const(i32),
    /// max(xs, -(base + b_prev)) once `b_prev > improved_above`, else xs
    Right { xs: i32, base: i32, improved_above: i32 },
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn prefix_sum(x: __m256i) -> __m256i {
    unsafe {
        let x = _mm256_adds_epi16(x, _mm256_slli_si256(x, 2));
        let x = _mm256_adds_epi16(x, _mm256_slli_si256(x, 4));
        let x = _mm256_adds_epi16(x, _mm256_slli_si256(x, 8));
        _mm256_adds_epi16(x, carry_low_last(x))
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn prefix_max(x: __m256i) -> __m256i {
    unsafe {
        // shifted-in zeros are harmless: the result is maxed with the carried
        // best, which is >= 0
        let x = _mm256_max_epi16(x, _mm256_slli_si256(x, 2));
        let x = _mm256_max_epi16(x, _mm256_slli_si256(x, 4));
        let x = _mm256_max_epi16(x, _mm256_slli_si256(x, 8));
        _mm256_max_epi16(x, carry_low_last(x))
    }
}

/// Word 7 (last of the low half) broadcast into the high half; zeros below.
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn carry_low_last(x: __m256i) -> __m256i {
    let w = _mm256_unpackhi_epi64(_mm256_shufflehi_epi16(x, 0xFF), _mm256_shufflehi_epi16(x, 0xFF));
    _mm256_permute2x128_si256(w, w, 0x08)
}

/// The value one lane earlier (lane 0 gets 0).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn shift_one(x: __m256i) -> __m256i {
    _mm256_alignr_epi8(x, _mm256_permute2x128_si256(x, x, 0x08), 14)
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn lanes16(x: __m256i) -> [i16; 16] {
    unsafe {
        let mut a = [0i16; 16];
        _mm256_storeu_si256(a.as_mut_ptr() as *mut __m256i, x);
        a
    }
}

/// A left-pass block: constant threshold `thr`, carried best `bc_rel`
/// (relative to the block's starting total, 0..=X-drop).
#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn block(v: __m256i, bc_rel: i32, thr: __m256i, n: usize) -> Block {
    unsafe {
        let p = prefix_sum(v);
        let bcv = _mm256_set1_epi16(bc_rel as i16);
        let b = _mm256_max_epi16(prefix_max(p), bcv);
        let b_prev = _mm256_max_epi16(shift_one(b), bcv);
        let stop_mask = _mm256_cmpgt_epi16(thr, _mm256_subs_epi16(p, b_prev));
        finish(p, b, b_prev, stop_mask, bc_rel, n)
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn block_right(v: __m256i, bc_rel: i32, thr: Threshold, n: usize) -> Block {
    unsafe {
        match thr {
            Threshold::Const(xs) => block(v, bc_rel, _mm256_set1_epi16(xs as i16), n),
            Threshold::Right { xs, base, improved_above } => {
                let p = prefix_sum(v);
                let bcv = _mm256_set1_epi16(bc_rel as i16);
                let b = _mm256_max_epi16(prefix_max(p), bcv);
                let b_prev = _mm256_max_epi16(shift_one(b), bcv);
                let xv = _mm256_set1_epi16(xs as i16);
                // total before the step = base + b_prev (fits: base + best < X-drop here)
                let total = _mm256_add_epi16(_mm256_set1_epi16(base as i16), b_prev);
                let t_imp = _mm256_max_epi16(xv, _mm256_sub_epi16(_mm256_setzero_si256(), total));
                let improved = _mm256_cmpgt_epi16(b_prev, _mm256_set1_epi16(improved_above as i16));
                let thr = _mm256_blendv_epi8(xv, t_imp, improved);
                let stop_mask = _mm256_cmpgt_epi16(thr, _mm256_subs_epi16(p, b_prev));
                finish(p, b, b_prev, stop_mask, bc_rel, n)
            }
        }
    }
}

#[cfg(target_arch = "x86_64")]
#[target_feature(enable = "avx2")]
unsafe fn finish(p: __m256i, b: __m256i, b_prev: __m256i, stop_mask: __m256i, bc_rel: i32, n: usize) -> Block {
    unsafe {
        let valid = ((1u64 << (2 * n)) - 1) as u32;
        let bits = (_mm256_movemask_epi8(stop_mask) as u32) & valid;
        let (stop, best_rel, last_p) = if bits == 0 && n == 16 {
            // the common case: a full block that doesn't stop
            (16, _mm256_extract_epi16::<15>(b) as i16 as i32, _mm256_extract_epi16::<15>(p) as i16 as i32)
        } else {
            let stop = if bits == 0 { 16 } else { bits.trailing_zeros() as usize / 2 };
            let last = n - 1;
            let best_rel = if stop < 16 { lanes16(b_prev)[stop] as i32 } else { lanes16(b)[last] as i32 };
            (stop, best_rel, lanes16(p)[last] as i32)
        };
        let mut first_best = 0;
        if best_rel > bc_rel {
            // first step reaching the best, before the stop
            let lim = stop.min(n);
            let eq = _mm256_movemask_epi8(_mm256_cmpeq_epi16(p, _mm256_set1_epi16(best_rel as i16))) as u32;
            let eq = eq & ((1u64 << (2 * lim)) - 1) as u32;
            first_best = eq.trailing_zeros() as usize / 2;
        }
        Block { stop, best_rel, first_best, last_p }
    }
}

fn cpu_has_avx2() -> bool {
    #[cfg(target_arch = "x86_64")]
    {
        is_x86_feature_detected!("avx2")
    }
    #[cfg(not(target_arch = "x86_64"))]
    {
        false
    }
}
