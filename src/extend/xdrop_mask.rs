//! Exact ungapped X-drop extension from match/mismatch masks, for plain
//! reward/penalty scoring. Same result as [`super::ungapped::extend_exact`].
//!
//! When every A/C/G/T pair scores `reward` if equal and `penalty` if not, a
//! walk depends only on which steps match. The 2-bit query and subject
//! bases are XORed 24 at a time into a mismatch mask, and the serial loop
//! of `s_NuclUngappedExtendExact` is replayed on it in one of two ways:
//!
//! * `Walk`: runs of matches are skipped with a trailing-zero count. A match
//!   never stops the walk (it only raises the running sum), and once the
//!   sum is positive every further match of the run improves, so a run is
//!   one addition, and X-drop is tested only at mismatches.
//! * `Table` ("Four Russians"): 8 steps per lookup in a table indexed by
//!   (sum - threshold, the 8-bit pattern), giving where the walk stops, the
//!   last improving step, the score gained and the new sum. It needs a
//!   fixed threshold, which the left pass always has and the right pass has
//!   once the total score reaches X (BLAST's `X_current` is
//!   `max(-X, -score)`). Before that, and for the last partial block, it
//!   uses `Walk`.
//!
//! Query positions that are not A/C/G/T are classed per buffer position:
//! sentinels score below -X against every base, so the walk always stops
//! there and they simply end the walk ("walls"). Any other code (ambiguity
//! codes) inside a window makes the extension fall back to the caller's
//! kernel. Subject bases are 2-bit packed, as the other kernels read them.
//!
//! Off by default (BLAST_RS_UNGAPPED_KERNEL=walk|table turns them on). On
//! EDTA's word-size-7 search most extensions end within a few bases, where
//! the branchy scalar walk costs about 35-50 ns more per extension than the
//! SIMD kernel (q300 against rice: 47 thread-s SIMD, 78 table, 92 walk).
//! `Table` beats SIMD only on long extensions (about 40 vs 45-60 ns at 60
//! bases with 3-10% mismatches; `bench_kernels`).

/// Bases per window.
const W: usize = 24;
/// Padding, in bases, before and after the packed query.
const QPAD: usize = 64;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum MaskVariant {
    Walk,
    Table,
}

/// Per-batch query data for the mask kernels.
pub struct MaskQuery {
    /// Query buffer bases `code & 3`, 2-bit packed like subjects, buffer
    /// index i at base `QPAD + i`.
    qpk: Vec<u8>,
    /// Bit `QPAD + i` set when buffer index i is a sentinel (wall).
    wall: Vec<u64>,
    /// Bit `QPAD + i` set when buffer index i is another non-A/C/G/T code.
    amb: Vec<u64>,
    /// BLAST's `query->length`.
    qlen: usize,
    reward: i32,
    penalty: i32,
    variant: MaskVariant,
    /// Per X-drop: entries `[stop, last, gain, next]` for (slack, pattern),
    /// slack = sum - (-X) in 0..=X.
    tables: Vec<(i32, Vec<[u8; 8]>)>,
}

impl MaskQuery {
    /// None unless the A/C/G/T block of `m` is a plain reward > 0 /
    /// penalty < 0 matrix and every other code of the buffer either scores
    /// below `-max X` against all bases or is handled by fallback.
    pub fn new(buf: &[u8], qlen: usize, m: &[[i32; 16]; 16], x_dropoffs: &[i32], variant: MaskVariant)
               -> Option<Self> {
        let (reward, penalty) = (m[0][0], m[0][1]);
        if reward <= 0 || penalty >= 0 {
            return None;
        }
        for a in 0..4 {
            for b in 0..4 {
                if m[a][b] != if a == b { reward } else { penalty } {
                    return None;
                }
            }
        }
        let max_x = x_dropoffs.iter().copied().max().unwrap_or(0);
        if max_x < 0 {
            return None;
        }
        let n = buf.len() + 2 * QPAD;
        let mut qpk = vec![0u8; n.div_ceil(4) + 16];
        let mut wall = vec![0u64; n.div_ceil(64) + 2];
        let mut amb = vec![0u64; n.div_ceil(64) + 2];
        for (i, &c) in buf.iter().enumerate() {
            let b = QPAD + i;
            if c < 4 {
                qpk[b / 4] |= c << (6 - 2 * (b % 4));
            } else if (0..4).all(|s| m[c as usize][s] < -max_x) {
                wall[b / 64] |= 1 << (b % 64);
            } else {
                amb[b / 64] |= 1 << (b % 64);
            }
        }
        // Padding outside the buffer is never walked; mark it as walls.
        for b in (0..QPAD).chain(QPAD + buf.len()..n) {
            wall[b / 64] |= 1 << (b % 64);
        }
        let mut xs: Vec<i32> = x_dropoffs.to_vec();
        xs.sort_unstable();
        xs.dedup();
        let tables = if variant == MaskVariant::Table && 8 * reward <= 255 && max_x <= 255 {
            xs.iter().map(|&x| (x, Self::table(reward, penalty, x))).collect()
        } else {
            Vec::new()
        };
        Some(MaskQuery { qpk, wall, amb, qlen, reward, penalty, variant, tables })
    }

    /// The 8-step table for threshold -x: for slack s = sum + x in 0..=x and
    /// pattern bits (1 = mismatch, bit j = step j), `[stop, last, gain,
    /// next slack, depth]`. `stop` is the stopping step or 8, `last` the
    /// last improving step + 1 or 0, `depth` the largest -sum after a step
    /// before the stop. A walk with a stricter threshold -c, c >= depth,
    /// does the same.
    fn table(reward: i32, penalty: i32, x: i32) -> Vec<[u8; 8]> {
        let mut t = Vec::with_capacity((x as usize + 1) * 256);
        for s in 0..=x {
            for pat in 0..256u32 {
                let mut sum = s - x;
                let (mut stop, mut last, mut gain, mut depth) = (8u8, 0u8, 0i32, -(s - x));
                for j in 0..8 {
                    sum += if pat >> j & 1 != 0 { penalty } else { reward };
                    if sum > 0 {
                        gain += sum;
                        sum = 0;
                        last = j as u8 + 1;
                    } else if sum < -x {
                        stop = j as u8;
                        break;
                    }
                    depth = depth.max(-sum);
                }
                t.push([stop, last, gain as u8, (sum + x).max(0) as u8, depth as u8, 0, 0, 0]);
            }
        }
        t
    }

    pub fn variant(&self) -> MaskVariant {
        self.variant
    }

    /// 24 bits of a bitmap from bit `a`, bit 0 first.
    #[inline(always)]
    fn bits24(v: &[u64], a: usize) -> u32 {
        let (w, o) = (a / 64, a % 64);
        let lo = v[w] >> o;
        let hi = if o == 0 { 0 } else { v[w + 1] << (64 - o) };
        ((lo | hi) & 0xFF_FFFF) as u32
    }

    /// 24 bases of packed `p` from base `b`, base b in bits 63:62. Bytes
    /// outside `p` read as 0.
    #[inline(always)]
    fn bases(p: &[u8], b: isize) -> u64 {
        let i = b >> 2;
        let w = if i >= 0 && i as usize + 8 <= p.len() {
            u64::from_be_bytes(p[i as usize..i as usize + 8].try_into().unwrap())
        } else {
            let mut w = 0u64;
            for k in 0..8 {
                let j = i + k;
                w = w << 8 | if j >= 0 && (j as usize) < p.len() { p[j as usize] as u64 } else { 0 };
            }
            w
        };
        w << (2 * (b & 3))
    }

    /// Mismatch bits of 24 bases: padded query base `qb` and subject base
    /// `sa` onwards. Bit 23 - j is base j.
    #[inline(always)]
    fn mism_pairs(&self, packed: &[u8], qb: usize, sa: isize) -> u32 {
        let x = (Self::bases(&self.qpk, qb as isize) ^ Self::bases(packed, sa)) >> 16;
        let mut m = (x | x >> 1) & 0x5555_5555_5555;
        m = (m | m >> 1) & 0x3333_3333_3333_3333;
        m = (m | m >> 2) & 0x0F0F_0F0F_0F0F_0F0F;
        m = (m | m >> 4) & 0x00FF_00FF_00FF_00FF;
        m = (m | m >> 8) & 0x0000_FFFF_0000_FFFF;
        m = (m | m >> 16) & 0xFFFF_FFFF;
        m as u32
    }

    fn table_for(&self, x: i32) -> Option<&[[u8; 8]]> {
        self.tables.iter().find(|t| t.0 == x).map(|t| &t.1[..])
    }

    /// `s_NuclUngappedExtendExact` on packed subject bases. `x` is the
    /// positive X-drop. None when an ambiguity code is in reach.
    pub fn extend(&self, packed: &[u8], s_len: usize, q_off: usize, s_off: usize, x: i32)
                  -> Option<(i32, i32, i32, i32)> {
        let (r, p) = (self.reward, self.penalty);
        let xs = -x;
        let table = if self.variant == MaskVariant::Table { self.table_for(x) } else { None };

        // Left: steps k = 1..=nl, query buffer index q_off + 1 - k,
        // subject s_off - k.
        let nl = s_off.min(q_off);
        let (mut score, mut sum) = (0i32, 0i32);
        let mut beg = 0usize; // last improving step
        let mut k0 = 0usize; // steps done
        'left: while k0 < nl {
            // Window of buffer indices [qe - 24, qe) and subject
            // [se - 24, se), walked from the top down.
            let qe = q_off + 1 - k0;
            let se = s_off as isize - k0 as isize;
            let qa = QPAD + qe - W;
            let walls = Self::bits24(&self.wall, qa).reverse_bits() >> 8;
            let ambs = Self::bits24(&self.amb, qa).reverse_bits() >> 8;
            // bit j = step k0 + 1 + j
            let mut n = (nl - k0).min(W) as u32;
            if walls != 0 {
                n = n.min(walls.trailing_zeros());
            }
            if ambs & ((1u32 << n) - 1) != 0 {
                return None;
            }
            let mm = self.mism_pairs(packed, qa, se - W as isize);
            let mut j = 0u32;
            if let Some(t) = table {
                while j + 8 <= n {
                    let e = t[((sum - xs) as usize) << 8 | (mm >> j & 0xFF) as usize];
                    if e[1] != 0 {
                        beg = k0 + (j + e[1] as u32) as usize;
                        score += e[2] as i32;
                    }
                    if e[0] < 8 {
                        break 'left;
                    }
                    sum = e[3] as i32 + xs;
                    j += 8;
                }
            }
            while j < n {
                let run = ((mm >> j).trailing_zeros()).min(n - j);
                if run > 0 {
                    let s2 = sum + run as i32 * r;
                    if s2 > 0 {
                        score += s2;
                        sum = 0;
                        beg = k0 + (j + run) as usize;
                    } else {
                        sum = s2;
                    }
                    j += run;
                    if j >= n {
                        break;
                    }
                }
                sum += p;
                if sum < xs {
                    break 'left;
                }
                j += 1;
            }
            // The end of the steps, or a wall, which stops the walk.
            if (n as usize) < W {
                break;
            }
            k0 += W;
        }
        let q_start = (q_off - beg) as i32;
        let s_start = s_off as i32 - beg as i32;

        // Right: steps i = 0..nr, query buffer index q_off + 1 + i, subject
        // s_off + i.
        let nr = (self.qlen - q_off).min(s_len - s_off);
        sum = 0;
        let mut end = 0usize; // steps up to the last improvement
        let mut x_cur = xs;
        let mut improved = false;
        let mut i0 = 0usize;
        'right: while i0 < nr {
            let qa = q_off + 1 + i0;
            let walls = Self::bits24(&self.wall, QPAD + qa);
            let ambs = Self::bits24(&self.amb, QPAD + qa);
            let mut n = (nr - i0).min(W) as u32;
            if walls != 0 {
                n = n.min(walls.trailing_zeros());
            }
            if ambs & ((1u32 << n) - 1) != 0 {
                return None;
            }
            let mm = self.mism_pairs(packed, QPAD + qa, (s_off + i0) as isize).reverse_bits() >> 8;
            let mut j = 0u32;
            while j < n {
                if let Some(t) = table {
                    // The table walks with threshold -X. The real one is
                    // -min(X, score) after an improvement, so a block is
                    // taken from the table only when its sums stay above
                    // the lowest threshold it can meet.
                    while j + 8 <= n {
                        let e = t[((sum - xs) as usize) << 8 | (mm >> j & 0xFF) as usize];
                        let c_lb = x.min(if improved { score } else { score + 1 });
                        if e[4] as i32 > c_lb {
                            break;
                        }
                        if e[1] != 0 {
                            end = i0 + (j + e[1] as u32) as usize;
                            score += e[2] as i32;
                            improved = true;
                            x_cur = if -score > xs { -score } else { xs };
                        }
                        if e[0] < 8 {
                            break 'right;
                        }
                        sum = e[3] as i32 + xs;
                        j += 8;
                    }
                    if j >= n {
                        break;
                    }
                }
                let run = ((mm >> j).trailing_zeros()).min(n - j);
                if run > 0 {
                    let s2 = sum + run as i32 * r;
                    if s2 > 0 {
                        score += s2;
                        sum = 0;
                        end = i0 + (j + run) as usize;
                        improved = true;
                        x_cur = if -score > xs { -score } else { xs };
                    } else {
                        sum = s2;
                    }
                    j += run;
                    if j >= n {
                        break;
                    }
                }
                sum += p;
                if sum < x_cur {
                    break 'right;
                }
                j += 1;
            }
            if (n as usize) < W {
                break;
            }
            i0 += W;
        }
        Some((q_start, s_start, (end + beg) as i32, score))
    }
}

#[cfg(test)]
mod tests {
    use super::*;
    use crate::extend::ungapped::extend_exact;
    use crate::query::Query;

    fn rng(x: &mut u64) -> u64 {
        *x ^= *x << 13;
        *x ^= *x >> 7;
        *x ^= *x << 17;
        *x
    }

    fn pack(s: &[u8]) -> Vec<u8> {
        s.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect()
    }

    fn check(q: &Query, subj: &[u8], m: &[[i32; 16]; 16], xs: &[i32], q_off: usize, s_off: usize, x: i32,
             mq: &[MaskQuery], fell: &mut usize) {
        let packed = pack(subj);
        let want = extend_exact(q, &packed, subj.len(), m, q_off, s_off, x);
        for k in mq {
            match k.extend(&packed, subj.len(), q_off, s_off, x) {
                Some(got) => assert_eq!(got, want, "{:?} q_off {q_off} s_off {s_off} x {x} xs {xs:?}", k.variant),
                None => *fell += 1,
            }
        }
    }

    fn kernels(q: &Query, m: &[[i32; 16]; 16], xs: &[i32]) -> Vec<MaskQuery> {
        [MaskVariant::Walk, MaskVariant::Table]
            .iter()
            .map(|&v| MaskQuery::new(&q.buf, q.blast_len(), m, xs, v).expect("plain matrix"))
            .collect()
    }

    /// Every match/mismatch pattern of up to 14 steps on each side of a
    /// seed, for several scorings and X-drops, including X larger than any
    /// reachable score and the walk running into both ends of the query and
    /// the subject.
    #[test]
    fn exhaustive_short_patterns() {
        let mut fell = 0;
        for (rw, pn) in [(1, -2), (1, -3), (2, -3), (1, -1), (4, -5), (5, -4)] {
            let m = crate::scoring::ka::RpMatrix::new(rw, pn).m;
            for x in [1, 3, 7, 11, 16, 30, 200] {
                // The query is all A; subject bases 0 (match) or 1.
                let ql = 14;
                let q = Query::from_seqs_strands(&[vec![0u8; ql]], true, false);
                let mk = kernels(&q, &m, &[x]);
                let q_off = q.contexts[0].start;
                for pat in 0..(1u32 << ql) {
                    let subj: Vec<u8> = (0..ql).map(|j| (pat >> j & 1) as u8).collect();
                    // seed at several points, so both passes see all patterns
                    for cut in [0usize, 1, 5, 7, 13] {
                        check(&q, &subj, &m, &[x], q_off + cut, cut, x, &mk, &mut fell);
                    }
                }
            }
        }
        assert_eq!(fell, 0);
    }

    /// Random and adversarial sequences: long matching runs with sparse
    /// mismatches, low complexity, many queries with sentinels, ambiguity
    /// codes (which must fall back), seeds near every edge.
    #[test]
    fn random_and_adversarial() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let (mut fell, mut ran) = (0usize, 0usize);
        for round in 0..400 {
            let (rw, pn) = [(1, -2), (1, -3), (2, -3), (1, -1), (3, -2)][round % 5];
            let m = crate::scoring::ka::RpMatrix::new(rw, pn).m;
            let nq = 1 + (rng(&mut x) % 4) as usize;
            let mismatch_rate = [2u64, 4, 10, 40, 1000][round % 5];
            let parent: Vec<u8> = (0..600).map(|_| (rng(&mut x) % 4) as u8).collect();
            let seqs: Vec<Vec<u8>> = (0..nq)
                .map(|_| {
                    let st = (rng(&mut x) % 300) as usize;
                    let len = 1 + (rng(&mut x) % 250) as usize;
                    parent[st..st + len]
                        .iter()
                        .map(|&b| if round % 7 == 0 && rng(&mut x) % 60 == 0 { 4 + (rng(&mut x) % 11) as u8 } else { b })
                        .collect()
                })
                .collect();
            let q = Query::from_seqs_strands(&seqs, true, round % 2 == 0);
            let subj: Vec<u8> = parent
                .iter()
                .map(|&b| if rng(&mut x) % mismatch_rate == 0 { (rng(&mut x) % 4) as u8 } else { b })
                .collect();
            let xs: Vec<i32> = vec![[5, 11, 16, 27, 60][(round / 5) % 5]; q.contexts.len()];
            let mk = kernels(&q, &m, &xs);
            for _ in 0..200 {
                let q_off = (rng(&mut x) % q.blast_len() as u64) as usize;
                let s_off = (rng(&mut x) % subj.len() as u64) as usize;
                let before = fell;
                check(&q, &subj, &m, &xs, q_off, s_off, xs[0], &mk, &mut fell);
                ran += 2 - (fell - before);
            }
        }
        assert!(ran > 100_000, "ran {ran}, fell back {fell}");
        assert!(fell > 0, "ambiguity codes never fell back");
    }

    /// A query that matches the subject exactly over long stretches, so the
    /// walks cross many windows and table blocks, with the seed anywhere.
    #[test]
    fn long_runs() {
        let mut x = 0x2545_F491_4F6C_DD1Du64;
        let mut fell = 0;
        for round in 0..60 {
            let m = crate::scoring::ka::RpMatrix::new(1 + (round % 2) as i32, -2 - (round % 3) as i32).m;
            let s: Vec<u8> = (0..1000).map(|_| (rng(&mut x) % 4) as u8).collect();
            let mut subj = s.clone();
            for _ in 0..(round % 6) * 3 {
                let k = (rng(&mut x) % 1000) as usize;
                subj[k] = (subj[k] + 1) % 4;
            }
            let q = Query::from_seqs_strands(&[s[100..900].to_vec()], true, true);
            let xs = vec![[3, 11, 20][round % 3]; q.contexts.len()];
            let mk = kernels(&q, &m, &xs);
            let q0 = q.contexts[0].start;
            for _ in 0..300 {
                let k = (rng(&mut x) % 800) as usize;
                check(&q, &subj, &m, &xs, q0 + k, 100 + k, xs[0], &mk, &mut fell);
            }
        }
        assert_eq!(fell, 0);
    }
}

#[cfg(test)]
mod bench {
    use super::*;
    use crate::query::Query;

    /// Timing only: `cargo test --release bench_kernels -- --ignored --nocapture`.
    #[test]
    #[ignore]
    fn bench_kernels() {
        let mut x = 0x9E37_79B9_7F4A_7C15u64;
        let mut rng = move || {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x
        };
        let m = crate::scoring::ka::RpMatrix::new(1, -2).m;
        for (label, mrate) in [("word hits", 0u64), ("10% mism", 10), ("3% mism", 33)] {
            let seqs: Vec<Vec<u8>> = (0..300).map(|_| (0..60).map(|_| (rng() % 4) as u8).collect()).collect();
            let q = Query::from_seqs_strands(&seqs, true, true);
            let xs = vec![11; q.contexts.len()];
            // subject: random, or copies of queries with mutations
            let mut subj: Vec<u8> = Vec::new();
            let mut seeds = Vec::new();
            while subj.len() < 1 << 20 {
                if mrate == 0 {
                    subj.push((rng() % 4) as u8);
                    continue;
                }
                let k = (rng() % 300) as usize;
                let at = subj.len();
                subj.extend(seqs[k].iter().map(|&b| if rng() % mrate == 0 { (rng() % 4) as u8 } else { b }));
                let q0 = q.contexts[2 * k].start;
                seeds.push((q0 + 20, at + 20));
                subj.extend((0..40).map(|_| (rng() % 4) as u8));
            }
            if mrate == 0 {
                // Random sequence around 7-base word hits, as real seeds.
                for _ in 0..200_000 {
                    let k = (rng() % 300) as usize;
                    let qo = q.contexts[2 * k].start + (rng() % 50) as usize;
                    let so = (rng() % (subj.len() as u64 - 10)) as usize;
                    for i in 0..7 {
                        subj[so + i] = q.buf[qo + 1 + i];
                    }
                    seeds.push((qo, so));
                }
            }
            let packed: Vec<u8> =
                subj.chunks(4).map(|c| (0..4).fold(0u8, |a, i| a << 2 | c.get(i).copied().unwrap_or(0))).collect();
            let simd = crate::extend::xdrop_simd::SimdQuery::new(&q.buf, q.blast_len(), &m, &xs).unwrap();
            let walk = MaskQuery::new(&q.buf, q.blast_len(), &m, &xs, MaskVariant::Walk).unwrap();
            let table = MaskQuery::new(&q.buf, q.blast_len(), &m, &xs, MaskVariant::Table).unwrap();
            let reps = 20;
            let t = std::time::Instant::now();
            let mut acc = 0i64;
            for _ in 0..reps {
                for &(qo, so) in &seeds {
                    acc += simd.extend_packed(&packed, subj.len(), qo, so, 11).2 as i64;
                }
            }
            let ns = |t: std::time::Instant| t.elapsed().as_nanos() as f64 / (reps * seeds.len()) as f64;
            let a = ns(t);
            let t = std::time::Instant::now();
            let mut acc2 = 0i64;
            for _ in 0..reps {
                for &(qo, so) in &seeds {
                    acc2 += walk.extend(&packed, subj.len(), qo, so, 11).unwrap().2 as i64;
                }
            }
            let b = ns(t);
            let t = std::time::Instant::now();
            let mut acc3 = 0i64;
            for _ in 0..reps {
                for &(qo, so) in &seeds {
                    acc3 += table.extend(&packed, subj.len(), qo, so, 11).unwrap().2 as i64;
                }
            }
            let c = ns(t);
            assert_eq!(acc, acc2);
            assert_eq!(acc, acc3);
            println!("{label}: mean length {:.1}  simd {a:.1} ns  walk {b:.1} ns  table {c:.1} ns",
                     acc as f64 / (reps * seeds.len()) as f64);
        }
    }
}
