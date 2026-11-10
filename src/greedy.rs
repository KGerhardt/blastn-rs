//! Greedy gapped extension (megablast's default; `greedy_align.c` and
//! `BLAST_GreedyGappedAlignment` in `blast_gapalign.c`, BLAST 2.17),
//! score-only as the preliminary stage runs it. A literal scalar port:
//! docs/gapped_extension.md §2 lists every rule kept here (the sentinel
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

/// One side's sequences: forward (base i of `q`, j of `s`) or reverse
/// (counted back from the ends).
struct Side<'a> {
    q: &'a [u8],
    s: &'a [u8],
    rev: bool,
}

impl Side<'_> {
    #[inline]
    fn len1(&self) -> i32 {
        self.q.len() as i32
    }
    #[inline]
    fn len2(&self) -> i32 {
        self.s.len() as i32
    }
    /// `s_FindFirstMismatch` (compressed branch): the run of equal bases
    /// from (i, j).
    #[inline]
    fn run(&self, i: i32, j: i32) -> i32 {
        let (l1, l2) = (self.len1(), self.len2());
        let (mut a, mut b) = (i, j);
        if self.rev {
            while a < l1 && b < l2 && self.q[(l1 - 1 - a) as usize] == self.s[(l2 - 1 - b) as usize] {
                a += 1;
                b += 1;
            }
        } else {
            while a < l1 && b < l2 && self.q[a as usize] == self.s[b as usize] {
                a += 1;
                b += 1;
            }
        }
        a - i
    }
}

/// Result of one side: the return value (distance or score), extents and
/// the seed; `None` when not converged within `max_dist`.
struct SideOut {
    value: i32,
    len1: i32,
    len2: i32,
    seed: Seed,
}

/// `BLAST_GreedyAlign` (non-affine; costs already doubled for odd rewards).
fn greedy_align(side: &Side, xdrop: i32, match_cost: i32, mismatch_cost: i32, max_dist: i32) -> Option<SideOut> {
    let (len1, len2) = (side.len1(), side.len2());
    let origin = max_dist + 2;
    let width = (2 * max_dist + 6) as usize;
    let mut rows = [vec![INVALID; width], vec![INVALID; width]];
    let xdrop_offset = (xdrop + match_cost / 2) / (match_cost + mismatch_cost) + 1;
    let index = side.run(0, 0);
    let mut out = SideOut { value: 0, len1: index, len2: index, seed: Seed { start_q: 0, start_s: 0, match_length: index } };
    let mut longest = index;
    if index == len1 || index == len2 {
        return Some(out);
    }
    // max_score[-xdrop_offset ..= max_dist]
    let xo = xdrop_offset as usize;
    let mut max_score = vec![0i32; xo + max_dist as usize + 1];
    let ms = |d: i32| (d + xdrop_offset) as usize;
    rows[0][origin as usize] = index;
    max_score[ms(0)] = index * match_cost;
    let (mut lo, mut hi) = (origin - 1, origin + 1);
    let (mut end1, mut end2) = (false, false);
    let mut best_dist = 0;
    let mut converged = false;
    for d in 1..=max_dist {
        let (prev, cur) = if d % 2 == 1 { (0, 1) } else { (1, 0) };
        {
            let p = &mut rows[prev];
            for k in [lo - 1, lo, hi, hi + 1] {
                p[k as usize] = INVALID;
            }
        }
        let mut xs = max_score[ms(d - xdrop_offset)] + (match_cost + mismatch_cost) * d - xdrop;
        xs = (xs as f64 / (match_cost / 2) as f64).ceil() as i32;
        let (mut ext, mut ext_j, mut ext_k) = (0, 0, 0);
        let (tlo, thi) = (lo, hi);
        for k in tlo..=thi {
            let ku = k as usize;
            let (a, b, c) = (rows[prev][ku + 1], rows[prev][ku], rows[prev][ku - 1]);
            let mut j = a.max(b) + 1;
            j = j.max(c);
            let mut i = j + k - origin;
            if j < 0 || i + j < xs {
                if k == lo {
                    lo += 1;
                } else {
                    rows[cur][ku] = INVALID;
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
            rows[cur][ku] = j;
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
    Some(out)
}

/// `BLAST_Gcd`
fn gcd(mut a: i32, mut b: i32) -> i32 {
    b = b.abs();
    if b > a {
        std::mem::swap(&mut a, &mut b);
    }
    while b != 0 {
        let c = a % b;
        a = b;
        b = c;
    }
    a
}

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

#[derive(Clone, Copy)]
struct Off3 {
    insert: i32,
    matched: i32,
    delete: i32,
}

/// `BLAST_AffineGreedyAlign` (delegates to [`greedy_align`] for 0/0 gaps).
/// `mismatch` is positive.
#[allow(clippy::too_many_arguments)]
fn affine_greedy_align(side: &Side, mut xdrop: i32, mut match_score: i32, mut mismatch: i32, mut gap_open: i32,
                       mut gap_extend: i32, max_dist: i32) -> Option<SideOut> {
    if match_score % 2 == 1 {
        match_score *= 2;
        mismatch *= 2;
        xdrop *= 2;
        gap_open *= 2;
        gap_extend *= 2;
    }
    if gap_open == 0 && gap_extend == 0 {
        return greedy_align(side, xdrop, match_score, mismatch, max_dist);
    }
    let (len1, len2) = (side.len1(), side.len2());
    let half = match_score / 2;
    let mut op = match_score + mismatch;
    let mut go = gap_open;
    let mut ge = gap_extend + half;
    let g = gdb3(&mut op, &mut go, &mut ge);
    let goe = go + ge;
    let max_penalty = op.max(goe);
    let scaled_max = max_dist * ge;
    let origin = max_dist + 2;
    let width = (2 * max_dist + 6) as usize;
    let xdrop_offset = (xdrop + half) / g + 1;
    let index = side.run(0, 0);
    let mut out = SideOut { value: 0, len1: index, len2: index, seed: Seed { start_q: 0, start_s: 0, match_length: index } };
    let mut longest = index;
    if index == len1 || index == len2 {
        out.value = index * match_score;
        return Some(out);
    }
    let xo = xdrop_offset as usize;
    let mut max_score = vec![0i32; xo + scaled_max as usize + 1];
    let ms = |d: i32| (d + xdrop_offset) as usize;
    // diag bounds for d in -max_penalty ..= scaled_max
    let mp = max_penalty as usize;
    let mut dlo = vec![INVALID_DIAG; mp + scaled_max as usize + 1];
    let mut dhi = vec![-INVALID_DIAG; mp + scaled_max as usize + 1];
    let db = |d: i32| (d + max_penalty) as usize;
    // rows: a ring of max_penalty + 1 (row d is d mod (max_penalty+1))
    let nrows = (max_penalty + 1) as usize;
    let blank = Off3 { insert: INVALID, matched: INVALID, delete: INVALID };
    let mut rows = vec![vec![blank; width]; nrows];
    let ri = |d: i32| (d as usize) % nrows;
    rows[0][origin as usize] = Off3 { matched: index, insert: INVALID, delete: INVALID };
    max_score[ms(0)] = index * match_score;
    dlo[db(0)] = origin;
    dhi[db(0)] = origin;
    let (mut clo, mut chi) = (origin - 1, origin + 1);
    let (mut end1_diag, mut end2_diag) = (0, 0);
    let mut nonempty = 1;
    let mut best_dist = 0;
    let mut converged = false;
    let mut d = 1;
    while d <= scaled_max {
        let mut xs = max_score[ms(d - xdrop_offset)] + g * d - xdrop;
        xs = (xs as f64 / half as f64).ceil() as i32;
        if xs < 0 {
            xs = 0;
        }
        let (mut ext, mut ext_j, mut ext_k) = (0, 0, 0);
        let (tlo, thi) = (clo, chi);
        let inb = |k: i32, e: i32| e >= -max_penalty && k <= dhi[db(e)] && k >= dlo[db(e)];
        for k in tlo..=thi {
            let ku = k as usize;
            // deletion: gap in seq1 from k+1
            let mut j = INVALID;
            if inb(k + 1, d - goe) {
                j = rows[ri(d - goe)][ku + 1].matched;
            }
            if inb(k + 1, d - ge) && j < rows[ri(d - ge)][ku + 1].delete {
                j = rows[ri(d - ge)][ku + 1].delete;
            }
            let del = if j == INVALID { INVALID } else { j + 1 };
            // insertion: gap in seq2 from k-1
            let mut j = INVALID;
            if inb(k - 1, d - goe) {
                j = rows[ri(d - goe)][ku - 1].matched;
            }
            if inb(k - 1, d - ge) && j < rows[ri(d - ge)][ku - 1].insert {
                j = rows[ri(d - ge)][ku - 1].insert;
            }
            let ins = j;
            let mut j = ins.max(del);
            if inb(k, d - op) {
                j = j.max(rows[ri(d - op)][ku].matched + 1);
            }
            {
                let r = &mut rows[ri(d)][ku];
                r.delete = del;
                r.insert = ins;
            }
            let mut i = j + k - origin;
            if j < 0 || i + j < xs {
                if k == clo {
                    clo += 1;
                } else {
                    rows[ri(d)][ku].matched = INVALID;
                }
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
            rows[ri(d)][ku].matched = j;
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
}

/// One side with BLAST's retry: on non-convergence, double `max_dist` and
/// run again (§2.1; the result does not depend on it).
fn side_retry(side: &Side, x: i32, sc: &GreedyScoring, max_dist: &mut i32) -> SideOut {
    loop {
        if let Some(o) = affine_greedy_align(side, x, sc.reward, -sc.penalty, sc.gap_open, sc.gap_extend, *max_dist) {
            return o;
        }
        *max_dist *= 2;
    }
}

/// `BLAST_GreedyGappedAlignment` (prelim: compressed subject, no traceback)
/// from (q_off, s_off): `query` is the context, `subject` the chunk's bases;
/// `x` the raw gapped X-drop (not min'd with the ungapped score).
pub fn greedy_gapped_alignment(query: &[u8], subject: &[u8], sc: &GreedyScoring, x: i32, q_off: i32,
                               s_off: i32) -> GreedyHit {
    let mut max_dist = MAX_DIST0;
    let right = Side { q: &query[q_off as usize..], s: &subject[s_off as usize..], rev: false };
    let r = side_retry(&right, x, sc, &mut max_dist);
    let left = Side { q: &query[..q_off as usize], s: &subject[..s_off as usize], rev: true };
    let l = side_retry(&left, x, sc, &mut max_dist);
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
    GreedyHit { score, q_start: q_box_l, q_stop: q_box_r, s_start: s_box_l, s_stop: s_box_r, q_seed, s_seed }
}
