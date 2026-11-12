//! Exact-mode traceback: the gapped alignment with traceback that
//! rmblastn runs on each surviving HSP (`BLAST_GappedAlignmentWithTraceback`
//! with `ALIGN_EX`, NCBI's traceback aligner, unmodified by RMBlast;
//! blast_gapalign.c), its start-point search
//! (`BlastGetStartForGappedAlignmentNucl`) and subject trimming
//! (`AdjustSubjectRange`), and RMBlast's complexity-adjusted scoring
//! (blast_traceback.c, blast_stat.c).
//!
//! Orientation: here the query is the DP's row sequence (A) and the subject
//! the column sequence (B), scored as `m[q][s]` (the ungapped kernel's
//! orientation; the preliminary gapped DP is the other way round). The
//! subject is read with its true ambiguity codes (`NuclDb::blastna`), not
//! the 2-bit data the earlier stages use.

/// Edit operations, with BLAST's `EGapAlignOpType` values.
pub const OP_DEL: u8 = 0;
pub const OP_SUB: u8 = 3;
pub const OP_INS: u8 = 6;
const OP_INVALID: u8 = 8;

/// ALIGN_EX's per-cell script: an operation plus "extend the gap" flags.
const SCRIPT_GAP_IN_A: u8 = OP_DEL;
const SCRIPT_GAP_IN_B: u8 = OP_INS;
const SCRIPT_OP_MASK: u8 = 0x07;
pub(crate) const SCRIPT_EXTEND_GAP_A: u8 = 0x10;
pub(crate) const SCRIPT_EXTEND_GAP_B: u8 = 0x40;

const MININT: i32 = i32::MIN / 2;

/// An edit script: (operation, count) runs in alignment order
/// (`GapEditScript`).
pub type EditScript = Vec<(u8, i32)>;

/// RMBlast's matrix lambda for complexity-adjusted scoring (Phil Green's,
/// from cross_match; blast_stat.c): the root of sum f_i f_j exp(l m_ij) = 1
/// over the bases with a frequency, found by doubling from 0.5, then
/// bisecting to an interval under 1e-5. Same loop order as the C code, and
/// the same glibc `exp`, so the same bits.
pub fn complexity_lambda(m: &[[i32; 16]; 16], freqs: &[f64; 16]) -> f64 {
    let sum_at = |lambda: f64| {
        let mut sum = 0.0f64;
        for i in 0..16 {
            for j in 0..16 {
                if freqs[i] != 0.0 && freqs[j] != 0.0 {
                    sum += freqs[i] * freqs[j] * (lambda * m[i][j] as f64).exp();
                }
            }
        }
        sum
    };
    let (mut lower, mut lambda) = (0.0f64, 0.5f64);
    loop {
        let sum = sum_at(lambda);
        if sum < 1.0 {
            lower = lambda;
            lambda *= 2.0;
        } else {
            break;
        }
    }
    let mut upper = lambda;
    while upper - lower > 0.00001 {
        lambda = (lower + upper) / 2.0;
        if sum_at(lambda) >= 1.0 {
            upper = lambda;
        } else {
            lower = lambda;
        }
    }
    lambda
}

#[derive(Clone, Copy)]
struct Cell {
    best: i32,
    best_gap: i32,
}

/// A preliminary edit block: runs appended one step at a time, merging a
/// step into the last run when the operation repeats
/// (`GapPrelimEditBlockAdd`).
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct Prelim {
    pub ops: Vec<(u8, i32)>,
}

impl Prelim {
    pub fn add(&mut self, op: u8) {
        match self.ops.last_mut() {
            Some(last) if last.0 == op => last.1 += 1,
            _ => self.ops.push((op, 1)),
        }
    }
    fn last_op(&self) -> u8 {
        self.ops.last().map_or(OP_INVALID, |o| o.0)
    }
}

/// ALIGN_EX calls reaching an ambiguous A (query) row, and such rows
/// (feature `kstats`).
#[cfg(feature = "kstats")]
pub static TB_AMB: (std::sync::atomic::AtomicU64, std::sync::atomic::AtomicU64) =
    (std::sync::atomic::AtomicU64::new(0), std::sync::atomic::AtomicU64::new(0));
/// Shapes of every `ALIGN_EX` call (feature `kstats`): (rows, cells, widest
/// row, best score, A letters, B letters).
#[cfg(feature = "kstats")]
pub static TB_SHAPES: std::sync::Mutex<Vec<(u32, u32, u32, i32, i32, i32)>> = std::sync::Mutex::new(Vec::new());

/// `ALIGN_EX`: X-drop DP with traceback from a corner, `m_len` letters of A
/// (`a(i)`, i in 1..=m_len) against `n_len` of B (`b(j)` for the column
/// entered at j, j in 0..=n_len). Returns (best score, A letters, B
/// letters) and appends the walk from the best cell back to the corner to
/// `edit`.
fn align_ex(m: &[[i32; 16]; 16], m_len: i32, n_len: i32, a: impl Fn(i32) -> u8, b: impl Fn(i32) -> u8,
            gap_open: i32, gap_extend: i32, x_dropoff: i32, edit: &mut Prelim) -> (i32, i32, i32) {
    let goe = gap_open + gap_extend;
    let x = x_dropoff.max(goe);
    if n_len <= 0 || m_len <= 0 {
        return (0, 0, 0);
    }
    // traceback rows: row a covers B offsets start[a].. (cells written)
    let mut rows: Vec<Vec<u8>> = Vec::new();
    let mut start: Vec<i32> = Vec::new();
    let mut sa: Vec<Cell> = vec![Cell { best: 0, best_gap: 0 }; n_len as usize + 2];
    let mut row0 = vec![0u8; 1];
    let mut score = -goe;
    sa[0] = Cell { best: 0, best_gap: -goe };
    let mut i = 1;
    while i <= n_len {
        if score < -x {
            break;
        }
        sa[i as usize] = Cell { best: score, best_gap: score - goe };
        score -= gap_extend;
        row0.push(SCRIPT_GAP_IN_A);
        i += 1;
    }
    rows.push(row0);
    start.push(0);
    let mut b_size = i;
    let mut best_score = 0;
    let mut first_b = 0;
    let (mut a_off, mut b_off) = (0, 0);
    #[cfg(feature = "kstats")]
    let (mut st_rows, mut st_cells, mut st_wide, mut st_amb) = (0u32, 0u32, 0u32, 0u64);
    for a_index in 1..=m_len {
        #[cfg(feature = "kstats")]
        {
            st_rows += 1;
            st_cells += (b_size - first_b) as u32;
            st_wide = st_wide.max((b_size - first_b) as u32);
            if a(a_index) >= 4 {
                st_amb += 1;
            }
        }
        let row_m = &m[a(a_index) as usize];
        let mut row: Vec<u8> = Vec::with_capacity((b_size - first_b) as usize + 8);
        let orig_first = first_b;
        let put = |row: &mut Vec<u8>, bi: i32, v: u8| {
            let k = (bi - orig_first) as usize;
            if row.len() <= k {
                row.resize(k + 1, 0);
            }
            row[k] = v;
        };
        let mut score = MININT;
        let mut score_gap_row = MININT;
        let mut last_b = first_b;
        let mut b_index = first_b;
        while b_index < b_size {
            let c = sa[b_index as usize];
            let mut score_gap_col = c.best_gap;
            let next_score = c.best + row_m[b(b_index) as usize];
            let mut script = OP_SUB;
            let script_col = SCRIPT_EXTEND_GAP_B;
            let script_row = SCRIPT_EXTEND_GAP_A;
            if score < score_gap_col {
                script = SCRIPT_GAP_IN_B;
                score = score_gap_col;
            }
            if score < score_gap_row {
                script = SCRIPT_GAP_IN_A;
                score = score_gap_row;
            }
            if best_score - score > x {
                if first_b == b_index {
                    first_b += 1;
                } else {
                    sa[b_index as usize].best = MININT;
                }
            } else {
                last_b = b_index;
                if score > best_score {
                    best_score = score;
                    a_off = a_index;
                    b_off = b_index;
                }
                score_gap_row -= gap_extend;
                score_gap_col -= gap_extend;
                if score_gap_col < score - goe {
                    sa[b_index as usize].best_gap = score - goe;
                } else {
                    sa[b_index as usize].best_gap = score_gap_col;
                    script += script_col;
                }
                if score_gap_row < score - goe {
                    score_gap_row = score - goe;
                } else {
                    script += script_row;
                }
                sa[b_index as usize].best = score;
            }
            score = next_score;
            put(&mut row, b_index, script);
            b_index += 1;
        }
        let done = first_b == b_size;
        if !done {
            if last_b < b_size - 1 {
                b_size = last_b + 1;
            } else {
                while score_gap_row >= best_score - x && b_size <= n_len {
                    sa[b_size as usize] = Cell { best: score_gap_row, best_gap: score_gap_row - goe };
                    score_gap_row -= gap_extend;
                    put(&mut row, b_size, SCRIPT_GAP_IN_A);
                    b_size += 1;
                }
            }
            if b_size <= n_len {
                sa[b_size as usize] = Cell { best: MININT, best_gap: MININT };
                b_size += 1;
            }
        }
        rows.push(row);
        start.push(orig_first);
        if done {
            break;
        }
    }

    #[cfg(feature = "kstats")]
    {
        TB_SHAPES.lock().unwrap().push((st_rows, st_cells, st_wide, best_score, m_len, n_len));
        TB_AMB.0.fetch_add((st_amb > 0) as u64, std::sync::atomic::Ordering::Relaxed);
        TB_AMB.1.fetch_add(st_amb, std::sync::atomic::Ordering::Relaxed);
    }
    // the optimal path, from the best cell back to the corner
    let (mut ai, mut bi) = (a_off, b_off);
    let mut script = OP_SUB;
    while ai > 0 || bi > 0 {
        let next = rows[ai as usize][(bi - start[ai as usize]) as usize];
        script = match script {
            SCRIPT_GAP_IN_A => if next & SCRIPT_EXTEND_GAP_A != 0 { SCRIPT_GAP_IN_A } else { next & SCRIPT_OP_MASK },
            SCRIPT_GAP_IN_B => if next & SCRIPT_EXTEND_GAP_B != 0 { SCRIPT_GAP_IN_B } else { next & SCRIPT_OP_MASK },
            _ => next & SCRIPT_OP_MASK,
        };
        match script {
            SCRIPT_GAP_IN_A => bi -= 1,
            SCRIPT_GAP_IN_B => ai -= 1,
            _ => {
                ai -= 1;
                bi -= 1;
            }
        }
        edit.add(script);
    }
    (best_score, a_off, b_off)
}

/// A gapped alignment with traceback, context/subject coordinates
/// (`BlastGapAlignStruct` after `BLAST_GappedAlignmentWithTraceback`).
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct Aligned {
    pub score: i32,
    pub q_start: i32,
    pub q_stop: i32,
    pub s_start: i32,
    pub s_stop: i32,
    pub edit: EditScript,
}

/// `BLAST_GappedAlignmentWithTraceback` (blastn, not out-of-frame): left
/// extension through the start point, right extension after it, the two
/// edit blocks joined (`Blast_PrelimEditBlockToGapEditScript`), and leading
/// or trailing gaps pruned from the script (their cost given back).
///
/// `q(k)` is query code k of the context for k in -1..=q_len (the ends are
/// sentinels); `s(k)` subject code k for k in -1..=s_len.
pub fn gapped_alignment(m: &[[i32; 16]; 16], q: impl Fn(i32) -> u8, q_len: i32, s: impl Fn(i32) -> u8, s_len: i32,
                        q_start: i32, s_start: i32, gap_open: i32, gap_extend: i32, x_dropoff: i32) -> Aligned {
    let (mut rev, mut fwd) = (Prelim::default(), Prelim::default());
    // left: A letters q_start down to 0, B columns s_start down to -1
    let left = align_ex(m, q_start + 1, s_start + 1, |i| q(q_start + 1 - i), |j| s(s_start - j), gap_open, gap_extend,
                        x_dropoff, &mut rev);
    let right = (q_start < q_len && s_start < s_len).then(|| {
        align_ex(m, q_len - q_start - 1, s_len - s_start - 1, |i| q(q_start + i), |j| s(s_start + j + 1), gap_open,
                 gap_extend, x_dropoff, &mut fwd)
    });
    join(left, rev, right.map(|r| (r, fwd)), q_start, s_start, gap_open, gap_extend)
}

/// `gapped_alignment`'s two `ALIGN_EX` DPs as lane-engine tasks (rows A
/// the query, `s`; columns B the subject, `q`): the context starts at
/// query buffer index `cs + 1`, the subject is `sb` read from `shift`
/// (`s(k) = sb[shift + k + 1]`). The right one is `None` when skipped.
pub(crate) fn tb_tasks(q: &Query, cs: usize, q_len: i32, sb: &[u8], shift: i32, s_len: i32, q_start: i32, s_start: i32,
                       x_dropoff: i32) -> (DpTask, Option<DpTask>) {
    let at = |k: i32| sb.as_ptr().wrapping_add((shift + k + 1) as usize);
    let base = cs as i32 + 1;
    // left: a(i) = q(q_start + 1 - i), b(j) = s(s_start - j)
    let left = DpTask { n: s_start + 1, m: q_start + 1, x: x_dropoff, q: QSrc::Bytes { p: at(s_start), step: -1 },
                        s: qsrc(q, (base + q_start + 1) as usize, -1) };
    // right: a(i) = q(q_start + i), b(j) = s(s_start + j + 1)
    let right = (q_start < q_len && s_start < s_len).then(|| DpTask {
        n: s_len - s_start - 1, m: q_len - q_start - 1, x: x_dropoff, q: QSrc::Bytes { p: at(s_start + 1), step: 1 },
        s: qsrc(q, (base + q_start) as usize, 1),
    });
    (left, right)
}

/// One `ALIGN_EX` task on the literal DP (the lane engine's fallback):
/// (best score, B letters, A letters), the walk appended to `edit`.
///
/// # Safety
/// The task's sources must be valid for its rows and columns.
pub(crate) unsafe fn align_ex_task(p: &TbParams, tk: &DpTask, edit: &mut Prelim) -> (i32, i32, i32) {
    let (a, b) = (tk.s, tk.q);
    let (best, al, bl) = align_ex(&p.m, tk.m, tk.n, |i| unsafe { a.at(i as isize) }, |j| unsafe { b.at(j as isize) },
                                  p.gap_open, p.gap_extend, tk.x, edit);
    (best, bl, al)
}

/// The rest of `gapped_alignment` once its DPs ran: `left` and `right`
/// are (best score, A letters, B letters) with their walks.
fn join(left: (i32, i32, i32), rev: Prelim, right: Option<((i32, i32, i32), Prelim)>, q_start: i32, s_start: i32,
        gap_open: i32, gap_extend: i32) -> Aligned {
    let (mut score_left, pl_q, pl_s) = left;
    let (mut qs, mut ss) = (q_start - pl_q + 1, s_start - pl_s + 1);
    let (mut score_right, mut qe, mut se) = (0, q_start - 1, s_start - 1);
    let mut fwd = Prelim::default();
    if let Some(((r, pr_q, pr_s), f)) = right {
        score_right = r;
        qe = q_start + pr_q + 1;
        se = s_start + pr_s + 1;
        fwd = f;
    }
    // join: rev as is (its walk ran backwards over reversed sequences, so
    // it reads forwards), then fwd reversed, merging the meeting runs
    let merge = !rev.ops.is_empty() && !fwd.ops.is_empty() && fwd.last_op() == rev.last_op();
    let mut esp: EditScript = rev.ops;
    if !fwd.ops.is_empty() {
        let mut it = fwd.ops.iter().rev();
        if merge {
            let first = it.next().unwrap();
            esp.last_mut().unwrap().1 += first.1;
        }
        esp.extend(it.copied());
    }
    // prune leading and trailing gaps
    while let Some(&(op, num)) = esp.first() {
        if op == OP_SUB {
            break;
        }
        score_left += gap_open + num * gap_extend;
        if op == OP_DEL {
            ss += num;
        } else {
            qs += num;
        }
        esp.remove(0);
    }
    while let Some(&(op, num)) = esp.last() {
        if op == OP_SUB {
            break;
        }
        score_right += gap_open + num * gap_extend;
        if op == OP_DEL {
            se -= num;
        } else {
            qe -= num;
        }
        esp.pop();
    }
    Aligned { score: score_left + score_right, q_start: qs, q_stop: qe, s_start: ss, s_stop: se, edit: esp }
}

/// `BlastGetStartForGappedAlignmentNucl`: keep the HSP's gapped start if a
/// run of more than 10 identities passes through it (counted forwards then
/// backwards from it, the start itself counted twice, as in BLAST);
/// otherwise move it to the middle of the first run of more than 15
/// identities along the HSP's start diagonal, or else of the longest run.
/// `q`/`s` index the context and subject (base k at `q(k)`, `s(k)`; reads
/// may reach index -1).
pub fn start_for_gapped(q: impl Fn(i32) -> u8, s: impl Fn(i32) -> u8, q_off: i32, q_end: i32, s_off: i32, s_end: i32,
                        q_gs: i32, s_gs: i32) -> (i32, i32) {
    let mut run = 10i32;
    let offset = (s_gs - s_off).min(q_gs - q_off);
    let mut score = -1;
    let (mut qi, mut si) = (q_gs, s_gs);
    while qi < q_end {
        let eq = q(qi) == s(si);
        qi += 1;
        si += 1;
        if !eq {
            break;
        }
        score += 1;
        if score > run {
            return (q_gs, s_gs);
        }
    }
    let (mut qi, mut si) = (q_gs, s_gs);
    while qi >= 0 {
        let eq = q(qi) == s(si);
        qi -= 1;
        si -= 1;
        if !eq {
            break;
        }
        score += 1;
        if score > run {
            return (q_gs, s_gs);
        }
    }
    run = (run as f64 * 1.5) as i32; // hspMaxIdentRun *= 1.5 (an int)
    let (q0, s0) = (q_gs - offset, s_gs - offset);
    let len = (s_end - s0).min(q_end - q0);
    let (mut max_score, mut max_offset, mut score) = (0, q0, 0);
    let (mut matched, mut prev) = (false, false);
    let mut index = q0;
    while index < q0 + len {
        matched = q(index) == s(index - q0 + s0);
        if matched != prev {
            prev = matched;
            if matched {
                score = 1;
            } else if score > max_score {
                max_score = score;
                max_offset = index - score / 2;
            }
        } else if matched {
            score += 1;
            if score > run {
                let mo = index - run / 2;
                return (mo, mo + s0 - q0);
            }
        }
        index += 1;
    }
    if matched && score > max_score {
        max_score = score;
        max_offset = index - score / 2;
    }
    if max_score > 0 { (max_offset, max_offset + s0 - q0) } else { (q_gs, s_gs) }
}

/// window of `offsets_for_gapped` (HSP_MAX_WINDOW)
const HSP_MAX_WINDOW: i32 = 11;

/// `BlastGetOffsetsForGappedAlignment` (not position-based), for HSPs whose
/// gapped start is (0, 0): the middle of a short HSP; else the end of the
/// best-scoring 11-letter window along its start diagonal (first best
/// wins), if positive; else near the HSP's end, if the window ending there
/// scores positive; else None (BLAST deletes the HSP).
///
/// Not seen in any captured call (a (0, 0) start needs a seed at the start
/// of both the query strand and the subject whose ungapped extension is
/// under 8 bases, which cannot reach the ungapped cutoff), so this port is
/// checked against the C source only, not against BLAST's output.
pub fn offsets_for_gapped(m: &[[i32; 16]; 16], q: impl Fn(i32) -> u8, s: impl Fn(i32) -> u8, h: &TbHsp)
                          -> Option<(i32, i32)> {
    let (q_len, s_len) = (h.q_end - h.q_off, h.s_end - h.s_off);
    let (q0, s0) = (h.q_off, h.s_off);
    if q_len <= HSP_MAX_WINDOW {
        return Some((q0 + q_len / 2, s0 + q_len / 2));
    }
    let sc = |k: i32| m[q(q0 + k) as usize][s(s0 + k) as usize];
    let mut score: i32 = (0..HSP_MAX_WINDOW).map(sc).sum();
    let (mut max_score, mut max_offset) = (score, q0 + HSP_MAX_WINDOW - 1);
    for k in HSP_MAX_WINDOW..q_len.min(s_len) {
        score -= sc(k - HSP_MAX_WINDOW);
        score += sc(k);
        if score > max_score {
            max_score = score;
            max_offset = q0 + k;
        }
    }
    if max_score > 0 {
        return Some((max_offset, max_offset - q0 + s0));
    }
    let tail: i32 = (0..HSP_MAX_WINDOW)
        .map(|k| m[q(q0 + q_len - HSP_MAX_WINDOW + k) as usize][s(s0 + s_len - HSP_MAX_WINDOW + k) as usize])
        .sum();
    (tail > 0).then_some((h.q_end - HSP_MAX_WINDOW / 2, h.s_end - HSP_MAX_WINDOW / 2))
}

const MAX_SUBJECT_OFFSET: i32 = 90000;
const MAX_TOTAL_GAPS: i32 = 3000;

/// `AdjustSubjectRange`: for subjects of 90 kb or more, the part of the
/// subject the alignment can reach. Returns (start, length, shift) with the
/// start relative to the shift.
pub fn adjust_subject_range(s_start: i32, s_len: i32, q_start: i32, q_len: i32) -> (i32, i32, i32) {
    if s_len < MAX_SUBJECT_OFFSET {
        return (s_start, s_len, 0);
    }
    let left = q_start + MAX_TOTAL_GAPS;
    let right = q_len - q_start + MAX_TOTAL_GAPS;
    let (start, shift) = if s_start <= left { (s_start, 0) } else { (left, s_start - left) };
    (start, s_len.min(s_start + right) - shift, shift)
}

#[cfg(test)]
mod tests {
    use super::*;

    struct Rng(u64);
    impl Rng {
        fn next(&mut self) -> u64 {
            self.0 ^= self.0 << 13;
            self.0 ^= self.0 >> 7;
            self.0 ^= self.0 << 17;
            self.0
        }
        fn below(&mut self, n: u64) -> u64 {
            self.next() % n
        }
        fn range(&mut self, lo: i64, hi: i64) -> i64 {
            lo + self.below((hi - lo + 1) as u64) as i64
        }
    }

    /// The lane engine's traceback mode, every backend and width this CPU
    /// runs, against the literal `ALIGN_EX` (score, end cell and walk) on
    /// random matrices, gap costs and X-drops, related query/subject pairs
    /// with ambiguity codes on both sides (query rows on one are evicted),
    /// both directions, in batches (lanes refilled mid-flight), with some
    /// X-drops large enough to force evictions on band width.
    #[test]
    fn lane_traceback_matches_align_ex() {
        use crate::gapped_simd;
        let mut rng = Rng(0x51ed_270b_1d3c_7a95);
        let mut eng = Engine::default();
        let (mut total, mut evicted, mut walked) = (0usize, 0usize, 0usize);
        for round in 0..200 {
            let mut m = [[0i32; 16]; 16];
            for (i, row) in m.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = if i == 15 || j == 15 {
                        crate::matrix::SENTINEL_SCORE
                    } else if i < 4 && j < 4 {
                        if i == j { rng.range(1, 12) as i32 } else { rng.range(-20, 1) as i32 }
                    } else {
                        rng.range(-6, 2) as i32
                    };
                }
            }
            let gap_open = rng.range(0, 30) as i32;
            let gap_extend = rng.range(1, 8) as i32;
            let x_dropoff = if round % 10 == 9 { rng.range(300, 3000) } else { rng.range(1, 200) } as i32;
            let p = TbParams { m, gap_open, gap_extend, x_dropoff, cutoff: vec![0; 2], min_diag_separation: 0,
                               complexity: None, reward: 0, expect: 10.0, karlin: vec![None; 2],
                               eff_searchsp: vec![0; 2], round_down: false , greedy: None, percent_identity: 0.0 };
            // subject: random bases, a few ambiguity codes; query: a mutated
            // slice of it
            let s_len = rng.range(20, 2500) as usize;
            let subj: Vec<u8> = (0..s_len)
                .map(|_| if rng.below(300) == 0 { rng.range(4, 14) as u8 } else { rng.below(4) as u8 })
                .collect();
            let (a, b) = (rng.below(s_len as u64) as usize, rng.below(s_len as u64) as usize);
            let (a, b) = (a.min(b), a.max(b) + 1);
            let div = rng.range(0, 25) as u64;
            let mut qs = Vec::new();
            for &c in &subj[a..b] {
                match rng.below(100) {
                    r if r < div / 3 => {}
                    r if r < 2 * div / 3 => qs.extend([c, rng.below(4) as u8]),
                    r if r < div => qs.push(rng.below(4) as u8),
                    _ if rng.below(400) == 0 => qs.push(rng.range(4, 14) as u8),
                    _ => qs.push(c.min(3)),
                }
            }
            while qs.len() < 12 {
                qs.push(rng.below(4) as u8);
            }
            let q = Query::from_seqs(&[qs]);
            let mut sb = vec![15u8];
            sb.extend(&subj);
            sb.push(15);
            let mut tasks = Vec::new();
            for _ in 0..rng.range(1, 60) {
                let c = &q.contexts[rng.below(q.contexts.len() as u64) as usize];
                let q_start = rng.below(c.len as u64) as i32;
                // near the matching diagonal mostly
                let s_start = if rng.below(4) == 0 {
                    rng.below(s_len as u64) as i32
                } else {
                    (a as i64 + q_start as i64 + rng.range(-5, 5)).clamp(0, s_len as i64 - 1) as i32
                };
                let (l, r) = tb_tasks(&q, c.start, c.len as i32, &sb, 0, s_len as i32, q_start, s_start, x_dropoff);
                tasks.push(l);
                tasks.extend(r);
            }
            let want: Vec<_> = tasks.iter().map(|t| {
                let mut e = Prelim::default();
                (unsafe { align_ex_task(&p, t, &mut e) }, e)
            }).collect();
            let gp = GappedParams::new(&p.m, gap_open, gap_extend, x_dropoff, 0, 0);
            type Run<'a> = Box<dyn Fn(&mut Engine, &mut [(i32, i32, i32)], &mut [Prelim]) + 'a>;
            let fb = |tk: &DpTask, ed: Option<&mut Prelim>| unsafe { align_ex_task(&p, tk, ed.unwrap()) };
            let mut backends: Vec<(&str, Run)> = Vec::new();
            backends.push(("dispatch", Box::new(|e, o, ed| gapped_simd::run_tb(e, &gp, &tasks, o, ed, &mut { fb }))));
            #[cfg(target_arch = "x86_64")]
            unsafe {
                use gapped_simd::x86;
                if std::is_x86_feature_detected!("sse4.1") {
                    backends.push(("sse4.1", Box::new(|e, o, ed| x86::tb_sse41(e, &gp, &tasks, o, ed, &mut { fb }))));
                    backends.push(("sse4.1 i16", Box::new(|e, o, ed| x86::tb_sse41_16(e, &gp, &tasks, o, ed, &mut { fb }))));
                }
                if std::is_x86_feature_detected!("avx2") {
                    backends.push(("avx2", Box::new(|e, o, ed| x86::tb_avx2(e, &gp, &tasks, o, ed, &mut { fb }))));
                    backends.push(("avx2 i16", Box::new(|e, o, ed| x86::tb_avx2_16(e, &gp, &tasks, o, ed, &mut { fb }))));
                }
                if std::is_x86_feature_detected!("avx512f") {
                    backends.push(("avx512", Box::new(|e, o, ed| x86::tb_avx512(e, &gp, &tasks, o, ed, &mut { fb }))));
                }
                if std::is_x86_feature_detected!("avx512f") && std::is_x86_feature_detected!("avx512bw") {
                    backends.push(("avx512 i16", Box::new(|e, o, ed| x86::tb_avx512_16(e, &gp, &tasks, o, ed, &mut { fb }))));
                }
            }
            for (name, f) in &backends {
                let mut got = vec![(0, 0, 0); tasks.len()];
                let mut ed = vec![Prelim::default(); tasks.len()];
                let before = eng.counts.3;
                f(&mut eng, &mut got, &mut ed);
                evicted += (eng.counts.3 - before) as usize;
                walked += ed.iter().map(|e| e.ops.len()).sum::<usize>();
                for (k, ((g, e), (w, we))) in got.iter().zip(&ed).zip(&want).enumerate() {
                    assert!(g == w && e == we, "{name}: round {round} task {k} of {} {:?}: got {g:?} {:?}, want {w:?} {:?}",
                            tasks.len(), tasks[k], e.ops, we.ops);
                }
            }
            total += tasks.len() * backends.len();
        }
        let ev = if gapped_simd::COUNTING { format!("{evicted} evicted to scalar") } else { "evictions: --features kstats".into() };
        eprintln!("{total} traceback DPs identical over every backend here ({walked} edit runs); {ev}");
    }

    /// BLAST's value for 20p53g.matrix (the EP line of the median EDTA
    /// call's digest).
    #[test]
    fn complexity_lambda_matches_blast() {
        let path = concat!(env!("HOME"), "/rmfast-work/src/RepeatMasker/Matrices/ncbi/nt/20p53g.matrix");
        let Ok(m) = crate::matrix::NuclMatrix::read(path) else {
            eprintln!("{path} not found; skipping");
            return;
        };
        let l = super::complexity_lambda(&m.m, &m.freqs);
        assert_eq!(l.to_bits(), 0.13335418701171875f64.to_bits(), "{l}");
    }
}

// ---- one HSP list (Blast_TracebackFromHSPList, blastn) ----

use crate::gapped::{qsrc, DpTask, GappedParams, Hsp, QSrc, Tree};
use crate::gapped_simd::Engine;
use crate::query::Query;

/// Karlin-Altschul block of a context (`Blast_KarlinBlk`, gapped).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct Karlin {
    pub lambda: f64,
    pub k: f64,
    pub log_k: f64,
    pub h: f64,
}

/// Traceback parameters (as rmblastn sets them).
pub struct TbParams {
    /// the blastna matrix, `m[q][s]`
    pub m: [[i32; 16]; 16],
    pub gap_open: i32,
    pub gap_extend: i32,
    /// `-xdrop_gap_final`
    pub x_dropoff: i32,
    /// per context: the hit-saving cutoff
    pub cutoff: Vec<i32>,
    pub min_diag_separation: i32,
    /// RMBlast's complexity adjustment: (matrix lambda, base frequencies)
    pub complexity: Option<(f64, [f64; 16])>,
    /// the match reward (rmblastn: 0)
    pub reward: i32,
    /// `-evalue`
    pub expect: f64,
    /// per context: gapped Karlin block (None: no parameters) and effective
    /// search space
    pub karlin: Vec<Option<Karlin>>,
    pub eff_searchsp: Vec<i128>,
    /// e-values from the score with its low bit cleared (the nucleotide
    /// table's `round_down`; gapped reward/penalty searches)
    pub round_down: bool,
    /// greedy traceback (megablast's `eGreedyTbck`) with this scoring
    /// instead of `ALIGN_EX`
    pub greedy: Option<crate::greedy::GreedyScoring>,
    /// `-perc_identity` (`s_HSPTest`; 0 never rejects)
    pub percent_identity: f64,
}

/// An HSP through traceback (the `BlastHSP` fields that matter here).
#[derive(Clone, Debug, PartialEq)]
pub struct TbHsp {
    pub context: i32,
    pub score: i32,
    pub q_off: i32,
    pub q_end: i32,
    pub s_off: i32,
    pub s_end: i32,
    pub q_gs: i32,
    pub s_gs: i32,
    pub num_ident: i32,
    pub edit: Option<EditScript>,
    pub evalue: f64,
    pub bit_score: f64,
}

impl TbHsp {
    pub fn from_prelim(h: &Hsp) -> Self {
        TbHsp { context: h.context, score: h.score, q_off: h.q_off, q_end: h.q_end, s_off: h.s_off, s_end: h.s_end,
                q_gs: h.q_gapped_start, s_gs: h.s_gapped_start, num_ident: 0, edit: None, evalue: 0.0,
                bit_score: 0.0 }
    }
    pub fn coords(&self) -> Hsp {
        Hsp { context: self.context, score: self.score, q_off: self.q_off, q_end: self.q_end, s_off: self.s_off,
              s_end: self.s_end, q_gapped_start: self.q_gs, s_gapped_start: self.s_gs }
    }
}

/// One traceback attempt, as the RMB_DIGEST try hash sees it: `None` when
/// the HSP was contained in a kept one.
#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TbTry {
    pub index: i32,
    pub done: Option<TbTryDone>,
}

#[derive(Clone, Debug, PartialEq, Eq)]
pub struct TbTryDone {
    pub kept: bool,
    pub q_start: i32,
    pub s_start: i32,
    pub shift: i32,
    pub raw: i32,
    pub score: i32,
    pub a: Aligned,
}

/// C's `(Int4)` of a double on x86-64: out of range and NaN give INT_MIN.
fn c_int(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x < -2147483648.0 { i32::MIN } else { x as i32 }
}

/// RMBlast's complexity-adjusted score (blast_traceback.c): the score plus
/// the log-probability of the aligned query composition under the matrix
/// frequencies (over substitution columns), divided by the matrix lambda.
fn complexity_adjust(score: i32, a: &Aligned, q: &impl Fn(i32) -> u8, lambda: f64, freqs: &[f64; 16]) -> i32 {
    let mut counts = [0i32; 32];
    let mut qi = 0;
    for &(op, num) in &a.edit {
        if op == OP_SUB {
            for _ in 0..num {
                counts[q(a.q_start + qi) as usize] += 1;
                qi += 1;
            }
        } else if op == OP_INS {
            qi += num;
        }
    }
    let (mut t_factor, mut t_sum, mut t_counts) = (0.0f64, 0.0f64, 0i32);
    for r in 0..16 {
        if counts[r] != 0 && freqs[r] > 0.0 && freqs[r].ln() != 0.0 {
            let c = counts[r] as f64;
            t_factor += c * c.ln();
            t_sum += c * freqs[r].ln();
            t_counts += counts[r];
        }
    }
    t_factor -= t_counts as f64 * (t_counts as f64).ln();
    t_sum -= t_factor;
    let mut adj = score as f64 + t_sum / lambda + 0.999;
    if adj < 0.0 {
        adj = 0.0;
    }
    c_int(adj)
}

/// `s_Blast_HSPGetNumIdentitiesAndPositives` (nucleotide): identical
/// letters over the substitution runs.
/// `Blast_HSPGetNumIdentities`: identities and the alignment length (every
/// column, gaps included).
fn identities_len(h: &TbHsp, q: &impl Fn(i32) -> u8, s: &impl Fn(i32) -> u8) -> (i32, i32) {
    let len: i32 = h.edit.as_deref().unwrap_or(&[]).iter().map(|e| e.1).sum();
    (identities_raw(h, q, s), len)
}

fn identities_raw(h: &TbHsp, q: &impl Fn(i32) -> u8, s: &impl Fn(i32) -> u8) -> i32 {
    let (mut qi, mut si, mut n) = (h.q_off, h.s_off, 0);
    for &(op, num) in h.edit.as_deref().unwrap_or(&[]) {
        match op {
            OP_SUB => {
                for _ in 0..num {
                    n += (q(qi) == s(si)) as i32;
                    qi += 1;
                    si += 1;
                }
            }
            OP_DEL => si += num,
            OP_INS => qi += num,
            _ => {
                si += num;
                qi += num;
            }
        }
    }
    n
}

/// `s_CutOffGapEditScript`: cut the alignment at the first point where it
/// reaches (q_cut, s_cut): keep what follows (`cut_begin`) or what precedes.
/// Unchanged when that point is never reached.
fn cut_edit_script(h: &mut TbHsp, q_cut: i32, s_cut: i32, cut_begin: bool) {
    let esp = h.edit.as_mut().expect("traced HSP has an edit script");
    let (q_cut, s_cut) = (q_cut - h.q_off, s_cut - h.s_off);
    let (mut qid, mut sid, mut opid) = (0, 0, 0);
    let mut found = false;
    let mut index = 0;
    while index < esp.len() {
        opid = 0;
        while opid < esp[index].1 {
            match esp[index].0 {
                OP_SUB => {
                    qid += 1;
                    sid += 1;
                    opid += 1;
                }
                OP_DEL => {
                    sid += esp[index].1;
                    opid += esp[index].1;
                }
                OP_INS => {
                    qid += esp[index].1;
                    opid += esp[index].1;
                }
                _ => {}
            }
            if qid >= q_cut && sid >= s_cut {
                found = true;
            }
            if found {
                break;
            }
        }
        if found {
            break;
        }
        index += 1;
    }
    if !found {
        return;
    }
    if cut_begin {
        let mut out: EditScript = Vec::new();
        if opid < esp[index].1 {
            out.push((esp[index].0, esp[index].1 - opid));
        }
        out.extend_from_slice(&esp[index + 1..]);
        *esp = out;
        h.q_off += qid;
        h.s_off += sid;
    } else {
        if opid < esp[index].1 {
            esp[index].1 = opid;
        }
        esp.truncate(index + 1);
        h.q_end = h.q_off + qid;
        h.s_end = h.s_off + sid;
    }
}

/// `Blast_HSPListPurgeHSPsWithCommonEndpoints` on a list with empty slots,
/// literally: HSPs sharing a start (then an end) with an earlier one in
/// sort order are moved past the active part of the list, trimmed to what
/// lies beyond the kept one (`purge` false) or emptied (`purge` true, or
/// nothing beyond). Returns the size of the active part; with `purge` the
/// empty slots are dropped.
fn purge_endpoints(list: &mut Vec<Option<TbHsp>>, purge: bool) -> usize {
    fn by<F: Fn(&TbHsp, &TbHsp) -> std::cmp::Ordering>(f: F) -> impl Fn(&Option<TbHsp>, &Option<TbHsp>) -> std::cmp::Ordering {
        move |a, b| match (a, b) {
            (Some(a), Some(b)) => f(a, b),
            (None, None) => std::cmp::Ordering::Equal,
            (None, _) => std::cmp::Ordering::Greater,
            (_, None) => std::cmp::Ordering::Less,
        }
    }
    let start_cmp = |a: &TbHsp, b: &TbHsp| {
        a.context.cmp(&b.context).then(a.q_off.cmp(&b.q_off)).then(a.s_off.cmp(&b.s_off))
            .then(b.score.cmp(&a.score)).then(b.q_end.cmp(&a.q_end)).then(b.s_end.cmp(&a.s_end))
    };
    let end_cmp = |a: &TbHsp, b: &TbHsp| {
        a.context.cmp(&b.context).then(a.q_end.cmp(&b.q_end)).then(a.s_end.cmp(&b.s_end))
            .then(b.score.cmp(&a.score)).then(b.q_off.cmp(&a.q_off)).then(b.s_off.cmp(&a.s_off))
    };
    let mut count = list.len();
    for pass in 0..2 {
        if pass == 0 {
            list[..count].sort_by(by(start_cmp));
        } else {
            list[..count].sort_by(by(end_cmp));
        }
        let mut i = 0;
        while i < count {
            while i + 1 < count {
                let same = match (&list[i], &list[i + 1]) {
                    (Some(a), Some(b)) => a.context == b.context && if pass == 0 {
                        a.q_off == b.q_off && a.s_off == b.s_off
                    } else {
                        a.q_end == b.q_end && a.s_end == b.s_end
                    },
                    _ => false,
                };
                if !same {
                    break;
                }
                count -= 1;
                let mut h = list[i + 1].take().unwrap();
                let keep = list[i].as_ref().unwrap();
                let moved = if pass == 0 && !purge && h.q_end > keep.q_end {
                    let (qc, sc) = (keep.q_end, keep.s_end);
                    cut_edit_script(&mut h, qc, sc, true);
                    Some(h)
                } else if pass == 1 && !purge && h.q_off < keep.q_off {
                    let (qc, sc) = (keep.q_off, keep.s_off);
                    cut_edit_script(&mut h, qc, sc, false);
                    Some(h)
                } else {
                    None
                };
                for k in i + 1..count {
                    list[k] = list[k + 1].take();
                }
                list[count] = moved;
            }
            i += 1;
        }
    }
    if purge {
        list.retain(|h| h.is_some());
    }
    count
}

/// `Blast_HSPReevaluateWithAmbiguitiesGapped`: rescore the alignment with
/// the true (ambiguous) letters, keep its best-scoring part (restarting
/// where the running sum drops below 0, unless the cutoff was already
/// reached), extend that part over exact A/C/G/T matches at both ends, and
/// report whether the HSP falls below the cutoff (to be deleted).
fn reevaluate_with_ambiguities(h: &mut TbHsp, q: &impl Fn(i32) -> u8, q_len: i32, s: &impl Fn(i32) -> u8, s_len: i32,
                               p: &TbParams) -> bool {
    let cutoff = p.cutoff[h.context as usize];
    let Some(esp) = h.edit.as_mut() else { return true };
    // non-affine (greedy 0/0 gaps): the real gap extension cost, all scores
    // doubled when it is not an integer
    let (go, ge, factor) = if p.gap_open == 0 && p.gap_extend == 0 {
        let factor = if p.reward % 2 == 1 { 2 } else { 1 };
        let penalty = p.greedy.map_or(0, |g| g.penalty);
        (0, (p.reward - 2 * penalty) * factor / 2, factor)
    } else {
        (p.gap_open, p.gap_extend, 1)
    };
    let (mut sum, mut score) = (0i32, 0i32);
    let (mut qi, mut si) = (h.q_off, h.s_off);
    let (mut best_qs, mut best_ss, mut best_qe, mut best_se) = (qi, si, qi, si);
    let (mut cur_qs, mut cur_ss) = (qi, si);
    let (mut best_start, mut best_end, mut cur_start) = (0usize, 0usize, 0usize);
    let mut best_end_num: i32 = -1;
    let mut index = 0;
    while index < esp.len() {
        let mut op_index = 0;
        while op_index < esp[index].1 {
            match esp[index].0 {
                OP_SUB => {
                    sum += factor * p.m[(q(qi) & 0x0F) as usize][s(si) as usize];
                    qi += 1;
                    si += 1;
                    op_index += 1;
                }
                OP_DEL => {
                    sum -= go + ge * esp[index].1;
                    si += esp[index].1;
                    op_index += esp[index].1;
                }
                OP_INS => {
                    sum -= go + ge * esp[index].1;
                    qi += esp[index].1;
                    op_index += esp[index].1;
                }
                _ => {}
            }
            if sum < 0 {
                if op_index < esp[index].1 {
                    esp[index].1 -= op_index;
                    cur_start = index;
                    op_index = 0;
                } else {
                    cur_start = index + 1;
                }
                sum = 0;
                cur_qs = qi;
                cur_ss = si;
                if score < cutoff {
                    best_qs = qi;
                    best_ss = si;
                    score = 0;
                    best_start = cur_start;
                    best_end = cur_start;
                }
            } else if sum > score {
                score = sum;
                best_qs = cur_qs;
                best_ss = cur_ss;
                best_qe = qi;
                best_se = si;
                best_start = cur_start;
                best_end = index;
                best_end_num = op_index;
            }
        }
        index += 1;
    }
    score /= factor;
    if best_start < esp.len() && best_end < esp.len() {
        // extend over exact matches of A/C/G/T at both ends
        let (mut qp, mut sp, mut ext) = (best_qs, best_ss, 0);
        while qp > 0 && sp > 0 && {
            qp -= 1;
            sp -= 1;
            q(qp) == s(sp)
        } && q(qp) < 4
        {
            ext += 1;
        }
        best_qs -= ext;
        best_ss -= ext;
        esp[best_start].1 += ext;
        if best_end == best_start {
            best_end_num += ext;
        }
        score += ext * p.reward;
        let (mut qp, mut sp, mut ext) = (best_qe, best_se, 0);
        while qp < q_len && sp < s_len && q(qp) < 4 && {
            let eq = q(qp) == s(sp);
            qp += 1;
            sp += 1;
            eq
        } {
            ext += 1;
        }
        best_qe += ext;
        best_se += ext;
        esp[best_end].1 += ext;
        best_end_num += ext;
        score += ext * p.reward;
    }
    // s_UpdateReevaluatedHSP
    h.score = score;
    if score < cutoff {
        return true;
    }
    h.q_off = best_qs;
    h.q_end = best_qe;
    h.s_off = best_ss;
    h.s_end = best_se;
    if best_end != esp.len() - 1 || best_start > 0 {
        *esp = esp[best_start..=best_end].to_vec();
    }
    let last = esp.len() - 1;
    esp[last].1 = best_end_num;
    false
}

/// An HSP ready for its traceback DP: its gapped start (moved as
/// `traceback_list` moves it) and the subject range the DP sees.
#[derive(Clone, Debug)]
struct Planned {
    h: TbHsp,
    q_start: i32,
    s_start: i32,
    /// the subject as the DP sees it: `s_len` letters from `shift`
    s_len: i32,
    shift: i32,
}

/// Each HSP's start for `traceback_list` (`None`: no start, so it is
/// dropped). It depends on the HSP alone, so every DP can run before the
/// list is replayed in order.
fn plan(q: &Query, sb: &[u8], list: &[Hsp], m: &[[i32; 16]; 16]) -> Vec<Option<Planned>> {
    let s_len = sb.len() as i32 - 2;
    let sub = |k: i32| sb[(k + 1) as usize];
    list.iter()
        .map(|hp| {
            let mut h = TbHsp::from_prelim(hp);
            let (cs, clen) = (q.contexts[h.context as usize].start as i32, q.contexts[h.context as usize].len as i32);
            let coder = q.coder((cs + 1 + h.q_off) as usize);
            let qc = |k: i32| coder.get((cs + 1 + k) as usize);
            if h.q_gs == 0 && h.s_gs == 0 {
                // no start from the preliminary stage: BLAST's generic ungapped
                // start finder; an HSP it finds none for is dropped (no attempt)
                (h.q_gs, h.s_gs) = offsets_for_gapped(m, &qc, &sub, &h)?;
            } else {
                (h.q_gs, h.s_gs) = start_for_gapped(&qc, &sub, h.q_off, h.q_end, h.s_off, h.s_end, h.q_gs, h.s_gs);
            }
            let q_start = h.q_gs;
            let (s_start, s_len_adj, shift) = adjust_subject_range(h.s_gs, s_len, q_start, clen);
            h.s_gs = s_start;
            Some(Planned { h, q_start, s_start, s_len: s_len_adj, shift })
        })
        .collect()
}

/// `Blast_TracebackFromHSPList` and `s_HSPListPostTracebackUpdate` for one
/// (query, subject) HSP list, sorted by score. `sb` is the subject as
/// `NuclDb::blastna` gives it (sentinel at 0). Returns the final list and
/// every attempt, in order.
pub fn traceback_list(p: &TbParams, q: &Query, sb: &[u8], list: &[Hsp]) -> (Vec<TbHsp>, Vec<TbTry>) {
    traceback_list_nomask(p, q, None, sb, list)
}

/// [`traceback_list`] with the query's unmasked buffer (hard masking:
/// identities count against `sequence_nomask`).
pub fn traceback_list_nomask(p: &TbParams, q: &Query, nomask: Option<&[u8]>, sb: &[u8], list: &[Hsp])
                             -> (Vec<TbHsp>, Vec<TbTry>) {
    let plans = plan(q, sb, list, &p.m);
    traceback_list_with_nomask(p, q, nomask, sb, list, plans, |_, pl| align_scalar(p, q, sb, pl))
}

/// One planned HSP's traceback alignment on the scalar code (`ALIGN_EX`,
/// or the greedy aligner).
fn align_scalar(p: &TbParams, q: &Query, sb: &[u8], pl: &Planned) -> Aligned {
    let (cs, clen) = (q.contexts[pl.h.context as usize].start as i32, q.contexts[pl.h.context as usize].len as i32);
    if let Some(g) = &p.greedy {
        let ctx = &q.buf[(cs + 1) as usize..(cs + 1 + clen) as usize];
        let win = &sb[(pl.shift + 1) as usize..(pl.shift + 1 + pl.s_len) as usize];
        return crate::greedy::greedy_traceback(ctx, win, g, p.x_dropoff, pl.q_start, pl.s_start);
    }
    let coder = q.coder((cs + 1 + pl.h.q_off) as usize);
    let qc = |k: i32| coder.get((cs + 1 + k) as usize);
    let sadj = |k: i32| sb[(pl.shift + k + 1) as usize];
    gapped_alignment(&p.m, &qc, clen, &sadj, pl.s_len, pl.q_start, pl.s_start, p.gap_open, p.gap_extend,
                     p.x_dropoff)
}

/// Traceback wave counters: (rounds, rounds on lanes, alignments on lanes,
/// alignments on the scalar code).
pub static TB_WAVE_COUNTS: [std::sync::atomic::AtomicU64; 4] = [const { std::sync::atomic::AtomicU64::new(0) }; 4];

/// [`traceback_list_nomask`] for many (subject, list) jobs at once, in
/// waves: each round takes every list's next HSP to align (`TbReplay::next`:
/// contained ones are skipped first, so no DP runs that BLAST skips), runs
/// those DPs together, and records them. A round whose DPs fill at least
/// one SIMD register runs in lanes (`gapped_simd::run_tb`), a smaller one
/// (and greedy traceback) on the scalar code; all identical, so the choice
/// (by the CPU's lane count only) never changes the output.
pub fn traceback_waves(eng: &mut Engine, p: &TbParams, q: &Query, nomask: Option<&[u8]>, jobs: &[(&[u8], &[Hsp])])
                       -> Vec<(Vec<TbHsp>, Vec<TbTry>)> {
    use std::sync::atomic::Ordering::Relaxed;
    let gp = GappedParams::new(&p.m, p.gap_open, p.gap_extend, p.x_dropoff, 0, 0);
    let lanes = if p.greedy.is_some() { 1 } else { crate::gapped_simd::lane_count(&gp) };
    let mut reps: Vec<TbReplay> =
        jobs.iter().map(|(sb, list)| TbReplay::new(q, sb, list, plan(q, sb, list, &p.m))).collect();
    // (job, HSP index, plan)
    let mut pending: Vec<(usize, usize, Planned)> = Vec::new();
    for (k, r) in reps.iter_mut().enumerate() {
        if let Some((i, pl)) = r.next(p, q) {
            pending.push((k, i, pl));
        }
    }
    let mut tasks: Vec<DpTask> = Vec::new();
    let mut at: Vec<(usize, bool)> = Vec::new();
    let mut aligned: Vec<Aligned> = Vec::new();
    let mut c = [0u64; 4];
    while !pending.is_empty() {
        c[0] += 1;
        aligned.clear();
        tasks.clear();
        at.clear();
        if lanes > 1 {
            for (k, _, pl) in &pending {
                let cx = &q.contexts[pl.h.context as usize];
                let (l, r) = tb_tasks(q, cx.start, cx.len as i32, jobs[*k].0, pl.shift, pl.s_len, pl.q_start,
                                      pl.s_start, p.x_dropoff);
                at.push((tasks.len(), r.is_some()));
                tasks.push(l);
                tasks.extend(r);
            }
        }
        if lanes > 1 && tasks.len() >= lanes {
            c[1] += 1;
            c[2] += pending.len() as u64;
            let mut out = vec![(0, 0, 0); tasks.len()];
            let mut edits = vec![Prelim::default(); tasks.len()];
            // SAFETY: the tasks read the query and the jobs' subjects, alive here
            crate::gapped_simd::run_tb(eng, &gp, &tasks, &mut out, &mut edits,
                                       &mut |tk, ed| unsafe { align_ex_task(p, tk, ed.expect("traceback edit")) });
            let res = |k: usize| (out[k].0, out[k].2, out[k].1);
            for ((_, _, pl), &(k, right)) in pending.iter().zip(&at) {
                let rev = std::mem::take(&mut edits[k]);
                let r = right.then(|| (res(k + 1), std::mem::take(&mut edits[k + 1])));
                aligned.push(join(res(k), rev, r, pl.q_start, pl.s_start, p.gap_open, p.gap_extend));
            }
        } else {
            c[3] += pending.len() as u64;
            for (k, _, pl) in &pending {
                aligned.push(align_scalar(p, q, jobs[*k].0, pl));
            }
        }
        let mut next = Vec::with_capacity(pending.len());
        for ((k, i, pl), a) in pending.drain(..).zip(aligned.drain(..)) {
            reps[k].record(p, q, nomask, jobs[k].0, i, pl, a);
            if let Some((i2, pl2)) = reps[k].next(p, q) {
                next.push((k, i2, pl2));
            }
        }
        pending = next;
    }
    for (x, v) in TB_WAVE_COUNTS.iter().zip(c) {
        x.fetch_add(v, Relaxed);
    }
    reps.into_iter().zip(jobs).map(|(r, (sb, _))| r.finish(p, q, nomask, sb)).collect()
}

/// `traceback_list` for many lists at once: every planned DP (contained
/// HSPs' too, about 8% of them, which the replay then skips) runs in the
/// lane engine, then each list is replayed in order on the results.
pub fn traceback_lists(eng: &mut Engine, p: &TbParams, q: &Query, jobs: &[(&[u8], &[Hsp])])
                       -> Vec<(Vec<TbHsp>, Vec<TbTry>)> {
    let plans: Vec<Vec<Option<Planned>>> = jobs.iter().map(|(sb, list)| plan(q, sb, list, &p.m)).collect();
    let mut tasks = Vec::new();
    // per planned HSP: its left task and whether a right one follows
    let mut at: Vec<Vec<(usize, bool)>> = Vec::with_capacity(jobs.len());
    for ((sb, _), pls) in jobs.iter().zip(&plans) {
        at.push(pls.iter().map(|pl| {
            let Some(pl) = pl else { return (usize::MAX, false) };
            let c = &q.contexts[pl.h.context as usize];
            let (l, r) = tb_tasks(q, c.start, c.len as i32, sb, pl.shift, pl.s_len, pl.q_start, pl.s_start,
                                  p.x_dropoff);
            let k = tasks.len();
            tasks.push(l);
            tasks.extend(r);
            (k, r.is_some())
        }).collect());
    }
    let gp = GappedParams::new(&p.m, p.gap_open, p.gap_extend, p.x_dropoff, 0, 0);
    let mut out = vec![(0, 0, 0); tasks.len()];
    let mut edits = vec![Prelim::default(); tasks.len()];
    // SAFETY: the tasks read the query and the jobs' subjects, alive here
    crate::gapped_simd::run_tb(eng, &gp, &tasks, &mut out, &mut edits,
                               &mut |tk, ed| unsafe { align_ex_task(p, tk, ed.expect("traceback edit")) });
    let res = |k: usize| (out[k].0, out[k].2, out[k].1);
    jobs.iter().zip(plans).zip(&at).map(|(((sb, list), pls), ks)| {
        let mut ks = ks.iter();
        let mut edits_of = |k: usize| std::mem::take(&mut edits[k]);
        let mut done: Vec<Option<Aligned>> = Vec::with_capacity(list.len());
        for pl in &pls {
            let &(k, right) = ks.next().unwrap();
            done.push(pl.as_ref().map(|pl| {
                let rev = edits_of(k);
                let r = right.then(|| (res(k + 1), edits_of(k + 1)));
                join(res(k), rev, r, pl.q_start, pl.s_start, p.gap_open, p.gap_extend)
            }));
        }
        traceback_list_with(p, q, sb, list, pls, |i, _| done[i].take().unwrap())
    }).collect()
}

/// `traceback_list`'s replay, the alignment of planned HSP `i` from
/// `align(i, plan)` (asked at most once per HSP).
fn traceback_list_with(p: &TbParams, q: &Query, sb: &[u8], list: &[Hsp], plans: Vec<Option<Planned>>,
                       align: impl FnMut(usize, &Planned) -> Aligned) -> (Vec<TbHsp>, Vec<TbTry>) {
    traceback_list_with_nomask(p, q, None, sb, list, plans, align)
}

#[allow(clippy::too_many_arguments)]
fn traceback_list_with_nomask(p: &TbParams, q: &Query, nomask: Option<&[u8]>, sb: &[u8], list: &[Hsp],
                              plans: Vec<Option<Planned>>, mut align: impl FnMut(usize, &Planned) -> Aligned)
                              -> (Vec<TbHsp>, Vec<TbTry>) {
    let mut r = TbReplay::new(q, sb, list, plans);
    while let Some((index, pl)) = r.next(p, q) {
        let a = align(index, &pl);
        r.record(p, q, nomask, sb, index, pl, a);
    }
    r.finish(p, q, nomask, sb)
}

/// `Blast_TracebackFromHSPList`'s loop over one list, resumable: `next`
/// skips HSPs contained in one already traced (and HSPs without a start)
/// and returns the next to align; `record` takes its alignment. Drivers
/// may interleave many lists (`traceback_waves`): each depends only on its
/// own list.
struct TbReplay {
    tree: Tree,
    hsps: Vec<Option<TbHsp>>,
    mirror: Vec<Hsp>,
    tries: Vec<TbTry>,
    plans: Vec<Option<Planned>>,
    at: usize,
}

impl TbReplay {
    fn new(q: &Query, sb: &[u8], list: &[Hsp], plans: Vec<Option<Planned>>) -> Self {
        let s_len = sb.len() as i32 - 2;
        TbReplay {
            tree: Tree::new(q.blast_len() as i32 + 1, s_len + 1),
            hsps: list.iter().map(|h| Some(TbHsp::from_prelim(h))).collect(),
            mirror: list.to_vec(),
            tries: Vec::new(),
            plans,
            at: 0,
        }
    }

    fn next(&mut self, p: &TbParams, q: &Query) -> Option<(usize, Planned)> {
        while self.at < self.hsps.len() {
            let index = self.at;
            self.at += 1;
            let h0 = self.hsps[index].take().unwrap();
            let cs = q.contexts[h0.context as usize].start as i32;
            if self.tree.contains(&self.mirror, &h0.coords(), cs, p.min_diag_separation) {
                self.tries.push(TbTry { index: index as i32, done: None });
                continue;
            }
            if let Some(pl) = self.plans[index].take() {
                return Some((index, pl));
            }
        }
        None
    }

    #[allow(clippy::too_many_arguments)]
    fn record(&mut self, p: &TbParams, q: &Query, nomask: Option<&[u8]>, sb: &[u8], index: usize, pl: Planned,
              a: Aligned) {
        // s_HSPTest (min_hit_length is always 0 for blastn)
        let fails = |n: i32, len: i32| (n as f64) * 100.0 < (len as f64) * p.percent_identity;
        let Planned { mut h, q_start, s_start, shift, .. } = pl;
        let cs = q.contexts[h.context as usize].start as i32;
        let coder = q.coder((cs + 1 + h.q_off) as usize);
        let qc = |k: i32| coder.get((cs + 1 + k) as usize);
        let sadj = |k: i32| sb[(shift + k + 1) as usize];
        let raw = a.score;
        let mut score = raw;
        let mut kept = true;
        if let Some((lambda, freqs)) = &p.complexity {
            score = complexity_adjust(raw, &a, &qc, *lambda, freqs);
            kept = score >= p.cutoff[h.context as usize];
        }
        self.tries.push(TbTry { index: index as i32, done: Some(TbTryDone { kept, q_start, s_start, shift, raw, score,
                                                                            a: a.clone() }) });
        if !kept {
            return;
        }
        h.score = score;
        (h.q_off, h.s_off, h.q_end, h.s_end) = (a.q_start, a.s_start, a.q_stop, a.s_stop);
        h.edit = Some(a.edit);
        // greedy: no identities here (Blast_HSPTest only for DP); they count
        // against the unmasked query
        if p.greedy.is_none() {
            let (n, len) = match nomask {
                Some(b) => identities_len(&h, &|k: i32| b[(cs + 1 + k) as usize], &sadj),
                None => identities_len(&h, &qc, &sadj),
            };
            h.num_ident = n;
            if fails(n, len) {
                return;
            }
        }
        // Blast_HSPTest: percent identity 0 and minimum length 0 never
        // reject; Blast_HSPAdjustSubjectOffset
        h.s_off += shift;
        h.s_end += shift;
        h.s_gs += shift;
        self.mirror[index] = h.coords();
        self.tree.add(&self.mirror, index, cs);
        self.hsps[index] = Some(h);
    }

    /// `s_HSPListPostTracebackUpdate` and the rest of the list's traceback.
    fn finish(self, p: &TbParams, q: &Query, nomask: Option<&[u8]>, sb: &[u8]) -> (Vec<TbHsp>, Vec<TbTry>) {
        let fails = |n: i32, len: i32| (n as f64) * 100.0 < (len as f64) * p.percent_identity;
        let s_len = sb.len() as i32 - 2;
        let sub = |k: i32| sb[(k + 1) as usize];
        let qlen_all = q.blast_len() as i32;
        let ctx = |h: &TbHsp| (q.contexts[h.context as usize].start as i32, q.contexts[h.context as usize].len as i32);
        let TbReplay { mut hsps, tries, .. } = self;
        hsps.retain(|h| h.is_some());
        // HSPs sharing an endpoint with a better one: trimmed to what lies
        // beyond it, then rescored with the true letters
        let mut extra_start = purge_endpoints(&mut hsps, false);
        // the low-level greedy algorithm ignores ambiguities: re-evaluate all
        if p.greedy.is_some() {
            extra_start = 0;
        }
        for slot in hsps[extra_start..].iter_mut() {
            let Some(h) = slot.as_mut() else { continue };
            let (cs, clen) = ctx(h);
            let coder = q.coder((cs + 1 + h.q_off) as usize);
            let qc = |k: i32| coder.get((cs + 1 + k) as usize);
            let mut delete = reevaluate_with_ambiguities(h, &qc, clen, &sub, s_len, p);
            if !delete {
                // Blast_HSPTestIdentityAndLength, on the unmasked query
                let (n, len) = match nomask {
                    Some(b) => identities_len(h, &|k: i32| b[(cs + 1 + k) as usize], &sub),
                    None => identities_len(h, &qc, &sub),
                };
                h.num_ident = n;
                delete = fails(n, len);
            }
            if delete {
                *slot = None;
            }
        }
        hsps.retain(|h| h.is_some());
        purge_endpoints(&mut hsps, true);
        let mut out: Vec<TbHsp> = hsps.into_iter().flatten().collect();
        out.sort_by(|a, b| crate::gapped::cmp_score(&a.coords(), &b.coords()));
        // drop HSPs contained in a better one
        let mut tree = Tree::new(qlen_all + 1, s_len + 1);
        let mirror: Vec<Hsp> = out.iter().map(|h| h.coords()).collect();
        let mut keep = vec![true; out.len()];
        for i in 0..out.len() {
            let cs = ctx(&out[i]).0;
            if tree.contains(&mirror, &mirror[i], cs, p.min_diag_separation) {
                keep[i] = false;
            } else {
                tree.add(&mirror, i, cs);
            }
        }
        let mut k = keep.iter();
        out.retain(|_| *k.next().unwrap());
        // e-values, the e-value reap, bit scores
        for h in out.iter_mut() {
            let c = h.context as usize;
            h.evalue = crate::params::evalue(p.karlin[c].as_ref(), h.score, p.eff_searchsp[c], p.round_down);
        }
        out.retain(|h| !(h.evalue > p.expect));
        for h in out.iter_mut() {
            h.bit_score = crate::params::bit_score(p.karlin[h.context as usize].as_ref(), h.score);
        }
        (out, tries)
    }
}

/// The final score order of a (query, subject) list, for merging lists
/// traced in independent groups (HSPs of different groups can only tie
/// across strands; broken by context here).
pub fn cmp_final(a: &TbHsp, b: &TbHsp) -> std::cmp::Ordering {
    crate::gapped::cmp_score(&a.coords(), &b.coords()).then(a.context.cmp(&b.context))
}

/// Experiment: `traceback_list` with the list split into groups whose
/// possible extents (`gapped::reach` with traceback's X-drop around each
/// preliminary HSP) don't overlap on the query, each traced on its own,
/// then merged into BLAST's final order (score order; HSPs of different
/// groups can only tie across strands, broken here by context). Should
/// equal `traceback_list`'s final list.
pub fn traceback_list_grouped(p: &TbParams, q: &Query, sb: &[u8], list: &[Hsp]) -> Vec<TbHsp> {
    let gp = crate::gapped::GappedParams::new(&p.m, p.gap_open, p.gap_extend, p.x_dropoff, 0, 0);
    let r = crate::gapped::reach(&gp, sb.len() - 2);
    let at = |h: &Hsp| q.contexts[h.context as usize].start as i64;
    let mut order: Vec<usize> = (0..list.len()).collect();
    order.sort_by_key(|&i| at(&list[i]) + list[i].q_off as i64);
    let mut group = vec![0usize; list.len()];
    let (mut g, mut hi) = (0usize, i64::MIN);
    for (k, &i) in order.iter().enumerate() {
        let (lo, top) = (at(&list[i]) + list[i].q_off as i64 - r, at(&list[i]) + list[i].q_end as i64 + r);
        if k > 0 && lo > hi {
            g += 1;
        }
        hi = if k == 0 || lo > hi { top } else { hi.max(top) };
        group[i] = g;
    }
    TB_GROUPS.fetch_add(g as u64 + 1, std::sync::atomic::Ordering::Relaxed);
    TB_SPLIT_LISTS.fetch_add((g > 0) as u64, std::sync::atomic::Ordering::Relaxed);
    let mut out = Vec::new();
    for gi in 0..=g {
        let sub: Vec<Hsp> = (0..list.len()).filter(|&i| group[i] == gi).map(|i| list[i]).collect();
        if !sub.is_empty() {
            out.extend(traceback_list(p, q, sb, &sub).0);
        }
    }
    out.sort_by(cmp_final);
    let ties = out.windows(2).filter(|w| crate::gapped::cmp_score(&w[0].coords(), &w[1].coords()).is_eq()).count();
    TB_TIES.fetch_add(ties as u64, std::sync::atomic::Ordering::Relaxed);
    out
}

/// Experiment counters: groups, lists split into more than one group, and
/// equal-comparing neighbours after the merge.
pub static TB_GROUPS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static TB_SPLIT_LISTS: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);
pub static TB_TIES: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

/// `Blast_HSPReevaluateWithAmbiguitiesUngapped` + `s_UpdateReevaluatedHSP`
/// (ungapped): rescan `[q_off, q_end)` with the full-alphabet scores; a
/// run dropping below 0 restarts, and the best piece so far is discarded
/// only while it is under `cutoff`. Returns the new (score, q_off, q_end,
/// s_off, s_end), or None when the score ends below `cutoff` (deleted).
pub fn reevaluate_ungapped(m: &[[i32; 16]; 16], q: &impl Fn(i32) -> u8, s: &impl Fn(i32) -> u8, q_off: i32,
                           s_off: i32, len: i32, cutoff: i32) -> Option<(i32, i32, i32, i32, i32)> {
    let (mut sum, mut score) = (0i32, 0i32);
    // offsets relative to the HSP start
    let (mut best_start, mut best_end, mut cur_start) = (0i32, 0i32, 0i32);
    for i in 0..len {
        sum += m[(q(q_off + i) & 0x0F) as usize][s(s_off + i) as usize];
        let here = i + 1;
        if sum < 0 {
            sum = 0;
            cur_start = here;
            if score < cutoff {
                best_start = here;
                best_end = here;
                score = 0;
            }
        } else if sum > score {
            score = sum;
            best_end = here;
            best_start = cur_start;
        }
    }
    (score >= cutoff).then(|| {
        let n = best_end - best_start;
        (score, q_off + best_start, q_off + best_start + n, s_off + best_start, s_off + best_start + n)
    })
}

/// `Blast_HSPListReevaluateUngapped` (blastn): each HSP re-evaluated on the
/// (hard-masked) query against the blastna subject with its context's
/// ungapped `cutoff`; identities on the unmasked query (`nomask`, else the
/// query itself); `s_HSPTest`; then the survivors stably sorted by score.
/// `sb` is the blastna subject with a sentinel at each end.
pub fn reevaluate_ungapped_list(m: &[[i32; 16]; 16], cutoff: &[i32], percent_identity: f64, q: &Query,
                                nomask: Option<&[u8]>, sb: &[u8], list: &[Hsp]) -> Vec<TbHsp> {
    let sub = |k: i32| sb[(k + 1) as usize];
    let mut out: Vec<TbHsp> = Vec::with_capacity(list.len());
    for h in list {
        let cs = q.contexts[h.context as usize].start as i32;
        let coder = q.coder((cs + 1 + h.q_off) as usize);
        let qc = |k: i32| coder.get((cs + 1 + k) as usize);
        let Some((score, qo, qe, so, se)) =
            reevaluate_ungapped(m, &qc, &sub, h.q_off, h.s_off, h.q_end - h.q_off, cutoff[h.context as usize])
        else {
            continue;
        };
        let mut t = TbHsp::from_prelim(h);
        (t.score, t.q_off, t.q_end, t.s_off, t.s_end) = (score, qo, qe, so, se);
        t.edit = Some(vec![(OP_SUB, qe - qo)]);
        let (n, len) = match nomask {
            Some(b) => identities_len(&t, &|k: i32| b[(cs + 1 + k) as usize], &sub),
            None => identities_len(&t, &qc, &sub),
        };
        if (n as f64) * 100.0 < (len as f64) * percent_identity {
            continue;
        }
        t.num_ident = n;
        out.push(t);
    }
    out.sort_by(|a, b| crate::gapped::cmp_score(&a.coords(), &b.coords()));
    out
}

#[cfg(test)]
mod ungapped_reeval_tests {
    use super::reevaluate_ungapped;

    /// +1 match, -2 mismatch on ACGT; anything with N (14) -2
    fn matrix() -> [[i32; 16]; 16] {
        let mut m = [[-2i32; 16]; 16];
        for (i, row) in m.iter_mut().enumerate().take(4) {
            row[i] = 1;
        }
        m
    }

    fn run(q: &[u8], s: &[u8], cutoff: i32) -> Option<(i32, i32, i32, i32, i32)> {
        reevaluate_ungapped(&matrix(), &|k| q[k as usize], &|k| s[k as usize], 0, 0, q.len() as i32, cutoff)
    }

    #[test]
    fn keeps_a_front_piece_over_the_cutoff() {
        // 10 matches, 6 mismatches (sum < 0: restart), 3 matches
        let q: Vec<u8> = [0u8, 1, 2, 3].iter().cycle().take(19).copied().collect();
        let mut s = q.clone();
        for b in &mut s[10..16] {
            *b = (*b + 1) % 4;
        }
        assert_eq!(run(&q, &s, 5), Some((10, 0, 10, 0, 10)));
        // under a cutoff of 12 the front piece is dropped at the restart,
        // and the tail (3) is under it too: deleted
        assert_eq!(run(&q, &s, 12), None);
    }

    #[test]
    fn ambiguity_cuts_the_alignment() {
        // 4 matches, an N run, 8 matches: the N run restarts the sum and the
        // 4-base front (under cutoff 6) is dropped
        let q = [0u8, 1, 2, 3, 14, 14, 14, 0, 1, 2, 3, 0, 1, 2, 3];
        let s = [0u8, 1, 2, 3, 0, 1, 2, 0, 1, 2, 3, 0, 1, 2, 3];
        assert_eq!(run(&q, &s, 6), Some((8, 7, 15, 7, 15)));
    }

    #[test]
    fn all_mismatches_are_deleted() {
        assert_eq!(run(&[0, 0, 0, 0], &[1, 1, 1, 1], 1), None);
    }
}
