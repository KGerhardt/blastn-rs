//! `ALIGN_EX` (the gapped DP with traceback), `BLAST_GappedAlignmentWithTraceback`,
//! the start-point search and the subject trimming, and the DPs as lane tasks.

#![allow(unused_imports)]
use super::*;

pub(crate) const MININT: i32 = i32::MIN / 2;

#[derive(Clone, Copy)]
pub(crate) struct Cell {
    best: i32,
    best_gap: i32,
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
pub(crate) fn align_ex(m: &[[i32; 16]; 16], m_len: i32, n_len: i32, a: impl Fn(i32) -> u8, b: impl Fn(i32) -> u8,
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
        // cells come in order, so a write is almost always the next slot
        let put = |row: &mut Vec<u8>, bi: i32, v: u8| {
            let k = (bi - orig_first) as usize;
            if row.len() == k {
                row.push(v);
            } else {
                if row.len() < k {
                    row.resize(k, 0);
                    row.push(v);
                    return;
                }
                row[k] = v;
            }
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
    let left = DpTask { n: s_start + 1, m: q_start + 1, x: x_dropoff, q: QSrc { p: at(s_start), step: -1 },
                        s: qsrc(q, (base + q_start + 1) as usize, -1) };
    // right: a(i) = q(q_start + i), b(j) = s(s_start + j + 1)
    let right = (q_start < q_len && s_start < s_len).then(|| DpTask {
        n: s_len - s_start - 1, m: q_len - q_start - 1, x: x_dropoff, q: QSrc { p: at(s_start + 1), step: 1 },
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
pub(crate) fn join(left: (i32, i32, i32), rev: Prelim, right: Option<((i32, i32, i32), Prelim)>, q_start: i32, s_start: i32,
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
pub(crate) const HSP_MAX_WINDOW: i32 = 11;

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

pub(crate) const MAX_SUBJECT_OFFSET: i32 = 90000;
pub(crate) const MAX_TOTAL_GAPS: i32 = 3000;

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
        use crate::extend::gapped::lanes as gapped_simd;
        let mut rng = Rng(0x51ed_270b_1d3c_7a95);
        let mut eng = Engine::default();
        let (mut total, mut evicted, mut walked) = (0usize, 0usize, 0usize);
        for round in 0..200 {
            let mut m = [[0i32; 16]; 16];
            for (i, row) in m.iter_mut().enumerate() {
                for (j, v) in row.iter_mut().enumerate() {
                    *v = if i == 15 || j == 15 {
                        crate::scoring::matrix::SENTINEL_SCORE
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
                               eff_searchsp: vec![0; 2], round_down: false , greedy: None, percent_identity: 0.0,
                               tries: true, per_query: false };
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
        let Ok(m) = crate::scoring::matrix::NuclMatrix::read(path) else {
            eprintln!("{path} not found; skipping");
            return;
        };
        let l = super::complexity_lambda(&m.m, &m.freqs);
        assert_eq!(l.to_bits(), 0.13335418701171875f64.to_bits(), "{l}");
    }
}

