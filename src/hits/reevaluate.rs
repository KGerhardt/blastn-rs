//! Ungapped re-evaluation with ambiguities (blastn `-ungapped`:
//! `Blast_HSPListReevaluateUngapped`).

#![allow(unused_imports)]
use crate::traceback::*;
use crate::query::Query;
use crate::extend::gapped::Hsp;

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
/// `sb` is the blastna subject (sentinels at each end), windowed.
pub fn reevaluate_ungapped_list(m: &[[i32; 16]; 16], cutoff: &[i32], percent_identity: f64, q: &Query,
                                nomask: Option<&[u8]>, sb: crate::seq::packed::Subj, list: &[Hsp]) -> Vec<TbHsp> {
    let mut out: Vec<TbHsp> = Vec::with_capacity(list.len());
    for h in list {
        // every read of h lies in its extent, inside one window
        let v = sb.view(h.s_off + 1);
        let sub = |k: i32| v.sb(k + 1);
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
    out.sort_by(|a, b| crate::extend::gapped::cmp_score(&a.coords(), &b.coords()));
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
