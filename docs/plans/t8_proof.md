# T8: skipping tracebacks that can't reach the output (rejected)

Kernel agenda item T8, 2026-11-19. **Verdict: rejected.** No exact skip rule
exists that is cheaper than the traceback itself.

## Motivation

On h399 (HiFi megablast, gator, `-max_target_seqs 5 -max_hsps 5`), 11.05 M
HSPs were traced for 9,916 output lines, and traceback was 67% of thread time.

The plan was two passes:
1. **Pass 1.** A score-only greedy on every HSP, to replay the traceback loop.
2. **Pass 2.** A full traceback only for HSPs whose raw score plus a proven
   re-evaluation bound can reach the list's m-th best final score.

Measured ceiling: the score-only greedy costs 72% of a traceback on the same
starts, so the gain was bounded at roughly 15–20% of h399 thread time.

## Scope

Even if proven, T8 applies only when all of these hold:
- greedy traceback (megablast);
- no RMBlast complexity adjustment (its `kept` test reads the edit script);
- `-max_hsps` set (otherwise every HSP can be output);
- no culling or best-hit pipe (they read whole lists before the trim);
- no digests.

The list-level `-max_target_seqs` cut would need the same bounds across
lists.

## What holds

**A. Score-only equals the traceback in score and box.**
- `greedy_traceback` and a score-only run differ only in the row store: the
  arena against two reused rows. Both run `greedy_rows` on the same `Side`
  (uncompressed), the same tier and the same `max_dist` doubling
  (`side_retry`).
- Under the `RowStore` contract (rows read only over the band, `INVALID`
  where unwritten, the sentinels written before the cells), every value the
  loop computes is the same.
- `reduce_gaps` changes only the edit script; the box `q0..qf`, `s0..sf` is
  passed through unchanged.
- Supporting evidence, not proof: the kstats probe found zero differences on
  11.05 M HSPs.

**B. The in-loop replay needs only the score and box.**
- For greedy without complexity, `TbReplay::record` keeps every traced HSP.
- `record` adds the box (plus the window shift) to the containment tree, and
  `next` skips by that tree.
- So pass 1 replays the loop exactly, and the same HSPs reach `finish` with
  the same pre-re-evaluation score and box.

**C. An HSP sharing no endpoint, and provably below the cut, changes nothing.**
- In `finish`, both `purge_endpoints` passes compare only HSPs that share a
  start or an end. The keeper is the higher score.
- The final containment prune removes only HSPs contained in a better one.
- The `-max_hsps` trim keeps the first m by score and the first m by e-value.
- So an HSP that shares no start or end (checkable from the score-only
  boxes), and whose final score is strictly below the list's m-th best, can
  be dropped without changing the kept set or its order. Stable sorts keep
  the others' relative order.

**D (partial). Re-evaluation's possible increase over the raw greedy score.**
1. *Ambiguity rescoring.* Greedy scores an ambiguous column as a mismatch;
   re-evaluation uses the matrix. The increase is at most
   (aligned ambiguous columns) × (best ambiguity score − mismatch penalty).
   The column count can be bounded from the sequences. Ambiguity scores can
   be positive (`RpMatrix`: e.g. reward 2, penalty −1, degeneracy 2 gives +1).
2. *Segment restart.* Re-evaluation keeps the best-scoring segment, which can
   beat the whole alignment. A greedy side's path prefix scores stay between
   −X and the side's final score (kept cells pass the X-drop test against a
   running best of at least 0; the best is the maximum over distances). So
   the maximum segment exceeds the raw score by at most
   max(0, X − L) + max(0, X − R) ≤ 2X, where L and R are the side scores.

## What fails: the end extension

After choosing its best segment, re-evaluation extends it over exact A/C/G/T
matches along the diagonal, backward from its start and forward from its end.

- **Greedy endpoints.** Each greedy run is maximal, so the next pair is a
  mismatch. The extension is zero unless the side ended at the subject
  window's edge (`adjust_subject_range`) or the context's edge. That case is
  checkable from the box.
- **After a restart at a mismatch.** The previous pair on the diagonal is that
  mismatch, so the extension is zero.
- **After a restart that follows a gap.** The segment starts at a point P
  reached by a gap from a neighbouring diagonal. The greedy explored P's own
  diagonal only up to its furthest point at the previous distance, or never
  (pruned or out of band). The letters before P on that diagonal are
  unconstrained, so the backward extension adds `reward × r` for an exact
  run r of letters the greedy never compared.

Bounding r needs P, which needs the path: the traceback. The only bound
available without it is reward × the query span, and that never falls below
a HiFi list's 5th-best final score.

So no HSP can be proven unable to reach the output without tracing it. The
exact two-pass scheme degenerates to score-only plus a full traceback of
everything, which costs more than today.

## Recorded

- Probe numbers: kernel agenda, "Counter results", T8 cost probe.
- Branches: `perf/stage-diag` c7350bf (probe); `perf/t8-proof` (no code).
