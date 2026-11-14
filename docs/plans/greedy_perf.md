# Greedy gapped extension: performance notes (branch perf/greedy, 2026-11-14)

Megablast's greedy extension (prelim score-only and traceback), `src/extend/gapped/greedy.rs`,
plus the prelim decode rule in `src/extend/gapped/prelim.rs` (`run_subject_s`).
Output is byte-identical (assess_agent PASS at every commit; 16S-mb and te-mb-zf subset
cmp-identical to stock 2.17).

## Structure now

- One distance loop, `greedy_rows<S, C: Cells, R: RowStore>`, for the prelim and the traceback.
  - `RowStore`: `TwoRows` (prelim; two flat rows in a per-thread scratch, the band a call can
    have written reset to `INVALID` after it, so every call sees fresh rows) or `Arena`
    (traceback; every row in one reused per-thread arena, diagonal-indexed raw pointers, a
    leading pad keeps each row's base inside the allocation). `traceback_walk` reads the arena
    with range checks (once per distance).
  - `Cells`: `Scalar` (BLAST's loop, one cell at a time) or `Avx2<UNC>` (8 diagonals per
    vector; `UNC` = the traceback's uncompressed sequences add the query-ambiguity test).
- The AVX2 cells: predecessors' max and X-drop test for all lanes; masked gathers of the first
  four bases of each passing lane's run, compared at once (prefix-AND byte count); a scalar
  run only for lanes whose four bases all match (3% of passing lanes); bounds, seed and
  furthest point from lane masks with BLAST's tie rule (first diagonal). A vector with a
  passing lane within four bases of a sequence end, or whose run reaches one, runs the scalar
  cells for its lanes. Differences in cells written (proved unread): a failing low-edge cell
  and lanes past the row get `INVALID` (BLAST leaves the former stale / never writes the
  latter). BLAST's four sentinel writes into the previous row are applied in registers and
  stored at the row's end (a vector load overlapping a scalar store in flight waits for it).
- Dispatch: AVX2 when the subject is bytes and the CPU has it (`is_x86_feature_detected!`),
  else scalar (packed genome chunks, non-x86). Unit test `prelim_kernel_matches_generic`:
  20k random pairs, the literal generic loop (kept, test-only) vs scalar vs AVX2, prelim and
  traceback (edit scripts), query and subject ambiguity codes, non-convergence.
- Decode rule (prelim): decode a packed chunk before an extension once
  8 x (cells already spent on it + mean cells per extension measured in this run) >= its
  bases. A packed 8-base word read costs the two table lookups that decode 8 bases, so this
  is ski rental with the next extension's cost predicted. 16S subjects decode before their
  first extension; genome chunks stay packed (zfsub unchanged). Buffer reused (Workspace).

## Measurements (paired interleaved medians; host shared, i7-12700H)

q4 = diag_16s_mb/q4.fa (4 queries), q16s = part/q16s.fa (32 queries), megablast vs 16S db.

| step | q4 | note |
|---|---|---|
| base 8ff8fa7 | 2.71 | |
| flat two-row kernel | 2.29 | |
| + per-thread scratch | 2.11 | |
| + unchecked SWAR loads | 2.00 (vs 2.00) | no effect alone (subjects mostly packed then) |
| + decode rule | 1.90 | |
| + AVX2 cells | 1.48 (vs 2.10 same batch) | -30% |
| + traceback on arena + AVX2 | 1.25 (vs 1.33) | traceback phase 0.184 -> 0.091 s |
| + deferred sentinels | 1.22 (vs 1.31) | |

Stock vs base vs branch (q4, 5 reps): 3.08 / 2.52 / 1.28 (2.4x stock).
q16s full (5 reps, before the sentinel step): stock 21.73, base 18.11 (1.20x), branch 9.61 (2.26x).

Final (84f0dbb), 5 reps each, paired interleaved:
- 16S-mb (q16s): stock 21.88, base 18.07, final 9.16 s -> 2.39x stock, 1.97x base.
- te-mb-zf subset (zfsub): stock 7.27, base 7.10, final 7.13 s (greedy <1%; unchanged).
- 16S-bn: base 35.97, final 36.78 s; te-bn-edta: base 9.60, final 9.69 s (no greedy in
  blastn; differences within this shared host's noise).

## Tried and dropped (measured, no gain or worse)

- Integer division skip when the divisor is 1 (x-drop bound): no change.
- Cheaper run count (`(x & -x) - 1` + maddubs/madd instead of prefix AND): no change.
- Per-lane running max of the furthest point across a row (one reduction per row instead of
  per vector): +8% (register pressure: 16 ymm live).
- Branchless (select) update of the furthest point: no gain.
- Fixed-grid vectors (row stores and next-row loads coincide; neighbours by lane shifts):
  +19% (more vectors per row, ~11 cells per row on 16S).

## Profile after (q4 callgrind): 14.7 G instr; prelim greedy 9.1 G (20.8 M rows, 229 M cells,
37 M vectors, 81% of cells pass the X-drop test); seeding+ungapped ~5.8 G; traceback 0.95 G.
~11 cells per row, ~1.8 vectors per row: the per-row serial chain (load previous row, gather,
store) and per-row branches now dominate, not arithmetic.

## Left

- Inter-task lanes (several extensions' wavefronts per vector) to break the per-row latency
  chain; or keeping narrow rows in registers. Not built.
- Gather cost on AMD Zen 2 (Anvil) is higher than on this Intel host; check 16S-mb there.
- Packed (genome) subjects stay on the scalar cells; greedy is <1% of te-mb-zf.
