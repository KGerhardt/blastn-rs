# Traceback variant: rolling per-DP subject code buffer

Branch `exp/tb-rolling`, on `exp/inplace-traceback` (994ba93). Experiment,
not for develop as is.

## Problem

994ba93 reads subjects in place (`SubjSeq`: packed 2-bit bases plus sparse
override runs). `ALIGN_EX` has the subject on the inner DP dimension (B, the
columns), so every cell paid a 2-bit extraction and a run check where
b405fe9 loaded a byte from a decoded window. Traceback got ~25-30% more
instructions. The DP orientation stays as it is: X-drop pruning and
tie-breaking depend on it.

## Design

Scalar `ALIGN_EX` (`src/traceback/align_ex.rs`):

- `align_ex` takes its B columns as `impl Cols` (`fill(from, to, out)`),
  not as a per-cell closure. Three readers: `FnCols` (a closure, which keeps
  the public `gapped_alignment` API), `SubjCols` (`SubjSeq::each` from base
  ±j: `align_scalar`), and `SrcCols` (`QSrc::each`: `align_ex_task`, the
  lane engine's fallback).
- `Rolling`: the DP's columns `base..hi`, with `buf[j - base]` holding
  `b(j)`. Before each row, `ensure(first_b, b_size)` decodes up to
  `b_size + 64` (capped at `n_len + 1`). Within a DP, `first_b` never
  decreases. When the buffer is full, the live part `[first_b, hi)` is
  moved to the front, and the buffer grows only when the band itself is
  wider than the buffer. The buffer holds roughly the band plus 64 columns,
  never the whole subject.
- The buffer belongs to the worker: a `thread_local` `Cell<Vec<u8>>` is
  taken for the DP and put back after it, so a DP does not allocate it.
- The row loop runs as `for (b_index, &bcode) in (first_b..b_size).zip(cols)`
  over the row's slice of the buffer. This form has no per-cell bounds
  check. An earlier version indexed `buf[b_index - base]` and ran ~0.35e9
  Ir slower on 16S. No new `unsafe`: `SrcCols::new` is `unsafe` and carries
  the existing `DpTask` source contract.
- `align_scalar` calls `gapped_alignment_cols` with two `SubjCols`. This
  replaces 994ba93's two readers (plain-packed, or `at()` with the run hint).
- Unit test `rolling_buffer_holds_the_band`: random forward-moving bands,
  narrow or much wider than the starting size, shrinking and growing, with
  the buffer reused across DPs. The buffer always equals `b(first..size)`.

Lane engine (`src/extend/gapped/lanes.rs`): **not changed**. Measured and
rejected:

- `fill` already writes each column into the score stream once. The only
  repeat reads are refills after a lane is re-centred: 24% of the columns
  filled on 16S (0.43M of 1.76M), 44% on the gator call (1.28M of 2.90M).
  Counted with a temporary counter.
- A per-lane ring of decoded codes (1024 per lane, decoded 64 at a time,
  `fill_tb`) took `tb_avx2_16` self back to b405fe9's level. But the
  out-of-line fill closure cost as much again: tb_avx2_16 inclusive went
  from 4.364 to 4.382e9 on 16S and from 1.560 to 1.572e9 on gator t1. It
  also changed how the prelim engine's `run_avx2_16` is compiled (+0.04e9).
  In the lanes the per-column cost is extraction work that a ring does not
  remove, so a ring only adds a copy. The rejected diff is not committed.

## Numbers (callgrind Ir, valgrind 3.x at ~/rmfast-work/tools/prof)

16S: `blastn -task blastn -query 16S_2.fa -db db16S/16S_ribosomal_RNA`
(16S_2.fa = the first 2 records of 16S_q.fa).

"main" = the function's own-file entry in callgrind_annotate.
"incl" = inclusive.

| 16S                            | b405fe9 | 994ba93 | rolling |
|--------------------------------|--------:|--------:|--------:|
| PROGRAM TOTALS                 | 27.333e9 | 30.648e9 | 29.879e9 |
| traceback_batch incl           | 4.206e9 | 5.198e9 | 4.430e9 |
| tb_avx2_16 incl                | 4.160e9 | 5.137e9 | 4.364e9 |
| tb_avx2_16 self (summed)       | 0.923e9 | 1.014e9 | 1.014e9 |
| align_ex_task incl             | 3.204e9 | 4.071e9 | 3.297e9 |
| align_ex_task self (main)      | 2.134e9 | 2.895e9 | 2.070e9 |
| align_ex_task self (summed)    | 3.015e9 | 3.708e9 | 3.090e9 |

On 16S the rolling buffer recovers 78% of 994ba93's traceback regression
(+0.99e9 → +0.22e9 over b405fe9). Per cell, the scalar DP now costs about
the same as in b405fe9 (main self is below it). What remains: the fill work
(O(columns)), ~0.1e9 of zip and range overhead, and the lane engine's
per-column extraction (+0.09e9, unchanged from 994ba93). The rise in
PROGRAM TOTALS over b405fe9 is mostly outside traceback: the prelim
`run_avx2_16` is +1.2e9 in both 994ba93 and this branch.

Gator heavy call 1790303248847426255-881844-3359 (rmblastn, args from the
.meta as check_cli.sh builds them, BLASTMAT from the meta, run from
oracle/blastprof). Output was identical for every binary. With the
recorded `-num_threads 4`, the amount of speculative traceback work
depends on scheduling under valgrind: b405fe9 ran `gapped_alignment` 886
times and this branch 1527 times. So the deterministic comparison uses
`-num_threads 1`.

| gator, -num_threads 1          | b405fe9 | 994ba93 | rolling |
|--------------------------------|--------:|--------:|--------:|
| PROGRAM TOTALS                 | 25.202e9 | 26.742e9 | 26.661e9 |
| traceback_batch incl           | 1.926e9 | 2.136e9 | 2.056e9 |
| tb_avx2_16 incl                | 1.385e9 | 1.579e9 | 1.560e9 |
| tb_avx2_16 self (summed)       | 1.189e9 | 1.361e9 | 1.361e9 |
| align_ex_task incl             | 0.109e9 | 0.132e9 | 0.113e9 |
| align_scalar incl              |    —    | 0.479e9 | 0.416e9 |

| gator, -num_threads 4 (noisy work) | b405fe9 | 994ba93 | rolling |
|--------------------------------|--------:|--------:|--------:|
| PROGRAM TOTALS                 | 27.305e9 | 30.634e9 | 30.063e9 |
| traceback_waves incl           | 3.971e9 | 6.021e9 | 5.451e9 |

On gator t1 the rolling buffer recovers 38% of the traceback regression
(+0.21e9 → +0.13e9). Here the remainder sits in the lane engine
(`tb_avx2_16` self +0.17e9): per-column extraction through
`QSrc::each`/`SubjSeq::each` in `fill`. A rolling buffer does not address
that; see "Lane engine" above.

Wall time: `callmany alu_chr21_1M -threads 1` (devtools), `BLAST_RS_TIMING=1`,
3 interleaved rounds, nice 10. Other agents were running at the same
time, so these numbers are noisy.

| alu, 1 thread (s)   | b405fe9 | 994ba93 | rolling |
|---------------------|--------:|--------:|--------:|
| traceback, round 1  | 1.966 | 2.512 | 2.061 |
| traceback, round 2  | 2.132 | 2.408 | 2.028 |
| traceback, round 3  | 1.822 | 2.317 | 1.910 |
| traceback, mean     | 1.973 | 2.412 | 2.000 |
| total, mean         | 10.67 | 11.08 | 10.63 |

The alu traceback phase is back within noise of b405fe9 (+1%).

## Identity

- `cargo test --release --features devtools`: lib 69/69, including the new
  `rolling_buffer_holds_the_band` test and the existing
  `lane_traceback_matches_align_ex` test (lanes vs. scalar `ALIGN_EX`
  on packed+runs subjects). Integration tests pass.
- e2e `^(amb/|dbm/|ug/)` with `BLAST_RS_WINDOW_CHECK=1`, final binary:
  624/624 identical. The full e2e run was started and then stopped on the
  coordinator's directive (no e2e runs). An earlier full run that reached
  1950/1950 identical used a mix of this branch's binaries: the binary
  was rebuilt while it ran. It is not a valid gate.
- check_cli alu_chr21_1M was not run; it was stopped together with the
  e2e chain. Instead, localized before/after comparisons against 994ba93,
  which itself matches stock BLAST. Each pair was compared with cmp on
  stdout, stderr and exit code, with `BLAST_RS_WINDOW_CHECK=1`. All are
  identical:
  - 16S_2 vs db16S, outfmt `6 std nident positive qseq sseq btop` (1015 rows)
  - ambq vs amb, and vs amb_dust with `-db_hard_mask 11`, for tasks
    blastn, megablast and dc-megablast (4870/4785, 53/73, 205/203 rows)
  - `callmany alu_chr21_1M -threads 1` (87272 rows)
- The gator heavy call's output was identical to the captured rmblastn
  output for all three binaries, with both 1 and 4 threads (the callgrind
  runs).

## Not verified

- Other CPUs and backends: SSE4.1, NEON, i32 lanes. Only AVX2-16 ran
  here. The lane engine is unchanged; the scalar path is shared.
- Greedy traceback (`align_scalar`'s greedy branch) is unchanged and was
  not measured.
- Multi-thread wall time and thread efficiency.
- Memory: buffer size per worker. It is bounded by the widest band plus
  64 bytes, with growth to twice the width needed, but its peak was not
  measured.
- Whether a faster block decode in `SubjSeq::each`/`QSrc::each` (4 bases
  per packed byte) would close the remaining lane-engine gap. That is a
  separate idea, not tried here.
