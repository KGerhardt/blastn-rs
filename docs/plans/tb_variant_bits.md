# Traceback variant: bitwise reads of the packed subject (exp/tb-bits, 2026-11-13)

Branch `exp/tb-bits` on `exp/inplace-traceback` (994ba93), commit 7641d14.
The question: can bit tricks make reading the 2-bit packed subject (plus
its sparse override runs) cheap enough inside traceback's DP loops that no
decoding is needed? Compared with b405fe9 (decoded bytes, `build/bench-base`),
994ba93 (in place, per-cell extraction and run lookup) and exp/tb-windows
(shared decoded windows, the best earlier variant).

## Short answer

Partly.

- **Lane engine:** yes. Its per-cell loop never sees subject codes (it reads
  score streams). The subject is read once per column in `fill`, and a
  shift register makes that read about as cheap as a byte load. On the
  RM-style gator call, `tb_avx2_16` is +1.4% over decoded bytes, against
  +14% for 994ba93.
- **Scalar `ALIGN_EX`:** no. Every cell reads the subject, because it is the
  inner dimension. The best bit trick costs about 3 instructions per cell
  (`mov`, `shr 62`, `shl 2`), where a decoded byte costs 2 (`movzx`, pointer
  increment). In this loop, which already spills registers, the measured
  cost is about +5 Ir per cell, so `align_ex_task` is +5.5% over bytes on
  16S. A decoded window is still cheaper for the scalar DP.
- **Prelim side effect:** fixed, though not by a bit trick. The lane engine
  is now generic over the column source, so the gapped stage compiles with
  bytes only, and `Lane` no longer carries a copy of its task. This puts
  `run_subjects_waves` below b405fe9: −0.17e9 on 16S and −0.13e9 on gator.
  The fix also applies to any other variant.

Totals:
- **16S:** within 0.1% of b405fe9.
- **gator, 1 thread:** 0.6% below b405fe9 and below tb-windows.
- **alu callmany wall time:** traceback is +10% over b405fe9 (1.91 s vs
  1.73 s; 994ba93 is 2.25 s). Units are equal to b405fe9.
- **alu callgrind:** traceback is +3.9% Ir, and +47% branch
  mispredictions, which come from segment ends. That is why wall time is
  worse than the instruction counts. See "Wall time".

## The candidates, per cell (reading the inner loops)

`align_ex` (src/traceback/align_ex.rs) reads `b(b_index)` once per cell to
index `row_m`. b405fe9 spends ~63 Ir per cell there (16S: `align_ex_task`
main self 2.134e9 over ~34M cells). The extra cost of each way of reading
the subject:

| reader | per-cell instructions for the code | notes |
|---|---|---|
| decoded byte (b405fe9, windows) | 2 (`movzx`, `add ptr,1`) | the floor |
| 994ba93 `QSrc::Packed` | ~9-10 (k = base + j·step, 2 bounds compares, `k>>2`, load, `6-2(k&3)`, `shr cl`, `and 3`) | measured +0.76e9 on 16S, ~+22 Ir/cell with spills |
| 994ba93 `QSrc::Seq` (runs nearby) | the above + hint check (3-6 compares) per cell | |
| (a) per-cell branchless override: `code = mask_bit ? ovr : 2bit` | 2-bit extraction + bit test + `cmov` ≈ 5-7 | needs a mask over the DP's reach (up to 90 kb + 2·3000) built per DP; worse than handling runs per segment |
| (b) SWAR shift register (prototyped) | 3 (`mov`, `shr 62`, `shl 2`) + per-segment setup ≈ 20-25 Ir per ≤32 cells | runs and sentinels become constant segments: no per-cell cost |
| (c) 256-entry table per packed byte → 4 scores | 1 load per cell + 1 byte load per 4 cells, *if* unrolled by 4 in phase with the bytes | ALIGN_EX's per-cell X-drop control flow (`first_b += 1`, MININT stores, best update) prevents a clean 4-cell unroll. Rows start at any phase, so prologue and epilogue cells pay full extraction. Even ideal, it is ≈ the byte load (saves ~1 Ir/cell at most). Not built |
| (d) pshufb expansion into SIMD lanes | n/a | the lane engine's hot loop reads score streams, not codes. Codes are used only in `fill` (once per column, scalar stores interleaved by lane), where (b) already makes extraction ~2 Ir per column |

Conclusion from the table: in the scalar DP, no bit trick goes below the
byte load, because a decoded byte is already one instruction plus a pointer
bump. The most a bit trick can do is tie with it. In the lane engine, the
subject read is O(columns), not O(cells), so (b) makes it nearly free.

## What was built

- **`seq::packed::SubjCols`** (`SubjSeq::cols(base, step, lo, hi)`): a
  `Copy` column source holding:
  - the packed pointer and its length;
  - base, step and the subject length;
  - the sub-slice of override runs that touch `[lo, hi]`;
  - a bytes mode for `-subject` sets.

  `for_each(from, to, f)` walks the range in segments:
  - **plain bases, forwards:** one 8-byte big-endian load at `k>>2`, shifted
    left by `2(k&3)`, gives 29-32 codes. Per code: `w >> 62`, then
    `w <<= 2`.
  - **plain bases, backwards:** a little-endian load of bytes `bi-7..=bi`,
    then two mask-and-shift swaps that reverse the 2-bit fields inside each
    byte. The next base is then in the top bits, so the same loop serves
    both directions.
  - **override runs, sentinels and the packed tail:** constant segments.
    The run cursor comes from one `partition_point` per call and then
    advances with the segments.

  `f` is called from exactly two places (register segment, constant
  segment), so it inlines into the DP. With per-direction loops it had
  8 call sites and LLVM out-lined the cell body: v1, 16S traceback
  5.12e9.
- **`Cols` trait** (src/extend/gapped/dp.rs):
  - **Implementations:**
    - `Bytes`: the gapped stage, and traceback's query rows;
    - `SubjCols`;
    - `FnCols` (a closure, which keeps the `gapped_alignment` API).
  - **`DpTask<Q = Bytes>`:**
    - `run_lanes` and `run_tb` are generic over `Q`;
    - `Cols::RANGED` lets the byte source keep b405fe9's per-element fill
      loop;
    - `QSrc` is removed.
- **`align_ex`** takes `b: &impl Cols` and runs each row as
  `b.each(first_b, b_size, cell)`. This works because `b_size` is fixed
  while a row runs.
  - `align_scalar` (via `gapped_alignment_cols`) and `align_ex_task` (the
    lane fallback) both read `SubjCols`.
  - `record` (identities) reads `SubjCols::get`.
- **`Lane`** stores the task index only (`tasks[l.task]` instead of a copied
  `DpTask`). This removed the remaining prelim codegen difference (see
  Numbers).

## Identity

- **Lib tests:** 68/68 pass, including:
  - `lane_traceback_matches_align_ex`: every backend against the literal
    `ALIGN_EX` on packed subjects with runs;
  - the extended `paint_and_at_match_a_painted_buffer`: 300 random subjects
    × 40 random `cols()` reads with random base, step ±1, range, lo/hi
    slack, and override runs. `for_each` and `get` are checked against
    `SubjSeq::at`, and the bytes mode against the decoded buffer.
- **Integration tests:** `cargo test --release --features devtools` all pass
  (api, gapped_random, libraries, xdrop_simd_random).
- **`~/rmfast-work/tbbits/cmp.sh`:** b405fe9 vs this branch, the branch
  under `BLAST_RS_WINDOW_CHECK=1`, stdout, stderr and rc compared with
  `cmp`. **17/17 identical:**
  - ambq vs `amb`, and vs `amb_dust -db_hard_mask 11`, for blastn,
    megablast and dc-megablast, each ± `-ungapped`;
  - 16S_2 vs db16S for blastn, megablast and dc-megablast;
  - zf g3k at T = 1 and T = 4;
  - all with `-outfmt "6 std nident positive qseq sseq btop"`.
- **`callmany alu_chr21_1M -threads 1`** with `BLAST_RS_WINDOW_CHECK=1`: md5
  a877b8cf…, the same as b405fe9, rc 0.
- **gator call, `-num_threads 1`:** output identical to b405fe9's.
- **Not run:** e2e.py (by directive). check_cli on other runs, SSE4.1,
  AVX-512, NEON and i32 lanes (only AVX2-16 ran here), and greedy
  traceback (its window is still built with `at()`).

## Numbers (callgrind Ir; nice 10, one process at a time)

Builds:
- **base:** b405fe9 (`build/bench-base`);
- **inplace:** 994ba93;
- **windows:** exp/tb-windows;
- **bits:** this branch (binary `~/rmfast-work/tbbits/v7`, the same code as
  7641d14 minus dead-code removal).

The base, inplace and windows profiles are the tb-windows agent's
(`~/rmfast-work/tbwin/cg*`). They are the same binaries and the same
commands.

### 16S (`-task blastn`, 16S_2 vs db16S)

| | base | inplace | windows | bits |
|---|---:|---:|---:|---:|
| PROGRAM TOTALS | 27.333e9 | 30.648e9 | **27.310e9** | 27.364e9 |
| run_subjects_waves incl | 16.803e9 | 19.130e9 | 16.804e9 | **16.629e9** |
| traceback_batch incl | 4.206e9 | 5.198e9 | **4.187e9** | 4.415e9 |
| tb_avx2_16 incl (lanes.rs) | 4.160e9 | 5.137e9 | 4.160e9 | 4.347e9 |
| align_ex_task incl | 3.204e9 | 4.071e9 | 3.204e9 | 3.381e9 |
| align_ex_task self, main file | 2.134e9 | 2.895e9 | 2.134e9 | 1.965e9 (+0.361e9 in inlined packed.rs lines) |

On 16S the scalar fallback carries most of the traceback cost: wide bands
are evicted to it. `align_ex_task` is +0.177e9 (+5.5%) over bytes. The
per-line profile shows the register loop's own lines (`w <<= 2`: 33.8M,
the cell count; `while j < e`: 74.8M; `j += 1`: 64M; the extraction:
99.5M) plus spills. The DP keeps `row_m`, the row vector and the counters
on the stack once `w` and the segment end take registers. The lanes part
(`tb_avx2_16` minus `align_ex_task`) is +0.01e9 over base.

### gator heavy call 1790303248847426255-881844-3359, `-num_threads 1`

| | base | inplace | windows | bits |
|---|---:|---:|---:|---:|
| PROGRAM TOTALS | 25.202e9 | 26.742e9 | 25.158e9 | **25.045e9** |
| run_subjects_waves incl | 9.742e9 | 11.074e9 | 9.742e9 | **9.608e9** |
| traceback_batch incl | 1.926e9 | 2.136e9 | **1.883e9** | 1.904e9 |
| tb_avx2_16 incl (lanes.rs) | 1.385e9 | 1.579e9 | 1.385e9 | 1.405e9 |
| align_scalar incl | – | 0.479e9 | – | 0.414e9 |
| align_ex_task incl | 0.109e9 | 0.132e9 | 0.109e9 | 0.115e9 |

With `--branch-sim=yes`, traceback_batch has 2.52M conditional
mispredictions on base and 3.09M on bits (+23%). They come from segment
ends and run cursors (gator's library has a run every ~92 bases).

### Intermediate steps (16S, Ir)

These show where the gains came from.

| step | run_subjects_waves | traceback_batch | change |
|---|---:|---:|---|
| v1 | 17.157e9 | 5.123e9 | Cols generic, per-direction loops: the cell closure was out-lined (2.46e9 self in `align_ex::{{closure}}`) |
| v2 | 17.157e9 | 4.423e9 | segment form, 2 call sites, closure `#[inline(always)]` |
| v4/v5 | 17.030e9 | 4.476e9 | byte fill loop kept per element (`RANGED`), placeholder lanes: prelim still +0.23e9 over base |
| v6 | 16.631e9 | 4.461e9 | `Lane` without its task copy: prelim −0.17e9 *below* base; tb fill closure got out-lined (gator +0.07e9) |
| v7 | 16.629e9 | 4.415e9 | `fill` as a local macro (inlined at both uses) |

The prelim side effect turned out to be a codegen effect of `run_lanes`'s
state, not of the column reads. Generics alone left +0.23e9. Dropping the
copied `DpTask` from `Lane` removed it, and gave back more than b405fe9
had. That change is independent of how the subject is read.

## Wall time (callmany alu_chr21_1M, -threads 1, BLAST_RS_TIMING=1)

Load ~1. Rounds were interleaved. Each cell gives traceback / units /
total in seconds.

| | base | windows | inplace | bits |
|---|---|---|---|---|
| rounds 1-3 | 1.744 / 7.258 / 9.645, 1.758 / 7.234 / 9.636, 1.734 / 7.206 / 9.579 | 1.719 / 7.166 / 9.524, 1.713 / 7.116 / 9.470, 1.720 / 7.198 / 9.562 | – | 1.908 / 7.207 / 9.751, 1.902 / 7.241 / 9.781, 1.901 / 7.256 / 9.795 |
| rounds 4-5 | 1.730 / 7.180 / 9.550, 1.723 / 7.183 / 9.542 | – | 2.253 / 7.434 / 10.328, 2.244 / 7.416 / 10.301 | 1.907 / 7.218 / 9.765, 1.906 / 7.237 / 9.784 |
| median traceback | 1.734 | 1.719 | 2.249 | 1.906 |

- **Units (prelim):** bits equals base. 994ba93 is +0.23 s.
- **Traceback:** bits recovers 66% of 994ba93's wall regression, but is
  still +0.17 s (+10%) over base. The alu workload has the densest runs of
  the three. Each segment boundary is a data-dependent branch, and the
  scalar cell loop is longer.

### callgrind with `--branch-sim=yes` on the same alu callmany

Columns: Ir and conditional mispredictions (Bcm). "scalar small rounds" is
`gapped_alignment` on base and `align_scalar` on bits.

| | base Ir | bits Ir | base Bcm | bits Bcm |
|---|---:|---:|---:|---:|
| PROGRAM TOTALS | 148.88e9 | 149.88e9 (+0.7%) | 366.8M | 386.3M |
| run_subjects_waves | 42.35e9 | **41.91e9** (−1.0%) | 106.1M | 105.4M |
| traceback_batch | 36.02e9 | 37.41e9 (+3.9%) | 42.2M | **62.3M (+47%)** |
| tb_avx2_16 incl | 19.18e9 | 20.17e9 | 22.7M | 32.2M |
| align_ex_task (lane fallback) | 12.51e9 | 13.34e9 (+6.6%) | 12.6M | 19.7M |
| scalar small rounds | 15.87e9 | 15.70e9 (−1.1%) | 10.0M | 19.0M |

On RM-style calls the scalar `ALIGN_EX` carries most of the traceback cost:
~28e9 of the 36e9 is `align_ex_task` plus the small rounds. Its per-cell
penalty is therefore what counts.

The Ir difference (+1.4e9) is small next to the mispredictions: +20M, which
at ~15 cycles each is ≈0.1 s of the 0.17 s wall difference. Every segment
ends in a data-dependent loop exit:
- after at most 32 cells;
- at every override run, which in RM libraries comes about every 92 bases.

A decoded row has one exit per row. A wider register (u128, 64 codes)
would halve the plain-segment exits but not the run exits. A per-cell
"refill when the count hits 0" branch only moves the misprediction.

## Verdict and what to do with it

1. **Take the prelim fix, whatever the traceback reader.** It has two parts:
   - make `run_lanes` generic over the column source, so the gapped stage
     never compiles traceback's reader;
   - drop the copied task from `Lane`.

   It is worth −0.13…−0.17e9 Ir in the gapped stage on both test cases. It
   would also apply to b405fe9 and tb-windows (not measured there).
2. **For the lanes' `fill`, the shift register is enough.** In-place reads
   cost ~1-2% of `tb_avx2_16`, with no decoded copy.
3. **For the scalar `ALIGN_EX`, decode.** A bit trick cannot go below one
   byte load per cell, and in this register-starved loop it costs about
   +5 Ir per cell. On wall time, alu traceback is +10%. Combining in-place
   lanes with a decoded window for the scalar DPs only (tb-windows' arena,
   or tb-rolling's per-DP buffer, now cheaper to fill with the shift
   register) should reach windows' numbers. It would still decode only
   for the scalar fallback and `align_scalar`. Not built.
4. **Independent of all variants:** `align_ex`'s `put` resizes the row `Vec`
   per cell (`vec/mod.rs` + `raw_vec` ≈ 0.4e9 on 16S). The index is always
   `row.len()` in the main loop, so a `push` would do. This would also
   relieve the register pressure that makes the bit read cost more than it
   should. Not changed here: it would change the baselines.

## Not verified

- Backends other than AVX2-16; aarch64 (`u64::from_be` and `from_le` are
  portable, but nothing ran there).
- Greedy traceback: `align_scalar`'s greedy window still comes from
  `SubjSeq::at` per base, unchanged from 994ba93.
- Multi-thread wall time and memory. This variant allocates nothing per DP
  and keeps no arena, so it should match 994ba93's memory: the same data
  structures plus one run sub-slice per task.
- The prelim fix on its own on b405fe9 or windows (expected: the same
  ~−0.15e9).
