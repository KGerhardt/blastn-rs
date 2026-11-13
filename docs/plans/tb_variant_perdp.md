# Traceback variant: per-DP decoded subject copy (exp/tb-perdp)

Branch `exp/tb-perdp` on top of `exp/inplace-traceback` (994ba93):
d000ee6 (per-alignment decode) and ddc4ba6 (QSrc back to plain bytes).

## Design

* `SubjSeq::decode_into(lo, hi, out)` (src/seq/packed.rs) appends positions
  `lo..hi` as `SubjSeq::at` gives them, with 15 outside the subject. It
  unpacks whole packed bytes through a 256-entry table, then paints the
  override runs (ambiguities, hard masks) that meet the range. Randomised
  test against `at()` in `paint_and_at_match_a_painted_buffer`.
* `traceback::reach(shift, s_len)` = `[shift-1, shift+s_len+1)`. That is the
  adjusted subject range (`adjust_subject_range`) plus the column past
  each end, which is the union of the left DP's columns `j = 0..=s_start+1`
  and the right DP's columns `j = 0..=n`. `tb_tasks` asserts that its window
  covers the reach.
* `traceback_waves`: in each round, the reach of every pending alignment is
  decoded into one arena `Vec<u8>`, which is reused across rounds and holds
  one buffer per alignment. The left and right DP of an alignment share that
  buffer. Tasks point into the arena as `QSrc::Bytes`. `align_scalar`
  (ALIGN_EX and greedy) and the identity count in `TbReplay::record` read
  the same buffer through `Win { b, lo }`.
* `traceback_list` (the scalar reference) decodes per alignment into a
  local buffer.
* `plan` and `finish` still read through `SubjSeq::at`: the start search,
  re-evaluation with ambiguities and identities. They run once per HSP and
  are not per cell.
* ddc4ba6: no task now uses `QSrc::Seq`/`QSrc::Packed`, so these variants and
  `QSrc::each` are removed. `dp.rs` and `lanes.rs` are restored to b405fe9
  and `align_ex_task` returns to its single generic form. 994ba93's
  `each()`-based lane fill loops had also slowed the **preliminary** gapped
  stage: on 16S, `run_subjects_waves` was 16.80e9 Ir at b405fe9, 19.13e9 at
  994ba93 and 16.80e9 again here.
* `BLAST_RS_COUNTS=1` adds `traceback decode: <sum over alignments of reach>
  bytes per alignment, <union of reaches per subject> union per subject,
  <subject lengths> whole subjects`. These are counted per traceback_waves
  call, keyed by subject storage.

## Numbers

Callgrind Ir (valgrind 3.x at ~/rmfast-work/tools/prof). base = b405fe9
(bench-base), inplace = 994ba93, perdp = this branch (ddc4ba6; d000ee6 where
noted).

16S: `blastn -task blastn -query 16S_2.fa -db db16S`. Output md5 is equal for
all builds.

| Ir | base | inplace | perdp d000ee6 | perdp ddc4ba6 |
|---|---|---|---|---|
| PROGRAM TOTALS | 27.33e9 | 30.65e9 | 29.80e9 | **27.31e9** |
| traceback_batch (incl) | 4.21e9 | 5.20e9 | 4.30e9 | **4.19e9** |
| tb_avx2_16 (incl, lanes.rs) | 4.16e9 | 5.14e9 | 4.27e9 | 4.16e9 |
| tb_avx2_16 → align_ex_task (incl) | 3.20e9 | 4.07e9 | 3.24e9 | 3.20e9 |
| align_ex_task (self) | 2.13e9 | 2.90e9 | 2.20e9 | 2.13e9 |
| decode_into (incl) | – | – | 7.1e6 | 7.1e6 |
| prelim run_subjects_waves (incl) | 16.80e9 | 19.13e9 | 19.18e9 | 16.80e9 |

gator_slice call 1790303248847426255-881844-3359. rmblastn is run with the
args from the meta as check_cli.sh builds them, with `-num_threads 1`. All
three outputs are byte-identical to the captured rmblastn output.

| Ir | base | inplace | perdp ddc4ba6 |
|---|---|---|---|
| PROGRAM TOTALS | 25.202e9 | 26.742e9 | 25.204e9 |
| traceback_batch (incl) | 1.926e9 | 2.136e9 | 1.944e9 (+0.9%) |
| tb_avx2_16 (incl) | 1.385e9 | 1.579e9 | 1.385e9 |
| align_ex_task (self) | 70.3e6 | 96.3e6 | 70.3e6 |
| decode_into (incl) | – | – | 42.0e6 (2.2% of traceback) |
| record (incl) | 23.1e6 | 39.2e6 | 23.2e6 |

Wall: `callmany alu_chr21_1M -threads 1`, BLAST_RS_TIMING, 3 interleaved
rounds, nice 10, with other agents' jobs running at the same time (noisy).

| s | base | inplace | perdp |
|---|---|---|---|
| traceback (r1/r2/r3) | 1.838 / 1.912 / 1.850 | 2.290 / 2.466 / 2.444 | 2.023 / 2.077 / 1.848 |
| traceback median | 1.850 | 2.444 | 2.023 |
| total median | 10.426 | 11.166 | 10.594 |

Decoded bytes (BLAST_RS_COUNTS):

| workload | sum over alignments | union per subject | whole subjects |
|---|---|---|---|
| 16S_2 vs db16S | 1,662,268 | 1,634,901 | 1,632,701 |
| gator call | 11,630,847 | 3,213,965 | 3,211,567 |
| alu_chr21_1M (216 calls) | 45,315,607 | 7,074,270 | 7,061,448 |

Subjects under 90 kb have the whole subject as their reach
(`adjust_subject_range`), so the union equals the whole subject. On alu,
per-alignment decoding decodes 6.4× the bytes of a once-per-subject
decode, and on gator 3.6×. On 16S it is about 1×. Even so, the decode is
only ~2% of traceback Ir on gator: the table unpack costs about 3.6
Ir/byte, against DP cells costing far more per subject column.

## Identity

All runs were on ddc4ba6 unless noted.

* `cargo test --release --features devtools`: lib 68/68, including the
  decode_into randomised test and the lanes-vs-scalar traceback test on
  packed+runs subjects (it decodes the window the way traceback_waves does).
* Before the coordinator's no-e2e directive, these ran on both commits:
  e2e amb/dbm/ug with BLAST_RS_WINDOW_CHECK 624/624, full e2e 1950/1950,
  check_cli alu_chr21_1M 216/216 identical.
* Targeted before/after comparisons: 994ba93 against this branch with
  BLAST_RS_WINDOW_CHECK=1 on ambq vs amb and amb_dust (`-db_hard_mask 11`),
  tasks blastn/megablast/dc-megablast, `-outfmt "6 std nident positive
  qseq sseq btop"`. All six are byte-identical (4870/4785/53/73/205/203
  rows). 16S_2 with the same outfmt has equal md5 for b405fe9, 994ba93 and
  this branch. `callmany alu_chr21_1M -threads 1` has equal md5 over 9 runs
  of the 3 builds, and also with BLAST_RS_WINDOW_CHECK=1. The gator call is
  byte-identical to the captured output.

## Not verified

* Only threads=1 was measured. Arena memory is one buffer per alignment in
  the round. For long subjects (≥ 90 kb) a buffer is at most about
  ctx + 6 kb, and for shorter subjects it is the whole subject. A round
  with many alignments on ~90 kb subjects can therefore hold N × 90 kB. The
  peak RSS was not measured.
* The decode-statistics union is computed per traceback_waves call (per
  group). A subject that appears in several groups would be counted once
  per group.
* The rmblastn greedy traceback path is covered only by the e2e and lib
  tests, with no separate measurement.
* No callgrind run on a workload dominated by long subjects (≥ 90 kb).
