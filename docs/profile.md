# Where rmblastn's time goes

Profiled 2026-09-25 with callgrind on RMBlast 2.17.1, replaying real
RepeatMasker calls: the alligator genome with the EDTA library (`-lib`),
stage 001, 60 kb batches. Harness and raw data: `~/rmfast-work/oracle/blastprof/`.

- 53 calls: 170 CPU-s at 1 thread, median 3.1 s per 60 kb batch.
- The replay is byte-identical to the captured output (5/5 checked).

## Median call: 44.0 G instructions

| Part | Share | Notes |
|---|---|---|
| **Ungapped X-drop extension** (fn 0xce3c40 = `s_NuclUngappedExtendExact`) | **54% self** | 9.7 M extensions, ~2,500 instructions each; **only 170 k (1.8%) are saved** |
| **`BLAST_GetGappedScore`** | **28%** | 7,960 calls, one per library entry with seeds |
| Traceback (`ALIGN_EX`) | 6% | |
| Diagonal table / initial-hit logic (0xce4830) | 5% self | 13.4 M seed hits |
| Subject scan (0xcd9ce0) | 2% | |
| Everything else (process start, DB load, output) | ~1.7% | negligible: an in-process engine gains nothing from avoiding spawns |

- The hot extension loop is scalar: byte loads, no ymm registers. The whole
  binary has only 74 ymm instructions (built for baseline x86-64).
- RepeatMasker passes `-xdrop_ungap 450`, taken as a **raw** score (see
  `blast_internals.md`).

## Context in a whole RepeatMasker run

Anvil, whole alligator genome (2.35 Gb), 64 threads, run-2 build:
- rmblastn: 308,303 CPU-s (92%);
- TRF: 21,013 (6%);
- rmfast itself: 6,786 (2%).

rmblastn dominates everything.

## Speed-up ceilings (Amdahl, exact mode)

| Change | Ceiling | Realistic |
|---|---|---|
| Ungapped only (54%) | 2.2× | ~1.8× at 6× kernel speed |
| Ungapped + gapped score (82%) | 5.5× | ~2.7–3.8×, depending on kernel gains (10–20× ungapped, 4–8× gapped) |

What remains after those two is traceback, seed bookkeeping and scanning
(~18%). The work that avoids doomed extensions entirely (see `design.md`)
could beat these ceilings without changing output, but its size is unmeasured.
