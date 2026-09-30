# Performance mode

Status: 2026-09-30. `perf::search` works and is byte-identical to stock
rmblastn on every whole-sequence test so far. Memory handling is being
compared on two branches.

## Contract

Performance mode is BLAST's algorithm, unchanged. Only the feeding
changes: each whole sequence is one query, instead of RepeatMasker's 60 kb
fragments. The reference is rmblastn given that sequence alone. That's
testable byte for byte up to 1 Mb; above 1 Mb BLAST splits queries
internally, which is a feeding artifact too, so the unsplit result is the
definition there. No algorithmic departures: the contract-breaking ideas
are a separate, opt-in research list.

## Why the data flow can be inverted

BLAST's roles are kept: the sequence is the query (its minus strand is
query context 1), library sequences are subjects, scored `m[query][subject]`.
Everything BLAST computes is a function of (query, subject, seed) except:

- **The ungapped stage's diagonal table.** Along one diagonal, query and
  subject offsets increase together, so exact per-diagonal state gives the
  same decisions in either direction. BLAST's own tables alias diagonals
  (array) or take over cells still live for a few positions (hash). With
  exact tracking, across all 670 captured calls, the ungapped stage runs
  0.04% fewer extensions, never changes a saved one, and every later stage
  and all 266,848 output rows are identical.
- **Per-(query, subject) lists** in the gapped stage and traceback: one
  score-ordered loop per subject over the whole sequence. HSPs interact
  only through overlap (tree containment, shared endpoints), so a list
  splits exactly into groups that can't interact, each replayed on its own
  tree spanning the whole query range and merged back in BLAST's order.

## Pipeline (`src/perf.rs`)

1. **Library index:** plus strand, by `lut`-mer at BLAST's subject scan
   positions (`lut = min(W, 12)`, every `W - lut + 1`th position).
2. **Scan by region:** each strand of each sequence, forward, is a chain of
   regions. Each seed is extended to a W-long word as BLAST does, and
   ungapped extension runs with exact per-diagonal state. A region starts
   one longest-subject length early with an empty table, and in that
   warm-up only extends diagonals that can reach the region. All seeds on
   one diagonal lie within one subject length, so this is exact.
3. **Group:** each subject's saved extensions are grouped by overlapping
   windows (the reach any alignment from them could have). Groups a region
   can finish run there; the rest are carried along the chain and run once
   no later region can reach them.
4. **Gapped stage, purge, traceback per group**, the DPs in SIMD lanes
   batched across groups.
5. **Order:** each subject's groups are merged in BLAST's score order, and
   the subjects put in rmblastn's order. Sequences no longer than the
   longest subject + 1 go through the compatibility path as one whole
   call, since BLAST's diagonal keys can join their two strands.

## Results

- **Byte-identical to rmblastn** (each sequence alone):
  - whole chr21 1 Mb: longlib 3,799 rows (20p47g) and 4,044 rows (20p51g),
    shortlib 17,562 rows;
  - gator EDTA W9 (first 1 Mb of a scaffold plus 3 small scaffolds):
    14,590 rows, at 1 and 12 threads and regions from 32 kb to 1 Mb.
- **Gator test speed:** rmblastn 66.5 s on 1 thread; this pipeline 38.6 s
  on 1 thread, 5.4 s on 12.
- **gator_whole5 (38 Mb, 12 threads):** 843,217 rows, byte-identical
  across region sizes and pipeline versions.
  - v1 (seams at the end): 198 s, 6.06 GB.
  - v2 (ordered batches, carried seams): 238 s, 2.76 GB.

## Open: memory

The windows use a provable worst-case reach, about 12× the subject length
for EDTA's matrices, since BLAST can bridge long insertions. Copies of
abundant families then chain into scaffold-long groups that can't finish
until the chain ends, so memory still grows with length (1.04 GB at 5 Mb,
2.76 GB at 38 Mb). Two candidate fixes are on branches:

- **Optimistic groups** (`dev/optimistic-groups`): group with a small
  reach, run, check the real footprints, and merge and rerun any groups
  that overlap.
- **Speculative footprints** (`dev/speculative-footprints`, after Sundram
  2026): run every DP as the scan finds it, group by real footprints, and
  replay BLAST's loop per group. Only small records are held, over a
  worst-case-reach band.
