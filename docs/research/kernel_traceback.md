# Traceback-stage compute: techniques that keep BLAST-identical alignments

Research only (2026-11-19). Nothing was built or benchmarked. blast-rs state read at develop `51b48e5`.
External source read (untrusted, not built) under `~/rmfast-work/research/src/` (ksw2, WFA2-lib, miniwfa,
block-aligner, libgaba, dozeu, TALCO, lastz, minimap2, bwa-mem2, diamond).

## 0. What our code already does (the baseline every estimate is against)

- **Megablast (the gator/HiFi workload) does not run ALIGN_EX in traceback.** `eTbackExt == eGreedyTbck`, so
  each HSP goes through `greedy_traceback` (src/extend/gapped/greedy.rs). `traceback_waves` sets `lanes = 1`
  for greedy, so these alignments run one at a time on `align_scalar`. Inside one alignment the distance-row
  cells use the AVX2 8-diagonal kernel (`greedy_rows_avx2`). That kernel exists **only on x86 AVX2**: aarch64,
  and x86 without AVX2, fall back to `Scalar` cells. Rows are kept in a per-thread `Arena` (i32 per cell; each
  row is INVALID-filled, then written). `traceback_walk` reads it back, and `reduce_gaps` follows.
- **blastn / dc-megablast / rmblastn** run ALIGN_EX on the lane engine (src/extend/gapped/lanes.rs `run_tb`).
  There is one DP per SIMD lane, and each lane runs the exact scalar row-major recurrence. Backends are
  i16/i32 for SSE4.1, AVX2, AVX-512 and NEON. One script byte is stored per cell, interleaved `[i][lane]`, and
  a block is released once no lane can still read it. A query row on an ambiguity code evicts that DP to
  scalar `align_ex`. Waves of fewer tasks than one register's lane count also run scalar.
- Per list (`TbReplay`): the containment tree skip (exact), then `record`, which for DP computes identities
  (scalar closure walk). In `finish`: `purge_endpoints` (a literal O(n²) shift loop), then
  `reevaluate_with_ambiguities` (scalar, every column; for greedy this runs on **every** HSP), then
  `identities_len` (a second scalar walk), purge, sort, the containment purge, and e-values.
- Measured in the brief: traceback is 47% of thread time on gator/HiFi megablast at 8 threads. **No
  breakdown inside traceback exists.** `BLAST_RS_TIMING` has a single "traceback" line, and the per-read
  w10prof runs (`~/rmfast-work/w10prof/per_read.txt`, 1 thread, each read alone) also count cold subject
  decode in it. Every gain estimate below is therefore conditional on that breakdown. Item R0 is the
  prerequisite.

Why traceback costs more than the prelim greedy on the same HSPs: megablast's final X-drop
(`gap_x_dropoff_final`) is much larger than the prelim one. With a larger X-drop the distance bands
(`xs` bound) are wider and the extensions run further, and the traceback also stores every row. This is
inferred from the parameters, not measured.

## 1. Ranked candidates

Each entry gives: the technique, whether it is identical to BLAST (and why), the expected gain, the
license or source, and architecture coverage.

### R0. Measure first: sub-timers and counters inside traceback (prerequisite)
Split the "traceback" timing into:
- subject window decode
- greedy forward cells
- arena bytes and the INVALID fill
- `side_retry` restarts
- `traceback_walk` and `reduce_gaps`
- `reevaluate_with_ambiguities`
- `identities_len`
- `purge_endpoints`
- tree operations

Also record histograms of distance D, band width per row, HSPs traced vs HSPs in the final list, and
duplicate `(context, q_start, s_start)` starts per list. Run it on w10 at 400 reads (batched, warm cache).
Without this the ranking below is reasoning, not data. Cost: hours. Identity: N/A (counters only, like
`kstats`).

### R1. Greedy cell kernel on every architecture (NEON, SSE4.1, AVX-512)
- **Technique:** port `greedy_rows_avx2` (8 diagonals per vector: predecessor max, X-drop test, a 4-base
  gathered compare, scalar run only for lanes still matching) to NEON (4×i32; or 8×i16 where offsets fit,
  which they usually don't, so i32), SSE4.1 (4×i32) and AVX-512 (16×i32, with masks in place of the blend
  and movemask tricks).
- **Identity:** same proof as the existing AVX2 kernel (same cells written; `greedy_rows` is already generic
  over `Cells`). Test against `greedy_align_rows`, as the AVX2 kernel is.
- **Gain:** on aarch64 today the whole megablast traceback runs on scalar cells. `docs/plans/greedy_perf.md`
  measured the AVX2 kernel taking the traceback phase from 0.184 to 0.091 s (about 2x on that phase).
  NEON at half the width plausibly recovers 1.3–1.7x of that phase on ARM. AVX-512 on x86 servers (Anvil is
  AMD Milan: **no AVX-512**, so no gain there) would be +10–30% at most, limited by the scalar run tails.
  This is also a **rule violation today** (memory: "SIMD on all architectures"), so it should be done
  regardless.
- **Source:** our own code. WFA2-lib (MIT) has AVX2/AVX-512 wavefront extend kernels to borrow
  patterns from.

### R2. Greedy: no restart on non-convergence (grow rows on demand)
- **Technique:** `side_retry` reruns `affine_greedy_align` from d = 0 with `max_dist *= 2` whenever a side
  passes 1000 distances (`MAX_DIST0`). In traceback mode the arena already grows per row, so the loop could
  simply continue. That needs `max_score` to grow, plus an origin and pad that don't depend on `max_dist`
  (or a re-based arena).
- **Identity:** exact. docs/spec/gapped_extension.md §2.6 [verified] says output never depends on
  `max_dist`, and the spec's own port note reads "grow rows on demand, no cap, no retry", which the code
  does not yet follow.
- **Gain:** zero for sides with D ≤ 1000. For sides that pass 1000 (long divergent repeat alignments, long
  HiFi reads on a diverged locus) it removes the wasted first 1000 rows (and 2000 more if it doubles again),
  which is up to about half of that side's work. The frequency is unknown, so count `side_retry` loops
  in R0.
- **Arch:** all (scalar control flow).

### R3. Memoize identical traceback calls within a list
- **Technique:** `Planned` (`context`, `q_start`, `s_start`, `shift`, `s_len`) fully determines the
  traceback alignment, a pure function of the sequences and parameters. Before running the DP, look up the
  `Aligned` result in a per-list map. Two different prelim HSPs whose `start_for_gapped` lands on the same
  run midpoint get the same start. The containment check does not always catch the second one, because it
  tests the *prelim* box of the new HSP against the traced boxes.
- **Identity:** exact by construction. Clone the `Aligned`; `record` then runs as usual, so tree and tries
  semantics are unchanged.
- **Gain:** equal to the fraction of duplicate starts, which is unknown (count it in R0). The cost is nil
  when there are none. Applies to both ALIGN_EX and greedy.

### R4. SIMD fast paths for the linear passes after alignment
- **Technique:** `reevaluate_with_ambiguities`, `identities_len` and `identities_raw`, and
  `complexity_adjust` walk every alignment column through bounds-checked closures. Per OP_SUB run:
  - **Identities:** 16 or 32 bytes per step, compare plus movemask plus popcount (byte equality of blastna
    codes, N==N counted as BLAST does).
  - **Re-evaluation:** a block in which every column is an exact A/C/G/T match scores `+reward·len`, and
    because the running sum only increases inside it, the state after the block equals the scalar loop's
    state at the block's last column (`score`, `best_qe`/`se`, `best_end`, `best_end_num`). Blocks with any
    mismatch or ambiguity fall back to the scalar loop.
  - The re-evaluation and identity walks could also be fused into one pass, but that is only exact when
    re-evaluation does not trim; simpler to keep them separate.
- **Identity:** exact (the same arithmetic; fast path only where it is provably the same).
- **Gain:** these passes are O(alignment length) per HSP. For long near-identical HiFi alignments
  (20 kb, few edits) the greedy DP itself is cheap and these two or three scalar walks may be a visible
  share. Guess: 3–15% of traceback, depending on R0.
- **Arch:** trivial on SSE2, AVX2 and NEON (compare, movemask or `vaddv`, popcount).

### R5. `purge_endpoints`: O(n) stable compaction instead of O(n²) shifting
- **Technique:** BLAST's loop moves each duplicate to the slot just past the shrinking active part, shifting
  the rest down one by one. The final arrangement is: the active part in order, then the moved HSPs in
  reverse removal order. A single pass can build that directly.
- **Identity:** exact. It is a rearrangement only, so the `cut_edit_script` calls stay as they are.
- **Gain:** only for lists with many shared endpoints (whole-chromosome subjects with repeat-rich HSP
  lists). The size is unknown; count list sizes and duplicates in R0.

### R6. Greedy traceback storage: smaller arena (only if R0 shows arena or cache cost)
- **Technique (miniwfa, MIT, `~/rmfast-work/research/src/miniwfa`):** miniwfa stores 1 byte per wavefront
  entry instead of full offsets, and has a low-memory mode that keeps a "stripe" every p cycles and re-runs
  WFA between stripes. For BLAST's non-affine greedy the walk needs *offsets* along the path
  (`s2 - new_s2` for SUB run lengths). A path cell's offset depends on non-path predecessors, so choice bits
  alone are not enough.
- **The exact variant: checkpoint and replay.** Keep full rows every p distances, plus per row `tlo`, `thi`,
  `xs` and the end flags (O(D) memory). During the walk, recompute the p rows of each segment from its
  checkpoint with the same kernel. Row d depends only on row d−1 and those stored scalars, so the replay is
  deterministic. Cheaper encodings (offset deltas against the same diagonal in the previous row) need an
  escape for long slides and pruned cells.
- **Identity:** exact for the replay (same kernel, same inputs).
- **Gain:** a compute *cost* of up to about 2x the forward work, paid back only if the arena (4 B per cell,
  written twice because of the INVALID fill) is cache- or bandwidth-bound for large D×W. Probably not a win
  for compute. List it as an option once R0 shows arena stalls. A cheaper step first: avoid the double write
  (INVALID fill then cell write) by writing only the sentinel cells the walk can read outside each row. The
  walk's `get()` already returns INVALID out of range, so only in-row unwritten cells matter, and per the
  greedy.rs comment those are only the low-edge failing cells.

### R7. ALIGN_EX lane engine refinements (blastn, dc-megablast, rmblastn; not the gator megablast case)
- **a. Packed script storage.** The ALIGN_EX byte carries an op (3 values) plus 2 flags, which fit in
  4 bits. ksw2's extz2/extd2 (MIT) store exactly this direction-plus-continuation information in one byte
  per cell, and miniwfa packs its 7 bits into one byte. Packing two cells per byte (`packus` and a shift/or
  per pair of vectors) halves the traceback write stream.
  - Identity: exact (storage only).
  - Gain: small, likely <5%, because the per-cell loop has about 15 vector ops against 1 byte stored.
    Worth it only if the script blocks spill out of L2 on wide RM DPs.
- **b. Earlier block release (TALCO's "convergence" insight, MIT, `research/src/TALCO`).** When every live
  frontier cell, and the current best cell, trace back through one cell, everything before that cell can be
  committed and freed.
  - Identity: exact if used only to *free memory and pre-walk*. TALCO's actual tiling restarts the DP at the
    convergence point, and that changes results, so it is ideas only.
  - Gain: memory and cache, not instructions.
- **c. i8 lanes (twice the lanes of i16).**
  - Identity: absolute scores do not fit in i8. A per-lane rebasing scheme (store `v − base_lane`, with the
    live window [best − x − goe, best + maxpos] fitting in i8 when x + max(goe, maxpos) ≤ ~120) would
    extend the existing i16 saturation proof. Rebasing has to rewrite a lane's stored band, which is
    expensive. The blastn default final X-drop is about 111 raw (an estimate), and RM's final X-drop is
    larger, so it would not apply there.
  - Expected: speculative, complex, possibly 1.3–1.6x on the per-cell loop for blastn only. Low priority.
- **d. Ambiguity rows in lanes.** An ambiguous query row currently evicts its DP to scalar. Adding a 5th
  "row plane" (the column stream of `m[r][col]` for the row's actual code r, filled on demand) would keep
  the DP in lanes.
  - Identity: exact (same values).
  - Gain: equal to the scalar fallback share, which `kstats` `TB_AMB` already counts. Measure before
    building.

### R8. Skipping tracebacks that cannot reach the output (speculative; highest risk)
Under `-max_hsps 5 -max_target_seqs 5` (w10), each list traces far more HSPs than the 5 it keeps. Exact
skipping needs all three of:
1. an upper bound on the HSP's *final* score (after re-evaluation, which can add exact-match extensions)
   below the list's 5th-best final score;
2. a proof that its absence cannot change any later containment skip, endpoint purge, culling or best-hit
   decision;
3. the same for the subject ranking (best e-value per subject).

Point 2 fails in general: a skipped HSP that would contain later HSPs makes us trace extra ones. Those are
probably droppable by the same bound, but this needs a careful argument. No cheap tight bound on the greedy
X-drop score is known; a score-only greedy pass costs almost as much as the traceback. Listed only so R0
counts "traced vs kept". Don't build unless that ratio is huge and someone proves the rule.

## 2. Rejected (one line each)

- **Intra-sequence anti-diagonal SIMD for ALIGN_EX** (ksw2 extz2/extd2 [MIT], libgaba [Apache-2.0, adaptive
  band], block-aligner [MIT, adaptive blocks]): ALIGN_EX's X-drop test uses the *row-major* running best,
  and failing cells keep stale gaps without paying extension. An anti-diagonal order cannot reproduce either.
  - https://github.com/lh3/ksw2
  - https://github.com/ocxtal/libgaba
  - https://github.com/Daniel-Liu-c0deb0t/block-aligner
- **Striped (Farrar) or scan SIMD with lazy-F** (parasail [Battelle BSD-style], SSW [MIT], Opal [MIT], SeqAn3
  [BSD-3], AnySeq [license not checked]): in-row pass/fail depends on F, which depends on pass/fail
  (circular with the quirky failing-cell carry). Exactness would need a verify-and-fallback costlier than
  the inter-lane engine we already have.
- **dozeu** ([MIT], "BLAST X-drop" SIMD with traceback, vg): blockwise X-drop over 16-lane vectors, which is
  not cell-exact ALIGN_EX. Ideas only. https://github.com/ksakai1/dozeu (local copy:
  research/src/dozeu)
- **Suzuki–Kasahara difference recurrences** (ksw2, 8-bit lanes): cannot represent MININT cells or the
  absolute best − score test.
- **Score-only pass, then banded traceback recompute** (ksw2 / minimap2 style two-pass): ALIGN_EX already
  computes only the X-drop region, so there is no cell saving. A narrower band is not exact, because path
  cells' values depend on cells outside it.
- **Hirschberg, BiWFA, wfalm** (WFA2-lib [MIT]): meet-in-the-middle picks a different co-optimal path than
  BLAST's backward walk tie rule. They save memory, not compute. Ideas only.
  https://github.com/smarco/WFA2-lib
- **TALCO tiling as an algorithm** ([MIT]): it restarts the X-drop or WFA-adapt DP per tile, so alignments
  can differ. Its convergence idea is kept in R7b.
  https://github.com/TurakhiaLab/TALCO ; https://escholarship.org/uc/item/2b23v24q
- **Four Russians for X-drop** (Berkeley TR 2020, 2.77x for X-drop): tile lookup tables assume small fixed
  scores and do no per-cell pruning, so they are not ALIGN_EX-exact.
  https://www2.eecs.berkeley.edu/Pubs/TechRpts/2020/EECS-2020-240.html
- **Myers/Hyyrö bit-parallel** (edlib [MIT]): unit-cost edit distance with global or semi-global ends. Not
  BLAST's weighted X-drop, its furthest-reaching tie rules, or its affine scoring.
- **GACT-X / Darwin-WGA tiling:** tiles change alignments. Ideas only.
- **LASTZ `ydrop_one_sided_align`** ([MIT]): a scalar descendant of ALIGN_EX with 1 byte per cell, nothing
  faster than ours. https://github.com/lastz/lastz
- **LAST and DIAMOND:** GPL-3, ideas only. Neither has a BLAST-exact traceback kernel.
- **mm2-fast** ([MIT], identical-output AVX2/AVX-512 ksw2 for minimap2): a useful *precedent* that
  identical-output SIMD rewrites ship, but its kernel is ksw2's, not ALIGN_EX's.
  https://github.com/bwa-mem2/mm2-fast
- **Magic-BLAST:** different spliced extension; no reusable traceback kernel.
- **Reusing the prelim greedy pass:** the traceback starts at the prelim's *seed estimate*, not its start,
  and uses the larger final X-drop, so the prelim rows do not apply.
- **Inter-HSP lanes for greedy:** one alignment's band is already wide enough for the 8-lane kernel, and
  lockstep across HSPs would diverge badly (lengths, D). Not worth it.
- **GPU** (LOGAN, WFA-GPU, AnySeq/GPU): excluded by policy.

## 3. Suggested order
R0 (counters) → R1 (NEON/SSE4.1 greedy, a rule fix) and R2 (no restart, the spec already says so) → R3/R4/R5
as the counters justify → R7d if `TB_AMB` is material → R6/R7a–c only on evidence of cache pressure → R8 no.

## 4. Uncertainty
- No profile exists inside traceback. The 47% could be dominated by greedy cells (R1/R2), by linear passes
  (R4), by list bookkeeping (R5), or by window decode (already handled elsewhere).
- Percentages above are reasoned guesses, not measurements.
- I did not verify that AnySeq's license, Anvil's exact CPU model, or the RM final X-drop rule out the R7c
  i8 variant.
