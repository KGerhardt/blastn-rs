# Kernel agenda (2026-11-19)

The working list for the remaining engine speed work. It covers the SIMD
coverage audit and every change the three research agents suggested, each
with an ID to refer to.

**Sources:**
- Research reports, copied here:
  - `docs/research/kernel_seed_ungapped.md`
  - `docs/research/kernel_gapped_prelim.md`
  - `docs/research/kernel_traceback.md`
- Stage timing: branch `perf/stage-diag` 8ebe778 (`BLAST_RS_TIMING` per-part
  stage lines).

**Rules that apply to every item:**
- Output is byte-identical to stock BLAST.
- Every SIMD kernel has x86 tiers, aarch64 NEON and scalar, chosen at run time.
- Measure before building. All gains below are the agents' reasoned estimates,
  not measurements.
- Satellite reads are a masking matter, not a target (they were excluded from
  the measured loads).

**Status values:** open / measuring / building / done / parked / rejected.

## Measured baseline (gator, T8, perf/stage-diag)

| load | scan+ungapped | gapped prelim | traceback |
|---|---|---|---|
| p200 probes, blastn-short | 97% | 1.6% | 1.6% |
| h400 HiFi, megablast | 10% | 43% (181 of 270 thread-s is satellite read 19) | 47% |

On megablast, both gapped prelim and traceback are the **greedy** aligner;
ALIGN_EX and the affine DP are not involved.

## Counter results (perf/stage-diag cc2f1e6, gator, T8, 2026-11-19)

Loads: p200 (blastn-short) and h399 (h400 without satellite read
SRR30180804.652; megablast, `-max_target_seqs 5 -max_hsps 5`). Output
identical (md5) for the production build, the `kstats` build and the
earlier diag build. Times from `BLAST_RS_TIMING` (production build); counts
from `--features kstats`, whose sub-times are inflated by the timers.

| load | scan+ungapped | gapped prelim | traceback | wall |
|---|---|---|---|---|
| p200 | 203 thread-s (97%); scan alone 32 (`BLAST_RS_SCAN_ONLY`) | 3.2 | 3.0 | 33 s |
| h399 | 63 (13%) | 96 (20%) | 324 (67%) | 72–81 s |

- **M1 (p200):** 2.49 G seeds, 682 M diagonal skips, 1.81 G kernel calls,
  2.73 M saved. 99.85% of kernel calls are unsaved, which is S1's ceiling.
- **M1 (h399):** 85 M seeds, 62 M diagonal skips, 23.1 M kernel calls, all
  saved. S1 does nothing for megablast.
- **M2:** the scan is 16% of p200 scan+ungapped; the hit path is 84%.
- **M3:** 863 identical repeats in 1.8 G calls. S4 rejected.
- **M4 (h399):** prelim greedy 29.6 M sides (7.4 M packed, 22.2 M bytes after
  5,810 chunk decodes), 13.1 G cells (3.5 G packed). Traceback greedy 22.1 M
  sides, **80.2 G cells** (final X-drop: distances mostly 32–255 against
  16–63 in prelim). 119 retries. Run lengths: 71% are 0, 99% are under 16.
- **M5:** 46 M contains calls (20% true), 8 M midpoint nodes walked, about
  13.6 s timed, inflated.
- **M6:** 14.6 M candidates right after an extension, of which 23% are
  contained.
- **M8 (h399):** 3,971 lists, 12.1 M HSPs in, 11.05 M traced and kept, 1.08 M
  skipped as contained, 84 duplicate starts. Sub-times (inflated): align 344,
  finish 60 (re-evaluation 38, purge 6, identities 4), decode 2.4 thread-s.
  **9,916 output lines for 11.05 M tracebacks.**
- **M9:** no ambiguous rows on either load.

- **T8 cost probe** (perf/stage-diag, h399, kstats): score-only greedy on the
  same traceback starts costs 265 thread-s against 369 for the tracebacks
  (72%). It gave the same score and box on all 11.05 M HSPs; that is
  evidence, not a proof. 23,434 traced HSPs have raw ≥ their list's 5th-best
  final score, before any re-evaluation bound. 1,989 of 3,971 lists reach
  the output, holding 6.91 M of the tracebacks.

## A. SIMD coverage audit (the promise: every platform)

| ID | where | finding | action | status |
|---|---|---|---|---|
| A1 | `src/extend/gapped/greedy.rs` `run_cells` (~l.467), `cells_avx2` | Greedy cells: **AVX2 only**, and only on decoded byte subjects. No SSE4.1, AVX-512 or NEON. Genome (packed) subjects run scalar on every architecture. | SSE4.1, AVX-512 and NEON cells plus a packed-subject path. This is the same work as G1 and T1. | done (T1 25db9b5 bytes, G1 3fa803c packed; every tier) |
| A2 | `src/seed/sparse.rs:7` `prefetch`, `src/seed/scan.rs:899` `disc::prefetch` (a duplicate) | **Prefetch does nothing off x86_64.** aarch64 loses the measured −8 to −21% on large tables. | aarch64 `prfm pldl1keep` through stable `asm!`; one shared `prefetch`. | done (perf/stage-diag ac635c2; aarch64 compile-checked, emits prfm) |
| A3 | `src/extend/xdrop_simd.rs` `Kernel::available` | Ungapped X-drop kernel: SSE4.1, AVX2 and NEON. **No AVX-512 tier**, while decode, DP lanes and ALIGN_EX lanes all have one. | Add an AVX-512 tier, or record measured evidence that it can't pay off (16-base blocks). | closed, no tier (2026-11-19): every x86 CPU already runs this kernel in SIMD (SSE4.1 preferred over AVX2 by measurement: 16-step blocks, most extensions end in the first block or two; AVX built 3-operand was slower); an AVX-512 tier can't be tested here or on Anvil (believed Milan) and its wider vector has nothing to fill. The promise (SIMD on every platform) holds: SSE4.1/AVX2 on x86, NEON on aarch64 |
| A4 | `src/extend/gapped/dp.rs` `align_asm` / `row_asm!` (~l.420–620), `dyn_prog_s` | Single score-only DP row loop in **x86-64 inline assembly**; every other architecture runs the Rust reference loop. Scalar, not SIMD, but tuned for one architecture only. | Measure the reference loop against the asm on x86, then either write an aarch64 equivalent or show that rustc's aarch64 code is on par. | closed (2026-11-19): measured on x86, the Rust reference loop (what aarch64 runs) matches the asm (word-11 blastn, 5 HiFi reads vs gator: gapped prelim 85.3/86.3 vs 85.4/84.5 thread-s, identical output); only 7% of prelim DP extensions take this scalar path (92% run on the SIMD lanes, which have NEON). Nothing lost on ARM |
| A5 | `src/seed/scan.rs` `disc::key` / `body_bmi2` | Discontiguous keys use BMI2 `pext` on x86. NEON has no pext; aarch64 uses the portable shift-and-mask builder. | Acceptable (no NEON instruction exists). Candidate for S6 (NEON multi-stream keys) if dc-megablast on ARM matters. | open (low) |
| — | `src/seq/packed.rs` decode | AVX-512BW, AVX2, SSE4.1, NEON and table | complete | done |
| — | `src/extend/gapped/lanes.rs` DP lanes and ALIGN_EX traceback lanes | AVX-512, AVX2, SSE4.1 and NEON (i16 and i32), plus the reference | complete | done |
| — | `src/seed/sparse.rs` `cpuid_l2` | Cache size from sysfs first, then CPUID on x86. aarch64 Linux gets it from sysfs. | not SIMD; fine on Linux | done |

NEON and AVX-512 paths have only been compile-checked so far; there is no
aarch64 or AVX-512 test machine yet.

## M. Measurements first (cheap counters, gated by `BLAST_RS_TIMING`, no output change)

| ID | what | decides | status |
|---|---|---|---|
| M1 | Seeds, diagonal skips, ungapped kernel calls, and calls whose S1 bound is below the cutoff (a pure counter next to the kernel) | S1 | done |
| M2 | Scan vs `wf.hit` split (by counts or a scan-only run), and the present-rate of probes | S2 | done |
| M3 | Seeds inside the previous unsaved run on the same diagonal | S4 | done |
| M4 | Greedy prelim time by subject form (packed vs decoded); rows, cells and run-length histogram per extension | G1, G2 | done |
| M5 | Time in `Tree::contains` / `Tree::add`, and midpoint-list lengths walked | G3 | done |
| M6 | How often init i+1 (in sorted order) ends up contained by the HSP extension i saves | G4 | done |
| M7 | Cache misses per extension (no `perf` in WSL: Anvil or a native box) | G1, G2, T6 | not pursued (user 2026-11-19) |
| M8 | Traceback sub-times: subject window decode, greedy cells, arena fill, `side_retry` restarts, walk and `reduce_gaps`, re-evaluation, `identities_len`, `purge_endpoints`, tree. Histograms of distance D and band width; HSPs traced vs kept; duplicate `(context, q_start, s_start)` starts per list | T1–T8 | done |
| M9 | `TB_AMB` share (ALIGN_EX DPs evicted to scalar by ambiguous query rows) | T7d | done |

Loads: p200 probes and h400 HiFi *without the satellite read* (gator), plus
w10 at 400 reads with a warm cache for traceback.

## S. Seed scan and ungapped extension (`kernel_seed_ungapped.md`)

| ID | change | identity | expected gain | license / source | effort | status |
|---|---|---|---|---|---|---|
| S1 | **Exact score upper bound before the X-drop kernel.** XOR the packed windows into a match mask; a 256-entry table per 8-base chunk gives total, max prefix and min prefix; stop where a prefix falls below −X. Skip the kernel when left max + right max is below the cutoff. Valid in one-hit mode, and in two-hit mode when `off_found` is false; digest mode (`want`) still runs the kernel. | exact by construction (an unsaved extension leaves only its decision) | ~15–35 cycles vs ~180 per kernel call; kernel cost 2–4× lower on blastn-short (the 98% discarded); coarser for rmblastn matrices | ours (SHD, GateKeeper and DIAMOND prefilter lineage); scalar, NEON and BMI2 | medium | rejected (dead end, perf/s1): exact and it skips 99.9999% of unsaved calls, but costs 39 ns against the SIMD kernel's 31–34 ns (which already stops in its first block); p200 7–10% slower |
| S2 | **Branch-free probe compaction** for cache-resident tables (reuse `scan_blocked`'s compaction, chosen by in-run timing), plus aarch64 prefetch (= A2) | no change | 10–30% of pure scan time | ours | low | rejected (pays only for cache-resident lookup tables, i.e. small query sets) |
| S3 | **Cross-seed SIMD ungapped** (lanes = seeds, up to 16, results applied in seed order; wasted lanes only) for hits that pass S1 | exact | 2–3× per extension standalone, much less after S1 | MMseqs2 `UngappedAlignment.cpp` (MIT, NEON via SIMDe); DIAMOND `window_ungapped` (GPL-3, ideas only) | high | parked (user 2026-11-19): complexity likely exceeds the gain; it amounts to speculative extension (G4-like), needs per-lane gathers, and must beat a ~30 ns early-exit kernel |
| S4 | **Reuse results within one exact-match run** on the same diagonal (step 1 re-extends 7 bases later with an identical result) | exact | unknown | ours | low–medium | rejected (M3: 863 repeats in 1.8 G kernel calls) |
| S5 | **Per-query ring arrays** instead of the `ExactDiags` hash (live diagonals < horizon + 2·qlen + word); the query index stored in the chain (no per-seed `query_at`) | exact | 5–15 cycles per seed; more after S1/S2 | ours | medium | rejected (perf/s5, parked): rings fit only small query sets (memory scales with query bases), not a mode worth designing for; the hash averages 1.87 chain steps per probe |
| S6 | **Multi-stream packed code generation** (8 interleaved streams per step) for discontiguous keys on NEON (no pext) | exact (block order restored) | small; dc-megablast on ARM only | packed-seq / simd-minimizers (MIT, Rust; check MSRV vs Anvil) | medium | parked (user 2026-11-19), a possible improvement we put less effort into. Measured: the portable key builder (ARM's path) makes dc-megablast scan+ungapped about 30% slower than pext (24.0–24.4 vs 18.6–18.7 thread-s, 5 HiFi reads vs gator, 8 threads), about 3% of total thread time. A NEON multi-stream builder could recover at most that, untestable without ARM |
| S7 | **Precomputed compressed query** per setup for `extend_approx_score` / `CompressedQuery::byte` (BLAST's own `compressed_nuc_seq`) | exact | −8 to −15% (est.) on word ≥ 11 blastn (paeru, chr21); none on blastn-short or rmblastn | ours / NCBI public domain | low | done (identical; word-11 HiFi vs gator: scan+ungapped -7%, about 1% of the total there). **Memory:** two byte arrays per setup (approximate-extension bytes, buf.len(); compressed-query bytes, blast_len), about 4 bytes per query base (both strands), so about 4 B x part bases x parts in flight (h399: about 3.2 MB per 810 kb part, about 26 MB at 8 threads); input streams through parts and long queries are split, so it never scales with the whole input; built in every mode, including megablast and blastn-short, which never read them. Follow-up done: both are built on first use (OnceLock), so modes that never read them allocate nothing |

Rejected: minimizer and sparsified seeding (different seed sets); subject
indexes (BLAT, SSAHA2, lastz, LAST [GPL], Magic-BLAST, indexed megablast: not
BLAST's seeds or order); HS-BLASTN (GPL-3) and BWA-MEM2 (covered by the
FM-index track; 7-mers occur everywhere); SeqAn's and lastz's ungapped
X-drop (scalar, nothing new); SneakySnake, GateKeeper and SHD as filters
(they bound edit distance, not score); PLAST and BLVector (protein-only,
AVX-512-only); FPGA and GPU BLASTs.

## G. Gapped prelim (`kernel_gapped_prelim.md`)

| ID | change | identity | expected gain | license / source | effort | status |
|---|---|---|---|---|---|---|
| G1 | **Packed-domain greedy.** Pack each query context once with an ambiguity bit-plane; 2-bit XOR LCE (29+ bases per u64, no lookup tables) and SIMD cells with packed gathers (AVX2 and AVX-512 gathers, scalar-load gathers on NEON). Fallback: decode a growing window around each extension and reuse the byte AVX2 kernel. Closes A1 for prelim. | exact (only the run-length computation changes); gates: `prelim_kernel_matches_generic` and the C greedy oracle | 20–40% of greedy prelim on genome chunks (est.) | ours; count-leading-zeros-via-float trick from WFA2-lib (MIT) | medium–high | done (perf/stage-diag 3fa803c): vector cells on packed bases, every tier; h399 gapped prelim -6 to -12%, identical; decode rule kept (never decoding was slower) |
| G2 | **Interleaved independent greedy streams.** (a) the left and right sides of one extension; (b) extensions in different chunks or subjects through a greedy branch in the wave scheduler; prefetch each one's subject start. A full one-extension-per-lane design only after (a) and (b) are measured. | trivially exact | 15–35% of greedy prelim (overlaps G1) | ours; batch-sort-by-length idea from bwa-mem2 (MIT) | medium | not pursued (user 2026-11-19) |
| G3 | **Containment index:** an exact index (e.g. diagonal buckets) over the HSPs `Tree::contains` can still reach, mirroring BLAST's endpoint-unlinking quirk | exact only if complete over the reachable set; needs a randomized differential test against brute force first | 0 to large (repeat-heavy reads); also helps DP tasks and rmblastn | ours | medium | rejected (user 2026-11-19): building an index costs more than the direct checks it saves (same lesson as S1) |
| G4 | **Speculative look-ahead** within one chunk: extend init i+1 while i runs, discard it if contained | output exact, but runs extensions BLAST skips | depends on M6 | ours | medium | rejected (user 2026-11-19): speculation approaches have not been worth the trouble; it would also need a two-stream interleaved greedy kernel to gain anything (M6: 23% of speculated extensions contained) |
| G5 | **i8 DP lanes with per-lane rebasing** (live window about 42 wide for blastn): twice the lanes | exact (same argument as the i16 scheme); not rmblastn (X-drop too large) | 0–40% of DP prelim, only with full waves | ours | high | not pursued (user 2026-11-19) |
| G6 | **Within-row DP vectorization** (lemma: the row's running best ignores horizontal-gap values) | only partly parallel because of BLAST's no-decay and stale-gap quirks | not worth it | — | — | parked |

Rejected: anti-diagonal kernels (ksw2, libgaba, LOGAN, SeqAn, LAST, IPU).
BLAST prunes each cell against the running best in row order, including
cells of the previous row to its right, so no anti-diagonal order reproduces
it. Also rejected: dozeu and block-aligner (different X-drop rules);
WFA2, miniwfa and lv89 (already our greedy technique); Myers bit-vector and
edlib (BLAST's pruning changes the values); parasail, opal, SSW, SWIPE [AGPL],
DIAMOND [GPL-3] and BSAlign [GPL-3] (no BLAST X-drop semantics; our lanes
already do the inter-sequence idea exactly); G-BLASTN and HS-BLASTN (GPU
seeding, NCBI's own gapped code); ADEPT, LOGAN, WFA-GPU and QUETZAL
(GPU or hardware).

## T. Traceback (`kernel_traceback.md`)

| ID | change | identity | expected gain | license / source | effort | status |
|---|---|---|---|---|---|---|
| T1 | **Greedy cell kernel on every architecture** (NEON, SSE4.1, AVX-512) for traceback. Closes A1 for traceback. | exact (same argument and harness as the AVX2 kernel) | ARM 1.3–1.7× on the greedy phase; x86 AVX-512 +10–30% at most (nothing if Anvil is AMD Milan; unchecked) | ours | medium | done (perf/stage-diag; x86 tiers tested except AVX-512, which is compile-only; NEON cargo-checked; h399 identical, time within noise) |
| T2 | **No restart beyond 1000 edits:** `side_retry` (`greedy.rs:1332`) restarts with a doubled `max_dist`; the spec (`gapped_extension.md` §2.6) says the result doesn't depend on it, so rows should grow on demand | exact per the spec | up to about half the work on long divergent alignments; frequency unknown | ours | low | rejected (M8: 119 retries in 22 M sides) |
| T3 | **Reuse identical tracebacks within a list:** the result depends only on the planned start and the subject window | exact | equals the duplicate rate (M8) | ours | low | rejected (M8: 84 duplicate starts in 12 M HSPs) |
| T4 | **SIMD fast paths** in re-evaluation and identity counting (16–32-byte exact-match blocks, scalar elsewhere) | exact | 3–15% of traceback (est.), mostly long near-identical HiFi alignments | ours | low–medium | rejected (user 2026-11-19; perf/t4): exact but slower as built (h399 traceback +5%); a complication to code that works well enough |
| T5 | **`purge_endpoints`:** O(n) stable compaction instead of O(n²) shifting | exact | part of T4's 3–15% | ours | low | done (one-pass compaction, tested against the literal loop; identical; time within noise) |
| T6 | **Smaller greedy traceback arena:** first stop the double write (INVALID fill, then cell write) by filling only the low-edge cells the walk can read; then checkpoint and replay (full rows every p distances, replay segments) | exact | compute cost of up to 2×; pays only if M7/M8 show arena stalls | miniwfa (MIT), ideas | medium | not pursued (user 2026-11-19) |
| T7a | ALIGN_EX lanes: **two cells' traceback bits per byte** | exact (storage) | < 5%; only if script blocks spill out of L2 on wide RM DPs | ksw2 extz2/extd2 and miniwfa (MIT) | low | not pursued (user 2026-11-19) |
| T7b | ALIGN_EX: **earlier block release** at convergence points (free and pre-walk only; no tiling) | exact if used only for memory | memory and cache, not instructions | TALCO (MIT), ideas | medium | not pursued (user 2026-11-19) |
| T7c | ALIGN_EX: **i8 lanes with per-lane rebasing** | speculative; not RM (X-drop too large) | 1.3–1.6× per-cell loop, blastn only (speculative) | ours | high | not pursued (user 2026-11-19) |
| T7d | ALIGN_EX: **ambiguity rows in lanes** (a 5th row plane filled on demand instead of evicting the DP to scalar) | exact | equals the `TB_AMB` share (M9) | ours | medium | rejected for now (M9: zero ambiguous rows on these loads) |
| T8 | **Skip tracebacks that can't reach the output** under `-max_hsps`/`-max_target_seqs` | no cheap tight bound; interacts with containment, purge and culling | — | — | — | rejected (docs/plans/t8_proof.md): score-only equality, replay and isolation hold, and the ambiguity and restart terms of the re-evaluation bound hold; the end extension after a gap restart can't be bounded without the traced path, so no HSP can be proven unreachable more cheaply than tracing it |

Rejected: anti-diagonal and striped SIMD (ksw2, libgaba, block-aligner,
parasail, SSW, Opal, SeqAn3, dozeu). ALIGN_EX's X-drop test uses the running
best in row order, and failing cells carry gap values forward without paying
extension, which these can't reproduce. Also rejected: difference recurrences;
score-only then banded recompute (ALIGN_EX already computes only the X-drop
region); Hirschberg, BiWFA and wfalm (a different path among equal-scoring
ones); TALCO and GACT-X tiling (restarting per tile changes results); Four
Russians; Myers/Hyyrö bit-parallel; LAST and DIAMOND (GPL-3). mm2-fast (MIT)
only shows that identical-output SIMD rewrites can ship.

## Suggested order

Final plan (user, 2026-11-19).

1. **T8:** proof first (`perf/t8-proof`), then build and measure if the proof holds.
2. **Close out SIMD:** A4 (measure the Rust row loop against the x86 asm), A3
   (AVX-512 X-drop tier, or a recorded reason not to have one).
3. **Measure on Anvil.** Then the kernel work may be done.

Everything else is done, rejected, parked or not pursued (see each row).
