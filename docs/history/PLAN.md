# Plan

Each phase is useful on its own, so the project can stop after any of them.
Nothing is started yet (2026-09-28).

## Phase 0: measure before building (cheap, local, no code commitment)

All of these use the existing replay harness (`~/rmfast-work/oracle/blastprof/`)
and the captured calls.

1. **Coverage build of rmblastn** (gcov) on one representative job, e.g.
   gator_slice with `-lib EDTA`. Result: how much of BLAST's ~37 MB of source
   actually runs, i.e. the real size of a port.
2. **Instrument the ungapped path** (a counting patch to the extension /
   diagonal functions, or a trace of `(q_off, s_off, diag, result)` per extension):
   - extensions per diagonal, and **bases walked more than once** (the
     re-walk after failed extensions: sizes design technique 3);
   - distribution of walk lengths and exact-run lengths at typical divergence;
   - seeds skipped by `last_hit` versus extended (the speculation waste of
     technique 2).
3. **Research-mode cost estimate:** of the 1.8% of extensions that pass,
   how many had a second seed on the same diagonal within 40 bp (or any
   window)? That's what a two-hit rule would lose.
4. **Microbenchmark** of `s_NuclUngappedExtendExact` alone on the captured
   seeds: the baseline ns/extension to beat.

Output: numbers written into `docs/history/profile.md`, and a go/no-go on phase 1.

## Phase 1: exact ungapped kernel in Rust, inside rmblastn

- A Rust crate exposing `extern "C"` functions with the same inputs and
  outputs as `s_NuclUngappedExtendExact` (plus a batched entry point).
- Techniques: lanes across seeds (design 1), with exact serial semantics per
  lane; optionally run-jumping (design 3).
- Portable SIMD with a scalar fallback; no `-march`-specific builds required.
- Link into a patched RMBlast build as a static library.
- **Gate:** byte-identical output on every captured call; per-call speed-up
  measured with the harness.
- Expected: up to ~1.8–2× on rmblastn.

## Phase 2: gapped score-only DP in Rust

- Read `Blast_SemiGappedAlign` / `BLAST_GetGappedScore` as carefully as the
  ungapped code (start point, per-row X-drop band pruning).
- SIMD DP (dozeu / ksw2 as references), reproducing BLAST's pruning exactly.
- **Gate:** byte-identical; expected cumulative ~2.7–3.8× on rmblastn.

## Phase 3: seed loop with speculation

- Move the diagonal/`last_hit` loop to Rust: gather hits, extend
  speculatively in lanes, serial commit (design 2). This removes the order
  dependence as a barrier to vectorizing.
- **Gate:** byte-identical.

## Phase 4: standalone Rust engine (exact mode)

- The remaining stages: seeding, both strands, cutoffs, traceback with
  BLAST's tie-breaks, RMBlast complexity adjustment and mask_level, HSP
  culling, the custom `-outfmt 6` output.
- In-process, with the library indexed once per worker; used by MaskerAide
  directly instead of spawning rmblastn.
- **Gate:** byte-identical on all captured calls and on full MaskerAide runs
  (prove_equal against stock RepeatMasker).

## Phase 5: research modes

- Seeders: multi-k, strobemers, FastGA-style library-side capped adaptive
  seeds, MEMs. Chainers: two-hit, diagonal, colinear.
- **Evaluation:** recall and precision of stock RepeatMasker's annotations
  (the alligator `.out`, 5.3 M lines) plus CPU-seconds. Never used by
  MaskerAide's exact mode.

## Tasks

- [x] **Port the ungapped SIMD kernel to the portable lane scheme.**
  Done 2026-09-29: `src/xdrop_simd.rs` is written once over a block-of-16
  trait (`B16`) with SSE4.1 (preferred on x86: 0.52 s vs AVX2's 0.58 s on
  the median EDTA call, Alder Lake), AVX2 and NEON backends, chosen at
  runtime; exact on all 670 digest calls and 800k random extensions.

### Remaining rmblastn pipeline (to byte-identical output)

Done and exact on all 670 calls: query batching, the library reader,
seeding (all three lookup tables), the ungapped stage and its parameters,
and the preliminary gapped stage (sort, interval tree, DP scores). Our
checks currently end at the per-subject gapped HSP list.

- [x] **HSP list processing after the gapped stage:** purge HSPs with
  common endpoints (`Blast_HSPListPurgeHSPsWithCommonEndpoints`) and sort
  by score; how lists enter the HSP stream (limits, per-query saving).
  Done 2026-09-30 (`gapped::finish_prelim`; exact on all 670 calls).
- [x] **Traceback** (`BLAST_ComputeTraceback`, `ALIGN_EX` with
  `-xdrop_gap_final`): full alignments and final scores and endpoints for
  the surviving HSPs. Done 2026-09-30 (`traceback.rs`, literal scalar
  port; U/EP/E/T digests; exact on all 670 calls, including real
  Karlin-Altschul contexts and libraries with ambiguity codes). Its
  statistics (Karlin blocks by RMBlast's modes, length adjustment,
  effective search space) are derived from the call
  (`params::derive_traceback`). `ALIGN_EX` is NCBI's own, unmodified; the
  RMBlast parts are the complexity adjustment and the statistics
  handling. The (0, 0)-start fallback (`offsets_for_gapped`) is ported but
  never reached by real calls.
- [ ] **RMBlast post-processing:** `-complexity_adjust` score
  adjustment, the final score cutoff, `mask_level` culling, redundancy
  removal, final ordering.
- [ ] **Output:** RepeatMasker's custom `-outfmt 6` columns (score,
  perc_sub, perc_query_gap, perc_db_gap, qseqid, qstart, qend, qlen,
  sstrand, sseqid, sstart, send, slen, kdiv, cpg_kdiv, transi, transv,
  cpg_sites, qseq, sseq), then the gate: byte-identical to stock rmblastn
  on every captured call.

### Edge cases that may be common in practice

- [ ] **Queries over 1 Mb:** BLAST splits long queries into overlapping
  pieces and merges the HSPs across the overlaps. The captured runs used
  ~120 kb query chunks, but RepeatMasker/MaskerAide chunk sizes are a
  setting, so larger queries must work. (The limit is on the query, i.e.
  the genome chunk; library entries (subjects) are split only past
  BLAST's ~5 Mb subject chunk size, which no TE reaches. TEs over 1 kb are
  already covered by the EDTA runs.)
- [ ] **Subject chunking** past `MAX_DBSEQ_LEN`, for completeness (not
  expected for TE libraries).
- [ ] **Multi-threading:** rmblastn's `-num_threads`; the captured calls
  all ran with one thread. Decide whether to reproduce BLAST's threading
  or parallelize our own way with identical output.
- [ ] **Run the NEON and AVX-512 backends on real hardware** (both
  kernels); so far they are only compiled / type-checked.

## Open questions

- The RMBlast patch's licence (see decisions.md).
- How DIAMOND handles lane divergence, and dozeu's exact pruning rule.
- Whether seed skipping from `last_hit` is common enough that speculation
  wastes much (phase 0, item 2).
