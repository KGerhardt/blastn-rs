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

Output: numbers written into `docs/profile.md`, and a go/no-go on phase 1.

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

- [ ] **Port the ungapped SIMD kernel to the portable lane scheme.**
  `src/xdrop_simd.rs` is AVX2-only (x86-64 intrinsics, byte shuffles);
  elsewhere it is compiled out and the scalar extension runs. Rewrite it
  over a lane abstraction like `gapped_simd::Lanes` (SSE4.1, AVX2,
  AVX-512, NEON, chosen at runtime), using only operations every ISA has,
  and keep it exact on all 670 digest calls and the random tests.

## Open questions

- The RMBlast patch's licence (see decisions.md).
- How DIAMOND handles lane divergence, and dozeu's exact pruning rule.
- Whether seed skipping from `last_hit` is common enough that speculation
  wastes much (phase 0, item 2).
