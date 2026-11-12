# attic: code kept out of the build

Nothing here is compiled or reached by the crate. These are experiments and
superseded drivers kept for reference (user decision 2026-11-12, docs/history/reorg_moves.md §5.1).
Each worked as described at the commit that moved it (git log -- attic/).

| Directory | What | Status |
|---|---|---|
| `perf_mode/` | `perf.rs` (with its sequence store/reader `packed_seq.rs`, formerly `PackedSeq`/`FastaReader` in packed.rs; the old performance-mode pipeline: library `WordIndex`, query streamed past it, region streaming with warm-up windows, grouped gapped/traceback) and its driver `perf_scan.rs` | Superseded: `-perf-mode` is now an engine mode (decisions.md "Performance mode in the engine"). Kept as the reference for M9: region streaming and the streaming library seeder (see branch `park/library-index`) are to be rebuilt in the engine there. Byte-identical to rmblastn when moved. |
| `seed_fm/` | FM-index seeder (`seed_fm.rs`, `fmindex.rs`, own SA-IS `sais.rs`), its bins and gate | **Experiment that has not worked yet**: identical seeds, but locate-dominated and 2–4.5× slower than the scan seeder (docs/research/seed_fm_findings.md, decisions.md open topics; grlBWT is the lead for a revisit). Needs porting from the deleted `NuclDb` to `SeqDb` before it can build again. |
| `experiments/` | grouped gapped DP and traceback (`run_subject_grouped`, `groups`, `reach`, `traceback_list_grouped`, `cmp_final`), the reference-DP driver `run_subject_ref`, and the up-front lane drivers `run_subjects_simd` / `traceback_lists` | **Experiments without a driver**: grouping has not been shown to pay outside perf mode; the up-front lane drivers were replaced by the wave scheduler (no DP that BLAST skips). |
| `benches/` | `gbench`, `tbench`, `ubench`, `ublocks`, `seeds` | Benches/checkers of the deleted rmblastn pipeline (`search.rs`, `NuclDb`); port onto the engine's observer if needed again. |
