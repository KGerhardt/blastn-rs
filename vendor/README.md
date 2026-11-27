# Vendored masking sources

Third-party code compiled into blast-rs by `build.rs` (masker module,
`src/mask/`). Each directory keeps its upstream licence.
Gate: `tests/gates/mask.py` (reference binaries in
`$BLASTN_RS_TESTDATA/tools/maskers`, see `tests/oracle/README.md`).

| Directory | Upstream | Version | Licence | Built |
|---|---|---|---|---|
| `sdust/` | github.com/lh3/sdust (= minimap2's `sdust.c`) | 89c42cb (0.1-r2) | MIT (minimap2; the k* headers carry it) | never: reference only; blast-rs's `src/mask/dust.rs` is the Rust port of its core |
| `longdust/` | github.com/lh3/longdust | 9491215 (1.4-r97) | MIT (`LICENSE.txt`) | always |
| `tantan/` | gitlab.com/mcfrith/tantan | 7b3a4d4 | GPL-3.0-or-later (`COPYING.txt`) | only with `--features tantan` |
| `ULTRA/` | github.com/TravisWheelerLab/ULTRA `src/` (minus `main.cpp`) | 99418b9 (1.2.2) | BSD-3 (`LICENSE`; reproduce it in binary distributions) | only with `--features ultra` |

Local changes:
- `sdust/sdust.c`: upstream's command-line `main()` (and its zlib/kseq
  includes) removed; the library part is unchanged.
- `ULTRA/ultra_shim.cpp`: new, a C entry point that drives ULTRA's windows
  as its FASTA reader does and captures the joined, filtered repeats
  (equals `ultra -t 1`).
- `tantan/tantan_shim.cc`: new, a C entry point that sets up tantan's DNA
  scoring as `tantan_app.cc` does and returns per-base repeat
  probabilities. Only the library files tantan's masking needs are copied.

A binary built with the `tantan` feature contains GPL code and is
distributed under the GPL; the default build has none.
