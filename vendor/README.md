# Vendored masking sources

Third-party code compiled into blast-rs by `build.rs` (masker module,
`src/mask/`). Each directory keeps its upstream licence.

| Directory | Upstream | Version | Licence | Built |
|---|---|---|---|---|
| `sdust/` | github.com/lh3/sdust (= minimap2's `sdust.c`) | 89c42cb (0.1-r2) | MIT (minimap2; the k* headers carry it) | always |
| `longdust/` | github.com/lh3/longdust | 9491215 (1.4-r97) | MIT (`LICENSE.txt`) | always |
| `tantan/` | gitlab.com/mcfrith/tantan | 7b3a4d4 | GPL-3.0-or-later (`COPYING.txt`) | only with `--features tantan` |

Local changes:
- `sdust/sdust.c`: upstream's command-line `main()` (and its zlib/kseq
  includes) removed; the library part is unchanged.
- `tantan/tantan_shim.cc`: new, a C entry point that sets up tantan's DNA
  scoring as `tantan_app.cc` does and returns per-base repeat
  probabilities. Only the library files tantan's masking needs are copied.

A binary built with the `tantan` feature contains GPL code and is
distributed under the GPL; the default build has none.
