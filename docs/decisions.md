# Decisions and ground rules

## Identical output is the policy for anything MaskerAide uses

> "Identical output would be the policy, here." (2026-09-25)

Exact mode must reproduce rmblastn's output byte for byte on the captured
calls. Speedups that change which hits are found (two-hit seeding, frequency
caps, chaining that skips lone seeds, adaptive seeds) belong only in research
modes.

## No GPU work

> "GPU acceleration is not something I'm very interested in simply because
> the hardware specificity tradeoff is never worthwhile." (2026-09-28)

Target commodity CPUs: portable SIMD (SSE2/AVX2 with fallbacks, or Rust
`std::simd` / `wide`-style crates) and ordinary threads. GPU papers are in
`research.md` only for their algorithmic ideas.

## Efficiency over scale

Get the most out of each CPU-second. Don't answer performance questions with
"more nodes". (Carried over from the MaskerAide work.)

## Pick fights: incremental, not a big-bang port

> "So picking and choosing fights is wiser. [...] Not as realistic with so
> many moving parts." (2026-09-25)

A full blastn port has many fidelity details (see `blast_internals.md`). So
the path is to replace BLAST's hot routines with Rust **inside rmblastn**,
each proven byte-identical, and to grow outward only when it pays. The
long-term goal remains a standalone Rust engine:

> "a genuine rust port of just blastn with flexibility for things like
> alternative matrices, multiple kmer-size chaining options, strobemer
> chaining, modern parallelism, and compute modernizations ala SIMD would be
> a revelation." (2026-09-28)

## Bandwidth

> "I REALLY want to do that project. On the other, I REALLY don't have THAT
> kind of bandwidth." (2026-09-25)

Parked, not rejected. Start with the cheap measurements in PLAN.md phase 0.

## Licensing

- NCBI BLAST source is **public domain** (a US Government Work; see the
  notice at the top of every core file). A Rust port or derivative carries no
  licence constraint from BLAST itself.
- RMBlast: the RMBlast 2.17.1 release is distributed under NCBI's
  public-domain notice (`LICENSE.rmblast` in the release tarball). MaskerAide
  redistributes those binaries since 2026-09-28. The patch file itself
  (`isb-2.17.1+-rmblast.patch.gz`) has no header of its own, so the release's
  notice is the operative statement for the RMBlast-specific code
  (`matrix_only_scoring`, complexity adjustment, `-mask_level`).
- For contrast: TRF is AGPL-3, which is why MaskerAide runs it as a separate
  `trf-server` process rather than linking it.
