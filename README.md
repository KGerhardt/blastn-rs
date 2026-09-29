# blast_rs

A Rust re-engineering of **blastn**, specifically the `rmblastn` path
RepeatMasker uses, built as a pipeline of swappable stages:

- **Exact mode:** one configuration reproduces rmblastn **byte for byte**. It is
  checked against captured real calls, and MaskerAide would use only this mode.
- **Research modes:** alternative matrices, multi-k-mer and strobemer seeding,
  FastGA-style adaptive seeds, chaining. These are judged by sensitivity
  against stock RepeatMasker, not by identity.

**Status (2026-09-28): ideas and plan only. No code.** Parked for bandwidth,
not rejected. It grew out of the MaskerAide (RepeatMasker speed-up) work: on
the alligator run, rmblastn is ~92% of all CPU, so the engine is what's left
to make faster.

## Documents

| File | What's in it |
|---|---|
| [PLAN.md](PLAN.md) | Phased plan, from cheap measurements to FFI kernels to a standalone engine |
| [docs/decisions.md](docs/decisions.md) | Ground rules and the decisions behind them |
| [docs/profile.md](docs/profile.md) | Where rmblastn's CPU goes (callgrind, alligator EDTA calls) |
| [docs/blast_internals.md](docs/blast_internals.md) | What BLAST 2.17 actually does, with source line references |
| [docs/design.md](docs/design.md) | Pipeline architecture, exact-mode techniques, research-mode ideas |
| [docs/research.md](docs/research.md) | Literature and prior art on fast X-drop, seeding and chaining |

## Existing assets (outside this directory)

- `~/rmfast-work/ref/ncbi-blast-2.17.0+-src.tar.gz`: NCBI BLAST source.
  `~/rmfast-work/ref/blastsrc/` has the core extension files extracted.
- `~/rmfast-work/ref/isb-2.17.1+-rmblast.patch.gz`: the RMBlast patch.
- `~/rmfast-work/tools/rmblast-2.17.1/`: RMBlast 2.17.1 build (the profiled binary).
- `~/rmfast-work/oracle/blastprof/`: the replay harness (`replay.py`, rebuilt
  EDTA `db/`, per-call times, the callgrind profile). It replays captured
  rmblastn calls byte-identically. This is the conformance suite.
- `~/rmfast-work/runs/*/oracle/engine/rmblastn/*.meta`: captured calls (argv +
  query + output) from the oracle runs.
- MaskerAide crate: `~/rmfast-work/rs/rmpr` (GitHub KGerhardt/MaskerAide).
  `src/driver/ncbi.rs` builds the exact rmblastn command line RepeatMasker uses.
