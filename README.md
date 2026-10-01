# blast-rs

A Rust re-engineering of RMBlast's **`rmblastn`**, the blastn search that
RepeatMasker runs, with output **byte-identical** to `rmblastn` 2.17.1.
blastn only.

- **Compatibility mode** reproduces RepeatMasker's searches exactly: each
  rmblastn call (a batch of query sequences against a repeat library) gives
  the same tabular rows, so RepeatMasker's final output is unchanged.
  [MaskerAide](https://github.com/KGerhardt/MaskerAide) runs its searches in
  process on this mode, and a drop-in `rmblastn` program serves stock
  RepeatMasker.
- **Performance mode** (`perf`): each whole sequence is one query, as if
  rmblastn were given that sequence alone. The algorithm is BLAST's, only the
  feeding changes. It streams long sequences in parallel regions with bounded
  memory, and is exact relative to rmblastn on the whole sequence. Not yet
  wired into MaskerAide.

## Results

- **Whole alligator genome** (2.35 Gb, 195 sequences) against the full EDTA
  library (8,301 families), RepeatMasker 4.2.4 options `-lib -gff -xsmall`, on
  the ANVIL HPC: MaskerAide with every search in process on blast-rs
  produced `.out`, `.out.gff`, `.tbl` and `.masked` byte-identical to stock
  RepeatMasker's. At 64 cores the run took **56:55**, against 1:41:00 for
  MaskerAide with the `rmblastn` program and 10:39:48 for stock RepeatMasker.
  The search stage needed about **1.8× less CPU** than `rmblastn`.
- **Every stage checked against `rmblastn` itself**: 670 captured
  RepeatMasker calls (alligator, human chr21 Alu, chr21 contigs, and synthetic
  word-size sweeps), compared stage by stage (seeds, ungapped and gapped
  extensions, HSP purge, traceback) and in the final rows (266,848,
  all identical).
- **Stock RepeatMasker with the drop-in `rmblastn`** (`RMBLAST_DIR` pointing at
  it) reproduces a reference run byte for byte (`.out .out.gff .masked .cat
  .tbl`, alligator 3 Mb slice).

## How it is fast

- 2-bit sequence storage with ambiguity runs, for queries and libraries.
- Ungapped X-drop extension in SIMD, with one pair-code score table.
- The gapped X-drop DPs and the traceback (`ALIGN_EX`) run many at once,
  one DP per SIMD lane, each lane following BLAST's recurrence exactly.
  16-bit lanes are used when the scores allow; the rare DP a lane can't
  finish (a band too wide, a score too large, an ambiguous query base in
  traceback) goes to the scalar port.
- Kernels for SSE4.1, AVX2, AVX-512 and NEON, plus scalar; the widest the CPU
  has is picked at run time.

## Use

As a crate, one rmblastn call in process:

```rust
use blast_rs::rmblastn::{call, Libraries};
let libs = Libraries::default();            // opened libraries, shared across calls and threads
let rows = call(&args, matrix_dir, &query_fasta, &libs)?;  // args as rmblastn gets them
```

As a program, a drop-in for RepeatMasker:

```
cargo build --release --bin rmblastn
```

Put `target/release/rmblastn` in a directory together with links to RMBlast's
other programs (`makeblastdb`, `dustmasker`, ...), and point RepeatMasker's
`RMBLAST_DIR` at it. `rmblastn -version` reports 2.17.1+, and the matrix is
read from `$BLASTMAT` as rmblastn does.

## Supported options and open items

The supported options are the ones RepeatMasker passes: `-db -query -matrix
-gapopen -gapextend -word_size -xdrop_ungap -xdrop_gap -xdrop_gap_final
-min_raw_gapped_score -complexity_adjust -dust no -mask_level 101
-num_alignments -num_threads -mt_mode -outfmt`, plus `-evalue` and `-out`.
Anything else is **refused with an error, never searched differently**.

Not implemented, because no RepeatMasker call needs it (none of the captured
calls do):

- `-mask_level` below 101 (masking HSPs by overlap). RepeatMasker always
  passes 101 (off).
- Hit-list pruning: an `-num_alignments` below the library's sequence count
  is refused. RepeatMasker passes 9,999,999.
- BLAST's result filters (`-qcov_hsp_perc`, `-max_hsps`,
  `-subject_besthit`).
- `-outfmt` other than RepeatMasker's two tabular column lists (with or
  without `qseq sseq`).
- `-dust` other than `no`.
- Databases built with `makeblastdb -parse_seqids`, and query deflines that
  BLAST would parse as Seq-ids (`gb|...`, `ref|...`). RepeatMasker builds its
  databases without `-parse_seqids`.

Other open items:

- **Queries over 1 Mb in compatibility mode.** BLAST splits these into
  overlapping chunks and merges the results. RepeatMasker's batches are about
  60 kb, so it never sends one. Performance mode handles long sequences on
  its own terms.
- **Threads within one call.** `-num_threads` is accepted and ignored: a call
  is single-threaded, and parallelism comes from running many calls at once,
  as MaskerAide and RepeatMasker do.
- **NEON and AVX-512** kernels compile, but only the SSE4.1 and AVX2 ones
  have been run (and checked against the scalar port): there was no ARM or
  AVX-512 hardware to test on.
- Libraries are read from `makeblastdb` databases, and an unpacked copy of
  the library is kept in memory.

## Documents

| File | What's in it |
|---|---|
| [PLAN.md](PLAN.md) | The original phased plan |
| [docs/decisions.md](docs/decisions.md) | Ground rules and the decisions behind them |
| [docs/profile.md](docs/profile.md) | Where rmblastn's CPU goes (callgrind, alligator EDTA calls) |
| [docs/blast_internals.md](docs/blast_internals.md) | What BLAST 2.17 actually does, with source line references |
| [docs/design.md](docs/design.md) | Pipeline architecture and exact-mode techniques |
| [docs/performance_mode.md](docs/performance_mode.md) | Performance-mode design |
| [docs/research.md](docs/research.md) | Literature and prior art on fast X-drop, seeding and chaining |
