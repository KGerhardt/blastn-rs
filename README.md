# blast-rs

A Rust re-engineering of RMBlast's **`rmblastn`**, the blastn search that
RepeatMasker runs, with output **byte-identical** to `rmblastn` 2.17.1, and
of **`makeblastdb`** for the databases it searches, written byte-identical
to BLAST 2.17's. Together they replace BLAST entirely for RepeatMasker.
blastn only.

- **Compatibility mode** reproduces RepeatMasker's searches exactly: each
  rmblastn call (a batch of query sequences against a repeat library) gives
  the same tabular rows, so RepeatMasker's final output is unchanged.
  [MaskerAide](https://github.com/KGerhardt/MaskerAide) runs its searches in
  process on this mode, and a drop-in `rmblastn` program serves stock
  RepeatMasker.
- **Performance mode** (`-perf-mode`, opt-in): each query is searched alone
  and whole (no BLAST query splitting), with exact per-diagonal state; a
  departure registered in docs/decisions.md, identical to rmblastn on every
  captured RepeatMasker call. Region streaming and the streaming library
  seeder of the earlier `perf` pipeline (now in `attic/perf_mode/`) return with
  threading (M9). Not yet wired into MaskerAide.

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

A database, in process (`makeblastdb -dbtype nucl` as RepeatMasker runs it):

```rust
use blast_rs::makeblastdb::{build, BuildTime};
let (files, _log) = build(&fasta, title, dbname, BuildTime::now())?;
files.write(Path::new(out_prefix))?;          // .ndb .nhr .nin .njs .not .nsq .ntf .nto
```

As programs, drop-ins for RepeatMasker:

```
cargo build --release --bin rmblastn --bin makeblastdb
```

Point RepeatMasker's `RMBLAST_DIR` at `target/release/` (with links to any
other RMBlast programs your RepeatMasker configuration checks for).
`rmblastn -version` reports 2.17.1+, and the matrix is read from `$BLASTMAT`
as rmblastn does.

The gate checkers (`dbcheck`, `dustcheck`, `kacheck`, `paramcheck`,
`qlayercheck`, `seedscan`, `winmaskcheck`) are built only with
`cargo build --release --features devtools`; the gates in `tests/blastn/`
need that build.

## makeblastdb

`makeblastdb -dbtype nucl -in <fasta> [-out <prefix>] [-title <title>]`
writes the same eight files as BLAST 2.17 (`.ndb .nhr .nin .njs .not .nsq
.ntf .nto`, database version 5), byte for byte, apart from the build time
that `.nin` and `.njs` record (two makeblastdb runs differ there too;
`BLAST_RS_BUILD_TIME=YYYY-MM-DDTHH:MM` fixes it). It follows NCBI's FASTA
reader with makeblastdb's settings (comments, blank lines, the "plausible
data" check, lower case, U, hyphens as gaps, invalid characters dropped,
empty records skipped, \n, \r\n or \r line ends), its title handling
(escape round trip, tabs, ^A, non-ASCII as `#`), and its 2-bit packing,
where each ambiguous base becomes a base it stands for, drawn from NCBI's
seeded `CRandom`.

Checked against makeblastdb 2.17: every library RepeatMasker uses here
(Dfam 4.0 `is.lib`, the human, mouse and zebrafish species libraries, the
EDTA alligator library) and 500 adversarial FASTA files (random deflines
with control, non-ASCII and escape characters, very long titles, ambiguity
runs past 15 and 4,095 bases, hyphens at line ends, comments, CR line ends,
33,000 records): 389 with all eight files identical, the other 111 refused by
both programs with the same error.

Not ported (refused with an error): `-parse_seqids`, protein databases, gap
lines (`>?`), masking data, taxonomy IDs, databases of more than one volume
(over 3 GB).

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

The full index, current versus history, is [docs/README.md](docs/README.md).

| File | What's in it |
|---|---|
| [docs/history/PLAN.md](docs/history/PLAN.md) | The original phased plan |
| [docs/decisions.md](docs/decisions.md) | Ground rules and the decisions behind them |
| [docs/history/profile.md](docs/history/profile.md) | Where rmblastn's CPU goes (callgrind, alligator EDTA calls) |
| [docs/spec/blast_internals.md](docs/spec/blast_internals.md) | What BLAST 2.17 actually does, with source line references |
| [docs/history/design.md](docs/history/design.md) | Pipeline architecture and exact-mode techniques |
| [docs/history/performance_mode.md](docs/history/performance_mode.md) | Performance-mode design |
| [docs/research/research.md](docs/research/research.md) | Literature and prior art on fast X-drop, seeding and chaining |
| [docs/plan.md](docs/plan.md) | Plan for a general `blastn` replacement (all nucleotide tasks, `-outfmt 6/7`) |
