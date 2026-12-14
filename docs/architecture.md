# Architecture

blast-rs is one crate with one search engine for every task (blastn,
megablast, dc-megablast, blastn-short, rmblastn), byte-identical to NCBI
BLAST 2.17 (docs/decisions.md). This page maps the modules; docs/README.md
indexes the rest.

## Layers

Each layer uses only the layers above it in this list (checked at the
reorganisation; keep it that way):

| Layer | What it holds |
|---|---|
| `seq/` | `alphabet` (blastna, NCBI4na, complements, `encode`), `cmath` (C and NCBI number semantics: `c_int`, `gcd`, `nint`, NStr parsing), `fasta` (the one FASTA reader), `packed` (2-bit bases, padding), `crandom` (BLAST's RNG), `pool` (the process's worker pools, one per thread count), `sched` (caller-first scheduling: items committed in order by the calling thread, helpers ahead of it) |
| `db/` | `seqdb` (BLAST databases: volumes, aliases, OID order, chunks), `seqread` (fast IUPAC windows), `fetch` (selections of sequences by id, range and strand, as blastdbcmd names them; also a query source), `subjects` (`-subject` sets), `defline`, `seqid` (ids and titles as BLAST prints them), `filter` (id and taxonomy lists), `mask` (database masks), `target` (database or subject set, as the engine reads it), `isam` (version 4 id indexes), `extract` (what blastdbcmd prints per sequence), `sidecar` (per-volume Arrow table of it), `makeblastdb`, `blastdbcmd`, `aliastool` (blastdb_aliastool's GI list conversion) |
| `query/` | `layout` (the blastna query BLAST searches; `Query`, `context_at`), `layer` (records, masks, contexts, splitting long queries, lookup segments), `batch` (the batch-size chain), `mask/` (DUST, sdust, longdust, tantan, ULTRA, WindowMasker; `dustmasker`, the drop-in program), `Strand`, `Range` |
| `scoring/` | `matrix`, `ka` (Karlin–Altschul), `nucl_ka` / `rmblast_ka` (BLAST's tables), `params` (cutoffs, X-drops, effective lengths, e-values, bit scores), `complexity` (RMBlast's matrix lambda) |
| `seed/` | `lookup` (table choice, word extension), `scan` (the query table and the ordered subject scan), `sparse` (the table's storage) |
| `extend/` | `ungapped` (the word finder, diagonal state), `xdrop_simd` (its SIMD kernel), `edit` (edit scripts), `gapped/` (`dp`, `tree`, `prelim` with the wave scheduler, `lanes` (SIMD DPs), `greedy`) |
| `traceback/` | `align_ex` (the DP with traceback, start points, trimming), `list` (one list's traceback, replay, waves) |
| `hits/` | `list` (HSP and list types, orderings, the hit-list heap), `filters`, `writers` (prelim writers, traceback pipes), `hspfilter` (culling, best-hit), `merge` (purge, chunk and split-query merges), `reevaluate` (ungapped re-evaluation) |
| `output/` | `tabular` (every column, outfmt 6/7/10/20), `text` (BLAST's number formatting), `rmblast` (RMBlast's statistics columns), `alnfmt/` (SAM, PAF, CIGAR), `store/` (result databases: schema, `StoreWriter`, Parquet/Arrow/SQLite sinks) |
| `engine/` | `run_on` (the batch loop), `setup` (`Run`, lookup building), `prelim` (`run_setup`: scan, ungapped, gapped waves per setup), `tback` (`traceback_batch`), `target` (opening the target), `observer` (digest hooks), `timing` |
| `cli/` | `args` (CArgs), `frontend` (task defaults, checks, verdicts, exit codes), `options` (the resolved options) |
| `repeatmasker/` | `rmblastn` (`call`, `Libraries`, `version`: the API MaskerAide uses) |
| `results/` | reading result databases and BLAST text: filters, best hits, summaries, convert, merge, `view` back to text/SAM/PAF, `import` |
| `devtools/` | `digest` (the oracles' digest files; feature `devtools`) |

The only aliases kept at the crate root are the public API's: `rmblastn`, `makeblastdb` and `blastdbcmd`.

## Public API (stable; pinned by tests/api.rs)

`blast_rs::rmblastn::{call, Libraries, version}`,
`blast_rs::makeblastdb::{run, BuildTime}`.

## Programs and features

| Program | Build |
|---|---|
| `blastn`, `rmblastn`, `makeblastdb`, `blastdbcmd`, `blastdb_aliastool`, `dustmasker`, `alnconvert` | default |
| `blastres` (result databases: view, convert, import, merge, info, compare) | default |
| `dbcheck`, `dustcheck`, `kacheck`, `paramcheck`, `qlayercheck`, `seedscan`, `winmaskcheck` (gate checkers) | `--features devtools` |

| Feature | What it adds |
|---|---|
| `devtools` | the gate checkers and `devtools/` |
| `tantan` | the tantan masker (GPL-3: a binary built with it is GPL) |
| `ultra` | the ULTRA masker (C++ toolchain) |
| `kstats` | kernel counters |
| `sqlite` (default) | SQLite compiled in: `-taxids` expansion and the sqlite result format |

Parquet and Arrow IPC (arrow-rs) are always built in: result databases, `results/`, `blastres`, BLAST database sidecars. The old `store` feature is kept, empty, so feature lists that name it still work.

## Where a search goes

`cli` resolves the command line → `engine::run_on`: per query batch
(`query::batch`), `query::layer` builds the setups (split long queries
into chunks) → per setup `engine::prelim::run_setup` (`seed::scan` →
`extend::ungapped` → `extend::gapped` waves → `hits` writers) →
`hits::merge` for split queries → `engine::tback::traceback_batch`
(`traceback` waves → `hits` pipes and filters) → `output::tabular`.

Code kept out of the build is in `attic/` (attic/README.md).

## Short words: one-hit exact extension

For word sizes under 11 BLAST runs an exact ungapped extension on every
seed that the diagonal state does not skip (one-hit, `window` 0). blast-rs
keeps that state per query, exactly as if each query were searched
alone, and reaches the same kept extensions in three layers, all in
`extend::ungapped` and `seed::scan`:

- **Sort-and-sweep** (`Sweep`): seeds are buffered per chunk, radix-sorted
  by diagonal and swept with one register per (query, diagonal), instead
  of one table probe per seed. Used whenever the one-hit exact conditions
  hold; `BLAST_RS_DIAG_SWEEP=hash` keeps the per-seed table.
- **Run rule** (`RunRule`, `WordFinder::rule_hit`), when every word
  position is indexed at stride 1 (word length = lookup word length) and
  the chunk is scanned whole. An exact extension ends just after a match
  followed by a mismatch or a wall, never inside a run of matches. So a
  seed further into a run either lies before a kept extension's end, and
  is skipped, or is extended to the same unkept segment as the run's
  first seed. Only run starts matter: a start is extended unless a kept
  extension on its (query, diagonal) ends past it. Runs are measured on a
  query copy where positions outside the lookup segments (masks) are
  breaks. `BLAST_RS_NO_RULE` falls back to the sweep, and
  `BLAST_RS_ALL_SEEDS` decides every seed by the run rule.
- **Run-start scan** (`Lookup::start_table`, `scan_starts`), for direct
  tables up to lut 8: chains keyed by the 8-mer (base before + word) hold
  only the query offsets not preceded by that base, so only run starts
  are emitted, in the original order. The query copy and this table are
  built once per query batch (`RuleShared`) and shared by all threads.

Extensions go through a pre-check (`SimdQuery::settle_lean`) before the
SIMD kernel. Its fast path reads a 16-step window on each side of the
seed's exact-match run and looks each up in a 64K-entry table. Steps past
the nearest query sentinel count as mismatches, which cannot raise a
side's maximum. Most extensions end within a few bases, and the pre-check
settles about 88% of them; the rest run the kernel. In the run-start
scan, seeds the fast path settles below the cutoff are dropped in the
scan loop itself (`Prefilter`), since they add no output whether skipped
or extended. `BLAST_RS_NO_LEAN` and `BLAST_RS_NO_PREFILTER` turn these
off.

Unkept extensions, and so the `exact_calls` and kstats counts, differ
from NCBI's under the run rule; kept extensions and output do not.
`engine::prelim::tests::rule_matches_table` checks the kept extensions
against the per-seed table.

## Static builds

Tools that pipelines start once per item (`blastdbcmd` in RepeatModeler's
per-sequence loop) start fastest as fully static, non-PIE executables:

    RUSTFLAGS="-C target-feature=+crt-static -C relocation-model=static" \
      cargo build --release --target x86_64-unknown-linux-gnu --bin blastdbcmd

Such a binary has no dynamic section, so no RPATH or library lookup (it
starts in about the time of `/bin/true`). Leave out
`-C relocation-model=static` and Rust makes a static-pie binary, which
segfaults at start with the conda glibc toolchain. Use a separate
`CARGO_TARGET_DIR`, since the flags rebuild every dependency.
