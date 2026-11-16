# Output without in-run ordering (spill redesign)

Status: design, 2026-11-16. Nothing implemented.

## Problem

Anvil (74de8de/dd39cc7 builds): w07 bt16 live heap 8.5 → 28.8 GB over the
run, w10 bt16 28 GB, with `spilled 0`. Tabular output commits parts in
query order (`engine::run_plan`, `caller_first` + held parts + spill past
an estimated 4T × 64 MiB); helpers claim far parts, so finished results
wait for the head part. Either `spill::size_of` underestimates or the
memory is elsewhere; to be confirmed by a local repro before and after.
Warts mode is forced into the ordered commit (`engine/mod.rs:710`), which
also keeps it off the shared scheduler.

## Principle (user, 2026-11-16)

Output order during a run matters only when stdout is the target. Every
other mode promises a disk copy that is correct at the end of the run,
not during it. Extra I/O is acceptable to keep RAM bounded.

- **All modes:** results go, in completion order, to ONE internal store
  (Parquet or Arrow IPC/Feather). The requested output (tabular file,
  Parquet, SQLite, IPC) is produced from it after the search, in BLAST
  order. Translating to a non-primary format at the end is accepted cost.
- **Streaming (stdout, tabular outfmts only):** additionally, each worker
  writes its finished part as rendered text to a temp file; the main
  thread copies the head part's file to stdout once complete and deletes
  it. Streaming is not offered for database outfmts.
- **Temp directory:** created beside the final output (working directory
  for stdout), never /tmp. Cleared on success and on failure
  (checkpointing is out of scope).
- **Library callers** (`rmblastn::call*`, MaskerAide): unchanged; hits go
  to the caller's sink in memory.
- **Warts and default:** same scheduler, same output path. Ordering is a
  final-pass concern only, so `!plan.warts` in the commit goes away.

## Design points

1. **The writer is its own thread.** `caller_first` makes the calling
   thread a worker; a store writer living on it would queue rows while it
   computes. A dedicated writer thread (I/O, mostly idle: the store
   measured ~3M rows/s on the laptop) is fed by a bounded channel; a full
   channel blocks the producing worker (backpressure), so RAM is bounded
   by channel capacity plus the parts in flight.
2. **Ordered read without a global sort.** Each part's rows are already in
   BLAST order and parts are contiguous query ranges. If the writer closes
   a row group (Parquet) / record batch (IPC) at each part boundary and
   keeps a part → group index, the final pass reads groups in part order:
   one part in memory at a time, no row sort. Tiny parts may share a group
   only if contiguous; otherwise many small groups (measure the cost).
3. **One render path.** The store holds the engine's hit lists losslessly
   (enough for every tabular column, incl. zero-hit queries for outfmt 7
   comments); the final pass and the streaming workers both render with
   the existing `TabularWriter`, so byte identity rests on the same code.
   The current blastres schema (query index + ranks per row) is the
   starting point; check it carries what tabular rendering needs.

## Approaches to try (measure RAM, wall, disk peak, final-pass time)

- **A. Single store, writer thread, part-indexed groups** (the principle
  above). No merge.
- **B. Per-part files** (each worker writes its own part file; final pass
  concatenates in part order). No shared writer, a merge at the end.
- Spill format for A/B: Parquet vs IPC (Parquet encoding expected ≈ free).

Workloads: local w07-like (athal reads, megablast) and w10-like (gator
HiFi, needs `q/gator_hifi.10k.fa` from Anvil; reads 4..22 are the heavy
part), T = 8, default and warts; plus the e2e/assess identity checks.

## Decisions (user, 2026-11-16)

- Writer thread: yes (the drain is always available).
- The part → row-group index is written as metadata in the store, so it
  persists with the data, not only as an in-RAM table.
- The internal store is KEPT as a run artifact in every mode: it nudges
  users toward it, and it is what the Python/polars interface reads.
- Streaming: stdout is the deliverable; a disk copy in the requested
  format is optional.
- Streamable formats: BLAST tabular (6/7/10), SAM, PAF. blastn does not
  emit SAM/PAF today (only `alnconvert` via `src/output/alnfmt`): they
  become blastn output formats rendered by alnfmt, through the same
  render path as the final pass.
- A vs B: prototype locally, decide at Anvil scale.

## Open

- Where the store goes and what it is called when output is stdout (no
  `-out` to sit beside); a flag to set it.
- SAM header: `@SQ` lines must precede records when streaming, so they
  cover every database sequence (large for read databases), unlike a
  header written at the end from the hit subjects only.
- Single-code-path list for warts vs default (plan, runner, per_query,
  prelim writer/early best-hit, db filters) as function swaps: separate
  section, after this lands.
