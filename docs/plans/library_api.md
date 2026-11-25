# The library API for callers that run blast-rs in process: plan (2026-11-25)

## 0. Scope

blast-rs is a BLAST/RMBlast tool in its own right. Its library API should let
a caller run any blast-rs behaviour in process without losses a user would
care about: no extra copies of the caller's data, no rendering the caller
does not use, and no file round trips. What a caller does with the results
stays in the caller (user, 2026-11-25). For MaskerAide that means:
- **In blast-rs:** query records taken from the caller's memory; typed hits
  built without rendering text and handed back as they finish; a Parquet
  copy of the results built from the same pass.
- **In MaskerAide:** RepeatMasker's batching and overlapped genome slicing,
  resolving the duplicate hits in the overlaps (RepeatMasker's rule, already
  ported), the stage chain, and the masks.

The `rmblastn` binary does not change: it stays a faithful RMBlast.

MaskerAide's two in-process modes, and what each needs from here:
- **Mode 2: MaskerAide-exact.** RepeatMasker's batches, one call per batch,
  `-warts-and-all`. The lasting artifact is one Parquet file merged from the
  calls. Needs §2 S1–S3.
- **Mode 3: lean.** RepeatMasker's direction (genome = query, library =
  database). MaskerAide slices the genome in memory with overlaps, then makes
  one call per stage over all the slices. Its check is mask similarity
  against mode 2. Needs §2 S1, S2, S4 and S5.

(Mode 1, stock RepeatMasker running the `rmblastn` binary, needs nothing
here.)

## 1. What the API does today, and what it costs

| entry points | queries in | results out |
|---|---|---|
| `call`, `call_in`, `call_many`, `call_each` | FASTA text blob | tabular text |
| `call_hits`, `call_hits_in`, `call_hits_many`, `call_hits_each` | FASTA text blob | `RmHits`, whole call at once |
| `call_hits_rows(_in)` | FASTA text blob | `RmHits` + Parquet rows for a `Session` |
| `call_store_file`, `call_kept_file(_stream)` | a query file, read in windows | Parquet (+ text rows streamed) |

MaskerAide (`feat/blastrs-hits`) uses `call_hits` once per batch, 1 thread
per call at `-pa > 1`, the database opened once (`Libraries`).

The costs, from reading the code at db2efb9:
1. **Queries as FASTA text** (`read_bytes_rmblast`). The caller formats its
   sequences as FASTA, and blast-rs parses them back into owned records.
   Per batch (mode 2) this is small. For one call over every slice (mode 3)
   it is a second copy of the genome, plus the overlaps, plus the text.
2. **Every query record copied into `RmHits.queries[].residues`**
   (`HitsBuilder::query`): every record, with or without hits, and whether
   or not alignments are kept. In mode 3 that is another genome copy, held
   until the call returns.
3. **Typed hits are built by rendering** (`hits_batch`): each HSP is
   rendered to letters (`Rendered`), the statistics are computed from the
   letters, and the alignment ops are encoded from the letters (phase 1 of
   maskeraide_hits.md §4.4).
4. **`RmAlignment` isn't cheap to share.** Its ops are a `Box<[u8]>`, so
   MaskerAide wraps each alignment in an `Arc` (`model.rs:44`), and
   `RMFAST_HITS_CHECK` clones the whole `RmHits`.
5. **The Parquet copy is a second builder.** `call_hits_rows` builds store
   rows and typed hits from the same batches, but through two separate
   per-HSP passes.
6. **All of a call's hits arrive at once,** when the call returns. For mode
   3's single call, that is every hit of the stage held in memory at once.

## 2. Steps

Each step lands on its own, keeps output identical, and is gated as in §3.

### S1. Cheap wins (modes 2 and 3)
- `HitsBuilder::query`: keep a record's residues only when alignments are
  kept, and only for records that have hits (cost 2). Memory: from every
  query's length to the letters of queries with hits, and none at all for an
  18-column argv.
- `RmAlignment`: ops as `Arc<[u8]>`, so `Clone` is two reference-count bumps
  (cost 4). MaskerAide then drops its `Arc` wrapper, and a conversion that
  borrows `&RmHits` costs nothing extra (the "non-consuming conversion" in
  MaskerAide's TODO). Memory: unchanged, apart from 16 bytes per alignment
  for the count.

### S2. Hits without rendering (maskeraide_hits.md §4.4 phase 2 = decode_free step 6)
- Build the ops straight from the traceback's edit script plus the
  subject's codes over `[s_off, s_end)`. For minus-strand HSPs, walk the
  script backwards with the codes complemented, so the ops come out in
  printed order.
- The statistics from one column walk: `rmblast_stats_cols(columns)`. The
  tabular path feeds `qa.zip(sa)`, the hits path `aln.columns()`. The order
  of floating-point operations is the same, so the `%.2f` values cannot
  drift.
- An 18-column argv walks the columns for the statistics and keeps no ops.
- Expected gain: the per-hit rendering, which decode_free_output.md put at
  about half of blast-rs's output cost per call set. To be measured
  (§4).

### S3. One pass for typed hits and Parquet rows (mode 2's merged artifact)
- The per-HSP values (coordinates, statistics, ops) are computed once and
  feed both the `RmHit` and the store row (cost 5).
- Mode 2 then calls `call_hits_rows_in` per batch and appends each call's
  rows to one `Session` in its own emit order. That session file is the
  merged Parquet of the parts. It's an existing API; nothing new is needed
  beyond the shared pass.
- Memory: a call's record batches until the caller appends them. That's
  what `call_hits_rows` holds today.

### S4. Records from the caller's memory, hits back per query (mode 3)
One new entry point (working name `search`):
- **Queries:** a source the search pulls from in windows. Each record is
  borrowed: an id, its residues as a `&[u8]` into the caller's buffer, and
  optionally the caller's own tag (MaskerAide: slice offset). Overlapping
  slices are just records whose residues overlap in the caller's buffer.
  The source's lifetime covers the call, so the caller can't change the
  buffer mid-search (the borrow checker enforces it; matters because
  MaskerAide masks its genome in place between stages).
- **Search:** the default mode's streamed windows (`run_stream`), with a
  second window source next to the query-file reader. Each window's records
  are encoded into blast-rs's own buffers and freed when the window's last
  part is done, as for files today.
- **Results:** typed hits handed to a callback per query record, from the
  thread that finished the part (the S2 builder); the Parquet rows built on
  the same threads (Parquet encoded on the search threads, 3b6ee9f) into the
  call's result file.
- **Threads:** the caller's pool or the process pool, as `call_in`.
- Memory: the windows in flight (as for a query file today) plus the hits
  not yet taken by the callback. Nothing proportional to the genome.

Open choice (§5a): callback in completion order (nothing held back) or in
query order (finished parts held until earlier ones finish).

### S5. `makeblastdb` from a path with a thread count (mode 3)
- `makeblastdb::build_path(fasta, out_prefix, title, threads)`: the
  library twin of the program. Today the library takes `build(bytes)` or
  `run(args)`. Small: the threading is already inside `build`.

## 3. Gates (identity first, then cost)

- **S1, S2, S3:** `RmHits::write_tabular` == `call`'s bytes on the
  callcheck sets (G1), the statistics columns equal (G3), and MaskerAide's
  `RMFAST_HITS_CHECK` clean on a local RepeatMasker run. Session rows ==
  text rows rendered from the session file.
- **S4:** `search` over borrowed records gives exactly `call_hits`'s hits
  on the FASTA of the same records, in any thread count; the result file ==
  `call_store`'s. Memory: on a genome-sized record set, peak RSS minus the
  caller's own buffer stays at the window size, not the genome size.
- **S5:** `build_path` == the `makeblastdb` program's files.

Small inputs only (tiny/ and record subsets); no end-to-end runs for local
checks.

## 4. Measurements to take

- Per-call output cost before and after S2 on the RepeatMasker call sets
  decode_free_output.md used (alu, contigs, gator): `call_hits` wall time and
  CPU against `call`.
- RSS of a mode-3-shaped call before (`call_hits` on one FASTA blob of all
  slices) and after (`search` over borrowed slices).

## 5. Decisions for the user

a. S4's callback order: completion order (cheapest; MaskerAide re-sorts or
   resolves overlaps as neighbours arrive) or query order (simpler for the
   caller; holds finished parts).
b. Is the Parquet copy mandatory for `search`, as for other library calls
   (2026-11-20 rule)? Assumed yes.
c. Order of work: S1 → S2 → S3 (finishes mode 2) → S4 → S5, or S4 first to
   unblock mode 3.

## 6. MaskerAide's side (not blast-rs; for coordination)

- Mode 2: S1's types (drop the `Arc` wrapper, borrow in `from_rm_hits`),
  then `call_hits_rows_in` + one `Session` per run.
- Mode 3: the in-memory overlapped slicing, the overlap rule, one `search`
  per stage, the stage chain, and the mask comparison against mode 2.
