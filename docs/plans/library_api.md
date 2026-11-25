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

## 1a. What MaskerAide does with the hits (read in rmpr, feat/blastrs-hits f3630b9)

- **Batch-major today.** `stream_batches` hands whole batches to workers.
  `run_batch` runs every stage of one batch on one worker, and the `.cat`
  text is emitted in batch order through a reorder window
  (`32 × workers + 2` batches, 1 GB cap). A batch is one fragment of a long
  sequence (60 kb, 2 kb overlap) or several short sequences packed
  together.
- **Per stage, per batch** (`Stages::run_stage`), in order:
  1. `fasta_bytes(&seqdb)`: the batch's current, masked sequence as FASTA
     text (today's copy for `call_hits`).
  2. One `search` with the stage's recipe. The **matrix depends on the
     batch**: `stage_matrix(recipe, gc)` picks the `NNp<GC>g` matrix from
     the batch's GC content (41g … 53g) when the batch is a single sequence
     over 2 kb, and 43 otherwise.
  3. `from_rm_hits`: a stable sort by (query name, query begin). Ties keep
     BLAST's row order, so **per-query row order is part of the result**.
  4. `filter_contained`, `pre_mask_level_filter` (stages 401/501/502/452),
     `mask_level_filter`, `filter_results`. These all sort, and ties again
     keep the incoming order.
  5. `post_process_search`: masks (or, in cut stages, excises) the batch's
     own `SeqDb` in place. The next stage searches what's left.
- **Branching per batch.** A batch stops once less than 15 bp is left
  unmasked (`subt() < 15`), and some stages only run if an earlier one cut
  something (353 after 352). So which batches take part changes from stage
  to stage. TRF stages (251, 252) and the IS check sit between the BLAST
  stages.
- **At the end of a batch:** `adjust_fragment_positions` maps a fragmented
  batch back to genome coordinates and trims hits at the middle of the
  overlap. Then the batch's `.cat` is emitted.
- **With `-lib`** (MaskerAide's common use: EDTA, custom libraries) there
  is **one** BLAST stage (001) between the two TRF stages.

So for mode 3:
- Each BLAST call covers one (stage, matrix) group of batches. Each batch
  keeps its own `SeqDb`, so the two copies of an overlap are masked
  separately, as in RepeatMasker. The borrowed records point into those
  per-batch buffers, with no copy beyond what MaskerAide already holds.
- MaskerAide needs each batch's hits complete, with every query's rows in
  BLAST's row order. Default mode's per-query results don't depend on what
  else is in the call, so query-order delivery gives exactly the rows a
  per-batch call would. That's the gate against mode 2 run in default mode.
- Two shapes for MaskerAide (its choice, but it decides what S4 must
  support):
  - **Stage-major with barriers.** Stage s's calls cover every batch that
    reaches s; MaskerAide post-processes, then starts stage s+1. Simple,
    but every batch's state (sequence and hits so far) is alive at once.
    For `-lib` runs this is the only shape that matters (one BLAST stage).
  - **Pipelined.** One long-lived call per (stage, matrix), fed batches as
    they finish the previous stage. Memory is bounded by the batches in
    flight, and batches emit early. This needs R2 and R3 below.

**Requirements for S4,** from the above:
- **R1. Complete records in supply order** (user, 2026-11-25): each
  record's rows are handed over complete, in the order the caller supplied
  the records. As BLAST does it, a finished part's hits are held in memory
  and its worker moves on. MaskerAide just keeps the returned values and
  schedules its own processing.
- **R2. A source that may wait.** Pulling the next record may block until
  the caller has one. The streamed search already allows a source to answer
  "later" (`More::Later`); the other threads keep working meanwhile.
- **R3. Several calls at once on one pool.** For the pipelined shape. Each
  call must start its work without waiting for a busy pool. That is the
  injector stall e4d1d49 fixed for a part, and `on_pool` (db2efb9) must not
  bring it back for a call started from a thread outside the pool while
  other calls keep the pool busy.
- **R4. Defline titles, not ids.** A record carries its defline title.
  blast-rs derives `qseqid` by its BLAST rules, as for FASTA input
  (maskeraide_hits.md §8), plus the caller's own tag.
- **R5. Parquet with many calls.** Each call writes its own result file
  during the search, and the run's files are merged into one at the end by
  copying row groups (no re-encoding). Same for mode 2's merged artifact.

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

### Measured (2026-11-25, workstation, captured RepeatMasker calls, 8 workers)

- **S1** (1849e3f) and **S2** (abc2d66) done; all 646 captured calls
  identical (`CALLCHECK=hits`: hits, hits-18, btop/seg).
- **S2 saved nothing measurable.** Building typed hits costs 0.38 / 0.68 /
  0.70 s over three gate modes (alu / contigs / gator_slice), against 0.39 /
  0.71 / 0.70 s with rendering. It is under 1% of the calls' CPU, so the
  rendering this plan (and maskeraide_hits.md §7) expected to matter
  doesn't. Kept: identical, no letter buffers, shared accumulators.
- **S3's single pass dropped.** `CALLCHECK=session` (callcheck): the
  session's Parquet copy costs +0.1–6.5% CPU (alu ~2–4%, contigs ~5–6%,
  gator ~0.1–2.5%; run-to-run spread about ±2%).
  - Building the store rows inside the calls: 0.25 / 0.52 / 0.50
    thread-s, about 2% / 2% / 0.4% of the calls' CPU.
  - The appends, serial and in call order: 0.20 / 0.36 / 0.35 s; finish
    0.03–0.17 s.
  - A single pass could only share the subject decode and the statistics.
    The store's `qseq`/`sseq` need the letters regardless, so the gain is
    about 1% of CPU at best, for a coupling of the two builders. Not done.
- **Mode 2 therefore needs nothing more from blast-rs.** It uses
  `call_hits_rows_in` per batch, and one `Session` appended at MaskerAide's
  emitter in batch order. That is MaskerAide-side work (§6).
- **Watch at scale:** the appends are serial, about 1.5% of the search CPU
  on hit-dense calls (alu). One thread keeps up to about 60 search threads.
  If MaskerAide's emitter shows up as a bottleneck on Anvil at 64 or more,
  encode the session's row groups off the emitter (slabs of at least 8 Ki
  rows, on helper threads, appended in order: par-encode's scheme).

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
- **Results:** typed hits handed to a callback per query record, complete
  and in supply order (R1). Finished parts are held until the earlier ones
  are done, and their workers move on. The hits are built on the thread that
  finished the part (the S2 builder). The Parquet rows are built on the same
  threads (Parquet encoded on the search threads, 3b6ee9f) into the call's
  own result file (R5).
- **Source:** may block (R2). A record carries its defline title and a
  caller tag (R4).
- **Threads:** the caller's pool or the process pool, as `call_in`.
- Memory: the windows in flight (as for a query file today) plus the hits
  not yet taken by the callback. Nothing proportional to the genome.

Several `search` calls may run at once on one pool (R3). Needed only
for MaskerAide's pipelined shape (§1a), so it can come second within S4.
Memory: the held parts are bounded by the window of parts in flight, as
for the streamed query file today.

### S4 done (2026-11-25)

`rmblastn::search(args, matrix_dir, libs, pool, queries, kept, hits)`:
borrowed `QueryRef`s (defline, residues), read with RMBlast's rules a window
at a time (`query::window::SourceReader`, a `Feed` source for
`engine::run_source_drained`). On the search threads, each batch's store
rows (the drain's `Builders`) and typed hits are built. On the writer
thread, rows go to `kept` and the hits are held until every earlier record's
are in, then handed to `hits(first, n, RmHits)` in supply order.

Checked on the workstation (callcheck, searchmem):
- `CALLCHECK=search`: all 646 captured calls through `search`. Fragments
  contiguous and in order, every record covered, rows identical to RMBlast's,
  Parquet row counts right. Also with `BLAST_RS_QUERY_WINDOW` 2000 and 20000
  (many windows, finishing out of order).
- `CALLCHECK=merged` (mode 3's shape): calls grouped by arguments (stage,
  matrix, library), each group's records through ONE `search`. 59 of 59
  groups identical to the per-batch captured outputs, in order.
- Memory (`searchmem`, 4 threads, A. thaliana in 60 kb fragments with 2 kb
  overlap, 113 Dfam families): the search's own peak 270 / 316 / 351 MB at
  5 / 20 / 40 Mb, against 214 / 341 / 486 MB for `call_hits` on one FASTA
  blob. That's 2.3 against 7.7 MB per Mb. What still grows is the Parquet
  copy's row group (up to 1 Mi rows); it's bounded by rows, not genome size.
- CPU: 122.8 s against 128.9 s for the blob (20 Mb). The blob's call ran
  4.67 cores on a 4-thread budget (the ordered path's caller part beside 4
  pool workers, a pre-existing quirk); `search` 3.86.
- R3, concurrent calls on one pool of 4: 2 or 4 calls side by side each
  start within 0.14–0.45 s, total wall 29.6 / 28.1 s against 31.8 s for one
  call (CPU 114 / 111 s against 123 s), same hits; about 35–40 MB per
  extra call. No injector stall seen: workers waiting inside parts steal
  the injected jobs. Re-check with Anvil-sized parts.
- Unit test: `SourceReader` == `read_bytes_rmblast` on the same FASTA
  (titles, residues, lower-case runs, `-query_loc`, numbering, windows).

### S5. `makeblastdb` from a path with a thread count (mode 3)
- `makeblastdb::build_path(fasta, out_prefix, title, threads)`: the
  library twin of the program. Today the library takes `build(bytes)` or
  `run(args)`. Small: the threading is already inside `build`.

### S5 done (2026-11-25)

`makeblastdb::build_path(fasta, out, title, threads, time) -> BuildLog`:
the build `run` does, typed, for a library caller. `run` now parses its
arguments and calls it. Checked: a unit test (files byte-identical to
`run`'s at 1 and 4 threads); the program's 8 files on Dfam (4 threads)
identical to db2efb9's.

## 3. Gates (identity first, then cost)

- **S1, S2, S3:** `RmHits::write_tabular` == `call`'s bytes on the
  callcheck sets (G1), the statistics columns equal (G3), and MaskerAide's
  `RMFAST_HITS_CHECK` clean on a local RepeatMasker run. Session rows ==
  text rows rendered from the session file.
- **S4:** `search` over borrowed records gives exactly `call_hits`'s hits
  on the FASTA of the same records, per record and in the same row order, in
  any thread count. Delivery order == supply order. The result file ==
  `call_store`'s. With R3, two concurrent calls on one pool each give their
  single-call output and neither waits on the other to start. Memory: on a genome-sized record set, peak RSS minus the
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

## 5. Decisions

Made (user, 2026-11-25):
- **Callback order:** supply order where MaskerAide needs it, and it does
  (§1a: per-query row order feeds stable sorts). Results are held BLAST's
  way while the workers continue.
- **The Parquet copy:** on by default for `search` too. A small artifact
  that costs 1–2% of a run saves ever repeating tens of CPU-hours of
  search.
- **Order of work:** S1 → S2 → S3 (mode 2 done; it's the correctness
  reference for mode 3), then S4 → S5.

- **Scope for this task** (user, 2026-11-25): the API gets the options
  MaskerAide needs to run mode 3 as efficiently as it can while keeping its
  results. Faithful means RepeatMasker's results under blast-rs's default
  mode, whose corrected diagonal handling is an improvement for every BLAST
  task, not a departure. So S4 includes R3: MaskerAide may pipeline (§1a).

Open (to settle with measurements, not now):
- **R6, a matrix per record.** Mode 3 makes one call per (stage, matrix),
  up to about 8 GC matrices per stage. If that many concurrent calls cost
  measurably more than one (each has its own windows and lookup tables),
  a record could carry its scoring group instead: parts are searched
  independently, seeds don't depend on the matrix, and each part would
  score with its records' matrix. Add only if S4's measurements show the
  per-matrix calls cost something.

## 6. MaskerAide's side (not blast-rs; for coordination)

- Mode 2: S1's types (drop the `Arc` wrapper, borrow in `from_rm_hits`),
  then `call_hits_rows_in` + one `Session` per run.
- Mode 3: the in-memory overlapped slicing, the overlap rule, one `search`
  per stage, the stage chain, and the mask comparison against mode 2.
