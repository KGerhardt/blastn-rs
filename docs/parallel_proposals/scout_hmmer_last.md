# Scout: how HMMER 3 and LAST parallelise, and what blast-rs can take

Agent-written, 2026-11-12. This is a source reading only: nothing was built
or run. The only repo change is this file. Sources read:

- HMMER 3.4: `EddyRivasLab/hmmer` at 9acd8b6 (merge of release-3.4).
- Easel: `EddyRivasLab/easel` at 07ca83b.
- LAST: `gitlab.com/mcfrith/last` at 88fbaf6 (2026-08-03).

Clones are in `~/rmfast-work/scout/{hmmer,easel,last}`. Citations are
`file:line` in those trees.

Read this with `scheduling.md` (caller-first units, `call_in`),
`unit_sizing.md` (factoring), `batch_pipelining.md` and
`query_region_axis.md`. Several findings below are independent evidence for
choices those documents already make. They are marked **confirms**, so
they don't get re-proposed as new work.

## 0. Summary

- **Neither tool parallelises inside one (query, target) comparison.**
  - HMMER puts each *target* sequence on one thread. The whole filter
    cascade, MSV → bias → Viterbi → Forward → domain definition, runs
    there.
  - LAST puts each *query* sequence on one thread.
  - The only intra-sequence cut is nhmmer's: long DNA targets become
    ~1 Mb blocks overlapping by `W` (max hit length). Duplicate hits from
    the overlaps are removed by a heuristic afterwards.
  - The heaviest RepeatMasker call (one 120 kb query against a small
    library) therefore has no analogue in either tool. Both would run it
    on one thread.
- **Determinism comes from different mechanisms.**
  - **HMMER has no ordering machinery at all.** Each worker keeps a
    private hit list (`P7_TOPHITS`). After the run they are merged
    pairwise and sorted under a (nearly) total key: sortkey, name,
    strand, start (`p7_tophits.c:310`). Statistics are summed. The few
    global quantities (Z, nhmmer's residue count) are applied after the
    merge. The stochastic domain step reseeds its RNG per region
    (`p7_domaindef.c:612`), so it doesn't depend on which thread ran
    what.
  - **LAST, by default, gives up global order.** Threads print per-query
    batches under a mutex, in completion order (`lastal.cc:1423-1461`).
    Only the order *within* a query is fixed, by a total comparator with
    a `strcmp` tie-break (`Alignment.hh:52-63`). With `-i` (batches),
    the order is fixed: static query chunks are printed in chunk order
    after a join (`lastal.cc:1336-1360`). The docs say this "makes -P less
    efficient" (`doc/lastal.rst:365-371`).
- **nhmmer is not thread-count-invariant against its serial path.**
  - The source admits it (`p7_tophits.c` RemoveDuplicates comment:
    "single vs multi threaded"). Block boundaries depend on the reader's
    packing of sequences into blocks, so `--cpu 0` and `--cpu ≥1` can
    differ.
  - Blocks are cut by the reader alone, so any `--cpu ≥ 1` gives the
    same result.
  - blast-rs's perf-mode warm-up regions are already the exact version of
    this idea. nhmmer is a cautionary example, not a model (§1.5).
- **Memory.**
  - HMMER: a fixed pool of 2 × ncpus recycled blocks, each ≤ 1000
    sequences or ≤ 1 M residues, gives a hard bound with backpressure
    (`hmmsearch.c:427,451-458`).
  - LAST: the index is mmapped read-only and shared by all threads (and
    processes). Large databases are cut into volumes that are processed
    one at a time.
- **Top ideas for blast-rs, ranked** (details in §3):
  1. Prefer calls over helping, and help only at the tail (from LAST's
     query-granular threads and hmmpgmd's resident db).
  2. Commutative effects fold per worker, and the sequencer keeps only
     what is truly order-dependent (from HMMER's merge-and-sort).
  3. Parallel, layout-identical lookup build (from LAST's padded
     bucket fill).
  4. Bounded recycled buffer pool, 2T, as the memory bound (from Easel's
     work queue).
  5. A streaming whole-chromosome reader with carried warm-up for perf
     mode (nhmmer's carried overlap, done exactly).
  6. Shrinking claim sizes (hmmpgmd): **confirms** `unit_sizing.md`.
  7. mmap'd persisted library index shared across processes (LAST).

  None of 1-7 changes output. Two ideas that *would* change output are
  listed and rejected in §3.9.

## 1. HMMER 3.4

### 1.1 Decomposition (hmmsearch)

- **Threads.** `--cpu N` (default `p7_NCPU`) gives
  `ncpus = min(N, cores)` worker threads plus the main thread. The main
  thread **only reads** (`hmmsearch.c:423-428`). `--cpu 0` uses
  `serial_loop` (`hmmsearch.c:1289`).
- **Queries are serial.** The outer loop runs over query HMMs
  (`hmmsearch.c:463`).
  - **Per query**, the target file is rewound and re-parsed
    (`hmmsearch.c:470-478`).
  - Each worker gets its own clone of the optimised profile
    (`p7_oprofile_Clone`), its own pipeline and its own hit list. Then
    the threads are **created** (`esl_threads_AddThread` →
    `pthread_create`, `hmmsearch.c:497-508`;
    `easel/esl_threads.c:127-140`).
  - They are joined at the query's end (`esl_threads_WaitForFinish`,
    `esl_threads.c:215-224`).
  - So every query pays thread spawn, profile cloning, a full re-parse of
    the database, and a barrier.
- **Unit = a block of target sequences.**
  - `ESL_SQ_BLOCK` holds up to `BLOCK_SIZE = 1000` sequences
    (`hmmsearch.c:145`), capped at `MAX_RESIDUE_COUNT = 1 M` residues
    (`easel/esl_sqio_ascii.h:18`, `sqascii_ReadBlock`
    `esl_sqio_ascii.c:1456`).
  - The reader (`thread_loop`, `hmmsearch.c:1321-1373`) fills blocks.
    Workers (`pipeline_thread`, `hmmsearch.c:1376-1426`) take a block
    and run `p7_Pipeline` on each sequence in it, in order.
- **Why the profile is cloned per thread.** `p7_oprofile_ReconfigLength`
  rewrites length-dependent transition scores into the profile *for every
  target* (`hmmsearch.c:1407-1409`). The kernel object mutates per
  target, so it can't be shared.

### 1.2 Work queue (Easel)

`esl_workqueue` (`easel/esl_workqueue.c:495` ReaderUpdate, `:564`
WorkerUpdate) is two ring buffers under one mutex:

- a *worker queue* of full blocks;
- a *reader queue* of empty blocks.

At start-up exactly `2 × ncpus` blocks are put into circulation
(`hmmsearch.c:451-458`). The reader takes an empty block, fills it and
pushes it. A worker returns its finished block and takes a full one in a
single call. Because there are only 2·ncpus blocks:

- memory is bounded by 2·ncpus × (≤1000 seqs, ≤1 Mres);
- the reader is throttled automatically (backpressure);
- buffers are recycled, so they are not reallocated per block. nhmmer
  shrinks a block that has grown beyond 20 × block_length,
  `nhmmer.c:1528`.

End of input is a sentinel: an empty block per worker
(`hmmsearch.c:1349-1352`, the `eofCount` logic).

Load balancing is dynamic pull with fixed-size units. The tail is at most
one block per worker. The main thread is a dedicated reader and never
computes.

### 1.3 Filter cascade and threading

`p7_Pipeline` (`p7_pipeline.c:697`) works on one target, start to end, on
one thread:

1. MSV/SSV (`impl_sse/msvfilter.c:74`, 16 × uint8 striped):
   P ≤ F1 = 0.02.
2. Bias filter.
3. Viterbi filter (`vitfilter.c:83`, 8 × int16 striped): P ≤ F2 = 1e-3.
4. Forward parser (`fwdback.c:132`, 4 × float striped): P ≤ F3 = 1e-5.
5. Backward, then domain definition (`p7_domaindef_ByPosteriorHeuristics`).

All three filters are SIMD *within* one target, using Farrar striping
along the model. Nothing is batched across targets.

- **No stage-level queues.** Survivors are not handed to another thread
  or batched. A target that reaches domain definition costs orders of
  magnitude more than one that dies at MSV. That skew is absorbed only
  by the dynamic pull of ~1000-sequence blocks, which hold enough
  targets that the fraction surviving to Forward (~1e-5 of random
  targets) averages out.
- **Filter thresholds are P-values, per target.** They never read
  database-wide quantities. So no cross-target state exists in the
  cascade.
  - E-values need Z, the number of targets (or residues for nhmmer).
    They are computed after the merge, from summed counts
    (`p7_tophits_Threshold`, `hmmsearch.c:543`;
    `p7_tophits_ComputeNhmmerEvalues` with summed `resCnt`,
    `nhmmer.c:1100-1120`).
- **Stochastic step made deterministic.** Domain definition samples
  stochastic tracebacks. With `--seed` ≠ 0 (default 42) the RNG is
  re-initialised to its seed for *every region*
  (`p7_domaindef.c:612-613`, `p7_pipeline.c:121-123`). So results don't
  depend on which thread processed which earlier targets.

### 1.4 Merge and determinism (hmmsearch)

After the join (`hmmsearch.c:530-542`):

- `p7_tophits_Merge(info[0].th, info[i].th)` for i = 1..n-1
  (`p7_tophits.c:475`). This sorts both lists and does a linear merge.
- `p7_pipeline_Merge` sums the counters (`p7_pipeline.c:618`).
- `p7_tophits_SortBySortkey`, then `Threshold`, then output.

The comparator (`p7_tophits.c:310-331`) is:

1. sortkey, descending;
2. `strcmp(name)`;
3. strand (+ first);
4. `dcl[0].iali`.

That is a total order *unless two hits share all four* (duplicate target
names, same start). There `qsort` instability makes the order depend on
arrival order. This is HMMER's only thread-order leak in hmmsearch: it is
not compensated for, but it is practically unreachable.

**Lesson:** HMMER needs no reorder buffer. Every per-target result is a
pure function of (model, target), and the final order is a sort under an
(almost) total key. The cost is that *all* hits are held until the end:
memory is O(hits), with no streaming.

### 1.5 nhmmer: windowing long DNA

- **Blocks.** nhmmer reads with `esl_sqio_ReadBlock(..., block_length,
  ..., long_target=TRUE)` (`nhmmer.c:1459`). `block_length` defaults to
  `MAX_RESIDUE_COUNT` = 1 Mres (`nhmmer.c:1043-1046`; `--block_length`
  ≥ 50 000).
  - A block holds windows of one or more sequences.
  - A sequence longer than the remaining room is cut. The block is
    marked `complete = FALSE`, and the **reader** carries a copy of the
    last window into the next block (`nhmmer.c:1484-1491, 1535-1550`).
- **Overlap.** The next window re-reads `C` residues of overlap, with
  `C = om->max_length` (`W`, the model's maximum expected hit length,
  set from `--w_beta`/`--w_length`, `nhmmer.c:939-940`).
  - If the carried tail is shorter than `W`, it is not searched in the
    old block at all (`count--`, `nhmmer.c:1540-1546`), because the next
    block covers it.
  - The residue count subtracts `C` (`nhmmer.c:1603`), so Z counts each
    residue once.
- **Inside a window.** `p7_Pipeline_LongTarget` (`p7_pipeline.c:1496`)
  works like this:
  - SSV finds diagonals.
  - `p7_pli_ExtendAndMergeWindows` (`:323`) widens each diagonal by
    model prefix/suffix lengths × `max_length`, and merges windows that
    overlap more than `pct_overlap`.
  - Viterbi and Forward run per window. Windows of one block are done
    serially by one thread.
  - Both strands are done by the same thread: the block is
    reverse-complemented in place (`nhmmer.c:1612-1620`).
- **Window-independent scores.** Each hit's score is re-normalised to a
  fixed length `max_length`, not to the window's length
  (`p7_pipeline.c:1171-1190`, "entrance/exit costs are shifted from
  env_len to max_length"). A hit found in a 1 Mb window and one found in
  an 80 kb window therefore score the same. This is how nhmmer keeps
  *statistics* independent of where the cut fell.
- **Duplicates from overlaps.** After the merge:
  `SortBySeqidxAndAlipos` → `RemoveDuplicates` → `SortBySortkey`
  (`nhmmer.c:1140-1144`). `RemoveDuplicates` (`p7_tophits.c:823`) marks
  one of two adjacent hits as a duplicate when all of these hold:
  - same model, same `seqidx`, same strand;
  - overlapping model coordinates;
  - either an end within ±3, or ≥95% mutual coverage.

  It keeps the better P-value. This is a **heuristic**. Its own comment
  concedes that a hit can pass "in one condition and not the other (e.g.
  --toponly, or single vs multi threaded)".
- **Thread-count dependence.** Boundaries are fixed by the reader: block
  packing depends on preceding sequence lengths and on the
  `request_size = max(max_residues - size, 5%)` rule in
  `sqascii_ReadBlock`. They don't depend on ncpus.
  - The serial path (`serial_loop` with `ReadWindow(C, block_length)`,
    `nhmmer.c:1340-1375`) windows each sequence by itself, so its cuts
    differ.
  - Output is invariant over `--cpu 1..N` but not against `--cpu 0`, and
    not over `--block_length`.
- **FM-index mode** (`thread_loop_FM`, `nhmmer.c:1638`): the reader loads
  each of the FM index's blocks from disk and queues it. Workers run
  `p7_Pipeline_LongTarget` on a whole FM block. The index is re-read per
  query, with no caching across queries.

**Mapping to blast-rs perf mode** (`docs/history/performance_mode.md`):

| | nhmmer | blast-rs perf mode |
|---|---|---|
| cut | reader-fixed blocks, ~1 Mb | query regions |
| overlap | `W` = model max hit length, re-searched | warm-up of one longest-subject length; only diagonals reaching the region are extended |
| hits spanning a cut | found twice, heuristic dedup | exact: groups carried along the chain until no later region can reach them |
| region-size invariant | no | yes (verified 32 kb-1 Mb) |
| thread-count invariant | yes for ≥1, not vs serial | yes |

What is still worth taking from nhmmer:

- The **reader-side carry**: the block pool holds only ~2T blocks, not
  the chromosome.
- **Statistics normalised to a fixed length.** For blast-rs that means
  every region must use the whole query's length and search space,
  never the region's.

See idea §3.5.

### 1.6 hmmpgmd: resident database, many queries

The daemon is the HMMER design closest to "thousands of small calls".

- **Resident database.** The target database is loaded once into memory
  (`cachedb.c`).
- **Per query** (`hmmdwrkr.c`):
  - `ncpus` threads are created (`esl_threads_Create`/`AddThread`,
    `:233,282`) and joined (`:304`).
  - They pull ranges from a shared index under a mutex
    (`hmmdwrkr.c:612-633`).
  - Each thread fills its own hit list. The lists are then merged and
    sorted as in hmmsearch (`:313-319`).
- **Shrinking claims** (`hmmdwrkr.c:285-300, 620-631`). The block size
  starts at 5000 sequences, or 1000 if there are not ≥4 blocks per
  thread, or one block per thread. Once the claimed index passes a
  limit (2/3 of the db), the block size is divided by 5 and the limit
  moves to 2/3 of what is left. This is a crude guided self-scheduling,
  aimed at the tail.
- **Across nodes.** `hmmdmstr`/`hmmdmstr_shard` split one query across
  worker processes by database range. Out of scope here (single node).

The resident database and shrinking claims are the transferable parts.
Spawning threads per query is not: blast-rs's one pool per process is
already better.

## 2. LAST (lastal)

### 2.1 Decomposition

- **Threads.** `-P N`; `0` means `hardware_concurrency`
  (`threadUtil.hh`). `aligners.resize(N)` makes one `LastAligner` per
  thread (`lastal.cc:1659`). It holds only scratch and output buffers:
  gapped aligner engines, splitter, text alignments, match counts
  (`lastal.cc:51-60`).
- **Shared, read-only state.** Everything else is a global shared by
  all threads without locks (`lastal.cc:95-125`):
  - the suffix arrays (up to 16 indexes, one per seed pattern);
  - the reference sequences;
  - score matrices, the E-value calculator and the masker.
- **Index storage.** The index files are mmapped (`Mmap.hh`,
  `VectorOrMmap.hh`), so the page cache shares them across threads *and*
  across concurrent lastal processes.
- **Unit = one query sequence** (or a pair, or one sequence plus the next
  if it is ≤ 2000 bp, `readSequenceData`, `lastal.cc:1400-1421`).
  - The thread takes `inputMutex`, parses the next sequence from the
    shared stream, and releases it.
  - It aligns the query against the whole index (`alignOneQuery`), then
    prints under `outputMutex` (`runOneThread`, `lastal.cc:1423-1461`).
  - Threads are spawned once, recursively (`runThreads`,
    `lastal.cc:1475-1485`).
  - Parsing is serialised, but it is cheap next to alignment.
- **Per-query state is local.** Seeding uses the suffix array:
  `SubsetSuffixArray::match` with multiplicity limit `m`,
  `lastal.cc:636-637`.
  - The `DiagonalTable` that suppresses re-extension of covered
    diagonals is a local variable of `alignGapless`
    (`lastal.cc:691`), created per query strand.
  - **No state crosses queries**, so the query axis is embarrassingly
    parallel. Contrast BLAST's DiagHash, whose bucket chains carry
    across subjects (plan M9, `hash_measurement.md`).
- **The axis is the opposite of BLAST's.** LAST indexes the *database*
  and streams queries, so per-query work is a lookup into a shared
  index. BLAST indexes the *query batch* and streams subjects. LAST
  never parallelises within one query: "Single query sequences are not
  divided between threads" (`doc/lastal.rst:310-321`).

### 2.2 Output order and determinism

- **Default mode.** Batches are printed in completion order, so output
  order across queries is **not** fixed. The docs guarantee only:
  - all of a query's alignments are contiguous and in a fixed order;
  - short query pairs stay adjacent.

  With `-P > 1`, alignments are buffered (`writeAlignment`,
  `lastal.cc:595-606`) and sorted by `AlignmentText::operator<`
  (`Alignment.hh:52-63`). The key is query number, score ↓, alignment
  size ↓, matches ↓, then `strcmp(text)`. The comment says: "Break ties,
  to make the sort order exactly reproducible".
- **Batch / multi-volume mode** (`-i BYTES`, or a lastdb split into
  volumes with `-s`):
  - The main thread reads one query batch into `qrySeqsGlobal`
    (`lastal.cc:1767-1792`).
  - `scanAllVolumes` (`:1559`) loads each volume in turn.
  - `scanOneVolume` (`:1336`) splits the batch statically into N
    contiguous chunks of roughly equal *letters*, snapped to the nearest
    sequence boundary (`firstSequenceInChunk`, `MultiSequence.hh:272`).
  - Each thread aligns its chunk. After the last volume, each chunk's
    alignments are culled and sorted (`cullFinalAlignments`,
    `lastal.cc:1329`).
  - Output is in chunk order, because the recursion joins thread
    k-1 before printing chunk k.
  - Result: output in input order, but a full barrier per (batch,
    volume), and no load balancing inside a batch. The docs call this
    less efficient.

### 2.3 Memory

- The index is read-only and mmapped. With multiple volumes, only one
  volume is resident at a time; queries are re-scanned per volume.
- Per thread: one `LastAligner` (DP scratch) and the text of the current
  batch's alignments.
- No cap on in-flight queries beyond one batch per thread.

### 2.4 lastdb: parallel index build

- **Suffix sort** (`SubsetSuffixArraySort.cc:536` `sortRanges`). It
  splits radix-sort ranges across threads, giving each big range threads
  in proportion to its share of the work (`numOfThreadsForOneRange`,
  `:475-488`).
- **Bucket table** (`SubsetSuffixArray.cc:200-225` `runThreads` /
  `makeSomeBuckets`). Each thread fills a contiguous range of bucket
  entries, derived from a contiguous range of the sorted array.
  - Neighbouring threads write into a **padded** copy, offset by `pad`
    items, so bit-packed words are never shared.
  - Afterwards the padded part is copied back.
  - The result is bit-identical to the serial fill. This is the pattern
    for a parallel, layout-identical table build (§3.3).

## 3. Ideas for blast-rs, ranked

Weaknesses addressed, as listed in the brief:

- W1: many tiny calls.
- W2: perf mode / many small setups (0.5 efficiency).
- W3: the 120 kb heaviest call (1.8× CPU at 8 threads).
- W4: serial phases (lookup build, commit thread, traceback tail, output
  write).
- W5: BLAST's batch-size chain.
- M: the 2 GB/thread memory target.

### 3.1 Prefer whole calls over helping; help only at the tail (W1, W3)

**Source.** LAST parallelises only across queries, with dynamic pull of
one query per lock, and reaches high efficiency on many-query inputs
precisely because it never splits a query (`lastal.cc:1423-1461`). hmmpgmd
keeps the database resident and spends per-query threads on one query at
a time (§1.6).

**Proposal.**

- Add one priority rule to the caller-pool design (`scheduling.md`,
  `rmblastn::call_in`): an idle worker takes **a new call** from
  MaskerAide's queue before it takes a helper item inside an in-flight
  call.
- Helper items are claimed only when the call queue is empty, which is
  the run's tail. They go to the in-flight call with the most unclaimed
  work (largest remaining bases).
- In the steady state of a RepeatMasker run, every core runs a whole
  50 ms call in the 1-thread path, with no speculation, logging or
  replay. In-call threads help only in the last ~T calls and in a lone
  huge call (W3).

**Identity.** Unchanged: calls are independent, and in-call helping is
already the gated `caller_first` path.

**Cost and risk.** Low. It is a priority between two job sources in the
pool. In rayon terms, MaskerAide's call jobs are `spawn`ed onto the same
pool, and helper jobs are offered only when `pool.current_queue_len()` is
zero. Or use an explicit two-level injector: a call queue first, then
helper windows.

**Where.** MaskerAide's driver (call submission), `rmblastn::call_in`, and
the helper-offer site in `engine/sched.rs` (`caller_first`). It needs a
cheap "are there pending calls?" probe passed in through `call_in`.

**Note.** `small_calls.md` measured threads slowing these calls down. LAST
is the existence proof that query-granular-only threading saturates cores
when there are many queries.

### 3.2 Fold commutative effects per worker; sequence only what is order-dependent (W4: commit thread)

**Source.** HMMER has no reorder buffer at all. Per-worker hit lists and
counters are merged at the end (`p7_tophits_Merge`, `p7_pipeline_Merge`),
and order is restored by a sort under a total key (§1.4). LAST likewise
sorts under a total key with an explicit tie-break.

**Proposal.** Split the effects that `engine::prelim::commit` applies in
unit order into two kinds.

- **Commutative effects** need not go through the sequencer. A worker
  folds them into a per-worker accumulator, and the accumulators are
  merged (pairwise, in parallel) at the setup's end:
  - Digest and statistics counters (sums).
  - The hit-list heap's *kept set*. `hits/list.rs` `cmp_lists` orders
    by `evalue_cmp`, then score, then `oid`. That is a total order: oid
    is unique, and `evalue_cmp`'s `< 1e-180 ⇒ Equal` class is still a
    valid weak order. So the top-`max` set is arrival-order independent,
    as plan M9 already notes.
  - Per-query HSP lists that are fully sorted by the final comparator
    before output.
- **Order-dependent effects** stay in the sequencer: DiagHash
  validation, the batch-size chain, observer events, `stream_merge`, and
  anything that reads the heap's *internal layout* (BLAST sorts lists
  inside `update` only when the heap first fills, `list.rs:180-186`;
  that is per-list, so still fine) or a stable sort's input order.

The commit thread's per-unit work then shrinks to validation and the
observer, which is the part that must be serial.

**Identity.** Kept, **provided each folded effect is proven
order-independent**. That needs an assertion mode like T0: fold both ways
and compare. Flag: any stable sort whose comparator is not total (ties
resolved by arrival order) must stay sequenced, or get the serial
position, (unit, index-in-unit), as an explicit last key. That is HMMER's
one leak (§1.4) and must not be repeated.

**Cost and risk.** Medium. It needs an audit of each commit effect. It
pays off only if the commit thread is measured as a bottleneck
(`measurement.md` harness).

**Where.** `engine/prelim.rs` `commit` (split into `fold` and
`sequence`), `engine/sched.rs`, `hits/list.rs` (merge two heaps: take the
union, then the top-max under `cmp_lists`).

### 3.3 Parallel, layout-identical lookup build (W4: lookup build; W2: many small setups)

**Source.** lastdb's bucket fill (§2.4): contiguous ranges per thread,
padded writes to avoid shared words, then copy back, bit-identical to the
serial fill.

**Proposal.** Build the query lookup table (`seed/lookup.rs`) in two
passes.

1. **Count.** Each worker counts word occurrences per bucket over a
   contiguous *query-offset range*.
2. **Prefix-sum** the counts in (range, bucket) order, so each worker
   gets its write offset within every bucket.
3. **Fill.** Each worker writes its range's entries at its offsets.

Inside each bucket the entries are in query-offset order, exactly as the
serial scan appends them. So the table is byte-identical. Thin-backbone
or overflow layouts (BLAST's inline `num_used ≤ 3` cells and the overflow
array) follow from the counts, which are known before the fill.

**Identity.** Kept, by construction. Gate: compare the built table
against the serial build in an assertion mode.

**Cost and risk.** Medium.

- It only pays when setup time matters: perf-mode/many-small-setups
  (W2), and the 120 kb call, where lookup build is part of the serial
  head (W3).
- It must fall back to serial below a size threshold measured in-run
  (decisions.md "Kernel selection").
- Two passes cost ~1.3-1.5× the serial work, so it only wins at ≥3-4
  threads on otherwise idle cores. With `caller_first` that is
  automatic: helpers that don't pick up count/fill chunks leave the
  caller doing the serial build.

**Where.** `seed/lookup.rs` (the builder), invoked from `engine/setup.rs`.

### 3.4 A hard memory bound: a fixed pool of 2T recycled buffers (M)

**Source.** Easel's work queue circulates exactly `2 × ncpus` blocks
(§1.2). The bound is structural, not computed: a reader cannot run ahead
by more than the free blocks, and buffers are never reallocated per
unit.

**Proposal.** Give the in-flight window in `sched` the same shape.

- Units, traceback groups and formatting jobs check out a buffer
  (decoded subject window, `UnitOut` vectors, format text) from a pool of
  ~2T per kind. They return it on commit.
- When the pool is empty, the producer (the caller, under
  `caller_first`) runs the head item itself instead of spawning.
- The `window` argument of `sched::ordered` (now `4 * run.threads`,
  `engine/prelim.rs:491`) becomes "buffers available". Memory then has a
  hard per-thread bound, independent of input shape, which is what the
  Anvil 2 GB/thread rule needs.

This complements `batch_pipelining.md`'s byte budget. The byte budget is
for frames; the buffer pool is for per-unit data.

**Identity.** Kept: scheduling only.

**Cost and risk.** Low-medium. Main risk: oversized buffers being kept
forever. Copy nhmmer's shrink rule (release a buffer that grew beyond k×
nominal, `nhmmer.c:1513-1532`).

**Where.** `engine/sched.rs` (pool type), per-worker `Scratch`, and the
`UnitOut` allocation sites in `engine/prelim.rs` / `engine/tback.rs`.

### 3.5 Streaming whole chromosomes in perf mode: reader-side carried warm-up (W2, M)

**Source.** nhmmer's reader cuts a long sequence into ~1 Mb blocks and
carries the tail into the next block (`nhmmer.c:1484-1550`). So memory is
O(2T × block), not O(chromosome).

**Proposal.** For perf-mode regions (plan T7, `query_region_axis.md`),
the region producer reads the chromosome as a stream:

- Region r's buffer is `[start_r - warmup, end_r)`, filled from the
  stream plus the carried tail of region r-1, where
  `warmup` = the longest subject length (`performance_mode.md` step 2).
- Regions come from the 2T buffer pool (§3.4). Regions are processed
  out of order on the pool and committed in order.

Unlike nhmmer, overlap hits are **not** de-duplicated heuristically:
blast-rs's warm-up only extends diagonals that reach the region, and
cross-region groups are carried exactly. Statistics must use the whole
sequence length (nhmmer's fixed-`W` normalisation lesson). BLAST's
length adjustment and search space are per query, so the region needs
the chromosome length *before* it reads to the end. Take it from the
`.fai` / FASTA index, or from a cheap first pass. LAST's `-H` re-reads
query files for exactly this reason (`lastal.cc:1716-1720`).

**Identity.** Kept: it is the existing exact region scheme, fed from a
stream. Flag: if the full sequence length is unavailable up front (stdin
input), the stream must be buffered whole. Fall back to that.

**Cost and risk.** Medium. It interacts with the perf-mode memory fix
still to be chosen (README decision 3). Carried groups still grow with
abundant families; this only removes the O(chromosome) sequence buffer.

**Where.** `query/layer.rs` (streaming reader), the region producer in
the planned `seed/stream.rs` / `engine/exec.rs`.

### 3.6 Shrinking claim sizes (W2, tails): confirms `unit_sizing.md`

hmmpgmd's 5000 → 1000 → one-per-thread schedule, with shrink points at
2/3 of the remaining work (§1.6), is a hand-tuned factoring rule. HMMER
added it to fix tails on a resident database, which is exactly blast-rs's
situation with an in-memory library.

`unit_sizing.md`'s measured `s = clamp(R/(c·P_eff), m, cap)` is strictly
better: c comes from the measured rate spread, m from the measured fixed
cost. Nothing new to build. This is outside evidence that the tail
problem is real, and that HMMER's fixed 1000-sequence blocks (hmmsearch)
were not considered enough for a resident database.

### 3.7 Persisted, mmapped library index, shared across processes (M; W1 set-up cost)

**Source.** LAST mmaps its index read-only (`VectorOrMmap.hh`). Threads
and concurrent processes share pages, and start-up costs nothing.

**Proposal.** This applies wherever blast-rs builds a per-library
structure that is reused across calls: the perf-mode library index by
`lut`-mer (`performance_mode.md` step 1), and decoded library sequences.

- Write it once next to the library, keyed by a content hash plus the
  parameters that shape it (`lut`, W, masking).
- mmap it from `Libraries`.
- Under MaskerAide's in-process model this mainly saves rebuild time
  per run. It saves RAM only if several MaskerAide processes run on one
  node, or `-pa` uses processes.

**Identity.** Kept: same data, different storage. Gate: compare the built
index with the mmapped one.

**Cost and risk.** Medium. Needs file-format versioning and invalidation.
Low priority unless profiles show index build time in the per-call cost.

**Where.** `db/` (index file format), `repeatmasker/` `Libraries`.

### 3.8 Lessons that confirm current choices (no new work)

- **Don't create threads or re-read inputs per query.** hmmsearch
  creates and joins threads, clones the profile and re-parses the whole
  database for **every query** (§1.1). hmmpgmd still spawns threads per
  query. Confirms: one pool per process, `Scratch` alive for the whole
  run, query kernels built once per setup and shared (`scheduling.md`).
- **Keep length-dependent state out of shared kernels.** HMMER clones the
  profile per thread *because* `ReconfigLength` writes per-target values
  into it. blast-rs's shared `SimdQuery`/`Profile` must stay immutable
  per setup. Per-subject quantities belong in `Scratch`.
- **A fused cascade per unit plus dynamic pull is enough when survivors
  are rare.** HMMER has no stage queues: MSV → Forward run on one thread
  per target, and the work skew is absorbed by pulling small blocks.
  RMBlast's profile is the same shape: 98% of ungapped extensions are
  discarded. That argues against a stage-separated task graph for the
  prelim stage (`pipeline_taskgraph.md`). The exception is SIMD lane fill
  for gapped waves, which wants many candidates per wave. That is a
  batching concern *inside* a unit, which `unit_sizing.md` already
  handles through the unit floor.
- **Per-(batch, volume) barriers cost efficiency.** LAST's `-i` mode
  (static chunks, join per batch) is documented as less efficient.
  Confirms `batch_pipelining.md`: overlap batch k+1's setup and prelim
  with batch k's traceback, and never put a barrier between batches.
- **Fixed cut points must be thread-count-independent.** nhmmer gets
  invariance over `--cpu ≥ 1` because the *reader* decides block
  boundaries. blast-rs goes further, since unit boundaries cannot change
  output at all (`unit_sizing.md` §1). Keep it that way. Never let a
  boundary decision feed an output-affecting heuristic like nhmmer's
  `RemoveDuplicates`.

### 3.9 Rejected: ideas that would change output

- **Query-local exact diagonal tables in default mode** (LAST's
  per-query `DiagonalTable`, `lastal.cc:691`). These would remove the
  DiagHash cross-subject dependence entirely, and with it speculation
  and replay.
  - `performance_mode.md` measured exact tracking as giving identical
    output on 670 captured calls (0.04% fewer ungapped extensions, no
    saved extension changed).
  - That is empirical, not a proof. BLAST's hash take-over can in
    principle forget a diagonal and produce an extra or a different
    extension.
  - **Cannot guarantee byte-identical output.** It is acceptable only
    as an opt-in non-identity mode, which the identical-output policy
    rules out as a default.
- **Overlap windows with post-hoc de-duplication** (nhmmer §1.5). Not
  exact: it changes results with window size and serial vs threaded.
  Rejected. blast-rs's warm-up and carried-group scheme is the exact
  replacement.

## 4. One-line answers to the brief's questions

| Question | HMMER 3.4 | LAST |
|---|---|---|
| Parallel unit | block of ≤1000 targets / ≤1 Mres (hmmsearch); ~1 Mb overlapping windows (nhmmer); shrinking index ranges (hmmpgmd) | one query (default); a static letter-balanced query chunk per thread (`-i`/volumes) |
| Distribution | one reader thread + mutex/condvar ring queue of 2·ncpus recycled blocks | mutex-guarded shared input stream (default); static split + recursive join (batch) |
| Determinism across thread counts | merge per-thread hit lists, sort by (sortkey, name, strand, start); RNG reseeded per region; Z applied post-merge. nhmmer: invariant over `--cpu ≥ 1`, not vs `--cpu 0` or block length | within-query order fixed by a total comparator (`strcmp` tie-break); cross-query order nondeterministic by default, input order under `-i` |
| Memory bound | 2·ncpus blocks in flight; all hits held to the end | mmapped shared index; one volume resident; per-thread scratch |
| Load balancing | dynamic pull of fixed blocks; hmmpgmd shrinks claims at 2/3 points | dynamic pull of single queries; none within a batch in `-i` mode |
| Filter cascade vs threads | whole cascade per target on one thread, no stage queues, SIMD (Farrar striping) inside each filter, P-value thresholds need no global state | seeding → gapless → gapped per query on one thread; `DiagonalTable` local per query strand |
| Intra-sequence parallelism | none, except nhmmer's long-target windows (heuristic dedup) | none ("single query sequences are not divided") |
