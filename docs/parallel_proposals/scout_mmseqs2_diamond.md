# Scout: how MMseqs2 and DIAMOND parallelise search, and what blast-rs can take

Agent-written, 2026-11-12, at blast-rs HEAD e1d6dec. This is a source read
only: nothing was built, run or benchmarked, and no blast-rs code changed.
Shallow clones were read at:

- MMseqs2 `d0185a2` (2026-11-11), in `~/rmfast-work/scout/MMseqs2`
- DIAMOND `51ee3ac` (2026-11-12), in `~/rmfast-work/scout/diamond`

Citations are `path:function` (with line numbers at those commits where it
helps).

## 0. Summary

- **Neither tool tries to match a serial reference whose result depends on
  processing order.** Both design their algorithms so that order does not
  matter: a total sort key at each phase boundary, and top-K sets chosen by
  a total comparator. blast-rs must reproduce BLAST's order-dependent state
  (the one-hit diagonal hash, word-finder history, the batch-size chain), so
  their designs cannot be copied wholesale. Their *techniques* carry over
  wherever BLAST's own semantics turn out to be order-free.
- **MMseqs2** is a chain of separate passes. Each pass reads a key-addressed
  database and writes a key-addressed database (prefilter → align →
  convertalis). Each pass is one OpenMP loop over **queries**
  (`schedule(dynamic, …)`), with per-thread output files. Determinism comes
  from **key-addressing**: results are indexed by query key, not by file
  order. The final TSV, however, is a concatenation of per-thread files, so
  **query order in `.m8` output depends on scheduling.** Memory is bounded by
  splitting the target (or query) database. The split count depends on the
  memory limit **and the thread count**, and target splits change
  `maxResListLen`, so **results can change with `--threads`/memory**. A
  single query gets one thread in the k-mer prefilter.
- **DIAMOND** (double indexing) partitions the **seed space**: seed key hash
  bits → `seedp` partitions, about 4 × threads × index chunks of them. Query
  and reference seed arrays are built per partition, hash-joined per
  partition, and stage-1/2 extension runs per partition from an atomic
  counter. Seed hits ("trace points") go to a hit buffer binned by query
  range, spilled to disk and loaded group by group with a background
  prefetch. They are then sorted, cut into query-boundary tasks of
  ≥ `min_task_trace_pts` hits and extended per query. Output goes through a
  reorder queue keyed by query number. Nested parallelism for huge queries
  uses a two-priority pool in which a waiting thread helps its own task set.
  Seed arrays are built at deterministic positions by **histogram +
  prefix-sum scatter**.
- **Top ideas for blast-rs, ranked** (§3 has the detail):
  1. Parallel, byte-identical **lookup build**: the histogram/prefix-sum
     scatter, or simply a parallel sort, since `Lookup::contiguous` already
     canonicalises by sorting `code<<32|pos`.
  2. An **order-free audit of the commit path**. `cmp_lists` is a total
     order (e-value, score, OID), so a hit-list heap of capacity K keeps the
     same *set* whatever the insertion order. Per-unit local top-K plus a
     merge would shrink commit work and bound per-unit memory. This needs a
     proof that no consumer depends on heap array order, and it must be
     gated off under order-dependent HSP filters.
  3. A **two-priority, help-while-waiting pool** for `rmblastn::call_in`:
     inner units of a running call take priority over starting a new call.
     This targets the heaviest RepeatMasker call (1.8× CPU at 8 threads).
  4. **"The finisher commits"** with a bounded ring, in place of a dedicated
     commit thread blocked on a channel. This complements `caller_first`.
  5. **Work-estimated task cutting** for traceback groups (DP cells, cut at
     list boundaries), as DIAMOND's `swipe_task_size` and
     `min_task_trace_pts` do.
  6. **Ordered write without a serial copy**: format into per-worker arenas,
     commit `(offset, len)` descriptors, `writev` in order (MMseqs2
     DBWriter's index/data split, made ordered).
  7. **Exact two-pass sizing** (count, then allocate) for memory admission
     under 2 GB/thread.
  8. **Guardrail**: no partition parameter may depend on threads or memory
     unless it is proven output-invariant. MMseqs2's split arithmetic shows
     what happens otherwise.

## 1. MMseqs2

### 1.1 Decomposition

**Shape.** A search is a shell workflow of separate binaries
(`data/workflow/blastn.sh`, `searchtargetprofile.sh`; driver
`src/workflow/Search.cpp`). Each module reads and writes an MMseqs2 DB: a
data file plus an index of `(key, offset, length)`. Parallelism exists
**only inside a module**. There is no pipelining between modules: each one
runs to completion before the next starts.

**Prefilter** (`src/prefiltering/Prefiltering.cpp`):

- `Prefiltering::runSplit` (l.757) chooses a target split or a query split.
  - In target split it builds a k-mer `IndexTable` for that target slice
    (`getIndexTable`).
  - Then it runs `#pragma omp parallel` with one `QueryMatcher` and
    `Sequence` per thread, built once and reused across queries.
  - Inside that is `#pragma omp for schedule(dynamic, 1)` over **query
    ids** (l.850).
  - Each iteration calls `QueryMatcher::matchQuery` on one query, which
    runs serially: k-mer generation, diagonal counting via
    `CacheFriendlyOperations` (radix-binned by diagonal for cache locality),
    then the ungapped diagonal score. Results go to
    `DBWriter::writeData(…, qKey, thread_idx)`.
- `localThreads = min(threads, querySize)` (l.807), so **a single query is
  searched by one thread**. There is no intra-query split.
- Splits run sequentially, one after another (`runSplit` per split). Target
  splits are merged by `mergeTargetSplits` (l.~420–530): a parallel loop
  over query ids with an atomic counter (`__sync_fetch_and_add`). Each step
  gathers that query's hits from every split file, sorts them by
  `hit_t::compareHitsByScoreAndId` and writes.

**Index build** (`src/prefiltering/IndexBuilder.cpp`, `IndexTable.h`):

- Pass 1 is a parallel `schedule(dynamic,100)` loop over target sequences
  that counts k-mers per cell with `__sync_fetch_and_add(&offsets[kmer],1)`
  (`IndexTable::addKmerCount`).
- Then a prefix sum.
- Pass 2 fills the table in parallel with an atomic per-cell cursor (l.340,
  396).
- Finally `IndexTable::sortDBSeqLists` sorts each cell's list in parallel
  by (seq id, position) **to restore a canonical order** that the racy fill
  destroyed.

**Ungapped prefilter** (`ungappedprefilter.cpp:runFilterOnCpu`, l.380–640)
is the only **target-parallel** CPU path:

- The query loop runs on every thread. Inside it,
  `#pragma omp for schedule(dynamic,1024) nowait` runs over **targets**.
- Each thread keeps a thread-local hit vector and truncates it to
  `maxResListLen` by `nth_element` (a per-thread top-K).
- An `omp critical` step concatenates the vectors. Then `omp master` runs
  `SORT_PARALLEL(…, compareHitsByScoreAndId)` and writes.
- There are barriers per query: this is good for few queries against a
  huge target, and bad for many tiny ones.

**Alignment** (`src/alignment/Alignment.cpp`, l.279–528): `omp parallel`,
then `omp for schedule(dynamic, 5)` over prefilter result entries (queries).
Every query's target list is aligned serially inside the iteration. Results
are sorted per query by `Matcher::compareHits` and written by key.

**Formatting** (`src/util/convertalignments.cpp`, l.331–852): `omp for
schedule(dynamic, 10)` over queries, into a `DBWriter`.

**Long sequences** (nucleotide search): `splitsequence` cuts query and
target into `maxSeqLen = 10000` pieces with `sequenceOverlap = 300`
(`src/util/splitsequence.cpp`, `Search.cpp:198`). The pieces are searched
as independent entries, and `offsetalignment` maps them back and
deduplicates. This is how MMseqs2 parallelises one long query. **It changes
results** relative to an unsplit search.

### 1.2 Determinism

- `DBWriter` (`src/commons/DBWriter.cpp`) has **one data file and one index
  file per thread**. `writeData` appends to the thread's file. At `close`,
  `mergeResults` concatenates the data files *in thread order*
  (`Concat::concatFiles`), rebases the offsets (`mergeIndex`) and **sorts
  the index by key** (`sortIndex`).
  - The DB therefore *reads* deterministically: by key.
  - Its byte layout does not: it depends on which thread ran which query.
  - `sortDatafileByIdOrder` (l.98) exists to rewrite a data file in key
    order when locality matters (used after target splits).
- Per-query results are deterministic, because one thread computes each
  query start to finish and the lists are sorted with total comparators
  (score, id).
- **The flat TSV from `convertalis` is not order-deterministic.**
  `resultWriter.close(true)` concatenates the per-thread data files, and the
  index (deleted for TSV output) was the only thing carrying key order. With
  `schedule(dynamic,10)`, which queries land in which thread's file depends
  on timing.
- **Results can depend on threads and memory.**
  - `estimateMemoryConsumption` (l.1100) includes
    `threads × (per-thread counting buffers)`.
  - `setupSplit` (l.288–410) derives the split count from it.
  - With target split and `split > 1`, `maxResListLen` becomes
    `maxResListLen/split + 4·sqrt(maxResListLen/split)` (l.393–396), an
    approximate per-split top-K.
  - When `-k 0`, the k-mer size is chosen from residues per split.
  - So different `--threads` or `--split-memory-limit` settings can change
    the prefilter output.

### 1.3 Memory bounding

- The split planner (`setupSplit`, `optimizeSplit`) is driven by a
  closed-form memory estimate: residues × 7 B, plus the index table, plus
  per-thread counting arrays sized from target-split residues. If 0.9 × the
  limit is exceeded, it moves to target split with more splits.
- Inter-module data lives on disk (the DB files). Memory per module is
  therefore one index slice plus per-thread workspaces.

### 1.4 Load balancing, small vs huge queries

- **Many small queries** are the design point: dynamic scheduling at grain
  1–10 queries, persistent per-thread matchers, no per-query allocation.
- **Few huge queries**: no intra-query parallelism in the k-mer prefilter or
  the alignment. The workarounds are (a) `ungappedprefilter`'s target-
  parallel inner loop with per-query barriers, and (b) splitting sequences
  into 10 kb pieces, which is not result-preserving.
- Residue-balanced domain cuts: `DBReader::decomposeDomainByAminoAcid`
  (`DBReader.cpp:1126`) cuts the entry range so that each part has about
  equal residues, not equal entries. MPI uses it for ranks, and the
  prefilter uses it for splits.
- Efficiency numbers: none are documented in the source tree. The README
  claims only "very good scalability".

## 2. DIAMOND

### 2.1 Decomposition

**Blocks.**

- `src/run/double_indexed.cpp:master_thread` (l.594) loops over **query
  blocks** of `-b` billion letters (default 2.0; `config.h:block_size()`).
- Inside, `run_query_iteration` loops over **reference blocks** of the same
  size and calls `run_ref_chunk` (l.105).
- Each (query block, ref block) pair is one complete search with phase
  barriers: histograms → seed search per shape → align. With more than one
  ref block, per-pair results go to temp files and are joined at the end
  (`join_blocks`).

**Seed search: the seed space is the parallel axis**
(`src/search/stage0.cpp:search_shape`).

- `seedp_bits(weight, threads, index_chunks)` (`search/setup.cpp:571`)
  gives about `threads × 4 × index_chunks` seed partitions (≥ 8 bits).
  Partitions are processed in `index_chunks` chunks (default 4) to bound
  memory.
- **Histogram pass.** `SeedHistogram` (`seed_array/seed_histogram.cpp`)
  enumerates seeds over `seqs.partition(threads)` sequence ranges and counts
  them per (sequence-range, seed-partition).
- **Scatter pass.** `SeedArray::SeedArray` (`seed_array_impl.h`) builds
  per-(sequence-range, partition) write cursors as prefix sums of the
  histogram (`build_iterators`). Each thread then writes its seeds through
  64-entry per-partition buffers (`BufferedWriter`). Within a partition,
  entries from range 0 precede range 1, and so on. **The layout is
  therefore the serial layout, whatever the thread count or timing.**
- **Join.** `seed_join_worker` claims partitions with
  `atomic<unsigned>::fetch_add` and runs a radix hash join of query and
  reference seeds for that partition (`util/algo/hash_join.h`).
- **Stage 1/2.** `search_worker` claims partitions the same way, runs
  `run_stage1` (`search/hamming/stage1_2.cpp`: SIMD Hamming/ungapped
  filters) and writes surviving hits to `HitBuffer::Writer`.

**Hit buffer** (`src/search/hit_buffer.h/.cpp`).

- Each writer thread has per-bin 64 KB buffers. A bin is a query-id range
  (`query_bins`, about threads/8). Full buffers are queued to disk writers,
  or kept in memory with `--trace-pt-membuf`.
- `plan_bin_groups(max_bytes)` groups consecutive bins up to
  `min(avail/2, trace_pt_fetch_size)`, where `avail` = `--memory-limit`
  (default 16 G) minus the blocks.
- `load()` reads the **next group on a background thread** (`load_worker_`)
  while the current group is being aligned.

**Align** (`src/align/align.cpp:align_queries`).

- For each loaded group:
  - `ips4o::parallel::sort` by `Hit::operator<`, which compares
    **query only**.
  - `make_partition` cuts tasks of ≥ `min_task_trace_pts` hits, extended to
    the next query boundary.
  - A `ThreadPool` whose default task is "task i" runs `align_worker`. The
    worker extends each query in the task and pushes the result to
    `output_sink->push(query, buf)`.
- Inside `Extension::extend`, `load_hits` (`align/load_hits.h:47`) re-sorts
  the query's hits by `Hit::CmpSubject`: (subject, query context, seed
  offset), a total order on distinct hits. So the unstable, query-only
  parallel sort does not leak into extension order.
- Target ranking uses `TargetScore::operator<`: score, then target id (also
  total).

**Nested parallelism for huge queries** (`util/parallel/thread_pool.h`;
`dp/swipe/swipe_wrapper.cpp:swipe_threads`, l.258–318).

- The pool has two priority queues plus a *default task range* (an atomic
  counter over task ids).
- `run_set(nullptr)` workers **pop queued tasks before claiming the next
  default item**.
- When one query's DP work is large, it creates a
  `ThreadPool::TaskSet(pool, priority 0)`. It enqueues swipe tasks of
  ≥ `swipe_task_size` DP cells (default 1e8,
  `query.length × target.cells`). Then `task_set.run()` makes the
  **waiting thread execute tasks from its own set** until the set is done:
  help-while-waiting, with no blocking.
- Idle workers drain those tasks before starting new queries.
- Results are spliced under a mutex in completion order and sorted
  afterwards.
- `--load-balancing target_parallel` instead runs queries one at a time,
  each with all threads.

### 2.2 Determinism

- Within a (query block, ref block) pair:
  - Seed arrays have deterministic layout (prefix-sum scatter).
  - Partition count depends on threads, but every seed maps to one
    partition and the join is exact.
  - Hit order inside a bin depends on thread timing, but it is erased by
    the per-query re-sort on a total key (`CmpSubject`).
  - Target ranking uses total comparators.
- Output order uses `ReorderQueue<TextBuffer*, OutputWriter>`
  (`util/data_structures/reorder_queue.h`), keyed by query number.
  - **No dedicated writer thread**: the thread that pushes item `next_`
    writes it, then drains any consecutive backlog. It writes outside the
    lock and takes the lock again to check for more.
  - The backlog is an **unbounded** `std::map` (only `max_size_` is
    tracked).
  - `--no-reorder` turns ordering off (used in clustering:
    `cluster/search.cpp:159`).
- Multi-ref-block join (`output/join_blocks.cpp`):
  - A per-query k-way heap merge over ref-block temp files with total
    comparators: `JoinRecord::cmp_evalue` / `cmp_score`, then `target_oid`.
  - Output is ordered through the legacy `TaskQueue`
    (`legacy/util/task_queue.h`), a **bounded ring of 3 × threads**.
    `get()` blocks a worker while `tail − head ≥ limit` (backpressure), and
    `push(n)` flushes when `n == head`, again on the finishing thread.
- **What is not invariant.** Block size `-b` and index chunks `-c` decide
  which sequences meet in one pass. Per-block frequency masking
  (`frequent_seeds.build`, per query-block × ref-block) and the join's
  per-block culling can then give different hits for different `-b`. Thread
  count, by the code paths above, does not.

### 2.3 Memory bounding

- `-b` (block letters) and `-c` (index chunks: the seed-partition range
  processed at once). Seed buffers are allocated **exactly** from the
  histogram (`SeedArray::alloc_buffer(hst, index_chunks)`, which uses
  `SeedHistogram::max_chunk_size`).
- Seed hits spill to `--tmpdir` and are loaded in memory-bounded bin groups
  (`plan_bin_groups`). `MEM_SCOPE` / `log_rss` instrumentation is
  everywhere.
- Align uses a per-worker `std::pmr::unsynchronized_pool_resource`, released
  per query (`align_worker`), so allocation stays thread-local and is
  recycled.

### 2.4 Load balancing, small vs huge queries

- **Many small queries**: the seed phase does not care about query count
  (seed-partition axis). The align phase uses tasks of
  ≥ `min_task_trace_pts` hits at query boundaries, which amortises per-task
  cost.
- **Few huge queries**:
  - The seed phase still splits (partitions are seed-space, not query
    space).
  - The align phase falls back on the nested TaskSet: swipe tasks cut by DP
    cells.
  - With `target_parallel` mode, a whole query uses every thread.
  - The query block may be length-sorted (`Block::length_sorted`, parallel
    ips4o) in some modes.
- Efficiency numbers: none in the source tree. The README cites the
  Nature Methods 2021 paper for cluster-scale throughput, not single-node
  thread efficiency.

## 3. Ideas for blast-rs, ranked

The ranking is by (weakness addressed × confidence it stays byte-identical)
÷ cost. "Identity" refers to docs/decisions.md's mandate: byte-identical to
single-thread BLAST at any thread count.

### 3.1 Parallel, order-canonical lookup build

- **Source.** DIAMOND `SeedHistogram` + `SeedArray` prefix-sum scatter.
  MMseqs2 `IndexTable` count → prefix sum → fill → `sortDBSeqLists`.
- **Weakness.** The serial lookup build per setup: per-setup serial work in
  perf mode and many small setups (0.5 efficiency), and the fixed cost of
  big RepeatMasker calls.
- **Identity.** **Yes, by construction.** `Lookup::contiguous` and
  `Lookup::discontiguous` (`src/seed/scan.rs:163, 219`) already gather
  `code<<32 | q_off` words and canonicalise with `sort_unstable`. Each key
  is unique (one offset per window), so any correct sort gives the same
  array.
  - Cheapest version: `windows()` per segment (or per fixed query slice) in
    parallel into per-slice vectors, concatenation, then `par_sort_unstable`
    or a parallel LSD radix sort.
  - DIAMOND-style version (no sort): histogram per (slice, high key bits),
    prefix sums, scatter. This reproduces the sorted order exactly when
    slices are taken in query order and each bucket is then sorted.
  - `Chains::new` (`src/seed/sparse.rs:20`) is a linear pass over sorted
    words. It can be done per key range in parallel: split at a code
    boundary, then concatenate `heads` with offsets and recompute `rank`
    (a prefix popcount).
  - The SmallNa overflow count (`cells`) is a reduction.
- **Cost/risk.** Low. Gate it with the existing lookup digests
  (`obs.lookup`). Only worth it above a size threshold (a 100–150 kb query
  has about 2–3 × 10⁵ words). Measure first with `BLAST_RS_TIMING=1`'s
  "lookup" phase.
- **Where.** `src/seed/scan.rs` (`Lookup::*`, `windows`),
  `src/seed/sparse.rs` (`Chains::new`), `src/engine/setup.rs:build_lookup`.
  It runs on the shared pool and inherits the caller-first rule (a 1-slice
  build never touches the pool).

### 3.2 Order-free audit of commit-side effects: per-unit top-K for hit-list heaps

- **Source.** MMseqs2 `runFilterOnCpu`: per-thread `nth_element` top-K,
  concatenation, sort by the total (score, id). DIAMOND: total comparators
  everywhere, and order fixed by sorting rather than by commit.
- **Weakness.** Serial commit work and memory held in the reorder window
  (prelim units' lists, traceback groups). This touches the heavy-call
  ceiling and the 2 GB/thread target.
- **Identity.** **Plausible but unproven; flag it.**
  - `cmp_lists` (`src/hits/list.rs:112`) is total: best e-value, then
    score, then OID.
  - For a capacity-K `HitHeap` fed distinct OIDs, the *set* kept after all
    updates is then the K best under that order, whatever the insertion
    order. A list outside a unit's local top-K can never enter the global
    top-K.
  - A unit could therefore return only its local top-K lists (bounded
    memory per unit), and the commit could merge them.
  - What must be proven before use:
    1. No consumer reads the heap's *array order*. BLAST's later sort may
       use an unstable `qsort` on equal keys, so check
       `Blast_HitListSortByEvalue`'s port.
    2. `evalue_cmp` is a total preorder, including NaN and ±∞ handling.
    3. The rule applies only when no order-dependent HSP filter runs before
       the heap: culling and best-hit (`hspfilter.rs`, `hits/merge.rs`'s
       split-query merges, where the same OID arrives in several pieces).
    4. RMBlast's settings (hitlist sizes per call).
  - Where (1)–(4) do not hold, ordered commit stays.
- **Cost/risk.** Medium (the proof is the work). It is a pure memory and
  serial-time win and composes with `caller_first`.
- **Where.** `src/hits/writers.rs` (`Writer::Collector`),
  `src/engine/prelim.rs` (unit result type), `src/engine/tback.rs:55–160`
  (`fin[qi].update`). Record the proof in decisions.md.

### 3.3 Two-priority, help-while-waiting pool for nested call/unit parallelism

- **Source.** DIAMOND `ThreadPool` + `TaskSet`
  (`util/parallel/thread_pool.h`; `swipe_wrapper.cpp:289`).
  - Workers pop queued (inner) tasks before claiming the next outer item.
  - A thread waiting for its inner set runs that set's tasks.
  - Inner tasks are cut by estimated work (`swipe_task_size` cells).
- **Weakness.** Many tiny calls run concurrently by MaskerAide gain nothing
  from in-call threads, and the heaviest RepeatMasker call (120 kb, about
  2 s) gets only 1.8× CPU at 8 threads.
  - With decision 1 (`rmblastn::call_in` on the caller's pool), the open
    question is priority. When the pool is busy with whole calls, a
    straggler call's units should be taken *before* new calls start, so the
    run's tail shrinks.
  - Rayon has no priorities: its local deques are LIFO, steals are FIFO,
    and `spawn_fifo` only changes local order.
- **Identity.** **Yes.** This is scheduling only. Output order is fixed by
  `caller_first` and the commit.
- **Cost/risk.** Medium.
  - Option (a): MaskerAide submits whole calls through a tiny outer queue
    (an atomic counter, as in DIAMOND's `default_task_`), and in-call units
    go to rayon. Idle workers then always find unit work in rayon before
    they return to the outer counter. Most of the effect, no custom pool.
  - Option (b): a custom two-level pool.
  - Risk: starvation of outer calls is harmless here, because outer calls
    are independent.
- **Where.** `src/repeatmasker/rmblastn.rs` (`call_in`), `engine::sched`
  (`caller_first`'s helper claim loop gets an "inner first" source). This
  extends scheduling.md §"one pool" and does not replace it.

### 3.4 "The finisher commits", with a bounded ring

- **Source.** DIAMOND `ReorderQueue::push` (the thread that completes the
  head item writes it and drains the backlog, writing outside the lock) and
  `TaskQueue` (a ring of 3 × threads; workers block on `tail − head ≥ limit`,
  which is backpressure).
- **Weakness.** Serial commit thread and output write. Today `sched::ordered`
  (`src/engine/sched.rs:16`) parks the calling thread on `mpsc::recv`, so
  commit only happens on that one thread, and the window is enforced by
  *not spawning*.
- **Identity.** **Yes.** Commits still happen in index order and under
  mutual exclusion. Only *which* thread runs them changes.
  - Caveat: `commit` closures that touch caller-thread-only state (the
    observer, `!Send` sinks) need `Send` plus a mutex.
  - `caller_first` (scheduling.md) already makes the caller do real work.
    Applied to the **output writer** (`TabularWriter`), this pattern lets
    whichever worker finishes item `head` write it, so no thread sits idle
    waiting for the head.
- **Cost/risk.** Low to medium. Keep the ring bounded (DIAMOND's
  unbounded `std::map` backlog is the counterexample).
- **Where.** `src/engine/sched.rs` (a `commit_by_finisher` variant), the
  `output::tabular` writer.

### 3.5 Cut traceback and formatting tasks by estimated work, at list boundaries

- **Source.** DIAMOND `make_partition` (tasks of ≥ `min_task_trace_pts`
  hits, cut at query boundaries) and the swipe tasks of ≥ `swipe_task_size`
  DP cells. MMseqs2 `decomposeDomainByAminoAcid` (cut by residues, not by
  entries).
- **Weakness.** The traceback tail (small_calls.md §2.2: "traceback … rarely
  parallelises (few lists)").
- **Identity.** **Yes**, if groups are applied in order and group
  boundaries cannot change results. That is the same argument as
  unit_sizing.md §1, and it needs a check for traceback (per-list
  independence, given the prelim heap is fixed).
- **Cost/risk.** Low. The estimate is Σ over HSPs of (query extent ×
  subject extent) or the prelim HSP count; neither is a data constant.
  This fits the kernel-selection rule (in-run measurement). One huge list
  remains one task. Splitting *within* a list needs BLAST's per-list order
  (HSP containment checks against already-traced HSPs), which DIAMOND does
  not face. Treat it as out of scope.
- **Where.** `src/engine/tback.rs:traceback_batch` (group formation),
  `src/traceback/list.rs`.

### 3.6 Ordered write without a serial copy

- **Source.** MMseqs2 `DBWriter`: per-thread data and an index of
  `(key, offset, len)`; the merge rewrites only the index. MMseqs2 fails to
  keep TSV order deterministic, so the transferable part is the descriptor
  idea, not its merge.
- **Weakness.** Serial output write.
- **Identity.** **Yes.** Bytes are produced by the same formatter and
  emitted in key order.
- **Design.** Each worker formats into its own arena. The commit records
  `(arena, offset, len)` per item in order. The writer issues `writev`, or
  copies in large blocks, in index order and recycles arenas once flushed.
  The serial part becomes about one syscall per many items instead of a
  memcpy of every byte through one thread.
- **Cost/risk.** Low. Only worth it if `BLAST_RS_TIMING`'s "output" phase
  shows up. Measure first.
- **Where.** `src/output/tabular.rs` (`TabularWriter`).

### 3.7 Exact two-pass sizing for memory admission

- **Source.** DIAMOND allocates seed buffers from the histogram's exact
  `max_chunk_size`. MMseqs2 counts k-mers before allocating the index.
  DIAMOND `plan_bin_groups` admits work by measured bytes.
- **Weakness.** The 2 GB/thread target. Perf-mode memory (decision 3). The
  batch_pipelining.md frame budget, which extrapolates per query base.
- **Identity.** **Yes.** Allocation size only.
- **Cost/risk.** Low where a cheap count exists: lookup words (§3.1's
  histogram gives it for free), unit subject bases, traceback list sizes.
  It replaces an estimate with a count where one is available. It is not a
  general fix for hash op-log growth (replay_cost.md removes that log
  instead).
- **Where.** The `batch_pipelining.md` admission budget,
  `unit_sizing.md`'s memory caps.

### 3.8 Guardrail: partition parameters must be invisible

- **Source (negative).** MMseqs2's split count depends on threads and
  memory, which in turn change `maxResListLen` (an approximate per-split
  top-K, `+4σ`) and the auto k-mer size. DIAMOND's `-b` and `-c` change
  which pairs meet per pass, and so per-block frequency masking.
- **For blast-rs.** Any parameter derived from threads, memory or in-run
  timing (unit size, window, partition count, admission budget) may only
  choose *how* work is cut, never *what* is computed. Every such parameter
  needs an invariance argument like unit_sizing.md §1, and the identity
  grid (threads × unit size) as a test. Add one line to plan.md M9's test
  list.

### 3.9 Considered and rejected (or deferred)

- **Seed-space partitioning (double indexing) for the word finder.**
  - BLAST's one-hit diagonal hash and word-finder decisions depend on the
    hit order within a subject scan (replay_cost.md §2). Hits would have to
    be materialised and re-sorted into scan order before a serial
    state-machine pass. That is decision 2's fallback (parallel scan,
    serial hash step, parallel rest), which blast-rs already has.
  - DIAMOND adds one detail worth reusing *if* that fallback is built:
    materialise hits as compact fixed-size records into per-thread,
    per-bin buffers keyed by (subject chunk), with a background prefetch of
    the next bin group.
  - Low priority otherwise.
- **Splitting a long query into overlapping pieces** (MMseqs2
  `splitsequence` + `offsetalignment`). **Changes output.** BLAST's own
  query splitting (`query::layer`) is the only identity-safe query split.
  Rejected.
- **Approximate per-split top-K** (MMseqs2 `maxResListLen/split + 4σ`).
  **Changes output.** Rejected. §3.2 is the exact version.
- **Batching many RepeatMasker calls into one multi-query search**
  (DIAMOND and MMseqs2 query blocks) to share pool start-up and amortise
  per-call cost. Not identity-safe without proof:
  - the batch-size chain;
  - diagonal-hash state shared across contexts of one batch;
  - per-query hit lists and e-values in one batch compared with separate
    calls.

  Decision 1 (caller pool) plus §3.3 gets most of the benefit without it.
  Deferred.
- **MMseqs2's per-thread output files with key-sorted index.** Not
  order-deterministic for flat output (§1.2). Rejected as a model. Only §3.6
  takes its descriptor idea.
- **MMseqs2's cache-binned diagonal counting** (`CacheFriendlyOperations`).
  A single-thread speed idea, not threading. The array diagonal could use
  it in the post-feature speed pass. The hash's bucket layout is
  semantically visible (replay_cost.md), so it is not usable there.

## 4. Where this lands relative to the existing proposals

| idea | relation |
|---|---|
| 3.1 parallel lookup build | new. Removes a per-setup serial phase that batch_pipelining.md overlaps but does not shrink |
| 3.2 per-unit top-K | new. Needs a decisions.md proof. Shrinks the commit and per-unit memory |
| 3.3 two-priority pool | refines scheduling.md (one pool, caller-pool API) for the straggler-call case |
| 3.4 finisher commits | complements scheduling.md's `caller_first`, mainly for the output writer |
| 3.5 work-cut traceback groups | extends unit_sizing.md's rule to traceback |
| 3.6 descriptor write | new, small. Only if output shows in timing |
| 3.7 exact sizing | feeds batch_pipelining.md and unit_sizing.md budgets |
| 3.8 guardrail | a test and doc rule for M9 |
