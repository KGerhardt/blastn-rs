# Scout: how BLAST derivatives parallelise BLAST (HS-BLASTN, Magic-BLAST, mpiBLAST)

Agent-written, 2026-11-12. Research only: no blast-rs source, test or build
changes, nothing built or benchmarked. It complements
`docs/research/blast_threading_research.md` (NCBI BLAST+ 2.17's own
threading), which it does not repeat.

## Sources

The source trees were cloned or downloaded to `~/rmfast-work/scout/` (WSL ext4).

| Tool | Source read | Notes |
|---|---|---|
| HS-BLASTN | `queries/hs-blastn-src/v0.0.5/sources/` (github.com/chenying2016/queries, HEAD af24b20, 2020-08) | v0.0.5 is the published version, which claims MegaBLAST output. The top-level tree is a later MECAT-based rewrite whose README says it "no longer pursue[s] producing the same results as BLASTN". Only v0.0.5 is analysed. |
| Magic-BLAST | `magicblast_src/ncbi-magicblast-1.7.2-src/` (NCBI FTP `blast/executables/magicblast/LATEST`) | `github.com/ncbi/magicblast` contains only docs, paper scripts and tools, not source. The 2.17 BLAST tree has `api/magicblast*.cpp` and the core mapper but not `app/magicblast/`, so the 1.7.2 source tarball was used. |
| mpiBLAST | `mpifast/` (github.com/jbreitbart/mpifast, HEAD de4337b, 2017) | mpiBLAST 1.6.0 (Virginia Tech) with MPI communication changes. It bundles a **patched NCBI C toolkit (blastall 2.2.20)** in `mpifast/ncbi/`. The suggested `carlosvdq/mpiblast` does not exist. mpiBLAST was never ported to BLAST+. |
| ParaBLAST, ScalaBLAST | not read | No source was found in a short search. They use the same two axes (query or database segmentation) and are not analysed further. |

Web check: the mpiBLAST papers (Darling, Carey & Feng 2003, ClusterWorld; Lin
et al. SC08) describe database segmentation. A later summary says "exact
e-value statistics" arrived in mpiBLAST 1.4. The code below is how that works.

Short paths in citations: `hs/` = `queries/hs-blastn-src/v0.0.5/sources/`,
`mb/` = `magicblast_src/ncbi-magicblast-1.7.2-src/c++/src/`, `mpi/` =
`mpifast/`.

## 0. Summary

- **Magic-BLAST** uses the **query axis with whole, independent searches**.
  N threads each pull a query batch under a mutex and run a complete
  single-threaded `CMagicBlast` search over the whole database. Each writes
  its output under a second mutex **in completion order**. There is no
  shared state between threads except the mmap'd database. The design works
  because the mapper has no e-values, length adjustment or `max_target_seqs`
  across subjects: the score cutoff is `a + b·read_length`. **Output order is
  nondeterministic at >1 thread**, and the batch size depends on the thread
  count.
- **HS-BLASTN v0.0.5** uses the **query axis with static partitioning and a
  shared FM-index**. Per batch (≤ 8000·N queries / 40 Mb·N), the queries are
  split into N contiguous equal-count ranges and one pthread runs per range,
  created and joined per batch. Output is flushed in thread order, so it stays
  in query order. The interesting part is not the threading. HS-BLASTN has **no
  diagonal table at all**: seeds are located with the FMD-index, then
  **sorted by (context, subject, 5 Mb block, diagonal, q_off)** and extended
  with a per-diagonal `last_qoff`. Results equal MegaBLAST's only "up to
  ordering of ties". The authors verify with `sort | diff`.
- **mpiBLAST** uses the **database axis plus query segments, across
  processes**. The unit is (query, database fragment). E-values are kept
  exact by **overriding each fragment's database totals with the global
  ones** (total length and sequence count from `mpiformatdb`'s spec file).
  For blastn those totals are the only database-wide input to the
  statistics. Hit lists are pruned **per fragment** to `hitlist_size`,
  traceback runs per fragment, and the master merge-sorts by (e-value, bit
  score, fragment id) and truncates. That is identical to serial BLAST only
  when prelim pruning does not bind and no ties fall across fragments.
  Culling-type filters are not handled.
- **For blast-rs:** none of the three gives byte-identical output at every
  thread count by construction. Three ideas are worth taking, all exact:
  1. Prune each unit's hit lists locally to `prelim_hitlist_size` under the
     total order (§4.1), to save memory and commit time.
  2. Treat the statistics as setup constants, which settles the
     effective-search-space question (§4.2).
  3. Reduce the batch-size chain's counter as a commutative sum (§4.5).

  Two more are exact only under proven conditions: HS-BLASTN's
  sort-by-diagonal seed kernel (§4.3), and Magic-BLAST-style duplicated
  subject scans per query slice for single-unit setups (§4.4). §5 lists
  the anti-patterns.

## 1. Magic-BLAST 1.7.2

### 1.1 Decomposition [src]
- `mb/app/magicblast/magicblast_app.cpp:413-451`:
  `batch_size = GetQueryBatchSize(eMapper)` = **50 000 000 bases**
  (`mb/algo/blast/blastinput/blast_input_aux.cpp`, `case eMapper`). Without
  database word counting (`-lookup_db_filter` off),
  `batch_size = MAX(batch_size / num_threads, 5000000)`. At most 500 000
  reads per batch (`BATCH_NUM_SEQS`). N `CMagicBlastThread`s are started
  once and joined at the end. There is one pool for the run, with no barrier
  per batch.
- `mb/app/magicblast/magicblast_thread.cpp` `Main()`: loop
  { lock `input_mutex` (l.113) → `GetNextSeqBatch`; build a **fresh
  `CSearchDatabase` / `CLocalDbAdapter` per batch** with
  `GetSeqDb()->SetNumberOfThreads(1, true)` (l.155); `CMagicBlast(...).RunEx()`
  (l.170) runs `CBlastPrelimSearch` with 1 thread; format into a private
  `ostringstream`; lock `output_mutex` (l.229) and append }.
- The **unit is a query batch × the whole database**. The database is scanned
  once per batch per thread. Total subject-scan work = (query bases / batch
  size) × database size, so it grows with N whenever batch_size is divided
  by N. The comment at app l.422 says this is a deliberate trade: "when not
  counting words in the database, processing smaller batches is faster".
- The only intra-search threading in the mapper core is the database word
  count used to filter query words (`-lookup_db_filter`):
  `mb/algo/blast/core/blast_nalookup.c:1827-1905`
  `s_NaHashLookupScanSubjectForWordCounts`. It is
  `#pragma omp parallel for schedule(dynamic,1)` over threads that draw OIDs
  under `omp critical`. Each thread fills its own saturating `Uint1` count
  array, and the arrays are merged by `min(a+b, max_word_count)`.
  Saturating addition of non-negative counts is associative and commutative,
  so **the merge is order-independent and exact**. In the app this runs with
  `num_threads = 1` per search thread.

### 1.2 Order- and statistics-dependent parts
- **Statistics:** none across subjects. `mb/algo/blast/core/blast_setup.c:743-751`:
  "Mapping does not need length correction" sets `eff_searchsp = db_length`
  and returns. The read cutoff is
  `(cutoff_score_fun[0] + cutoff_score_fun[1]·query_len)/100`
  (`hspfilter_mapper.c:4758-4761`). No result depends on the database totals.
- **Hit lists / pruning:** the mapper writer (`hspfilter_mapper.c`) keeps the
  best alignments and pairs per read. It is per query and independent of
  other reads.
- **Diagonal state:** `JumperNaWordFinder` (`na_ungapped.c:1930`) uses its own
  per-context `last_diag/last_pos` filter, reset per subject. Word hits are
  bucketed by `q_off / divisor` (l.2048) and a bucket is extended when full
  (l.2076). Flush timing therefore depends on the batch's composition, and a
  read whose hits fall into two buckets can see its extensions in a different
  order. Whether that can change a read's alignments (through the
  containment checks in `BlastNaExtendJumper`) was not established
  (inferred, not tested).
- **Subject chunks:** for reads < 110 bp the chunk overlap is 1.5× the
  longest read (`blast_engine.c:462`). It depends on the batch.

### 1.3 Identity, memory, balance
- **Output equals 1-thread output?** The record set is per read, and probably
  equal as long as per-read results do not depend on batch composition (see
  1.2). The **record order is not equal**: it is completion order under
  `output_mutex`. Batch boundaries also change with N (`50 Mb / N`), so
  per-read independence is exactly what thread-count independence rests on.
  NCBI does not claim identical output across thread counts.
- **Memory:** each thread holds its own lookup table for its batch (5–50 Mb
  of reads), plus its own SeqDB handle and buffers. The database is mmap'd
  and shared.
- **Load balance:** dynamic, pulling one batch at a time. The tail is one
  batch.

## 2. HS-BLASTN v0.0.5

### 2.1 Decomposition [src]
- `hs/align.h` `process_one_query_file`: `while GetQueryBatch(nts) > 0`
  { `pthread_create` × N (l.54), join × N, then `sws[i]->FlushResults` **in
  thread order** (l.65) }. Threads are created and torn down per batch.
- `hs/query_info.h:78-79`: batch ≤ `8000·N` queries and ≤ `40 Mb·N` bases.
- `hs/thread_structure.h:133` `SetupThreadQueries`: **static** split of the
  batch into N contiguous ranges of equal query **count**, not bases.
- Each `SearchWorker::Go` (`hs/search_worker.cpp:255`) runs the whole pipeline
  on its range: mask → setup → FM seeding → prelim → traceback → format into a
  private buffer.
- Shared and read-only: the FMD-index of the database (both strands; BWT and
  a suffix array sampled every 8: `hs/index.h:100 kSaIntv = 8`), `DbInfo`
  (packed database), options. Per thread: DUST or WindowMasker objects
  (`ThreadCommonDataNew`), allocator, gapped aligner, interval tree.

### 2.2 How it replaces BLAST's order-dependent parts
- **No subject scan, no diagonal table.** `PrelimSearchStage`
  (`hs/prelim_search.cpp:568`) collects every seed (exact 11+-mers located
  through the index), then `std::sort` by `SeedCmpContextGiBlockDiagQoff`
  (l.136): context → subject → 5 Mb block → diagonal → q_off.
  `OneContextOneSubjectBlockUngappedExtension` (l.365) walks one diagonal at
  a time and skips a seed whose `q_off < last_qoff` (the end of the last
  extension on that diagonal). That is the one-hit megablast "already
  extended" rule as a pure function of the sorted seed list. No state
  crosses subjects, so the result cannot depend on scheduling.
- **5 Mb subject chunks reproduced as data.** `BuildOneSubjectTmpSeed`
  (l.196-263) assigns each seed to BLAST's `MAX_DBSEQ_LEN` block (overlap
  100). It **duplicates** seeds in a block's first `overlap − word` bases
  into the previous block, and drops seeds that run past a block end unless
  they match. This is BLAST's chunk overlap, re-derived per seed.
- **Gapped stage:** per (context, subject block), the ungapped hits are
  qsorted by score with full tie-breaks (`score_compare_match`: score,
  s_off, len, q_off) and then filtered for containment through an interval
  tree (l.425-478). The process order is a total order that does not depend
  on how hits arrived.
- **Statistics:** `SearchWorker::BLAST_GapAlignSetup` (`search_worker.cpp:53`)
  computes effective lengths per thread from the **whole database's**
  `GetDbLength()` / `GetNumSeqs()`. The length adjustment is per context, so
  a query subset gets the same values as the full batch.
- **Hit lists:** `max_target_seqs` is applied at output
  (`result_format.cpp:1126`, `min(num_sbjs, hitlist_size)`), per query.
  Default 500 subjects.

### 2.3 Identity, memory, balance
- **Claim** (`v0.0.5/how_to_verify_HS-BLASTN_produce_same_results_as_MegaBLAST.txt`):
  "same results as MegaBLAST", except that alignments with identical e-value
  and bit score may be printed in a different order. Verification is
  `sort | diff` of outfmt 6 on their two query sets against hg38. That is
  identity of the **record set** on a test corpus, not byte identity. It
  cannot catch BLAST's lossy DiagHash cell takeover (`docs/spec/seed_order.md`
  §6, plan.md M9: real in one-hit hash mode), nor `max_target_seqs` prelim
  pruning effects. The sort-based model is the "ideal diagonal" semantics.
  BLAST matches it only where its diagonal structure loses nothing.
- **Memory:** the index is shared. From the source constants it is about
  2n bytes of sampled suffix array plus n/2 bytes of BWT for a database of n
  bases, both strands (hg38: around 8 GB in all; derived, not measured).
  Per-thread state is small. All seeds of a thread's query range are
  materialised and sorted.
- **Load balance:** static by count. A thread with long or repetitive
  queries sets the batch time, and every batch ends in a barrier.

## 3. mpiBLAST 1.6.0 (mpifast)

### 3.1 Decomposition [src]
- `mpiformatdb` splits the database into F fragments. Each is an ordinary
  `formatdb` volume set. It also writes a **database spec file** with the
  global total length and sequence count (`mpi/src/mpiformatdb.cpp:816`,
  read back by `MpiBlast::ReadDBSpecs`, `mpi/src/mpiblast.cpp:1893-1906`).
- Super-master → masters (partitions) → workers (README, "hierarchical
  scheduling"). Queries go to masters in segments of `--query-segment-size`
  (default 5).
- **Unit = (query, fragment).** `BlastJob::getAssignment`
  (`mpi/src/blastjob.cpp:78-160`), called on `WORKER_IDLE`
  (`mpiblast_scheduler.cpp:160-260`): give the idle worker the **least
  distributed unassigned fragment it already holds**. Otherwise tell it to
  copy the least distributed uncopied fragment (rate-limited by
  `concurrent_accesses`). Otherwise `DO_NOTHING` or move on to the next
  query. This is dynamic, locality-first self-scheduling.
- Each worker runs the patched blastall (`mpi/src/blast_hooks.c`
  `runBLASTPIO`) on its fragment and sends records (e-value, bit score,
  sizes, `frag_id`) to the master. The alignments themselves go through
  parallel I/O.

### 3.2 Statistics: how e-values stay exact [src]
- The patched toolkit adds `calculate_statistics_and_exit`,
  `query_adjustments[]`, `effective_db_lengths[]` and `current_queryI` to
  `BLAST_OptionsBlk` (`mpi/ncbi/tools/blastdef.h:1204-1207`).
- Default (`parallel_evalue_adjust = 1`, `mpiblast_util.cpp:93`): the master
  broadcasts `global_db_len` and `global_dbseq_num`
  (`blast_wrapper.cpp:218-231`). In `BLASTSetUpSearch` every worker
  overwrites `search->dblen` / `search->dbseq_num`
  (`mpi/ncbi/tools/blast.c:5098-5102`) and the `readdb_get_totals` result
  used for the average subject length (l.5435-5438) with the globals. The
  length adjustment, effective search space and cutoffs are then computed
  per query exactly as for the whole database.
- Alternative (`--use-evalue-dryrun` → `parallel_evalue_adjust = 0`): the
  master runs a stats-only pass (`COLLECT_STATS_MODE`:
  `calculate_statistics_and_exit = TRUE`, which skips word finding,
  blast.c:5529-5559) on the whole database. It broadcasts per-query
  `query_adjustments` and `effective_db_lengths` (`blast_wrapper.cpp:233-257`).
  `--fast-evalue-approximation` copies query 0's values to every query,
  which is **explicitly approximate**.
- The same reasoning holds for BLAST+ 2.17: `BLAST_CalcEffLengths`
  (`core/blast_setup.c:708-842`) reads only `db_length` (or the `-dbsize`
  override), `dbseq_num`, the context length and the Karlin–Altschul
  parameters. **For blastn, (total bases, sequence count) is the complete
  database-wide statistics input.** blast-rs mirrors it in
  `scoring::params::SearchSpace { db_length, num_seqs, … }`
  (`src/scoring/params.rs:72-86`, `eff_lengths` l.334).

### 3.3 Hit-list pruning and merging [src]
- Each worker keeps `hitlist_size = MAX(descriptions, alignments)`
  (`blast_hooks.c:600`) **per fragment**, and runs traceback per fragment.
- The master merges: `mergeSeqAlignResults` (`mpiblast.cpp:805-840`) and
  `QueryOutput::AddOutputRecords` / `PruneOutputList`
  (`mpiblast_writer.cpp:790-845`) order by `OutputRecordCmp`
  (`pio_intercept.cpp:967-985`): e-value ascending, bit score descending,
  then **frag_id descending**. The merged list is truncated to `_max_size`.
- **When this is not serial BLAST's output:**
  1. **Prelim pruning.** With BLAST+ semantics (`GetPrelimHitlistSize`,
     `core/blast_hits.c:44-70`; blast-rs `hits::writers::Writer::new`) a
     subject can be in some fragment's prelim top-K and outside the global
     prelim top-K. After traceback it can outrank a globally kept subject.
     The union of per-fragment results then differs from serial BLAST's.
     The fix is to merge the **prelim** heaps before traceback; mpiBLAST
     merges after traceback.
  2. **Ties.** Equal (e-value, bit score) across fragments are ordered by
     fragment id, not by BLAST's OID tie-break.
  3. **Culling, best-hit and similar writers** carry state across subjects.
     Per-fragment application followed by a merge is not the serial filter.
  4. Per-fragment process state (diagonal arrays, word-finder history) starts
     fresh at each fragment. This is harmless in blastall 2.2.20, but it would
     matter for BLAST+'s DiagHash.

  So mpiBLAST's output is exact **as long as no query has more passing
  subjects than the prelim list size, there are no cross-fragment ties and
  no culling is used**. Its e-values are always exact (default mode).

### 3.4 Memory, balance
- Memory per worker is one or a few fragments (local disk or
  `--use-virtual-frags` in RAM) plus that fragment's lookup and query data.
  This was the source of mpiBLAST's "superlinear" speedups: the fragments
  fit in cache.
- Balance comes from many fragments and dynamic assignment. The README's own
  trade-off: more fragments balance better but cost more overhead per
  (query, fragment) unit.

## 4. Ideas for blast-rs, ranked

Weaknesses (from the brief): **W1** many tiny calls, **W2** many small setups
/ perf mode, **W3** the heaviest call's 1.8× CPU at 8 threads, **W4** serial
phases, **W5** BLAST's batch-size chain, **W6** statistics and effective
search space, **W7** memory (2 GB/thread).

### 4.1 Unit-local prelim top-K pruning before commit (mpiBLAST, done right)
- **What:** a unit's results go into per-query `HitHeap`s of size
  `prelim_hitlist_size` (the same `HitHeap`, `src/hits/list.rs:127-202`)
  before they reach the sequencer. The commit then inserts only the lists
  that survived, still in OID order, into the setup's real `Writer`.
- **Why it is exact:** `cmp_lists` (`list.rs:112-122`: best e-value, then
  top HSP score, then OID) is a strict total order, and a list's key depends
  only on that subject. The replace-the-root heap keeps the top-K of
  everything it has seen. A list cut from a unit's local top-K has K better
  lists in that unit alone, so the global heap would have discarded it too.
  This is the step mpiBLAST misses (§3.3 item 1): merge at the **prelim**
  key, never after traceback.
- **Conditions:** only for `Writer::Collector`. Culling and best-hit writers
  (`hits/writers.rs:14-29`) depend on order and stay unpruned. **Verify
  first:** the heap's internal `Vec` layout depends on what was inserted. If
  any consumer reads `lists` in heap order without a full re-sort, pruning
  changes output. Check the traceback grouping in `engine::tback`, then gate
  with the chaos schedule and the thread grid.
- **Addresses:** W7 (memory held by the speculation window: units with
  thousands of hit subjects, e.g. 16S or many reads, shrink to K lists per
  query), W4 (less commit work on the caller thread), W3 a little.
- **Cost / risk:** small (a few dozen lines, in `engine::prelim::run_unit`'s
  output plus the commit in `engine::sched`). Low risk once the layout check
  is done. Byte-identical: **yes**, under the conditions above.

### 4.2 Statistics are setup constants: make that structural (mpiBLAST §3.2)
- **What:** a setup computes `SearchSpace`, the length adjustments and the
  cutoffs once, before any unit runs. Units receive them read-only, inside the
  `Arc` frame (scheduling.md) and never touch database totals. Add a debug
  assertion that no unit-side code reaches `SeqDb` totals. `rmblastn::call_in`
  (T5) could also accept an explicit `SearchSpace` override (= `-dbsize` /
  NSEQ). That lets a caller search a slice of a library with whole-library
  statistics, which is mpiBLAST's trick, safely.
- **Answer to the brief's open question:** database segmentation keeps
  e-values exact by **broadcasting (total length, sequence count)**. For
  blastn and rmblastn nothing else in the statistics is database-wide.
  Pruning stays exact only with a prelim-key merge (4.1). Within one blast-rs
  process, units already share the setup's statistics, so W6 is **not a
  threading problem** in blast-rs. It would become one only if a run were
  split into separate searches (per volume, per process, per library slice).
- **Addresses:** W6 (closes it), and T5 / MaskerAide flexibility.
- **Cost / risk:** small. Byte-identical: **yes**, because these are BLAST's
  own inputs. Where: `engine::setup`, `scoring::params`, `repeatmasker::rmblastn`.

### 4.3 HS-BLASTN's sorted-seed, per-diagonal kernel as an alternative unit kernel
- **What:** for a unit, collect the scanner's (or the FM-index's) seed hits.
  Sort them by (context, subject, chunk, diagonal, q_off), and run the
  extension rule per diagonal with a scalar `last` instead of a diagonal
  table. It needs no per-thread diagonal array sized to the concatenated
  query (59–65 MB at 8 threads in BLAST, blast_threading_research.md §5), no
  table clear per unit, and it can cut units anywhere, because a unit is just
  a seed range.
- **Where it can be exact:**
  - **Array mode (one-hit and two-hit)**, if the sort reproduces the
    per-diagonal processing order. Within one diagonal, scan order (s_off
    ascending) equals q_off ascending. The kernel must also keep BLAST's
    cross-context diagonal coupling in concatenated coordinates (plan.md M9
    coupling table, two-hit window across context boundaries). HS-BLASTN
    sorts by context first, which **drops that coupling**. blast-rs would
    sort by concatenated diagonal instead.
  - **Two-hit hash setups:** exact by replay_cost.md Theorem D (decisions do
    not depend on layout).
  - **One-hit hash setups: NOT exact.** BLAST's stale-cell takeover loses
    information (plan.md M9). An "ideal" diagonal answers differently there.
    Use it only with the existing replay validation, or not at all.
  - The ungapped hits must then reach the gapped stage in BLAST's order:
    `s_BlastInitHitListSort` / the wave scheduler input, with every
    tie-break.
- **Addresses:** W3 and the T6 few-unit cases (cut points are free), W7 (no
  diagonal arrays), W1 (no per-call table allocation and clear).
- **Cost / risk:** medium to high. It is a second word-finder path, so per
  the one-engine rule it would have to be a kernel *selected by input
  properties* inside `extend::ungapped`, not a parallel engine. It is
  gated by T0-style assertion mode against the table kernel. Overlaps the
  M8 and FM-index seeding work (docs/research/seed_fm_findings.md).
  Byte-identical: **yes for array and two-hit hash** (to prove and gate),
  **no for one-hit hash** without validation.

### 4.4 Duplicated cheap subject scans per query slice for single-unit setups (Magic-BLAST's axis, kept exact)
- **What:** when a setup is one unit because the library is tiny (small_calls.md:
  five of nine RepeatMasker libraries, 144/216 alu calls), parallelise on
  the query instead. Each helper scans the **whole** tiny library, but its
  seeds are restricted to a slice of query contexts or regions. The
  per-query reductions then partition naturally. Magic-BLAST shows the
  price is one extra subject scan per slice, which is negligible when the
  library is ≤ 1 Mb and the query is 100+ kb.
- **Exactness:**
  - Slices on **context boundaries**: exact for array and exact setups in
    one-hit mode. An extension stops at a context's end, so a level stored in
    context A cannot suppress a seed in context B on the same concatenated
    diagonal (B's s_off is past A's end).
  - **Two-hit**: the window couples contexts. Each slice needs the previous
    `window` of state (query_region_axis.md's warm-up).
  - **Hash** (every RepeatMasker call, since 90–150 kb concatenated > 8000):
    bucket layout couples contexts, so the slices must be validated by the
    T3 replay.
  - A slice inside one query (one 60 kb fragment, two strands → two
    contexts) needs query_region_axis.md's regions with warm-up.

  This proposal adds no new mechanism to those documents. Its point is that
  the duplicated scan is cheap in exactly the W1 regime.
- **Addresses:** W1, W2, partly W3.
- **Cost / risk:** medium, with most of the machinery already designed in
  query_region_axis.md / T7. Byte-identical: **yes with validation**. Never
  re-batch the queries the way Magic-BLAST does: batch composition sets the
  lookup type and diagonal mode.

### 4.5 Commutative reduction of the batch-size chain's counter (Magic-BLAST's word-count merge, BLAST's diagnostics)
- **What:** `CBatchSizeMixer` needs only batch k's total
  `good_init_extends`, a sum. Units report their counts, and the next batch's
  boundary is fixed when every unit of batch k has **finished**, in any
  order, rather than when the last one **commits** in order
  (batch_pipelining.md).
- **Exactness:** a sum is order independent. A speculative hash unit's count
  is final only after validation, so the early boundary applies only when
  all of batch k's units are array/exact or validated; otherwise wait for
  the commit. This follows Magic-BLAST's saturating `min(a+b, max)` merge
  (`blast_nalookup.c:1905`).
- **Addresses:** W5 (shorter chain latency), W4.
- **Cost / risk:** small. Gain is modest (it moves the boundary earlier only
  by the commit lag). Byte-identical: **yes**. Where: `query::batch`,
  `engine::run_on`, `engine::sched`.

### 4.6 Locality-first claiming (mpiBLAST `getAssignment`)
- **What:** when a helper claims, prefer the next unit of the subject range
  it decoded last (a warm decoded window, decode_ranges.md) or of the frame
  it already holds. Only then take the globally next unit.
- **Addresses:** W7 (fewer live decoded windows), cache behaviour on long
  subjects.
- **Cost / risk:** small, scheduling only. Byte-identical: **yes** (claim
  order never affects output in blast-rs). Low priority: it is worth
  measuring only after T6.

## 5. Patterns not to copy

| Pattern | Seen in | Why not |
|---|---|---|
| Output written in completion order | Magic-BLAST (`output_mutex`) | breaks byte identity; blast-rs's sequencer already avoids it |
| Batch size divided by thread count | Magic-BLAST (`50 Mb / N`) | batch composition then depends on N; in BLAST semantics batches decide the lookup type and diagonal mode |
| Static equal-count query split, threads created per batch | HS-BLASTN | tail imbalance plus a barrier per batch; blast-rs has one pool and caller-first claiming |
| Traceback per segment, then merge and truncate | mpiBLAST | not serial BLAST once prelim pruning binds (§3.3); merge at the prelim key (4.1) |
| Tie-break by segment id | mpiBLAST | must be BLAST's OID tie-break (`cmp_lists`) |
| Approximate statistics shortcuts | mpiBLAST `--fast-evalue-approximation` | changes e-values |
| Ideal-diagonal semantics everywhere | HS-BLASTN | differs from BLAST's one-hit DiagHash takeover |
| Verifying with `sort \| diff` on a test set | HS-BLASTN | hides order and tie differences; blast-rs gates on bytes |

## 6. What was not done

- Nothing was built or run. Three things are inferred, not tested: Magic-BLAST's
  per-read independence of batch composition (§1.2), the HS-BLASTN index
  size (§2.3), and the condition that the heap layout does not leak (§4.1).
- ParaBLAST and ScalaBLAST source was not examined.
- mpiBLAST's base is the C toolkit (blastall 2.2.20), not BLAST+. Its
  statistics mechanism maps one-to-one onto BLAST+'s `BLAST_CalcEffLengths`
  inputs. Its pruning analysis uses BLAST+'s prelim hit list semantics,
  because that is what blast-rs reproduces.
