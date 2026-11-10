# How BLAST+ 2.17 blastn uses threads (research for M9)

Written 2026-11-10 as input to blastn_plan.md "M9. Threads". It describes
what BLAST does and what that teaches us; it does not redesign M9.

Sources: stock 2.17.0 tree (`~/rmfast-work/ref/blastsrc_full/.../c++/src`).
SeqDB comes from the RMBlast tree (`~/rmfast-work/build/rmblast-instr/c++/src`),
which has the same engine. Tags: **[src]** = read from source,
**[meas]** = measured on the workstation (i7-12700H, 6P+8E cores / 20
logical, `nice -n 10`, stock binaries, `-outfmt 6`).

## 0. Short answer

BLAST's threading is fork/join around a serial, batch-by-batch driver.
Inside a batch only two loops run in parallel: the preliminary search
(one work unit = one subject OID) and the traceback (one work unit = one
subject OID with hits). Everything else runs on the main thread, and the
batches never overlap. That includes query reading, masking, the lookup
table build, split-query chunk setup, the sort and merge of the HSP
stream, the reduction of per-thread results, Seq-align conversion, sequence
prefetch and formatting. Scaling is good when one batch holds a lot of
prelim work spread over many subjects. It is poor with few subjects (the
unit is a whole OID), big queries (serial setup per batch or chunk), many
cheap batches (barriers, serial tails), and in `-subject` mode (forced to
1 thread).

## 1. Work units per stage

### Driver: `-mt_mode` (app/blast/blastn_app.cpp `CBlastnApp::Run`)  [src]
- **0 (default, "auto").** The search goes split-by-query only if the
  database has fewer bases than `max_db_size` *and* the query **file**
  is larger than `min_q_size` (`s_GetMT1Cutoffs`): 150 Mb / 1.5 MB if
  `word_size < 10`, else 6 Gb / 10 MB, so even the blastn task (word 11)
  gets the megablast cutoffs. Otherwise it splits by database.
- **2, split by database** (`x_RunMTBySplitDB`). One process-wide query
  loop. `CBlastInput::GetNextSeqBatch` reads a batch, `CLocalBlast::Run`
  searches it with N threads, the formatter prints it, then the next batch
  starts. Batch size (`CBatchSizeMixer`): 5000 bases first, then derived
  from the previous batch's `good_init_extends` (a serial chain), capped
  at `SplitQuery_GetChunkSize − 1000` (1 Mb blastn, 5 Mb (dc-)megablast).
- **1, split by query** (`x_RunMTBySplitQuery`, api/blast_node.cpp,
  blastn_node.cpp). `CBlastNodeInputReader::GetQueryBatch` cuts the FASTA
  text into chunks of `GetQueryBatchSize(program)` letters (100 000
  blastn, 500 000 dc-megablast, 5 000 000 megablast). Each chunk becomes
  a `CBlastnNode` thread running a **complete single-threaded blastn**
  (own options, `InitializeSubject`, batch loop and mixer, lookup tables,
  formatting into a string stream). The master runs at most N nodes and
  writes their output in chunk order.
- `-subject`: `CMTArgs::x_ExtractAlgorithmOptions` resets `num_threads`
  to 1 with a warning (SB-635), so subject mode never uses threads.

### Preliminary stage (seed → ungapped → prelim gapped)  [src]
- `CBlastPrelimSearch::x_LaunchMultiThreadedSearch` (prelim_stage.cpp)
  creates N new `CPrelimSearchThread`s **for every batch**, and for every
  split-query chunk, then joins them all. That join is a barrier.
- Each thread runs the whole `Blast_RunPreliminarySearchWithInterrupt` →
  `BLAST_PreliminarySearchEngine` (core/blast_engine.c), which pulls
  subjects from a shared iterator: `BlastSeqSrcIteratorNext` →
  `s_SeqDbGetNextChunk` → `CSeqDBImpl::GetNextOIDChunk` (an OID range).
  In MT mode `x_FillSeqBuffer` sizes it to about
  `min(1 GiB, largest db file) / (4·N)` bases, roughly 16·N chunks for a
  single volume: dynamic self-scheduling over OID ranges.
- **The atomic work unit is a whole subject.** Its 5 Mb sub-chunks
  (`s_GetNextSubjectChunk`, `MAX_DBSEQ_LEN`), word finding, ungapped
  extension, prelim gapped scoring (`s_BlastSearchEngineCore`) and HSP
  cleanup all run in the one thread that drew it.
- Split-query (a batch longer than the chunk size, `CQuerySplitter`):
  chunks run **one after another**. Each chunk has a serial setup
  (`SplitQuery_CreateChunkData`, a new lookup table) and its own thread
  launch and join. After it, `BlastHSPStreamMerge` merges it into the
  batch stream on the main thread.

### Traceback  [src]
- `Blast_RunTracebackSearchWithInterrupt` → `BLAST_ComputeTraceback_MT`
  (core/blast_traceback.c):
  1. Serial: `BlastHSPStreamClose` sorts and flattens the stream, then
     `BlastHSPStreamToHSPStreamResultsBatch` regroups it **by subject
     OID** (blast_hspstream_mt_utils.c).
  2. Parallel: `#pragma omp parallel for schedule(guided)` over the
     per-OID batches. The thread count is `min(N, #subjects with hits)`.
  3. Serial: `SThreadLocalDataArrayConsolidateResults` concatenates the
     per-thread results. Then come the TBack writer pipes, the
     (RMBlast) masklevel step, `s_FilterBlastResults`,
     `Blast_HSPResultsSortByEvalue` and `s_BlastPruneExtraHits`.
- `CBlastTracebackSearch::Run` (traceback_stage.cpp) then runs on the
  main thread: `LocalBlastResults2SeqAlign` builds ASN.1 Seq-align objects
  for every HSP, and `BlastBuildSearchResultSet` the result set.

### Formatting  [src]
- Main thread only, after the batch's search (`x_RunMTBySplitDB` loop):
  `BlastFormatter_PreFetchSequenceData` loads subject ids and ranges into
  the object-manager scope, then one `PrintOneResultSet` per query.
  Nothing overlaps the next batch's search.

## 2. Shared vs per-thread state  [src]

| Object | Prelim | Traceback |
|---|---|---|
| Query `BLAST_SequenceBlk`, lookup table, `BlastScoreBlk`, options memento | shared, read-only | shared, read-only (`gap_align->sbp` points at the shared sbp) |
| `BlastQueryInfo` | per-thread copy (`BlastQueryInfoDup`, "TSan warnings") | per-thread copy (`SThreadLocalDataArraySetup`) |
| BlastSeqSrc handle | per-thread (`BlastSeqSrcCopy` → `datap->clone()`) over **one shared `CSeqDB`** (mmap'd files) | same |
| Diagonal table / DiagHash (`aux_struct->ewp`), offset pairs, init hitlist, gap_align, score/ext/hit params | per thread, allocated once per batch, **kept across all subjects that thread draws** | gap_align per thread |
| HSP results (hit lists, heaps) | **one shared `BlastHSPStream`**, every write under one mutex | per-thread `BlastHSPResults`, merged afterwards |
| Diagnostics | thread-local, merged once at the end (`Blast_DiagnosticsUpdate`) | – |
| SeqDB sequence buffers | per thread (`m_CachedSeqs[cacheID]`; `x_GetCacheID` maps the thread id under a shared_mutex) | same |

Synchronisation points:
- `BlastHSPStreamWrite` (core/blast_hspstream.c) takes `x_lock` (a
  `CFastMutex`, `Blast_CMT_LOCKInit`) **once per subject with hits**. It
  runs the whole writer under the lock: `s_BlastHSPCollectorRun` splits
  the list per query, does a `calloc(num_queries)` and the heap inserts.
- `CSeqDBImpl::GetNextOIDChunk` takes the atlas `CMutex` once per OID
  chunk, and fills that thread's sequence buffer while holding it.
- `#pragma omp critical` in traceback (error flags, genetic code).
- Barriers: prelim thread join (per batch, per split chunk), end of the
  OMP loop, and the batch loop itself.
- One unlocked read of the shared results (`hit_params->low_score`, only
  with `low_score_perc`).

The per-thread diagonal state that persists across subjects is the root
of BLAST's thread-dependent output (blastn_plan.md design rules; DiagHash
reuse, seed_order.md §6). Which subjects a thread sees, and in what
order, depends on the dynamic OID-chunk schedule.

## 3. Serial phases and their size

Per batch (or split chunk), main thread [src]: (1) read and parse the
queries (object manager), DUST/lower-case masking, score block and
Karlin–Altschul setup; (2) lookup table build (`LookupTableWrapInit_MT`;
its `num_threads` is used only by the mapper's hash table); (3) prelim
threads create/run/join; (4) stream close, sort, group by OID; (5) OMP
traceback, then consolidate/filter/sort/prune; (6) Seq-align conversion,
prefetch, formatting; (7) batch-size update, then the next batch.

Measured (CPU-use timelines sampled from `/proc/<pid>/task/*/stat` every
0.1 s) [meas]:
- `ecoli.fa` (4.7 Mb, 1 query) vs `db/bact` (4 subjects, 20 Mb),
  megablast, 8 threads: ~0.4 s at 1 core (setup, lookup table), ~0.5 s
  at about 2 cores (prelim has only 4 OIDs of very different lengths),
  ~0.2 s at 1 core (traceback, formatting). Serial plus starved phases
  fill about 70% of the wall time.
- `16S_q.fa` (3 queries) vs the 16S database (27 618 subjects), blastn,
  8 threads: about 8 cores from the first sample to the end, with a short
  tail. The serial part is negligible.
- `reads150.fa` (1013 × 150 bp) vs 16S, megablast, 8 threads: about 7.8
  cores during the prelim stage. Each batch boundary shows a dip and a
  thread teardown, about 10 batches in total.

## 4. Scaling measurements [meas]

All outputs were byte-identical to `-num_threads 1` in these cases (`cmp`).

| Case | t1 wall | t2 | t4 | t8 | t8 speedup | user CPU t1 → t8 |
|---|---|---|---|---|---|---|
| 16S_q.fa vs 16S db, blastn | 8.52 | 4.56 | 2.95 | 1.75 | 4.9× | 8.3 → 10.6 s |
| 110 16S seqs vs 16S db, megablast, mts 50 | 83.3 | – | 24.1 | 13.3 | 6.3× | 82.4 → 98.7 s |
| 1013 × 150 bp reads vs 16S db, megablast, mts 5 | 44.3 | – | – | 8.8 | 5.0× | 44.3 → 56.9 s |
| ecoli.fa (4.7 Mb) vs bact (4 seqs), megablast | 1.81 | 1.66 | 1.31 | 1.28 | 1.4× | 1.6 → 1.6 s |
| paeru_6M.fa (6.4 Mb) vs bact, megablast | 1.71 | 1.53 | 1.40 | 1.32 | 1.3× | 1.4 → 1.5 s |
| reads150, `-mt_mode 1`, 8 threads | – | – | – | 43.9 | 1.0× | 87.3 s (2 cores busy) |
| ecoli, `-mt_mode 1`, 8 threads | – | – | – | 2.11 | 0.86× | 3.2 s |

Notes:
- **Many subjects, heavy prelim stage:** 5–6× at 8 threads. User CPU
  rises 20–30%. Part of that is the hybrid CPU: P-core SMT siblings,
  E-cores, lower turbo. Part may be shared cache and memory bandwidth. We
  did not separate the two.
- **Few subjects or one big query:** almost no gain. The OID unit caps
  parallelism at the number of subjects that have work, and
  setup/traceback/format stay serial.
- **`-mt_mode 1` is worse than useless here.** Both query sets fit in one
  5 Mb megablast node chunk, so one single-threaded node runs. The master
  (`CBlastMasterNode::Processing`, looped in `x_RunMTBySplitQuery`) blocks
  only while `IsFull()`; after input EOF it **busy-spins** (87 s user for
  44 s of work). With more input each node has its own batch chain, so
  batch composition (lookup table type, DiagHash use, mixer history)
  depends on the mode [src]; identical output to mode 0 is not guaranteed
  (inferred, multi-node case not tested).

## 5. Why it scales poorly (ranked)

1. **Coarse, unsplittable work unit in both parallel loops: the subject
   OID.** One 6 Mb genome is one unit; its 5 Mb sub-chunks are walked by
   one thread. Databases with few long sequences (genomes, assemblies,
   the gator/RepeatMasker case) get about `#subjects` parallelism at most,
   plus a long-tail imbalance. [src + meas: bact]
2. **Amdahl serial fraction per batch.** Query setup, DUST, the lookup
   table build (large for multi-Mb queries), the HSP-stream sort,
   consolidation, Seq-align (ASN.1 object) conversion and formatting all
   run on the main thread. No batch overlaps another, so every batch pays
   them in full. [src + meas: ecoli timeline]
3. **Fork/join per batch, and per split-query chunk.** Threads are
   created and destroyed for every prelim run. Split-query chunks of one
   big query run one after another, each with its own setup and barrier.
   The adaptive batch chain starts at 5000 bases, so a run with many small
   queries pays for many barriers and tails. [src + meas: reads150 dips]
4. **One global lock on hit saving.** Every subject with HSPs takes the
   stream mutex and does per-query splitting and heap work inside it.
   That costs little when hits are rare, but it serialises
   hit-dense workloads (many queries × many similar subjects). Not
   isolated in our measurements. [src]
5. **Duplication and blunt heuristics.** `-mt_mode 1` copies the whole
   search per node; each prelim thread owns a diagonal structure sized to
   the concatenated query (not a limit at our sizes: 59–65 MB at 8
   threads). Mode choice looks at file and database size; the prelim
   thread count ignores the subject count. [src + meas]

## 6. Lessons for blast-rs M9

Avoid:
- **The subject OID as the smallest unit.** M9's (batch or chunk,
  subject-chunk) unit is right. Split long subjects at the 5 Mb chunk
  boundaries BLAST already uses (diagonal state already resets there,
  seed_order.md). Then a 4-genome database still feeds many threads.
- **Diagonal state that lives with the thread.** BLAST's per-thread `ewp`
  carries history across whatever subjects the scheduler hands it; that
  is the source of thread-dependent output. Keep M9's rule: the state is
  rebuilt from a defined per-unit start (DiagHash speculation) and never
  inherited from a worker.
- **A serial main thread between stages.** Pipeline them: batch k's
  traceback and formatting run while batch k+1 seeds (M9 step 1); format
  a query as soon as its reduction is final; build the lookup table in
  parallel (or the FM-index once per run); go from HSP straight to output
  row, with no Seq-align-like intermediate.
- **Thread creation per batch.** Use one rayon pool for the whole run.
- **A global mutex around hit saving.** Use per-worker results and a
  deterministic per-query reduction (M9 step 4), as BLAST's own traceback
  does (`SThreadLocalDataArrayConsolidateResults`).
- **mt_mode=1-style duplication** (a separate search, database handle and
  lookup per worker) and busy-wait coordination.
- Dropping threads in subject mode: BLAST forces 1. blast-rs can thread
  `-subject` like a database.

Worth copying:
- **Shared read-only query, lookup table and score block; per-thread
  scratch** (gap_align, offset buffers, DP rows), as M9 already plans.
- **Self-scheduled OID ranges sized by bases, not by count**
  (`x_FillSeqBuffer`): dynamic, cheap to hand out, cache friendly.
  Steal finer units (subject chunks) for the tail.
- **Thread-local diagnostics merged once at the end**
  (`Blast_RunPreliminarySearchWithInterrupt`). Counters that the serial
  chain needs (`good_init_extends` for `CBatchSizeMixer`) are sums, which
  are order independent, so they can be reduced exactly.
- **Grouping traceback by subject** (one sequence fetch serves every
  query's HSP lists) with guided scheduling.
- **Order-independent final ordering.** The sort by e-value and the
  pruning after consolidation (`Blast_HSPResultsSortByEvalue`,
  `s_BlastPruneExtraHits`) are why BLAST's output is mostly independent
  of thread scheduling. Our total order (e-value, score, OID) must
  include every tie-break BLAST's sort uses, and the prelim heap must not
  prune in arrival order where BLAST would not.

Measurement method: sample each task's utime+stime in `/proc/<pid>/task/*/stat`
every 0.1 s; this gives the per-phase core-use timeline the M9 gate asks for.
