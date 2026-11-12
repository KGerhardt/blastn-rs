# M9 proposal: the search as a task graph

Proposal, 2026-11-12. Lens: the pipeline (stages, units, ordered commits,
SIMD waves). Where a plain data-parallel split is simpler, this proposal
uses it and says so. Written against the target tree (docs/reorg_moves.md
§1.5, architecture_audit.md §3): `engine/{mod,target,setup,prelim,tback,
observer,select}.rs`, `hits/*`, `extend/gapped/{prelim,lanes,waves}.rs`,
`traceback/*`, `seed/{lookup,scan}.rs`. Current-code citations are
`file:line` at 44a0d4b. `engine.rs` = `src/blastn/engine.rs`. Code that the
legacy removal deletes is cited as `44a0d4b:path`.

Nothing here was measured for this proposal (no builds, per the brief).
Every scaling figure is an estimate with its reasoning. §11 lists the
measurements that would settle them, done single-threaded before any
threading code is written.

## 0. Summary

- **Execution model.** One run is a DAG of *units* on one shared
  work-stealing pool (rayon). Results come back through *ordered commits*:
  a small reorder buffer per stream, applied by whichever thread finishes
  the unit at the head. Every order-sensitive step (heap updates, chunk
  merges, observer events, output) runs in BLAST's order on the commit
  side. Every order-free step (seeding, extension, DP, traceback, row
  formatting) runs on any thread. No thread ever blocks waiting for
  another.
- **Cross-unit state.** Three things carry state from one unit to the next:
  1. the diagonal **offset**: a prefix sum, computed ahead;
  2. the **DiagHash** cell population: speculation plus a validated serial
     scan, as blastn_plan.md M9 proposes, with a measured recompute count;
  3. the **batch chain**, `CBatchSizeMixer`: serial across batches,
     pipelined so that batch k's gapped, traceback and output fill the
     cores while batch k+1 seeds.
- **SIMD lanes.** The wave schedulers (`gapped::run_subjects_waves`,
  `traceback::traceback_waves`) stay per worker over a *wave group* of
  independent lists. Groups are sized from the measured round occupancy,
  not from the thread count. Few-list cases get lanes from (a) splitting a
  list into groups that cannot interact, along its long axis, and (b)
  speculative DP for one dominant list.
- **Outer callers (MaskerAide).** `rmblastn::call` runs inline on the
  caller's thread by default, so N concurrent calls are N single-threaded
  searches. That is already the most efficient split for RepeatMasker.
  Optionally, calls share one pool, so idle workers steal units from
  calls still running; that only helps at the tail of a run. The library
  index lives in `Libraries` and is shared across calls.
- **Perf mode.** Region streaming becomes the unit for whole-sequence
  queries, fed by the planned **streaming library seeder** (library indexed
  once; query words streamed past it; no query table).

## 1. Stage inventory (current code → target unit)

| # | Stage | Current site | Order coupling | Target unit (module) |
|---|---|---|---|---|
| S0 | Read queries, masks, ids | `query_layer::read_for`, `engine.rs:707` | none per record | per record, streamed ahead (`query/`) |
| S1 | Batch boundary | `take_batch`, `batcher.next(saved_total)` `engine.rs:768,1069` | **serial chain**: needs batch k's saved-extension total | serial, on the commit side |
| S2 | Setup: `derive_batch`, split-query chunks, lookup build | `engine.rs:776-800`, `build_lookup` `engine.rs:1278` | none between the chunk setups of a split batch | one task per setup (`engine/setup.rs`) |
| S3 | Seed + ungapped, per subject chunk | group phase A `engine.rs:865-998`; `WordFinder::hit` `ungapped.rs:751` | diagonal state across chunks: offset (`ungapped.rs:648`) and DiagHash cells (`ungapped.rs:463`) | **prelim unit** = (setup, OID range of chunks) (`engine/prelim.rs`) |
| S4 | Prelim gapped, per chunk (waves across a group) | phase B `engine.rs:1001-1020`; `gapped.rs:1357` | the `Replay` chain inside one chunk's list (`gapped.rs:1136`) | **wave group** of chunk lists (`extend/gapped/waves.rs`) |
| S5 | Chunk merge + per-subject tail (purge, prelim e-values, reap, ungapped re-eval) | `engine.rs:1022-1053`, `merge_subject_chunk` `gapped.rs:1579` | the subject's chunks in chunk order | per subject, after its last chunk's S4 |
| S6 | Prelim hit saving (`Writer::write`, heaps) | `engine.rs:1054`, `Writer` `engine.rs:515` | heap in OID order; observer order | **ordered commit** per setup |
| S7 | Split-query merge | `stream_merge` `engine.rs:1066` | chunk order | ordered commit per batch |
| S8 | Traceback jobs (OID asc, query desc) | `engine.rs:1078-1159`; `traceback_waves` `traceback.rs:1172` | `TbReplay` chain inside one list (`traceback.rs:1330`); `fin[qi].update` in job order `engine.rs:1128,1156` | **tback wave group** (`engine/tback.rs`) + ordered commit |
| S9 | Per-query finish: `tback_pipe`, `filter_list`, sort, truncate | `engine.rs:1164-1182` | inside one query only | per query (data-parallel) |
| S10 | Format + write | `sink`, `TabularWriter::batch` | output in query order | format per query in parallel; one ordered writer |

Observer callbacks (`Observer` `engine.rs:225`: `lookup`, `chunk`,
`gapped`, `prelim`, `traced`) fire only from the commit side, in today's
order (§7).

## 2. The task graph

```
                 ┌──────── batch chain (serial, cheap) ────────┐
 S0 records ──▶ S1 batch k ──▶ S2 setups(k) ──▶ S3/S4 prelim units(k) ──▶ C_prelim(k) ──▶ S7 ──▶ S8 tback groups(k) ──▶ C_tb(k) ──▶ S9 per query ──▶ S10 writer
                     ▲                              │ saved-ext counts (sum, order-free)
                     └──── S1 batch k+1 ◀───────────┘   (released when all S3 of k are done, before S4/S5)
```

- **Edges are data, not barriers.** Batch k+1's setup waits for the *sum*
  of batch k's saved ungapped extensions, i.e. for its S3 units, not for
  S4–S10. So k's gapped stage, traceback and output overlap k+1's
  seeding. This is blastn_plan.md M9 step 1, made explicit by splitting
  today's group (phases A+B, `engine.rs:865-1055`) into an S3 task and an
  S4 task.
- **After a split batch** the next size is `batcher.next(0)`
  (`engine.rs:1069`), so the chain moves on at once.
- **Perf mode** has no chain: every query is its own batch
  (`engine.rs:756`) and the batch size never feeds back. Its queries
  pipeline freely; there is a memory window (§6).

### 2.1 Units and their sizes

| Unit | Contents | Size rule (adaptive, decisions.md "Kernel selection") |
|---|---|---|
| prelim unit | one setup × a run of consecutive subject chunks (OID order) | target `B_u` bases of subject, with ≥ `M` chunks that have seeds. `B_u` comes from total work / (8 × threads), clamped to [1 chunk, 64 MB] (the current `GROUP_BYTES`, `engine.rs:861`). Self-scheduled like SeqDB's OID chunks (blast_threading_research.md §1). |
| sub-chunk region | one setup × one 5 Mb subject chunk × a subject range plus warm-up | only where diagonal state is history-free (Array, Exact; §3.1), and only when chunks are too few for the threads |
| wave group | the chunk lists (S4) or (oid, query) lists (S8) from ≥1 prelim units | enough concurrent lists that ≥ x% of rounds run on lanes; x and the group size come from `WAVE_COUNTS`/`TB_WAVE_COUNTS` (`gapped.rs:1333`, `traceback.rs:1163`) measured in this run |
| list group | one (query, subject chunk) list cut into groups that can't interact along its long axis | §5.2 |
| query region (perf mode) | one strand region of one whole query, plus warm-up | `REGION` = 1 Mb in `44a0d4b:src/perf.rs:254`, adaptive |
| query finish | one query's lists | always one task per query (or per run of small queries) |

Units are claimed by bases, not by subject count, so 4 genomes and 20 k 16S
genes both cut into ~8×threads pieces.

## 3. Ordering-sensitive state

| State | Where | Treatment | Exact because |
|---|---|---|---|
| `WordFinder.offset` | `ungapped.rs:648-668`: `offset += s_len + window` per chunk, all state cleared when `offset ≥ i32::MAX/4` | prefix sum over the setup's chunk lengths, computed serially before the units start (O(#chunks)). Each unit starts at its own `(offset, cleared?)` | the update depends only on chunk lengths |
| Diag **array** (query ≤ 8000, `ungapped.rs:600-613`) | `last_hit`/`flag`/`hit_len` from earlier chunks | **no carry**: each unit starts with a zeroed array at its prefix offset | after `offset += s_len + window`, every older entry fails `s_off_pos < last_hit`, has `s_end_pos > last_hit + window`, and fails the neighbour test `off_s_end ≥ s_a` (`ungapped.rs:779-812`). An old `flag`, when set, only takes the same branch. **Must be proven in a gate** (§10 T3), not assumed |
| Diag **hash** (query > 8000; every RepeatMasker call, since a 60 kb fragment's two strands are 120 kb) | the cell population per bucket (`DiagHash2::insert`, `ungapped.rs:463`) | **speculation + serial validation** (§3.2) | blastn_plan.md M9 "DiagHash speculation" |
| `Exact` diags (perf mode) | cleared per chunk (`ungapped.rs:648-668`) | no carry | no carry by construction |
| Two-hit coupling across context boundaries | inside one scan | stays inside the unit | the unit holds the whole query batch |
| Batch boundaries | `Batcher` (`batch.rs`) | serial chain on the commit side (§2) | `saved_total` is an integer sum, order-free |
| Prelim heaps / `Writer` | `HitHeap::update` `engine.rs:412` | ordered commit in OID order | the same calls in the same order as single-threaded; nothing relies on tie-break arguments |
| Subject-chunk merge | `merge_subject_chunk` | per subject, chunks in order | the same calls |
| Split-query merge | `stream_merge` | ordered by chunk index | the same calls |
| Traceback final heaps | `fin[qi].update` in job order | ordered commit in (OID asc, query desc) order (`engine.rs:1085`) | the same calls |
| Counters (`WAVE_COUNTS`, `SEEDER_COUNTS`, …) | relaxed atomics | unchanged | sums only; never in the output |

Rule: **every non-commutative fold runs on the commit side in today's
order, with today's code.** Parallel code only computes the fold's inputs.
That is what makes identity hold by construction rather than by argument,
and it keeps `hits/*` single-threaded code.

### 3.1 Sub-chunk regions (default mode)

A 5 Mb chunk can be split into regions `[a, b)`. Each region scans from
`a − warm` with an empty table. Only seeds whose diagonal can reach `a`
are extended in the warm-up (the perf-mode trick,
`44a0d4b:src/perf.rs` header). `warm` is the largest ungapped extension
reach plus the window: about one query context length + `window`, which is
small for reads and large for long queries.

This is valid only for **Array and Exact** state. In **Hash** mode the
chain layout inside a chunk depends on every earlier insert, so a
mid-chunk restart is not exact. Hash-mode chunks stay whole units, and the
long-axis list groups (§5.2) supply the parallelism instead.

### 3.2 DiagHash speculation

1. Each prelim unit runs with an unbounded pool of stale "old" cells per
   bucket. At a chunk start every older cell is stale and interchangeable
   (blastn_plan.md M9). The run never pushes a cell; it records `u_b`, the
   number of old cells it took, for each of the 512 buckets.
2. A **serial validator** on the commit side keeps the true `L_b`, the
   cell count per bucket. It starts at 0 at every setup start and at every
   offset clear.
   - If `u_b ≤ L_b` in every bucket, the unit's result is exact and `L`
     is unchanged (an exact run pushes nothing).
   - Otherwise the unit is **recomputed** with the true chain state.
     Recomputation adds the pushes it makes to `L`.
3. The validator costs O(512) per chunk. Recomputes form a serial chain
   (unit i's `L` waits on i−1's recompute), so they sit on the critical
   path.
4. Mitigations:
   - **(a)** The first unit after a reset runs exact directly, since `L`
     is known to be 0.
   - **(b)** A unit is **pre-run exact** whenever the validator already
     knows its `L` when it is scheduled (common once `L` saturates).
   - **(c)** Scheduling prefers the oldest unvalidated unit.
5. **Risk:** if `u_b` behaves like an i.i.d. count per bucket, `L_b`
   tracks a running maximum, so a new unit beats it in *some* bucket with
   probability ~512/k after k units. Hundreds of early units would then be
   recomputed serially. In one-hit mode cells go stale almost at once
   (threshold `window + delta + 1`, `ungapped.rs:868`), so `u_b` is
   probably a small, quickly saturating number. **This is the first thing
   to measure (§11 M1).** If it is bad, the fallback is that Hash-mode
   setups run their S3 units in order on one thread, at 0.5 ns/base +
   seeds, while S4–S10 stay parallel. S3 is 5–60% of the CPU time
   depending on the task (profile.md: ~60% ungapped + seeding in
   rmblastn), so this fallback would cap rmblastn's in-call scaling near
   1.6× (rmblastn calls still scale through the outer caller, §8).

## 4. Critical path and Amdahl, per workload

Notation: `T1` = single-thread time; `s` = serial fraction at 1 thread.
Estimates assume no SMT and enough memory bandwidth unless stated.

| Workload | Units that carry it | Critical path | Serial remainder | Est. ×8 | Est. ×64 |
|---|---|---|---|---|---|
| **(1) RepeatMasker rmblastn calls** (60 kb × few, library of 10³–10⁴ consensi, Hash mode), outer parallel | one call per caller thread (MaskerAide `-pa`, `stream_batches` in `rmpr/src/rmfast.rs:1147`, calls inline at `:801`) | the longest call, ~3 s (profile.md median, RMBlast) | per call: none across calls; run tail ≈ one call | 7.5–7.8 | 55–60 (memory bandwidth; thousands of calls/genome make the tail ≪ 1%) |
| (1') one call, in-call threads | prelim units over library OID ranges | Hash validator + recomputes; lookup build of 120 kb (ms); commit | 3–10% (setup, validator, commit, final per query) | 5–6 | 10–15 (a 3 s call has only ~50 ms per thread at 64) |
| **(2) many subjects** (16S, 27 k; blastn or megablast, few queries) | prelim units by bases; tback groups by OID | one batch: S3 span + Hash validation (megablast batches > 8000 bp) | lookup build, validator, per-query finish, write: < 2% | 7.3–7.7 | 40–55 (limit: validator chain if recomputes are frequent, else bandwidth) |
| **(3a) few huge subjects, reads** (2.2 Gb genome, 5 Mb chunks ⇒ ~440 chunks/batch) | prelim units = chunks; tback by (oid, query) list | batch chain: each batch's S3 span = whole db scan / threads (~1.2 s/thread for 2.2 Gb, `blastn_plan.md` M8) | batch boundary dips (~10 batches); Hash recomputes | 7.5 | 45–55 |
| **(3b) few huge subjects, one long query** (ecoli 4.7 Mb vs bact 4 genomes; chr21 vs genome) | Hash mode (query > 8 kb): whole chunks only, so 4–8 S3 units; gapped/traceback via long-axis list groups (§5.2) and speculative DP | S3 of the largest chunk (serial in Hash mode) + the longest list's replay chain | S3 of one chunk ≈ 5 Mb × (0.5 ns + seeds) | 3–5 | 5–10 (bounded by #chunks unless the query is split; split-query chunks are independent setups and multiply the units) |
| **(4) perf mode**, whole chromosomes vs a library | query regions (1 Mb + warm-up) × 2 strands; then reach groups per subject | the longest *carried group chain* (seams). Regions themselves are embarrassingly parallel | streaming-seeder index build (once per library, shared); final ordering per subject | 7.5 | 50–58 (reported: `performance_mode.md` 38.6 s→5.4 s at 12 threads = 7.1×, before this design) |
| **(5) many reads vs a db** | as (3a); one scan per batch serves all its queries | batch chain (`CBatchSizeMixer`): a batch's S3 span; k's S4–S10 overlap k+1's S3 | the first small batch (5000 bases, `batch.rs` `new`), boundary dips | 7.5 | 40–55 (fewer, larger batches as the mixer settles; the early tiny batches run at low occupancy) |

Why (1) uses outer parallelism: every call is independent. Running one
call per thread has zero coordination cost and keeps each call's working
set (query table, DiagHash, lane buffers) in one core's cache. In-call
threads add the validator, the commit and barrier costs to every call. So
for RepeatMasker, in-call threads only help at the end of a run (§8).

## 5. Keeping SIMD lanes and cores both full

### 5.1 Wave groups under threads

- Today one group per setup step holds up to 4096 subjects / 64 MB
  (`engine.rs:861-868`). Each round takes one pending extension per list
  (`gapped.rs:1388-1434`). Rounds shrink as lists finish and fall back to
  scalar below `lane_count` (`gapped_simd.rs:331`: 8–32 lanes).
- Under threads, each worker runs its own wave group, so lanes are never
  shared across threads. That avoids a per-round barrier, which would cost
  more than the SIMD gain.
- Group size is adaptive (`engine/select.rs`). Start at
  `max(4·lanes, lists of one prelim unit)`, then grow the group (merge
  units) while the measured share of extensions on lanes stays below a
  target. The inputs are the run's own `WAVE_COUNTS[2] / (WAVE_COUNTS[2] +
  WAVE_COUNTS[3])`; nothing is tuned per dataset.
- Threads reduce lane occupancy only when total lists < threads × lanes ×
  k. That is exactly the few-list case, handled by §5.2/§5.3.
- **Wave tail.** The last rounds of a group are scalar. With many groups
  in flight, a worker in its tail does not stall the others. The cost is
  bounded by the scalar share, which is counted.

### 5.2 Long-axis list groups (few lists, many HSPs each)

- One (query, chunk) list's replay is a serial chain (`Replay::next`
  `gapped.rs:1136`, `TbReplay::next` `traceback.rs:1330`).
- HSPs interact only through containment and endpoint overlap
  (performance_mode.md "Why the data flow can be inverted"), so a list
  splits exactly into groups whose possible extents cannot overlap. Each
  group is replayed on its own tree, and the results are merged back in
  BLAST's score order.
- `gapped::groups` / `run_subject_grouped` (`44a0d4b:src/gapped.rs:1219`,
  reach `:1207`; now in `attic/experiments`) does this along the query
  axis for short subjects (perf-mode orientation). It is a parked
  experiment (reorg_moves.md §5.1 #3), so it is reinstated only behind
  its own identity gate.
- The default-mode orientation (short query, 5 Mb chunk) needs the same
  grouping along the **subject** axis, with reach derived from the
  query's context length.
- Each group becomes a list in a wave group, so one genome × read set
  yields thousands of lanes' worth of work.

### 5.3 Speculative DP for one dominant list

- When a wave group has fewer than `lanes` live lists (§5.1 measured),
  run *every* pending initial HSP of the dominant list in lanes, then
  replay containment serially over the results.
- `traceback_lists` (`44a0d4b:src/traceback.rs:1243`, now in `attic/`) is
  this form for traceback:
  "contained HSPs' too, about 8% of them" are wasted.
- Selection uses the run's measured share of skipped initial HSPs
  (`WAVE_COUNTS[4]`): speculate only while the skipped share stays below
  the lane gain. decisions.md names this rule explicitly. The wasted DPs
  are counted and reported.

### 5.4 Ungapped SIMD

The exact ungapped kernel (`xdrop_simd`) is per seed and sequential per
diagonal (the result updates the table before the next seed). Batching it
across units would break the diagonal order. It stays per unit; threads
scale it by units.

## 6. Memory bounding (2 GB/thread on Anvil; also 8 cores × 16–32 GB)

| Item | Size | Bounded by |
|---|---|---|
| Target (packed db, mmap) | 0.25 B/base (2.2 Gb ⇒ ~550 MB), shared | once per process; `Libraries` shares it across calls (`rmblastn.rs` `Libraries::target`). On cgroups, page cache counts toward the job, so it is part of the budget |
| Streaming library index (perf mode, rmblastn) | ~4–8 B per indexed position (positions = bases/step) | once per (library, grid), shared, in `Libraries` |
| Lookup per live setup | sparse chains (e25349d) | at most 2 batches live (k in S4–S10, k+1 in S3), plus split-query chunk setups of the live batch |
| Per-worker scratch | DiagHash/array, `gapped::Workspace`, lane `Engine` buffers (traceback script bytes grow with alignment length × band) | one set per worker, reused (blastn_plan.md M9 "Memory") |
| In-flight unit outputs | unpacked chunk (1 B/base + 2·PAD), inits, wave results | **reorder window**: at most `W = 4·threads` units ahead of the commit head, **and** `bytes_in_flight ≤ 0.5 GB × threads` (a token budget, like MaskerAide's `PENDING_CAP`, `rmfast.rs:1155`) |
| Traceback subjects | `blastna_search` copies, 64 MB groups (`engine.rs:1134`) | per worker group |
| Perf mode carried groups | grows with chromosome length (1.04 GB at 5 Mb, 2.76 GB at 38 Mb; performance_mode.md) | **open**: needs the optimistic-groups or speculative-footprints fix before 64-thread whole-genome runs fit 2 GB/thread |

- When the window is full, a worker does not block. It takes the next
  ready task of a *later* stage of an *earlier* batch (S4, S8, S9, S10),
  which frees memory.
- If no such task exists, it helps the oldest unit: a sub-chunk region or
  a list group, where splittable.
- Only if both fail does it park (a condvar, not a spin; BLAST's
  `-mt_mode 1` busy-spins, blast_threading_research.md §4).

## 7. Scheduling: rayon plus a thin commit layer

- **Executor:** one rayon `ThreadPool`, for its work stealing, nesting and
  join. Pool selection, in order:
  1. a pool passed in by the caller (the library API, §8);
  2. otherwise one built from `--threads/-num_threads` (all three
     spellings, blastn_plan.md M9);
  3. `-mt_mode` is accepted and ignored.
- **`engine/sched.rs` (new, ~300 lines):**
  - `Stream<T>`: a reorder buffer keyed by sequence number. `complete(i,
    T)` inserts the result and, if i is the head, drains in order on the
    calling thread under a short `Mutex`. Commit work (heap updates,
    merges, the validator, observer calls) is small and runs there.
  - Spawn-ahead: the commit of unit i spawns unit i+W. That gives bounded
    memory without blocking (rayon `scope.spawn`).
  - Two streams per setup (prelim commit, traceback commit), one per batch
    (split merge), one per run (output).
- **Priority:** stealing is LIFO-local / FIFO-steal. Draining stages
  should win, so the commit thread spawns downstream tasks (S4, S8–S10)
  *after* draining. Downstream tasks then sit on top of its local deque
  and are picked before new S3 work. This needs no custom priority queue.
- **Why not custom threads:** rayon already gives stealing, nested
  parallelism for the outer caller's pool, and `join` for the perf-mode
  overlap (`44a0d4b:src/perf.rs` `search_with` uses `rayon::join`).
- **Why not plain `par_iter` per stage:** that recreates BLAST's fork/join
  barriers per batch (blast_threading_research.md §5.3).

### 7.1 Observer and digest gates

- `Observer` methods are called only from commit drains, so they see the
  same sequence as single-threaded code: `chunk` → `gapped` → `prelim` in
  OID/chunk order, then `traced` in job order.
- The unit result carries what the callbacks need (digest, inits, tries,
  hsps). It does so only when `digests(obs)` (`engine.rs:245`, `O::ENABLED`
  after reorg C28b) asks for them, so production pays nothing.
- `digest_batch` (`engine.rs:918-920`) is computed on the commit side.
- `Observer` needs no `Send`/`Sync` bound: it lives on the commit side
  only, behind the stream mutex. Observers stay `&mut`.

## 8. Cooperating with an outer parallel caller (rmblastn::call)

Today MaskerAide runs `-pa` worker threads (`rmfast.rs:1147-1200`). Each
calls `blast_rs::rmblastn::call` inline (`rmfast.rs:801`) with
`-num_threads 1` when `-pa > 1` (`rmfast.rs:750-756`), and all of them
share one `static Libraries` (`rmfast.rs:655`).

| Mode | API | Behaviour | When |
|---|---|---|---|
| **Inline (default)** | `call(args, mdir, query, libs)` with `-num_threads 1` or absent | the whole search on the calling thread; no pool, no commit locks (`Stream` degenerates to direct calls) | MaskerAide today. Best CPU efficiency |
| Shared pool | `call_in(pool: &rayon::ThreadPool, …)` or `Libraries::with_pool` | the call's units are spawned on the caller's pool; idle workers steal them | MaskerAide moves its batch loop onto the same pool (`pool.scope`). The end-of-run tail and calls on slow libraries then use the idle cores. Gains roughly the tail (≤1–3% of a genome run) |
| Per-call budget | `-num_threads N` | builds/reuses a process-wide pool of N | standalone use; not for MaskerAide |

- **Shared across calls (in `Libraries`):**
  - the opened `Target` (already, `rmblastn.rs` `Libraries::target`);
  - the **streaming library index** per (db, lut, step), built once,
    read-only and `Arc`-shared. Today the per-run `SubjectIndex` was
    rebuilt per call, and it was parked (`park/library-index`) because
    build + join lost where chosen.
  - per-library score/Karlin–Altschul constants that don't depend on the
    query (if `derive_batch` allows the split; open question Q4).
- **Never shared:** per-call query lookup, DiagHash, heaps, lane buffers
  (per worker, thread-local, as the legacy `WORKSPACE` thread-local did).
- **Oversubscription rule:** inside a call on a shared pool, never create
  threads. A call that finds itself on a pool with no idle workers simply
  runs its units on the calling worker, in order. That is the inline
  mode's behaviour, without a separate path.

## 9. Region streaming and the streaming library seeder (perf mode)

The building block (user, 2026-11-12, after `park/library-index`):
- the library is indexed once (shared, §8);
- the query's words are streamed past it, applying the lookup's segment
  rules (masks, contexts) but building no query table;
- seeds come out ordered by (chunk, scan position, query offset in the
  table's chain direction): descending for MB tables, ascending for
  SmallNa/Na (seed_order.md "The order").

Units:
1. **Perf mode:** (query, strand, region) with warm-up = longest subject +
   W (`44a0d4b:src/perf.rs` `warm_up`). Exact diagonals (no carry, §3), so
   regions are independent.
   - Each region streams only its own query words.
   - Saved extensions go to per-subject reach groups. Groups a region can
     finish run in that region's wave group. Carried groups (seams) join a
     per-subject ordered stream and are run when no later region reaches
     them.
   - Per-subject ordering merges the groups in BLAST score order. Subjects
     then go in rmblastn order (the commit side).
   - Short queries (≤ longest subject + 1) use the whole-call path as one
     unit (`needs_whole_call`, `44a0d4b:src/perf.rs:139`), because BLAST's
     diagonal keys can join strands there.
2. **Default mode with the streaming seeder** (rmblastn calls, many-subject
   dbs): unit = library chunk window (the parked design's `SEED_WINDOW`
   of chunks). Each worker streams the whole (short) query's words against
   its window's postings and sorts them into scan order. The stream is
   re-read once per window, which is cheap next to a scan for 60 kb
   queries. The prelim unit is otherwise unchanged (§3 still applies:
   Hash speculation, offsets).
3. **Seeder choice** stays a per-setup cost rule (decisions.md "Kernel
   selection"), now with the index build amortised over the calls sharing
   `Libraries`. Paired timings so far: perf mode on the scan seeder costs
   the same as default mode on the RepeatMasker calls. So the seeder's
   gain must come from skipping the query table and from sharing, not from
   the mode.

## 10. Test plan: output independent of thread count

| ID | Test | Pass condition |
|---|---|---|
| T1 | e2e gate, check_cli (646 calls) and seed_scan at `--threads 1,2,3,4,7,16,64` (64 oversubscribed on the workstation is fine) | byte-identical to stock and to threads=1; exit codes equal |
| T2 | **Chaos scheduler**: `BLAST_RS_SCHED_CHAOS=<seed>` shuffles spawn order, injects random yields/sleeps at commit and unit boundaries, randomises the window W ∈ [1, 64] and unit sizes ∈ {1 chunk … 64 MB} | identical over 50 seeds × the quick corpus |
| T3 | **State-carry assertions** (devtools): each unit is also run in a single-threaded in-order mode with the inherited state, and the unit outputs are compared: array mode (no carry), hash validated units (speculative = exact), sub-chunk regions (warm-up = from chunk start) | zero mismatches. Counts: recomputed units, regions |
| T4 | Hash speculation stress: megablast batches > 8000 bp on 16S and the 2.2 Gb db; one-hit and two-hit; offset reset forced by a small `i32::MAX/4` test constant | identical; recompute count reported and deterministic across thread counts |
| T5 | Concurrent library calls: K threads × `rmblastn::call` on a shared `Libraries` (inline and shared-pool modes), the 646 captured calls | each call's bytes equal its single-call output |
| T6 | Observer digests at N threads | `seed_scan` digest files identical line for line |
| T7 | Perf mode: region lengths {32 kb … 4 Mb} × threads {1, 12, 64} on gator W9 and chr21 | identical to rmblastn-per-sequence and to each other |
| T8 | Memory: peak RSS under `/usr/bin/time` and the cgroup at threads {8, 64} with the budget set | ≤ budget; window stalls counted |
| T9 | Phase timelines (`/proc/<pid>/task/*/stat` every 0.1 s, blast_threading_research.md method) | per phase, cores busy ≥ 0.8·N where §4 predicts it; serial dips listed |

T1, T2 and T3 go into the default gate set. T2 is the one that catches an
accidental order dependence.

## 11. Staged implementation order (after the reorg)

| Step | Work | Gate | Risk |
|---|---|---|---|
| M1 (measure, single thread) | Instrument the sequential engine: per-chunk `u_b` vs `L_b` (would-be recomputes); wave occupancy vs group size; stage CPU split per workload (1)–(5); one-hit stale-cell behaviour | none (counters) | **decides §3.2 feasibility**; if recomputes are common, Hash setups get the in-order S3 fallback |
| M2 | Make units pure: `prelim::run_unit(setup, chunks, UnitStart{offset, diag_state}) → UnitOut`; split S3 from S4; commit-side `Writer`/observer; still one thread | e2e, check_cli, seed_scan | refactor only |
| M3 | `engine/sched.rs` + rayon: parallel S3/S4 for Array/Exact setups; ordered commit; `--threads` | T1, T2, T3 | commit mutex contention on hit-dense runs (measure; shard per setup) |
| M4 | Traceback groups in parallel + ordered `fin` commit; S9/S10 parallel per query, one ordered writer | T1, T2 | output buffering memory |
| M5 | DiagHash speculation + validator (or the M1 fallback) | T3, T4 | serial recompute chain |
| M6 | Batch pipelining (S3 of k+1 ‖ S4–S10 of k); split-query setups in parallel; spawn-ahead window and memory tokens | T1, T2, T8, T9 | two lookups live; mixer chain stalls |
| M7 | Few-list parallelism: sub-chunk regions (array), long-axis list groups, speculative DP for dominant lists (selector) | T3 (groups = ungrouped), T1 | proving group independence in subject-axis orientation |
| M8' | Streaming library seeder + perf-mode region streaming (needs the carried-group memory fix decided) | T7, seed_scan with seeder forced | perf memory (open since 2026-09-30) |
| M9' | Library API: `call_in(pool)`, shared index in `Libraries`; MaskerAide on one pool (MaskerAide-side change, separate tool) | T5 | API stability (`tests/api.rs` pin) |

## 12. Open questions for the user

1. **Hash-mode fallback.** If M1 shows frequent DiagHash recomputes, is
   in-order S3 for Hash setups acceptable, with only S4–S10 parallel and
   RepeatMasker scaling coming from the outer caller? Or should the
   speculation be refined (e.g. per-bucket replay that recomputes only
   from the first exhausted insert)?
2. **Shared pool for MaskerAide.** Is it worth changing MaskerAide's batch
   loop to a shared rayon pool for the tail gain (≈1–3%)? Or keep inline
   one-thread calls, which are the simplest and cost nothing?
3. **Commit-side ordering.** OK to keep every heap and merge strictly
   serial in BLAST order (simple, provably identical, a small Amdahl term),
   rather than proving the heaps arrival-order independent and reducing
   them in parallel?
4. **Library-side precomputation shared across calls** (`Libraries`):
   the index is fine. Should per-library statistics also be cached, given
   that RMBlast recomputes them per call (identity risk: none if the
   function is pure)?
5. **Perf-mode memory fix** (optimistic groups vs speculative footprints):
   which one becomes the M9 base? It decides whether 64-thread whole-genome
   perf runs fit 2 GB/thread.
6. **Sub-chunk regions in Hash mode** are not exact as designed. Is
   long-query-vs-few-genomes (workload 3b) important enough to research a
   Hash-mode region restart, or does split-query + list groups suffice?
7. **`--threads` default:** 1 (BLAST's default) or all cores? MaskerAide
   always passes it explicitly, so this concerns standalone use only.
