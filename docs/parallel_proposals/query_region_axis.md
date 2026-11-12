# M9 proposal: query/region axis first, subject axis where it wins

Written 2026-11-12 (planning only; nothing built or run). Lens: query
batches, split-query chunks and regions along long queries as parallel
units, with a streaming library-side seeder. The lens is dropped where the
subject axis is better (most default-mode work). Code citations are to the
working tree of 2026-11-12 (after 44a0d4b; `engine.rs` = `src/blastn/engine.rs`,
which is being edited, so line numbers drift: item names are the anchors).
`perf.rs` citations are to `git show 44a0d4b:src/perf.rs` (moved to `attic/`).
Module names are the reorg targets (docs/reorg_moves.md §1): `engine/{setup,
prelim,tback,select}.rs`, `seed/{scan,lookup,sparse}.rs`, `extend/{ungapped,
gapped/{waves,tree,…}}.rs`, `traceback/`, `hits/{list,writers,merge,hspfilter}.rs`,
`query/{layer,batch}.rs`, `db/{target,view}.rs`. New: `engine/exec.rs`
(scheduler, sequencer), `seed/stream.rs` (streaming library seeder),
`engine/ledger.rs` (footprint ledger).

## 0. Summary

| Workload | Main parallel unit | Why not the query axis / why it | Est. 8 t | Est. 64 t |
|---|---|---|---|---|
| (1) RepeatMasker rmblastn call (≈60 kb fragments vs a library) | subject range (OID range by bases) | a call is 1–5 tiny batches; queries share one scan | 5–6× | 10–20× (Amdahl: setup, chain) |
| (1′) the same under MaskerAide `-pa` = cores | none (inline, in order) | every core already busy: **zero speculation, zero overhead** | 1× (by design) | 1× |
| (2) 16S (27k subjects) | subject range | many units, cheap setup | 7–7.5× | 40–55× |
| (3a) reads vs 2.2 Gb genome db | 5 Mb subject chunk | 440 chunks per batch | 7–7.5× | 35–45× |
| (3b) 5 Mb genome vs 4-genome db (megablast) | subject chunk + **query-context/footprint groups** in phases B/C + quiet-point sub-chunks | few subjects: phase B/C split along the query | 5–6× | 10–25× (quiet points decide) |
| (3c) chr21 subject, long query (blastn) | 5 Mb subject chunk × split-query chunk | split chunks are independent setups | 6–7× | 20–35× |
| (4) perf mode: whole chromosomes vs library | **query region** (with warm-up) × all subjects | exact diagonals make regions exact; no batch chain | 7.5× | 45–55× |
| (5) many reads vs db | subject range, batches pipelined | batch chain is serial only at phase A | 7× | 30–50× (db size decides) |

Estimates are reasoned (§9), not measured. The BLAST measurements in
blast_threading_research.md §4 are the baseline: 4.9–6.3× at 8 threads on
heavy many-subject cases, 1.3–1.4× on few subjects.

Core guarantees (§3): every unit is a pure function of (setup, unit
range, **exact serial start state**); start states are either handed over
by the predecessor or speculated and then proven equal; every
order-dependent reduction is replayed in serial order by one sequencer.
Thread count, unit sizes, steal points and region sizes never reach the
output.

## 1. What the current engine does serially (the target of the split)

`run_on` (engine.rs:714) per batch:

| Step | Code | Order dependence |
|---|---|---|
| batch size → composition | `take_batch` (batch.rs:79), `n = 1` in perf mode (engine.rs:759) | **serial chain**: `batcher.next(saved_total)` (engine.rs:1069); after a split batch `next(0)`: known at once |
| query layer, split plan, chunk setups | engine.rs:774–792 | per batch; chunks independent |
| per setup: lookup, `WordFinder::new` | engine.rs:795–824 | one diagonal container per setup (ungapped.rs:470: hash if concatenated > 8000) |
| phase A: scan + word finder, OID order, groups of ≤64 MB/4096 subjects | engine.rs:861–999 | diagonal state carried across subjects (`subject_done_len`, ungapped.rs:514); DiagHash cell layout carries (ungapped.rs:334–350) |
| phase B: gapped waves over the group | `run_subjects_waves` (gapped.rs:1167) | per-subject `Replay` (gapped.rs:1060): score-ordered, containment tree |
| per-subject tail: chunk merge, early best-hit, prelim e-values, reevaluate, `writer.write` | engine.rs:~1000–1054 | `Writer` (engine.rs:515) is order dependent: `HitHeap::update` (engine.rs:412) ties use `hsps[0].score` whose sort state depends on whether the heap was heapified (`cmp_lists`, engine.rs:349) ⇒ **replay in OID order**; culling/best-hit are order dependent outright |
| writer finish; split: `stream_merge` per chunk | engine.rs:1060–1066 | chunk order |
| traceback jobs (OID asc, query desc) in groups, `traceback_waves` | engine.rs:1085–1156 | per-list independent; `fin[qi].update` in job order |
| tback pipe, filters, sort, sink | engine.rs:1164–1183 | per query |

## 2. Parallel units

| Unit | Definition | Used for |
|---|---|---|
| **U-A** subject range | (setup, contiguous OID/chunk range sized by bases) | phase A in default mode |
| **U-A′** sub-chunk | (setup, subject chunk, `[a, b)` of scan positions) with a quiet-point seam (§3.3) | phase A for few huge subjects |
| **U-R** query region | (query, `[a, b)` in **concatenated** query coordinates, all subjects or a subject range) with warm-up (§3.4) | phase A in perf mode |
| **U-B** gapped group | (setup, subject chunk, set of initial HSPs whose footprints are disjoint from the rest) | phase B |
| **U-C** traceback group | (query, subject, set of prelim HSPs with disjoint tb footprints) | phase C |
| **U-S** setup | split-query chunk or a whole batch | lookup build, chunk merges |
| **U-Q** query | one query of a batch | query layer (DUST/WindowMasker/…), writer replay, final filters/sort, formatting |

Default unit sizes come from measured cost: the first units of a run are
sized by bases (`total / (8 × threads)`, at least one subject); later units
from the measured ns per base of finished units (kernel-selection rule,
decisions.md: input properties or in-run measurements, no data constants).

### Phase DAG (one batch k; default mode)

```
S_k  setup: U-Q query layer ∥, plan_chunks, U-S lookups ∥
 │       (S_k needs the boundary of k: B(k) = f(Σ saved of A_{k-1}),
 │        except fixed BATCH_SIZE, perf mode, or k-1 split → known at once)
 ├─ A_k[u]  U-A / U-A′ units ∥ ──► V_k validation pass (in order, cheap)
 │                                   ├─► Σ saved ──► B(k+1) ──► S_{k+1}
 │                                   └─► B_k[g] U-B ∥ (per validated unit)
 │                                          └─► per-subject tail ∥
 │                                               └─► W_k writer replay (per query ∥, OID order)
 │                                                     └─► M_k stream_merge (per query ∥, chunk order)
 │                                                           └─► C_k[g] U-C ∥
 │                                                                 └─► F_k fin heaps (job order),
 │                                                                     pipes/filters/sort (per query ∥)
 │                                                                       └─► O_k format (per query ∥), write in order
```

Critical path over a run: `S_1 → A_1 → V_1 → S_2 → A_2 → …`; everything
right of V_k overlaps A_{k+1}. Perf mode has no chain edge (n = 1 per batch,
composition never depends on hits): batches are independent tasks.

## 3. Identity: how each coupling stays exact

### 3.1 Diagonal state at a subject boundary (U-A)

| Container | State that survives `subject_done_len` | Start state of a unit | Proof sketch / test |
|---|---|---|---|
| Array (concat ≤ 8000) | none that matters: `offset += s_len + window` (ungapped.rs:514) puts every old `last_hit` (≤ old offset + s_len) at least `window` below any new `s_end_pos`, so old cells act as empty | empty table, `offset` = prefix sum of `(clen + window)` with BLAST's `INT4_MAX/4` resets (computable from lengths before the search) | property test: random unit cuts vs serial, all tables/strides |
| Exact (perf mode) | none (cleared per subject, ungapped.rs:514 via `ExactDiags::clear` :432) | empty | trivial |
| Hash (concat > 8000) | the bucket chains: all cells stale at a subject start, so the history is 512 per-bucket cell counts `L_b` (blastn_plan.md M9 "DiagHash speculation") | **handed over** (512 counts) when the predecessor finished; else speculative: `L = ∞`, record per-subject depth `U_s,b` | §3.2 |

### 3.2 DiagHash: speculation per subject, not per unit

The plan's protocol, refined to subject granularity:

1. A speculative unit runs its first subject with an unbounded stale pool
   (inserts never push) and records `U_s,b` = deepest pool position used in
   bucket b. Later subjects of the same unit run on the unit's real running
   state (known relative to the unit's start), also recording `U_s,b`.
2. V_k walks subjects in OID order with the true `L` (starts at 0 per setup;
   reset at `INT4_MAX/4` clears, ungapped.rs:514): subject s is exact iff
   `U_s,b ≤ L_b` for all b (identical walk: the chain end is never reached,
   no push changes the head order); then `L ← L` (no pushes). Otherwise
   subject s is **recomputed alone** with the true chain state, and `L` is
   taken from that run.
3. Buckets are independent (a hit reads and writes only its diagonal's
   bucket), so a failed subject can be recomputed for the failed buckets'
   diagonals only (seeds rescanned, extensions only where `bucket(diag)` ∈
   failed set). Counted: `hash_recompute_subjects`, `…_buckets`.
4. Failures happen only at "record-setting" subjects (busier in some bucket
   than all before); `L` only grows. Expected few per setup; measured.
5. Not speculated at all when the predecessor's `L` is available at start:
   the owner thread runs its units in order and hands `L` on (§5). Under
   full external load (MaskerAide), no unit ever speculates.

Recomputes sit on the V_k chain (serial). Cost is gated by a counter and the
Amdahl table (§8); if the measured failure rate exceeds a threshold derived
from the measured per-subject cost (recompute time > 5% of A_k), the
scheduler switches that setup to handover-only (units wait for `L`;
throughput then comes from pipelining B/C and the next setups).

### 3.3 Quiet-point seams (U-A′, few huge subjects; optional stage)

Inside one subject chunk the diagonal state is live, so a sub-chunk cut at
`a` needs a seam:
- **Quiet point** `p`: a position where every cell is stale for all later
  inserts (`level + window < p`, the predicate of ungapped.rs:339; for the
  array the same on `last_hit`). At a quiet point the state reduces to the
  Hash counts `L_b` (Array/Exact: nothing).
- Unit k−1 runs past `b = a` until its first quiet point `p ≥ a` (overrun,
  capped by a budget, e.g. 2 × max extension length measured so far);
  unit k starts at `a` from an empty state with an unbounded pool.
- Unit k's results from `p` on are exact iff (i) unit k's own state at `p`
  is quiet too and (ii) its pool depth after `p` ≤ the true `L_b` at `p`.
  Results before `p` come from unit k−1. Otherwise unit k is rerun from
  k−1's true state at `p` (serial).
- Quiet points are frequent when seeds are sparse (megablast 28-mers,
  Array-sized queries), rare for blastn word 11 against a 1 Mb query. The
  scheduler uses U-A′ only where the measured quiet-point gap is small
  relative to the sub-chunk; otherwise it stays at 5 Mb chunks (BLAST's own
  reset points, seed_order.md §6).

### 3.4 Regions along a query (U-R, perf mode only)

Valid only with exact diagonals (perf mode, decisions.md 2026-11-12):
BLAST's array aliases diagonals and its hash takes over stale cells, so the
default mode can't be cut along the query (except via §3.3).
- Coordinates: the **concatenated** query `[0, 2L+1)` (both strands, BLAST's
  keys). A region `[a, b)` scans `[a − W_s, b)` for subject s, `W_s = len(s) +
  word_size`. All seeds of one diagonal lie within `len(s)` query bases, so
  the warm-up replays every diagonal that reaches the region from its
  first seed. Because the warm-up crosses the strand junction, plus/minus
  diagonals sharing a key (perf.rs `needs_whole_call`, 44a0d4b:139) need no
  separate path.
- Warm-up seeds are extended only on diagonals that reach `a` inside the
  subject (perf.rs 44a0d4b module doc). Saved extensions are owned by the
  region holding their seed's `q_off`.
- One-hit mode: outputs depend only on per-diagonal order (ascending s);
  two-hit (dc-megablast) reads neighbouring diagonals, so seeds are always
  ordered as BLAST's: `(chunk, scan position, query offset in table
  direction)` (seed_order.md "The order").
- Initial HSPs of a (query, subject) are re-sorted into BLAST's save order
  (seed order key) before `compare_init` (gapped.rs:72), so ties resolve as
  in an unsplit run.

### 3.5 Gapped and traceback groups (U-B, U-C)

- Containment is context-local: `is_contained` returns false when the query
  contexts differ (gapped.rs:716–719). So one subject's initial HSPs split
  exactly by query (and strand): the query axis inside phase B, even with
  one subject.
- Within a context, groups whose **footprints** (query ranges of every HSP
  they put in a tree: inits, prelim HSPs before purge, traced alignments,
  final HSPs) don't overlap (inclusive ends) cannot interact (perf.rs
  `Ran`/`resolve`, 44a0d4b:497–618; performance_mode.md "Why the data flow
  can be inverted"). Groups that saved no gapped HSP put nothing in any
  tree and are dropped from conflict checks.
- Grouping is optimistic (`modest_groups`: within one subject length,
  44a0d4b:664), then checked; overlapping groups are merged and rerun
  until none overlap. Merged output = tries/HSPs merged by init index, then
  BLAST's purge and score sort.
- Default mode uses groups only when a subject chunk has more initial HSPs
  than one unit's share (few-subject workloads); otherwise one subject
  chunk = one Replay, as now.
- An observer that reads gapped tries (`Observer::gapped`, engine.rs:225)
  needs BLAST's skip decisions across groups: when it is attached, groups
  are disabled (one Replay per subject chunk; still parallel across
  subjects). Output gates don't need it.

### 3.6 Batch chain and split merges

- Boundary of k+1 = `f(Σ saved over A_k)`: an integer sum, order free.
  S_{k+1} waits on V_k only (not on B/C of k).
- Split batch: chunks are independent setups (own lookup, writer, diagonal
  state; query_split_plan.md §1.1); A/B of all chunks run concurrently; each
  chunk's writer finishes alone; `stream_merge` (engine.rs:596) runs per
  query in chunk order (sequencer). The next boundary is known at once
  (`next(0)`, engine.rs:1069), so a split batch never blocks the chain.
- Optional, measured: once the remaining A_k units are a small tail, start
  S_{k+1}'s query layer for the records that are in batch k+1 under **every**
  possible remaining Σ (the minimum `take_batch` over the size bounds:
  size is monotone non-increasing in hits). No speculative search work.

### 3.7 Deterministic reductions (the sequencer)

One sequencer per run (an ordered commit log, not a thread): units deliver
results tagged with their serial position; the sequencer applies, strictly
in serial order and per query in parallel where independent:

| Reduction | Order key | Parallel across |
|---|---|---|
| `ChunkDigest`/observer events, `digest_batch`, `last_oid` (engine.rs:~917–925) | (setup, OID, chunk) | — (cheap) |
| DiagHash validation V_k | OID | setups |
| per-subject chunk merge `merge_subject_chunk` (gapped.rs:1387), early best-hit | chunk index | subjects |
| `Writer::write` (collector heaps, culling, best-hit) | OID | queries (heaps and filters are per query) |
| `stream_merge` | chunk | queries |
| `fin[qi].update` | traceback job order (OID asc, query desc) | queries |
| tback pipe, `filter_list`, `cmp_lists` sort, truncate | — | queries |
| output | query order | formatting per query |
| Σ saved, diagnostics | — (integer sums) | — |

No floating-point sums are reduced across units; e-values are per HSP.

## 4. The streaming library seeder (`seed/stream.rs`)

Replaces the parked `SubjectIndex` (park/library-index 4b377a8: needed the
query table, lost on gator/contigs).
- Library indexed once per run per grid `(lut, step)`: for every unmasked
  subject chunk, lut-mers at BLAST's scan positions, grouped by code,
  sorted by `(chunk, pos)`. Shared, read-only.
- Query side: no lookup table. Query words are streamed over the region
  (or whole setup) with the lookup's segment rules (`lookup_segments`,
  masked/ambiguous words skipped, the `ws > right − left + 1` segment test),
  each probed in the index (restricted to the unit's chunk range by binary
  search), the extender applied as in `scan.rs` (`probe`), seeds sorted by
  `(chunk, scan position, q in table direction)`.
- Kernel selection (`engine/select.rs`): stream vs scan per setup by
  expected probes (query words × mean occurrences per code, from the
  index's histogram) vs library positions / step, plus index memory vs
  budget (a 2.2 Gb db at step 1 would need ~17 GB: scan). Counted.
- Units: U-R in perf mode; U-A in default mode (one unit = a chunk range;
  each unit streams the setup's query words once against its range).

## 5. Scheduler (`engine/exec.rs`)

- **One rayon pool per process.** CLI `-threads N`/`-num_threads N`
  builds it; the library API (`rmblastn::call`) runs on the caller's pool,
  so MaskerAide's concurrent calls and their inner units share one pool
  (no oversubscription).
- **Ordered unit sequences with handover.** Units of a phase form a
  sequence. The owner runs them in order and hands the exact end state
  (Array: nothing; Hash: `L`; sub-chunk: quiet-point state) to the next.
  Thieves take from the far end (rayon's halving), so speculation happens
  only at steal seams (≈ threads × log(units) per phase), never under full
  load. With `threads = 1` the code path is exactly today's loop.
- **Pipelining.** Phase B of unit u starts when u validates; batch k's
  W/M/C/F/O tasks are ordinary pool tasks that run while A_{k+1} runs.
  Priority: critical-path tasks (A_{k+1}, V) before B/C of k (two-level
  queue: rayon `scope_fifo` for the chain, spawned tasks for the rest).
- **Lane fill.** Waves need several subjects per group
  (`run_subjects_waves`): a U-B task takes ≥ `lanes × k` pending extensions
  (k measured from rounds per wave), so splitting never runs the scalar
  fallback more than the serial engine does.
- **No busy waiting**; idle workers steal or park.

## 6. Memory bounding

| Item | Size | Bound |
|---|---|---|
| database / library | mmap, shared | page cache |
| query batch (`buf` + `nomask`), CompressedQuery, SIMD query profile | per setup, shared | ≤ 2 setups in flight (k, k+1) + split chunks of one batch |
| lookup table | per setup, shared (sparse for small setups) | same |
| streaming index | per run per grid, shared | refused above `budget / 4`; then scan |
| per-thread scratch: `WordFinder` (diag array ≤ 2(8000+window) cells; hash; exact), gapped `Workspace`, lane engines, unpacked chunk (≤ 5 Mb + PAD) | per thread, reused across units (reset, not reallocated) | fixed |
| A→B buffers (inits, unpacked chunks) | per unit | per-thread cap `GROUP_BYTES` derived from the budget (today a 64 MB constant, engine.rs:861) |
| prelim lists in flight (W), traceback groups | per batch | `TB_GROUP_BYTES` per thread (engine.rs:1134), from the budget |
| subject for traceback | today `blastna_search(oid)` whole (engine.rs:1145): 250 MB for a chromosome subject, per thread | **windowed decode** (`db/view.rs`): only `[s_off − reach_tb, s_end + reach_tb]` per list group |
| results | output-sized | compact records; per query until its output is written |

Backpressure: a byte account of A→B buffers + in-flight prelim lists; when
over `0.5 × budget × threads`, no new A unit starts (in order, so B drains
first). Budget = 2 GB × threads (Anvil); on a workstation, `min(2 GB ×
threads, 0.6 × MemAvailable)`.

### 6.1 Fix for perf mode's chaining-group memory (performance_mode.md "Open: memory")

Cause: groups formed with the worst-case reach (~12 × subject length) chain
across abundant families and can't be released until no later region can
reach them; v2 holds 2.76 GB at 38 Mb.

Fix: **a footprint ledger with rescan-on-conflict; nothing is held for
reach.**
1. Each region groups optimistically (within one subject length), runs
   prelim gapped + traceback per group, and keeps for each active group
   only `(oid, lo, hi, group id)` plus its final HSPs (compact). Initial
   HSPs and prelim lists are dropped at once.
2. `engine/ledger.rs`, per (query, subject): an interval set of active
   footprints. Inserting a group whose footprint overlaps (inclusive) an
   existing one is a conflict.
3. Conflict repair: take the transitive union `U` of the overlapping
   footprints, **rescan subject s alone** over `U` widened by `W_s` (the
   streaming seeder restricted to one OID: probes only that subject's
   postings), rebuild the initial HSPs, run them as one group (then the
   usual merge/rerun), and replace the conflicting groups' results.
   Repeat until no overlaps.
4. Exact: the final state is a set of groups with pairwise disjoint
   footprints, each BLAST's loop over its own inits, which is the
   per-(query, subject) loop (§3.5). Correctness no longer needs a
   reach bound, so `release_slack` (44a0d4b:632) and whole-subject
   `recompute` (44a0d4b:714) go away.
5. Memory: ledger (≈24 B per active group) + results + in-flight regions
   (≤ 2 × threads). Independent of reach and of chromosome length (except
   results, which are output). Repairs are counted (`ledger_repairs`,
   `repair_bases`); cost ≈ rescanning the conflicted spans, which occur
   only where real alignments of one subject nearly touch.
6. Prelim hit-list cap: if the number of library subjects could exceed
   `prelim_hitlist_size` (known before the search), traceback is deferred
   until the query's writer replay has kept its subjects (prelim HSPs kept
   compact; tb groups then use tb footprints in the same ledger).
   Otherwise traceback runs inside the region (no subject can be dropped).

## 7. Workloads end to end

**(1) RepeatMasker calls.** 60 kb fragments; first batch 5000 bases → one
fragment (`BatchSizeMixer`, batch.rs:23–47, target 1e6 hits); concatenated
120 kb → Hash. Units: library OID ranges; DiagHash per §3.2. Under
MaskerAide `-pa` = cores every call runs inline in order: no steals, no
speculation, CPU equal to 1 thread. Standalone with threads: phase A splits
the library; B/C per subject; serial: query layer, lookup build per batch
(ms), V_k, chain. At ~0.13 s single-thread per call (gator: 87 s / 646
calls), 64 threads leave ~2 ms per thread: setup and tail dominate.
Recommendation: parallelise across calls (MaskerAide) or use perf mode;
intra-call threads only to fill idle cores at the end of a genome.

**(2) 16S, 27k subjects.** Pure subject axis; thousands of units per batch;
Hash speculation fails only at record-setters; B/C per subject. Serial:
lookup (small), V, final sort. Tail per batch ≈ one unit.

**(3a) reads vs 2.2 Gb (84 seqs).** 440 × 5 Mb chunk units per batch
(seed_order.md §3 chunking resets the state); scan ≈ 1.2 s/thread per pass
(blastn_plan.md M8) / 64. Batches: mixer chain; pipelined B/C. Traceback:
windowed subject decode (§6) else 64 × 250 MB.

**(3b) one bacterial genome vs 4 genomes (megablast).** Few units: phase A
= 4–8 chunk units (+ U-A′ quiet points: 28-mer seeds are sparse, so likely
plentiful); lookup build of a 9.4 Mb concatenated query parallelised by
query range (chains concatenated in BLAST's chain order: SmallNa/Na
ascending, MB newest first, seed_order.md §2); phase B/C split by context
and footprint groups (the query axis). BLAST: 1.4× at 8 threads.

**(3c) long query vs chr21 (blastn).** Query > 1 Mb splits into chunks:
chunk setups × 10 subject chunks = many units; merges per query in chunk
order.

**(4) perf mode, chromosomes vs library.** Batches independent (n = 1).
U-R regions of the concatenated query × all subjects; streaming seeder
(no query table); exact diagonals; groups + ledger (§6.1). Region length
from input properties: `≥ 50 × max W_s` (warm-up ≤ 2%) and enough regions
for `4 × threads`, adjusted by measured seeds per base. Small contigs:
one region each; many contigs fill the pool. Final per query: writer
replay over subjects (OID order), sort, format: per query serial,
O(rows log rows).

**(5) many reads vs a db.** As (2)/(3a); batch boundaries are the only
serial chain, at phase A only.

## 8. Serial remainder (Amdahl)

| Serial piece | Per | Size | Mitigation |
|---|---|---|---|
| batch boundary wait (last A unit of k) | batch | ≈ one unit (units sized ≤ A_k / (8 × threads)) | B/C of k and O of k−1 fill the gap |
| V_k pass | batch | O(subjects × touched buckets) integer ops | none needed |
| DiagHash recomputes on V chain | record-setting subject | one subject's scan | bucket-restricted rerun; switch to handover if > 5% |
| query layer of a 1-query batch (DUST etc.) | batch | O(query) | parallel per query; per region for long queries if the masker is local (DUST windows), else serial |
| lookup build | setup | O(query) | parallel by query range |
| writer replay (one query) | batch | O(subjects log phl), culling more | per query parallel |
| final sort/format of one query | query | O(rows log rows) | per query parallel |
| output write | run | I/O | buffered, in order |

Estimated serial fraction: (2)/(5) ≈ 1–2% → ≤ 40–55× at 64; (1) ≈ 5–10%
per call → 10–20×; (3b) A-phase limited without quiet points (≈ #chunks);
(4) ≈ 1% + seam repairs → 45–55×.

## 9. Scaling reasoning per workload

| W | 8 threads | 64 threads |
|---|---|---|
| 1 | units plenty (library thousands of subjects), serial setup ≈ 5–10% → 5–6× | per-thread work ~ms; serial + chain dominate → 10–20× |
| 1′ | inline, 1× by design, 0% waste | same |
| 2 | BLAST already 4.9×; we remove barriers/serial main thread/global lock → 7–7.5× (hybrid-core CPU caps it) | 1–2% serial → 40–55× |
| 3a | 440 units/batch → 7–7.5× | batch tails + scan bandwidth → 35–45× |
| 3b | 4–8 A units + parallel B/C → 5–6× | A phase limits unless quiet points work: 10× (no) to 25× (yes) |
| 3c | split chunks × subject chunks → 6–7× | 20–35× (merge per query serial) |
| 4 | regions ≫ threads → 7.5× | warm-up ≤ 2%, repairs small → 45–55× |
| 5 | as 2/3a → 7× | 30–50× (db size: units per batch) |

Memory bandwidth (scan ≈ 0.5 ns/base) may cap phase A at 64 threads; to
measure, not assume.

## 10. Observer and digest gates

- Units produce observer events as data only when the observer asks
  (`digests`, engine.rs:245; commit 9df6654); the sequencer replays them in
  BLAST's order, including the digest batch counter. So `seed_scan_gate`,
  check_cli digests and the M4–M6 per-chunk digests compare unchanged at
  any thread count.
- `Observer::gapped` (tries) disables footprint grouping (§3.5). The
  observer stays on the sequencer; it needs no `Send`.
- New counters (stderr diagnostics, never output): steals, speculative
  starts, hash recomputes (subjects, buckets), quiet-point overruns and
  reruns, ledger repairs, rescanned bases, kernel choices.

## 11. Test plan: thread-count independence

1. **Schedule-chaos mode** (`BLAST_RS_SCHED=chaos:<seed>`, devtools):
   random unit sizes (down to one subject / one chunk / 1 kb regions /
   1 kb sub-chunks), forced speculation at every unit start (no handover),
   random steal order, random task completion order (sleep-free: the
   sequencer receives results in a shuffled order), forced bucket-depth
   failures. Output must equal the 1-thread output byte for byte; digests
   too. Cheap inputs, many seeds.
2. **Thread grid**: e2e gate subsets at 1, 2, 3, 4, 7, 16, 64 threads
   (oversubscription is fine for identity), every task, including:
   megablast batches > 8000 bp (Hash), Array-sized batches, split batches
   (`CHUNK_SIZE` grid), subject > 5 Mb, `-subject` mode, culling, best-hit,
   `-max_target_seqs 1`, `-ungapped`, `-db_soft_mask`, perf mode on
   check_cli (646 calls) and gator whole scaffolds.
3. **Unit tests**: Array start-state equivalence (random cuts); DiagHash:
   `U ≤ L` ⇒ identical, and the counterexample (L < U ⇒ may differ) found by
   search; quiet-point equivalence; region warm-up across the strand
   junction; footprint ledger vs whole-subject replay (random interval
   sets, adversarial nearly-touching alignments); `HitHeap` replay order.
4. **Region-size independence** in perf mode: 1 kb … whole sequence,
   byte-identical (as performance_mode.md did for v1/v2).
5. **Memory gate**: peak RSS per thread under the budget on gator_whole5
   and a 250 Mb chromosome; ledger size reported.
6. **Per-phase core use** (blast_threading_research.md method, /proc
   sampling): the M9 gate's "wall ≈ CPU / N per phase".

## 12. Implementation order (after the reorg) and risks

| Step | Content | Gate | Risk |
|---|---|---|---|
| 0 | `engine/exec.rs`: pool, ordered sequences with handover, sequencer; t=1 = today | e2e identical, t=1 speed unchanged | overhead at t=1 |
| 1 | C and F/O parallel (traceback groups, per-query pipes, formatting); windowed subject decode | thread grid | memory of whole-subject decode until windowed |
| 2 | B parallel across subject chunks (A still serial) | thread grid | lane fill |
| 3 | A over U-A: Array/Exact exact starts; Hash §3.2 | chaos + grid, recompute counters | Hash recompute rate; proof of `U ≤ L` |
| 4 | batch pipelining + backpressure; split chunks as concurrent setups; per-query `stream_merge` | grid incl. split grid | memory with 2 batches in flight |
| 5 | phase B/C footprint groups inside one subject (few-subject case) | chaos, grouped vs ungrouped | conflict rate on dense self-hits |
| 6 | streaming library seeder + selector | seed digests identical vs scan | index memory, sort cost |
| 7 | perf-mode regions + ledger (§6.1) | region-size independence, check_cli perf | repair cost on abundant families |
| 8 | parallel lookup build, per-query maskers | identical | chain order in MB tables |
| 9 | quiet-point sub-chunks (only if 3b-type workloads matter) | chaos | overrun cost, rarity of quiet points for word 11 |

Main risks: (a) the DiagHash argument must be proved by test before step 3
ships (blastn_plan.md marks it "real"); (b) the batch chain bounds many-batch
runs on few-subject dbs (3b with reads): only quiet points or more chunks
help; (c) memory bandwidth at 64 threads; (d) footprint rule completeness:
`purge_common_endpoints` (gapped.rs:656) and traceback containment must be
covered by the footprint (perf.rs included traced alignments; keep that).

## 13. Open questions for the user

1. **MaskerAide integration:** should `rmblastn::call` run on the caller's
   rayon pool (shared, no oversubscription), or always single-threaded with
   MaskerAide owning all parallelism? (Proposal: caller's pool; inline when
   busy.)
2. **Quiet-point sub-chunks (§3.3):** worth building for few-huge-subject
   workloads, or accept ≈ #chunks parallelism in phase A there?
3. **Optional query-layer early start (§3.6):** allowed? It does no search
   work, only masking of records that are in the next batch under every
   possible boundary.
4. **Perf mode traceback deferral (§6.1 item 6):** RepeatMasker's
   `-max_target_seqs`/hit-list settings decide whether eager traceback is
   always safe; confirm the values MaskerAide passes.
5. **Results spill:** whole-chromosome perf-mode results are held until the
   query is written (output-sized). Spill sorted runs to the working
   directory above a budget, or keep in memory?
6. **Hash recompute fallback threshold (§3.2):** a fixed share (5%) of phase A
   time is a policy, not a data constant; OK, or prefer always-handover for
   Hash setups (simpler, scales only via pipelining)?
