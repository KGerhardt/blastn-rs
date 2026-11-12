# M9 proposal: subject axis first

Written 2026-11-12 (proposal only, nothing built or measured). Code
citations are at **44a0d4b** (`git show 44a0d4b:<file>`), because
`engine.rs`/`scan.rs` are changing in the working tree. Each
`engine.rs` range maps to an `engine/{setup,prelim,tback}.rs` item of the
reorg target (reorg_moves.md §1.5), and the design is written against
those names.

Lens: a **subject unit** (an OID range, or one 5 Mb subject chunk) is the
parallel unit, and **queries are the reduction axis** (blastn_plan.md M9).
The lens is dropped in three places: perf mode (query regions, §6), split
queries (chunk setups, §3.3), and huge single (query, subject) pairs
(interaction groups, §3.6).

---

## 0. Summary

| Item | Proposal |
|---|---|
| Parallel unit, prelim | `PUnit = (setup, contiguous run of subject chunks in OID/chunk order)`, sized by bases (§4) |
| Cross-unit state | Diagonal **array** and **exact**: provably none (§2.1). **DiagHash**: a small summary passed between units, with speculation and **op-log replay validation** (§2.2) |
| Batch chain | Serial only at "phase A done → mixer → next batch". Everything after phase A overlaps the next batch (§3.2) |
| Reductions | Per query, exact: canonical heap merge for the collector; an OID-ordered sequencer for culling/best-hit and the final heap (§3.5) |
| Scheduler | One rayon pool for the run (it can be shared with MaskerAide). Priority queue "oldest batch, latest stage first". Self-scheduled units in OID order, guided sizes at the tail (§4) |
| Thread-count independence | By construction: every value that reaches output is a function of the inputs alone (unit cuts, schedule and speculation are invisible). Gated with 1/2/3/8/20 threads, plus schedule fuzzing and forced-speculation modes at 1 thread (§8) |
| 1 thread | The same code path, but no speculation (a unit starts only after its predecessor), so there is zero overhead. This matters for MaskerAide's 1-thread calls |

---

## 1. What couples work today (44a0d4b)

| Coupling | Where | Kind |
|---|---|---|
| Diagonal state carried across subjects and chunks | one `WordFinder` per setup, `engine.rs:822`; `wf.subject_done_len` per chunk `engine.rs:917`; `ungapped.rs:648-670` | serial in OID/chunk order |
| Offset reset at `INT4_MAX/4` | `ungapped.rs:649` | a function of the cumulative chunk lengths only, so a prefix sum gives it |
| DiagHash insert takes the first stale cell on the bucket chain | `ungapped.rs:463-480`, called at `ungapped.rs:868` with stale window `window + delta + 1` | the cell layout depends on history: **real** |
| Batch boundaries | `take_batch` (`batch.rs:79`) with `batcher.next(saved_total)` `engine.rs:1069`; mixer `batch.rs:50` | serial chain on the *sum* of saved ungapped extensions |
| Split-query chunks | setups loop `engine.rs:786ff`, `stream_merge` `engine.rs:596`, called at `:1066` | ordered fold by chunk index; the chunks themselves are independent |
| Subject chunk merge | `gapped::merge_subject_chunk` (`gapped.rs:1577` @44a0d4b), `engine.rs:997` | ordered fold by chunk index within a subject |
| Prelim writer | `Writer::write` per OID `engine.rs:541`, at `:1054` | Collector: a heap, order-insensitive kept set (§3.5). Culling/BestHit: **arrival order** (hspfilter.rs `run`) |
| Traceback order and final heap | `jobs.sort_by` (OID asc, query desc) `engine.rs:1085`; `fin[qi].update` `:1156` | per-query heap, in OID order |
| Lane batching (gapped/traceback waves) | `GROUP_BYTES` `engine.rs:861`, `run_subjects_waves` `gapped.rs:1357`; `traceback_waves` `traceback.rs:1172` | output is independent of the grouping (gated), but lane fill depends on it |
| Observer events | `obs.chunk/gapped/prelim/traced` `engine.rs:966,981,1053,1154` | must come out in serial order |

---

## 2. Cross-unit diagonal state

Notation: `Wst = window + delta_raw + 1` is the hash's stale window
(`ungapped.rs:868`). A unit starts at a chunk boundary, where
`offset' = offset + clen + window` (`ungapped.rs:660`). Every stored
`level`/`last_hit` ends at or before `offset + clen` (an extension or word
end inside the chunk). So at the next chunk, `s_off_pos - level ≥ window +
s_off`.

### 2.1 Array and exact: no state crosses a unit (proof obligation P1)

- **Array** (concatenated query ≤ 8000, `ungapped.rs:161,600`). An entry
  left by an earlier chunk:
  - fails `s_off_pos < last_hit`;
  - passes `s_end_pos > last_hit + window`. That is the same branch the
    `flag` path takes (`ungapped.rs:772`), so a stale `flag` is
    irrelevant;
  - fails both off-diagonal range tests (`off_s_end - δ ≥ s_a` with
    `s_a = s_off_pos + wl - window`; `ungapped.rs:810-826`).
  - So a zeroed table at `offset = window` gives identical decisions
    (translation invariant: `bits31` is a no-op below `INT4_MAX/4`).
- **Exact** (perf mode): already cleared per chunk (`ungapped.rs:664`).
- **Consequence:** with these containers each unit starts from a fresh
  per-thread table and needs no predecessor.
- **Gate:** a debug assertion mode that runs every chunk from fresh state
  next to the carried state and compares the extensions.

### 2.2 DiagHash: summary, speculation, op-log validation

The hash is used when the concatenated query is over 8000
(`ungapped.rs:600`). That covers most megablast batches, every
RepeatMasker call (60 kb fragment → 120 kb concatenated), and long
queries.

**State that matters at a unit start.** It is per bucket (512 buckets), as
a chain of cells. A cell that is *stale* at the unit's first position
(`s - level > Wst`) stays stale at every later position. Such cells:
- are taken by the first insert walk that reaches them;
- act as a miss on `get`. Shown for the main diagonal and the off-diagonal
  tests above. A stale cell with the same diag is taken by insert as
  well, and if a duplicate diag sits deeper in the chain it is older,
  hence also stale.

So stale cells are **interchangeable placeholders**, and the state is:

`HashSummary = { L_b: cell count per bucket, live: [(bucket, chain position, diag, level, len, saved)] }`

where `live` are the cells not yet stale at the unit's first scan
position. At a chunk boundary `live` is tiny or empty: a cell is live
there only if its level lies within `Wst - window = delta_raw + 1`
(≤ ~30) bases of the previous chunk end, and it is live only for hits in
the first `delta_raw + 1` positions. In one-hit mode `Wst = 1 - wl < 0`,
so `live` is always empty at a boundary (the argument is the same).
Clearing at `INT4_MAX/4` sets `L = 0` at a position known from the
length prefix sums.

**Speculative run of a unit (used only when its predecessor isn't
finished).**
- Start with an "infinite placeholder" old region: an insert walk that
  passes the unit's own cells and reaches the old region takes old cell
  `j = next` (by induction, the cells taken from the old region always
  form a prefix of it).
- Record:
  - `u_b`: the old cells taken per bucket;
  - an **op log**, only for operations that touch the old region: insert
    walks entering it, `get`s that pass the unit's own cells. Each entry
    is `(bucket, op, diag, s_off_pos, result)`, about 16 B.
- Extensions, inits and digests are produced as usual and held in the
  unit's output.

**Validation (serial, in unit order, on the "sequencer" task).**
1. Given the predecessor's exact `HashSummary`:
   - a bucket with `u_b ≤ L_b` and no logged op inside the live band is
     **clean**;
   - otherwise, replay that bucket's logged ops against the real chain
     (placeholders plus live cells; pushes go at the head when the old
     region runs out). This is pure pointer work.
2. If every replayed `get` returns the same result as logged, **and**
   every insert lands in a cell of the same class (own cell / old-prefix
   index / pushed), the unit is valid. No decision changed, so no write
   changed, so nothing downstream changed. This holds across buckets too:
   two-hit off-diagonal reads cross buckets, but every read is checked.
3. Otherwise, **recompute** the unit exactly from the real summary. The
   recompute reuses a memo of the spec run's extension results keyed by
   `(q_off, s_off)` (extension is a pure function of the seed and
   subject), so it re-runs only the hash logic plus the extensions the
   spec run never did.
4. The successor summary:
   - valid unit: `L` unchanged (a spec run never pushes), and `live` comes
     from the unit's own last cells;
   - recomputed unit: from the exact run.

Why this beats the plan's per-bucket-count rule (blastn_plan.md M9 item
4):
- **Counts only:** "invalid if any `u_b > L_b`" fails on almost every
  early unit when per-bucket demand is spread out. With 512 buckets a
  record anywhere invalidates the unit, and P(record) ≈ 512/k at unit k
  for continuous demand.
- **Op-log replay** fails only when a changed layout *changes a read*,
  and its recompute avoids repeating most extensions.
- **Costs to measure (S2 counters):**
  - recompute rate;
  - log bytes per unit;
  - replay ns per op.
- **Fallback (selector, decisions.md "Kernel selection"):** if the
  measured recompute share for a setup exceeds a threshold derived from
  the measured costs, the setup switches to a mode where workers do only
  the stateless part (scan → seed lists per unit, in parallel) and the
  sequencer task runs the word finder in order. The choice is counted and
  never changes output.

**Proof obligations:** P2 (stale ⇒ placeholder), P3 (old-region prefix
property), P4 (replay soundness). Each gets a unit test on synthetic seed
streams against `DiagHash2` run serially (§8).

### 2.3 Sub-chunk splitting (only when units < threads)

- **Array or exact.**
  - Split a chunk at position `P`. The piece scans from
    `P - (concat_qlen + window)` with a fresh table, but only extends
    diagonals that can reach `P`. A diagonal spans at most `concat_qlen`
    subject bases, and aliased diagonals `d, d+len` have disjoint spans
    separated by ≥ `window` (since `len ≥ qlen + window`, `ungapped.rs:603`).
  - Warm-up costs ≤ 8 kb for the array. In perf mode the cost follows
    each diagonal's own reach (perf.rs@44a0d4b lines 29-35 give the
    argument).
- **Hash.** Mid-chunk the `live` set is large: every alignment crossing
  `P`. A warm-up can't recreate the chain *positions*, so a split would
  nearly always fail validation. Not proposed. Few-huge-subject plus
  long-query hash searches stay limited to #chunks in phase A (§7, W3b).

---

## 3. DAGs per phase

### 3.1 Per setup (a batch, or one split-query chunk)

```
Q  query layer: read+mask per record (par over records) ─┐
L  lookup build (par: per-thread counts → prefix sums)   ├─ setup S
                                                          │
P1[u]  for each unit u (par): scan + word finder (exact if pred. done, else spec)
         └─▶ V[u]  sequencer, unit order: validate/recompute, digest events,
                    saved_total += , HashSummary → u+1
                       └─▶ P2[u] (par): gapped waves over u's chunks, purge,
                                   chunk merge (subjects whole in u),
                                   per-subject tail (prelim e-values, reap,
                                   ungapped re-eval) → per-subject lists
                              └─▶ R1  per-query writer (§3.5)
all V done ─▶ mixer ─▶ next batch's Q/L/P1 may start   (batch chain, §3.2)
all R1 done ─▶ (split batch) stream_merge in chunk order, per query (par over queries)
           ─▶ T[g] (par): traceback groups = one subject's lists for all queries
                 └─▶ R2 per query: final heap in OID order, tback_pipe,
                        filter/sort/truncate (par over queries)
                        └─▶ O  format per query (par), write in query order
```

- **P1 → V edge.** V[u] needs P1[u] and V[u-1]. P1[u+1] does not wait
  for V[u]; that is the point of speculation.
- **A subject split across units** (a subject larger than one unit): the
  chunk merge, the subject's tail, and P2 for it run when its last unit
  has passed V. They are keyed by OID, so the merge order is the chunk
  order (`merge_subject_chunk` stays a fold).
- **P2 starts only on validated units.** It is the expensive DP work, and
  a recomputed unit's inits can differ. V lags P1 by about one unit, so
  this costs little.

### 3.2 Batch chain (BatchSizeMixer)

- Batch k+1's boundary needs only batch k's `saved_total`. That is a sum
  over units of *validated* phase-A counts (`engine.rs:922`), so it is
  exact and order independent.
- Batch k+1's Q, L and P1 therefore start when batch k's last V finishes,
  and batch k's P2, R1, T, R2 and O overlap batch k+1.
- After a split batch the next size is known at once
  (`batcher.next(0)`, `engine.rs:1069`). Batch k+1 can start immediately,
  concurrently with all of batch k.
- `$BATCH_SIZE` fixed (`Batcher::is_fixed`): no chain at all, so batches
  are independent.
- **Pipeline depth:** at most 2 batches past V (memory: lookups and hit
  lists). Batch-chain cost = phase-A tail of each batch (the last units
  finishing). Units are small at the tail (guided sizing), so the cost is
  ≈ one tail-unit time per batch.
- **Not proposed:** speculating batch k+1's boundary. `batch_size` is
  continuous in the hit count except at clamps, so a guess would usually
  be wrong. The waste rule forbids it unless measured cheap.

### 3.3 Split-query chunks (lens dropped: query axis)

- Chunks of one batch are independent setups: own lookup, own fresh
  `WordFinder` (`engine.rs:805,822`). So their P1/V/P2/R1 run
  concurrently, and the unit becomes `(chunk, subject unit)`.
- `stream_merge` is applied in chunk order per query. It is a cheap
  ordered fold; R1 outputs are buffered until their predecessors have
  merged.
- Memory: lookups of in-flight chunks. Cap in-flight setups at
  `max(2, budget / lookup_bytes)`.

### 3.4 Perf mode

See §6. Each query is its own batch, with no mixer (`engine.rs:759`
ignores `size`). Queries are independent, and within a query the regions
are independent.

### 3.5 Deterministic reductions

| Reduction | Today | Parallel, exact |
|---|---|---|
| Prelim collector heap (`HitHeap::update`, engine.rs:412) | serial in OID order | Each worker keeps a local `HitHeap(phl)` per query over the subjects it finished. Merge: union of the local survivors; keep top-`phl` under `cmp_lists` (a total order: e-value, score, OID, engine.rs:349). **Invariant to reproduce:** if the query's *total* list count `> phl`, every kept list's HSPs are e-value sorted (the heapify at `:418-424`); otherwise they keep score order. Order of the lists themselves: canonical OID order (no consumer reads the heap layout: traceback jobs re-sort at `:1085`, `stream_merge` sorts by OID at `:625-626`). Kept-set proof: the global top-`phl` ⊆ ∪ local top-`phl`. |
| Culling / best-hit prelim writer (`Writer::run`, hspfilter.rs) | arrival = OID order | **Sequencer**: per-subject lists enter a reorder buffer keyed by OID and are applied in OID order. The state is per query (trees per context), so it is sharded by query: parallel across queries, serial within one. |
| `merge_subject_chunk`, `stream_merge` | ordered folds | the same folds, triggered when the predecessor is present |
| Final heap `fin[qi]` (engine.rs:1156) | OID asc | traced lists buffered per query (≤ phl each), fed in OID order; parallel across queries |
| `tback_pipe`, `filter_list`, sort, truncate (engine.rs:1164-1170) | per query | parallel across queries, unchanged code |
| Observer events | inline | Events become data. They are buffered per unit/job and emitted by the sequencer in serial order (chunk/gapped/prelim in OID order; traced in job order). `Observer` stays `&mut`, single-threaded, and is not `Sync`. Digests are computed only when `digests(obs)` (engine.rs:245) |
| Counters (`saved_total`, diagnostics) | sums | sums of per-unit values (order independent) |

### 3.6 Huge single pairs (lens dropped: interaction groups)

- Inside one (query, subject) list, the gapped stage and the traceback
  are order dependent: containment against already-made HSPs (`Replay`,
  `gapped.rs:1120`; `TbReplay`, `traceback.rs:1264`). One list of 100k
  HSPs (genome vs genome) is then one serial job.
- HSPs interact only through overlap. A list therefore splits into
  groups that can't interact (worst-case `reach`, `gapped.rs:1207`
  @44a0d4b, going to attic): each group is replayed on its own and merged
  back in BLAST's score order. This is the perf-mode technique.
- Use it only when one job exceeds `total_work / threads`, measured from
  the list's init count.
- Memory risk as in performance_mode.md "Open: memory" (scaffold-long
  groups). Prefer the speculative-footprint variant.

---

## 4. Scheduling, load balance, memory

- **Pool:**
  - one `rayon::ThreadPool` per run, created once;
  - library API (`rmblastn::call`): accept an optional caller pool, so
    MaskerAide and blast-rs share threads and an idle MaskerAide worker
    steals intra-call units instead of oversubscribing. Without a pool:
    `threads = 1`.
- **Ordering:**
  - rayon's LIFO stealing does not respect the pipeline's priorities, so
    a small in-crate scheduler (`engine/sched.rs`, new in the target tree
    beside `prelim.rs`/`tback.rs`) keeps a priority queue of ready tasks
    and spawns them on the pool;
  - priority: older batch first; within a batch V > R1/R2/O > T > P2 > P1;
  - units are handed out in OID order (like BLAST's `GetNextOIDChunk`) so
    that reorder buffers stay short.
- **Unit size, by bases:**
  - `B = clamp(total_target_bases / (8·threads), lane_floor, 5 Mb chunk)`;
  - guided: later units shrink geometrically toward `lane_floor`;
  - `lane_floor` keeps P2 waves fed (measured lane fill; counted, never
    output-affecting);
  - inputs only (target size, threads) and a measured lane-fill rate; no
    data-tuned constants.
- **Speculation policy:**
  - P1[u] runs exact if V[u-1] is done when it starts, else speculative;
  - at 1 thread nothing is ever speculative;
  - under a saturated shared pool, speculation only uses otherwise idle
    workers.
- **Memory (2 GB/thread):**

| Item | Bound |
|---|---|
| Per-thread scratch: diag array (≤ 64 KB) or hash (reused, `clear`), `gapped::Workspace`, lane engines, unpack buffer (≤ 5 Mb + pad) | O(threads × ~(chunk + DP rows)) |
| In-flight units (unpacked chunk kept for P2, inits, op log) | window ≤ `4·threads` units past the oldest un-validated; ≤ ~20 MB each at 5 Mb chunks, so ≈ 80 MB/thread |
| Lookups | ≤ 2 batches (+ in-flight split chunks, capped). Dense 4^12 ≈ 64 MB each, sparse less |
| Hit lists | ≤ `phl` lists per query per batch, as serial |
| Perf mode | regions in flight ≤ `2·threads`; carried groups (the open risk, §6) |

- **Back-pressure:** P1 isn't scheduled past the window. The window is
  computed from the per-thread budget and the measured bytes per unit.

---

## 5. Serial remainder (Amdahl)

| Serial piece | Cost model | Expected share |
|---|---|---|
| V sequencer: summary passing, replay of touched buckets | O(logged ops), only for hash setups with speculation | < 1% of P1 unless recompute is frequent (then the selector falls back) |
| Recomputes on the V critical path | (recomputed units) × (hash logic + unmemoised extensions) | data dependent: **measure first** (S2) |
| Batch-chain tail | one tail unit per batch | many-small-batch read runs: 1–5% at 64 threads |
| Ordered folds (heaps, culling sequencer, `stream_merge`, final heap) | O(lists log phl) per query, parallel across queries | ≪ 1% |
| Setup scalars (`derive_batch`, Karlin) | per batch | ≪ 1% |
| Output write | memcpy of formatted per-query buffers | ≪ 1% |

---

## 6. Perf mode: region streaming (lens dropped for the query axis)

- **Units:**
  - queries (chromosomes) are independent: no mixer, no shared
    diagonals;
  - within a query, `RUnit = (query region [R0,R1), whole library)`.
- **Exactness:**
  - exact diagonals, cleared per subject (`ungapped.rs:496,664`);
  - the region scans from `R0 - (longest subject + W)` and extends in the
    warm-up only the diagonals that reach `R0`;
  - output depends neither on cut points nor on thread count
    (perf.rs@44a0d4b:29-35; gator W9 identical at 1 and 12 threads,
    32 kb–1 Mb regions).
- **Seeder:** the M9 **streaming library seeder** (coordinator note;
  parked `park/library-index`, whose index+join needed the query table
  and lost on timing):
  - library indexed once per run, read-only and shared by all region
    units;
  - each region streams its query words (with the lookup's segment and
    mask rules) past the index;
  - the seeds are bucket-sorted into BLAST's order: (subject chunk, scan
    position, query offset ascending or descending per table direction),
    seed_order.md "The order";
  - no query lookup table, so whole-chromosome queries need no 4^12 table
    per query.
  - Region size from the measured seed density: halve when the sort
    buffer would exceed its budget share.
  - Selection vs the scan seeder: by input sizes, gated identical.
    Measured paired timings: perf mode on the scan seeder costs the same
    as default on RepeatMasker calls, so the gain comes from region
    parallelism and no query table, not from the seeder's per-seed cost.
- **Gapped and traceback:**
  - per (subject, reach group);
  - groups finished inside a region run there (P2 inside `RUnit`);
  - carried groups go into an ordered carry list, flushed when no later
    region can reach them;
  - per subject, groups merge in score order; subjects in rmblastn's
    order.
- **Short queries** (≤ longest subject + 1): one region (diagonal keys
  join strands; `needs_whole_call`, perf.rs@44a0d4b:139).
- **Risk:** carried scaffold-long groups (2.76 GB at 38 Mb). Adopt the
  speculative-footprint branch's grouping before scaling past 1 Mb
  regions × 64.

---

## 7. Workloads: how each parallelises, expected scaling

Estimates are reasoning, not measurement. "8/64" means threads.

| # | Workload | Units that carry the work | Limits | Est. 8 | Est. 64 |
|---|---|---|---|---|---|
| 1 | **RepeatMasker rmblastn**: 60 kb fragments × few vs a repeat library (1–50 Mb, thousands of short subjects); hash container | OID-range units, ~lib/(8·T) bases, many subjects each; speculative hash with op-log validation; T by subject | batch chain per fragment (first batch 5000 bases → one fragment per batch); per-call setup; lane fill drops as units shrink; recompute rate unknown | 5–7× per call (calls ≥ ~100 ms) | 15–35× per call |
| 1′ | the same under MaskerAide with calls in parallel | **calls** (MaskerAide's axis), 1 thread each; shared pool lets idle workers steal intra-call units at the genome tail | none at saturation (≈ 100% efficient, no speculation) | ≈ 8× | ≈ 60× (tail absorbed by stealing) |
| 1″ | the same in perf mode (whole chromosomes) | region units, row 4 | – | – | – |
| 2 | **many subjects** (16S ~20k × 1.5 kb), few or many queries | OID-range units; array container when the batch concat is ≤ 8000, else hash | essentially none; T over thousands of pairs | 7–7.5× (BLAST: 4.9×) | 40–55× |
| 3a | **huge subjects, short reads** (reads vs 2.2 Gb, 84 seqs) | ~440 chunk units per batch; hash (concat > 8000) | batch-chain tail per batch; lookup build per batch (parallel) | 6.5–7.5× | 35–50× |
| 3b | **few huge subjects, long query** (4.7 Mb ecoli vs 4 genomes, megablast) | phase A: #chunks (~4–5); P2/T: interaction groups (§3.6) | phase A capped at #chunks (hash: no sub-chunk split, §2.3); BLAST 1.4× | 2.5–3.5× | 3–5× |
| 3c | **few huge subjects, short query** (≤ 4 kb per strand, array) | sub-chunk split with warm-up (§2.3) | warm-up ≤ 8 kb per piece | ~7× | 30–45× |
| 3d | **long query vs genome db** (chr21 46 Mb vs 2.2 Gb) | split-query chunks (1 Mb blastn, 5 Mb megablast) × subject chunks | in-flight lookups (memory cap) | ~7.5× | 45–55× |
| 4 | **perf mode**: whole chromosomes vs library | queries × regions (§6) | carried groups (memory and tail); library index build (once, parallel) | ~7.5× (perf.rs measured 7.1× at 12 on gator, with the old pipeline) | 40–55× per chromosome ≥ ~64 Mb; more with several chromosomes |
| 5 | **many reads vs a db** | per batch: subject units; pipelined batches | mixer chain: 1 tail unit per batch, many small batches when hits are dense | 6.5–7.5× (BLAST: 5.0×) | 30–50× |

Notes:
- Row 1 vs 1′: for a genome run, MaskerAide's call-level parallelism is
  strictly more efficient. Intra-call threads are for the tail and for
  single-call use; they cost nothing at 1 thread (§4 speculation policy).
- Row 3b is the weak case; BLAST's is weaker. Lifting it needs
  query-side parallelism inside one hash setup, which BLAST semantics
  make order dependent (open question Q3).

---

## 8. Testing thread-count independence

1. **Gates at several thread counts:** e2e (1938 cases), check_cli (646),
   seed_scan, conformance, each at 1, 2, 3, 8 and 20 threads on the
   workstation (odd counts break even splits), and 64 on Anvil once.
   Byte comparison only.
2. **Schedule independence without many cores**
   (`BLAST_RS_SCHED=…`, devtools feature):
   - `spec=always`: every unit speculative even at 1 thread (exercises
     validation/replay);
   - `spec=invalid`: every validation forced to recompute (exercises the
     recompute and the memo);
   - `order=shuffle:SEED`: random task execution order and random legal
     unit cut points (random sizes, sub-chunk splits where allowed);
   - `delay=SEED`: injected sleeps at task boundaries.
   - Each mode must be byte identical to the default and to `-threads 1`.
     Run it in CI with a few seeds per case on a corpus subset.
3. **Observer digests:** the digest stream (chunk, gapped, prelim,
   traced) is identical across thread counts and sched modes. This checks
   stage-level identity and localises a divergence.
4. **Property tests (cheap, unit level):**
   - hash: random seed streams split at random unit boundaries;
     speculative + validated/recomputed vs one serial `DiagHash2` run,
     with identical per-hit decisions (P2–P4);
   - array/exact: fresh-state-per-chunk vs carried state (P1);
   - heaps: local-heap merge vs serial `HitHeap::update` on random lists
     with tied e-values and scores, list order and HSP order compared;
   - culling sequencer: arrival-order shuffles of per-OID results, which
     the reorder buffer must make identical.
5. **Counters reported** (devtools): units, speculated, validated, buckets
   replayed, recomputed, extensions memo-hit, lane fill, batch-chain idle
   time. Per-phase core-use timeline via `/proc/<pid>/task/*/stat`
   sampling (blast_threading_research.md method). The M9 gate asks for
   it.

---

## 9. Staged implementation (after the reorg, on `engine/`)

| Stage | Content | Gate | Risk |
|---|---|---|---|
| S0 | Make units explicit at 1 thread: `prelim::Unit`, `HashSummary` in/out of `WordFinder`, events-as-data with a sequencer, canonical heap merge. `run_on` = scheduler over tasks, inline execution | e2e/check_cli identical; P1 assertion mode | refactor churn; needs reorg done |
| S1 | Speculation + op log + replay + memoised recompute, at 1 thread under `spec=always/invalid` | identical in all sched modes; recompute counters on the corpus | **the recompute rate decides the rest of the design** for hash workloads (RM, megablast) |
| S2 | Pool + scheduler: P1/V/P2 parallel within a setup; T by subject; R per query | multi-thread gates, digest identity | priority inversion, memory window tuning |
| S3 | Batch pipelining, concurrent split chunks, parallel query layer + lookup build, parallel format | same + core-use timelines (rows 3d, 5) | lookup memory at 64 threads |
| S4 | Perf mode region units + streaming library seeder | perf gate identical at all cut points and threads; check_cli in perf mode | carried-group memory |
| S5 | Sub-chunk split (array/exact) and interaction-group split of huge pairs | sched fuzz with random cut points | reach-bound memory |
| S6 | Library API with a caller pool (MaskerAide) | rmblastn API test; MaskerAide driver_check | API stability (decisions.md: `rmblastn::call` stays stable) |

---

## 10. Open questions for the user

1. **Hash fallback.** If S1 shows high recompute rates on RepeatMasker or
   megablast setups, is "parallel scan, serial word finder, parallel
   everything after" acceptable as the selector's fallback, or should
   effort go into a better summary?
2. **Shared pool.** Should `rmblastn::call` take a caller-supplied pool
   (MaskerAide shares threads), and stay 1-thread by default?
3. **Row 3b** (long query × few huge subjects, hash): accept ~#chunks
   parallelism in phase A, or research query-side splitting inside a hash
   setup (order dependent; needs its own validation scheme)?
4. **Default `-num_threads`**: 1 (BLAST's default) or all cores? Is
   `-mt_mode` accepted and ignored (plan says yes)?
5. **Pipeline depth**: 2 batches in flight (more memory, less chain idle)
   — fine as the default?
6. **Order of S4 vs S2–S3**: perf-mode regions (the RepeatMasker use
   case) before default-mode threading, since they are independent?
