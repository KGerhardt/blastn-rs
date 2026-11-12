# Batch pipelining and concurrent split-query setups (M9 T4)

Agent-written design, 2026-11-12, at HEAD 3202fb5 (M9 T3). It plans plan.md
M9 stage T4 on top of `scheduling.md` (the caller-first scheduler
`sched::caller_first`, one pool, per-worker state). One measurement was run
for it (§7.1). Everything else is quoted from `array_review.md`,
`small_calls.md`, `pipeline_taskgraph.md`, `subject_axis.md` and
`query_region_axis.md`.

## 0. Summary

- **What overlaps.** Batch k+1's setup (query layer, lookup, kernels) and
  its prelim units can run alongside batch k's traceback and output once
  batch k+1's boundary is known. In chain mode that is when batch k's last
  prelim unit commits. With no chain (perf mode, a fixed `$BATCH_SIZE`,
  after a split batch, after an all-empty batch) the boundary is known at
  once. The chunks of a split batch are independent setups, so they run
  concurrently, and their `stream_merge` stays in chunk order.
- **How output stays identical.** One thread, the caller, still applies
  every order-dependent effect, in the order the serial loop applies it:
  `obs.lookup`, `dg`, `saved_total`, the batch-size chain, each setup's
  `Writer`, `stream_merge`, the traceback heap, `obs.traced`, the sink and
  errors. Helpers only produce data: a built frame, or a unit's or group's
  result. Nothing is buffered or replayed into the observer, because the
  caller emits each event at its serial point, as it does today.
- **Memory.** In chain mode the depth is structurally 2: batch k+2's
  boundary needs batch k+1's commits, and the caller makes those only after
  `sink(k)`. In unchained runs, frames are admitted against a byte budget.
  The budget uses each frame's measured size, extrapolated per query base,
  and defaults to half of the 2 GB/thread target.
- **Scheduling.** The caller-first caller walks the serial item sequence
  across batches. Helpers claim from the open streams in serial priority.
  In the caller's own stream they claim from the back of the window
  (scheduling.md §2.2). In streams the caller has not reached they claim
  from the front, where unit 0 of a fresh frame is exact, so the caller
  adopts it without a replay.
- **Gain.** Perf mode: about +20% at 8 threads (array_review §3c). Many
  queries against a small db: about +5% (measured share, §7.1), and up to
  +10–15% with the optional phase-A release (P4). Many queries against a
  genome: up to about +30% while the output decode stays serial. A split
  query against a target of few units: up to min(chunks, T)× on the prelim
  stage, from about 1× today. One-batch, unsplit runs gain nothing.
- **Stages.** P0 is a refactor with no behaviour change (frames, word
  finders over reusable buffers, a unit split computed once). Then P1
  (split chunks concurrent), P2 (unchained batches), P3 (the chain) and,
  optionally, P4 (release the chain after phase A). Every stage is gated
  byte-identical over the thread grid and chaos schedules, with new
  pipeline cases.

## 1. What the code does now

`engine::run_on` (src/engine/mod.rs) runs one loop per batch, entirely on
the calling thread, and opens parallelism only inside a stage:

```
size = batcher.first()
loop:
  n = perf_mode ? 1 : take_batch(lens[at..], size)            // B(k)
  plan = plan_chunks(...)  (None in perf mode)
  full = build(kept); [derive_batch; stored masks; build_chunk for EVERY chunk]   // S(k), serial
  for each setup (one, or one per chunk):
     derive_batch_searchsp; skip if no valid context
     prelim::run_setup:  build_lookup → obs.lookup → units() → units in parallel,
                         commit in order (dg, saved_total, obs.chunk/gapped/prelim, writer)
     split: stream_merge(global, lists, chunk parts)          // M(k), chunk order
  size = split ? batcher.next(0) : batcher.next(saved_total)  // chain release
  tback::traceback_batch (groups in parallel, applied in order, obs.traced)   // T(k)
  sink(tgt, recs, first..at, results)                          // O(k), serial
```

The state that crosses setups and batches, and who touches it:

| State | Scope | Order rule |
|---|---|---|
| `batcher` (the `CBatchSizeMixer` chain), `at` | run | `next(saved_total(k))` after every prelim commit of batch k; `next(0)` after a split batch or an all-empty batch |
| `dg` (digest batch, last oid) | run, across setups | incremented at each chunk commit whose oid ≤ last oid, so the numbering depends on setup order |
| `saved_total` | batch | an integer sum over commits, so order-free, but complete only after every commit |
| `obs` events | run | `lookup(k.c)`, then per chunk `chunk`/`gapped`, per subject `prelim`, …, then `traced(k)`, then `lookup(k+1)` |
| `Writer` (prelim heaps, culling, best-hit) | setup | in OID order (commit) |
| `global` + `stream_merge` | batch | in chunk order |
| `fin` heaps, traceback pipes | batch | in job order (applied in order) |
| sink (`TabularWriter`: `subjects` cache, `processed`, comments) | run | batch order; output bytes stream per batch |
| errors | run | the first error in serial order, after the sinks of every earlier batch |
| `WordFinder` / diagonal state | setup | fresh per setup (`new_wf()` in `run_setup`), so **nothing crosses setups** |

Two facts make T4 possible:

1. **No search state crosses setups.** Each setup builds its own lookup,
   word finder and writer. A setup's results depend only on its frame
   (query batch, parameters, lookup) and the target.
2. **When batch k+1's boundary is known.** This table settles brief point 1:

| Case | Boundary of k+1 known | Source |
|---|---|---|
| mixer chain, unsplit batch | after **all** of k's prelim commits (`saved_total`) | `batcher.next(saved_total)` |
| split batch k | at k's planning (`plan_chunks` depends only on lengths) | `batcher.next(0)` |
| batch k with no searchable record | immediately | `batcher.next(0)` |
| `$BATCH_SIZE` set (`Batcher::is_fixed`) | always | fixed |
| `-perf-mode` | always: `n = 1` whatever `size` is. `batcher.next(...)` is still called, but its value is never read | run_on line `if r.perf_mode { 1 } ...` |

So perf mode does go through the batcher, but it has no chain dependence.
Its batches are fully independent apart from the ordered effects above.

## 2. The dependency graph

Per batch k: `B(k)` boundary, `S(k.c)` frame build per setup (c = chunk, or
one setup), `P(k.c)` prelim units, `C(k.c)` its commits, `M(k)` merge,
`T(k)` traceback groups, `O(k)` sink.

| Edge | Kind | Why |
|---|---|---|
| `C(k) → B(k+1)` | data (chain mode only) | the mixer needs the batch's saved total |
| `B(k) → S(k.c)` | data | the frame needs the batch's records |
| `S(k.c) → P(k.c)` | data | units need the frame |
| `P(k.c) → C(k.c)` | data, plus validation for hash units | |
| `C(k.c) → C(k.c+1)` | **order** | `dg`, observer |
| `C(k.*) → M(k) → T(k)` | data | traceback needs every prelim list |
| `T(k) → O(k)` | data | |
| `T(k)`'s events → `C(k+1.0)`'s events | **order** | observer: `traced(k)` before `lookup(k+1)` |
| `O(k) → O(k+1)` | **order** | output bytes, `TabularWriter` caches |

The **order** edges constrain only the thread that applies effects (the
caller). Everything else is parallel data flow. In particular `S(k+1.*)`
and `P(k+1.*)` depend on nothing from `T(k)`/`O(k)`, so they can run while
the caller is in `T(k)`/`O(k)`. Their commits wait their turn.

What cannot overlap. Batch k's prelim tail (its last units running) cannot
be filled by batch k+1 in chain mode, because k+1's size is unknown until
those units commit. It cannot be filled by `T(k)` either, because which
lists survive the prelim heap depends on every subject. The only lever on
that tail is P4: release the chain after phase A, before the gapped DP.

## 3. Design

### 3.1 Frames

A frame is everything `run_setup` builds before its first unit, built off
the serial path, owned by an `Arc`, and dropped after its last commit:

```rust
/// One setup's search state: a whole batch, or one chunk of a split batch.
/// A pure function of (batch records, chunk, run options, target totals):
/// whoever builds it, it is the same.
pub(crate) struct Frame {
    pub(crate) batch: usize,
    pub(crate) chunk: Option<usize>,
    pub(crate) setup: QueryBatch,
    pub(crate) bp: BatchParams,
    /// all contexts invalid: BLAST skips the chunk (no lookup event)
    pub(crate) skip: bool,
    pub(crate) lookup: Lookup,
    pub(crate) kern: QueryKernels,          // scheduling.md §4.2
    pub(crate) wp: NaWordParams,
    pub(crate) cut: NaCutoffs,
    pub(crate) gs: GapSetup,
    pub(crate) hash: bool,
    /// each unit's starting diagonal offset (hash; prefix sum over chunk lengths)
    pub(crate) offs: Vec<i32>,
    /// measured: lookup + query + kernels (memory admission, §4)
    pub(crate) bytes: usize,
}

/// A batch: its records, its split plan, its full setup (statistics and
/// traceback of a split batch), and its frames as they are built.
pub(crate) struct BatchPlan {
    pub(crate) k: usize,
    pub(crate) records: std::ops::Range<usize>,
    pub(crate) idx: Vec<usize>,
    pub(crate) plan: Option<Vec<ChunkPlan>>,
    pub(crate) full: OnceLock<Result<(BatchParams, QueryBatch), String>>,
    pub(crate) frames: Box<[OnceLock<Result<Arc<Frame>, String>>]>,
}
```

- **The unit split** (`prelim::units`) is computed **once per run**
  (array_review §3a). It depends only on the target and the thread count,
  and frames share it through an `Arc<[Range<usize>]>`.
- **No self-reference.** Today `WordFinder<'a>` borrows the setup's query
  and lookup, and worker states are kept per setup on a stack. With frames
  in an `Arc`, a stored `WordFinder` would borrow its own frame. Instead:
  - Split the allocations out: `WfBuffers` holds the diagonal array or hash
    table, the hit-level vectors and the op log.
  - `WordFinder::view(&Frame, &mut WfBuffers)` builds a word finder per
    unit with no allocation. `into_buffers()` returns the buffers when the
    unit ends.
  - `WfBuffers` and `Scratch` live in the per-worker scratch for the whole
    run (scheduling.md §4.3). This also settles that document's "recycle
    diagonal buffers across setups" item.
  - A unit holds the frame's `Arc` only while it runs.
  - Gate: an allocation counter (devtools) shows 0 allocations per unit
    after warm-up.
- **The caller's real word finder (hash setups)** is a view over buffers
  the caller owns. It lives only while the caller is in that frame's stream.
- **Adopting unit 0.** At a frame's start the real diagonal state is
  known: empty, at the first unit's offset. Unit 0 run by any thread from
  fresh buffers, non-speculatively and with no log, is therefore the real
  run. Its `WfBuffers` (table contents and offset) **become the caller's
  real state**: the caller swaps them in instead of replaying. This
  generalises scheduling.md's "unit 0 is the caller's": unit 0 is exact
  whoever runs it, provided it starts from fresh state.
- **Lifetimes and the gate.** Run-level borrows (`&Resolved`, `&Target`,
  `&Run`, the oid list) live for all of `run_on`. Setup-level state is
  `Arc`-owned. So scheduling.md §2.7's gate moves from per setup to **per
  run**: one `Gate`, closed by a drop guard as `run_on` returns. Helper jobs
  dereference only run-level pointers, and only inside the gate. That is the
  same unsafe core with one fewer lifetime.

### 3.2 Who applies effects: the caller, in serial order

The caller executes the serial sequence. For each batch k, it:

1. **B(k)** (chain mode): `take_batch` with the size the chain gave. The
   error "a query batch size that reads nothing" is raised here, in serial
   position.
2. For each setup c, **S/P/C(k.c)**:
   - takes the frame (built by a helper, or by itself now) or its build
     error, and returns that error here;
   - emits `obs.lookup(&frame.lookup.plan)`, which moves out of `run_setup`
     to this serial point;
   - commits the units in order: real, validated, or adopted. This is
     `prelim::commit`, unchanged: `dg`, `saved_total`, `obs.chunk/gapped/
     prelim`, `writer.write`;
   - finishes the writer, then runs `stream_merge` into `global` in chunk
     order.
3. **Release B(k+1)**: `batcher.next(saved_total)`, or `next(0)`, which is
   already released at planning time for a split batch. This opens batch
   k+1's frame-build items and unit streams to helpers.
4. **T(k)**: traceback groups. They are applied in order, with
   `obs.traced`, and the caller traces groups itself in order (caller-first).
5. **O(k)**: `sink(k)`. Formatting goes through `sched::fill`, and the
   sink's cross-batch state stays on the caller.
6. Continue with k+1. Its units are mostly DONE by now, so the caller
   validates or adopts them.

The observer's event order, `dg`'s numbering, the writer and heap orders,
the sink order and the error order are therefore **exactly** the
single-thread ones, by construction. The determinism argument is
scheduling.md §6, applied to one longer item sequence: (a) the caller
commits in sequence order; (b) each committed result is real, validated or
adopted (adoption is real: §3.1); (c) frames are pure functions of their
inputs, so a frame built early equals the frame built late.

**Errors and partial output.** A helper's error, whether from a frame
build or a unit, is stored in its slot and never reported by the helper.
The caller reaches it at its serial position: after `sink` of every earlier
batch, which is exactly where the serial run fails. Unit results of batches
past an error are dropped. This matters because output streams per batch,
so the bytes written before an error must be the serial run's.

**Note: frame builds can't fail earlier than serial.** Frame errors (bad
stored masks, `derive_batch` failures) come from the frame's inputs only.
Building early only moves *when* the error is computed, never which error
is reported first.

### 3.3 Chain mode: overlap T(k) + O(k) with S(k+1) + P(k+1)

- The release point is step 3. The caller then spends `T(k) + O(k)` on
  batch k. Helpers build frame k+1 (one item; its internal parallelism is
  not T4's), then claim k+1's units from the front.
- **Hash setups.** k+1's unit 0 is adopted. Its later units are
  speculative and logged, and the caller replays the logs when it reaches
  them. That is the same serial replay work as today (the caller already
  replays every log), only later.
  - The replay's serial share (10–20% of unit work, small_calls) becomes
    the critical path sooner. Bucket-restricted replay (small_calls §3.4)
    is its fix and is independent of T4.
  - Logs held while the caller is in `T(k)/O(k)` are bounded by the window
    and counted in `held_bytes` (scheduling.md §2.5). Gator: 24.5 M ops ×
    24 B ≈ 590 MB with today's window, so the budget matters here.
- **Depth is 2, structurally.** Batch k+2's boundary needs batch k+1's
  commits. The caller makes them only after `sink(k)`. So at most two
  batches hold frames: k (its frame is kept for traceback, plus `global`)
  and k+1.

### 3.4 Split batches: chunks as concurrent setups

- Today every chunk's `QueryBatch` is built up front
  (`chunks.iter().map(build_chunk)`) and the chunks are searched in turn.
- Under T4 each chunk's frame is one build item. Its units form one stream.
  The streams follow in chunk order.
  - **Admission.** At most F frames are built ahead (§4). Chunk frames are
    built lazily, so a 50-chunk query no longer holds 50 `QueryBatch`es.
  - **Concurrency.** Helpers idle in chunk c's window (its last units
    running) claim from chunk c+1's front: frame build, then unit 0
    (adopted). With few units per chunk (a short target, a `-subject`
    pair), chunks are the parallel axis. Today such a run is serial:
    `units()` cannot cut below one subject.
  - **Merge order.** `stream_merge` stays a fold in chunk order on the
    caller. It is cheap (a list map and merge per query); if it ever shows
    up in timings, it parallelises per query (`fill`) without changing
    order.
- **The chain after a split batch** is `next(0)`, known at planning. So
  batch k+1 (and its frames) is released *before* k's first chunk runs and
  queues behind k's chunks in serial priority.
- **The full setup** (`full`, `derive_batch` over the whole query) is
  needed only by traceback and statistics (`chunk_sp`). It is one more
  build item, ordered before chunk 0's frame (chunk frames need `chunk_sp`).

### 3.5 Unchained runs: perf mode, `$BATCH_SIZE`, empty batches

- Every boundary is known from the lengths, so batches are released as fast
  as frames are admitted (§4).
- Perf mode is the workload array_review §3 measured. Today there are 26
  setups of about 6 ms, each with a ~1 ms tail, 0.8–1.0 ms of serial
  per-setup start-up, and 10 ms of between-setup barriers out of 170 ms.
  With T4:
  - the unit split is computed once (P0);
  - worker buffers are kept (P0);
  - setup k+1's frame build and units fill setup k's tail and its
    traceback/output gaps.
- **Ordering with T7.** T7 later cuts perf-mode queries into regions with
  warm-up. Regions are units of a frame, so T7 slots into this structure:
  a region stream per query frame, frames pipelined.

### 3.6 Optional P4: release the chain after phase A

`saved_total` is a sum of per-chunk `saved` counts from phase A (scan and
ungapped). Phase B (gapped DP, chunk merge, reap) never changes them. So:

- Split `run_unit` into A and B items. B needs A's inits.
- Let the caller commit A results in order. For hash units, A is where
  validation happens (pipeline_taskgraph.md §2, subject_axis.md §3.1).
- Release B(k+1) as soon as every A of batch k is committed, before batch
  k's gapped tail. This also fills the part of the prelim tail spent in
  gapped DP.

Cost: two item kinds per unit, A-results held until B runs, and SIMD waves
that span the B item, not A+B. Do it only if P3's counters show the
gapped tail is a large share of the per-batch tail (§6, `tail_B`).

## 4. Memory bound: how many frames in flight

What a frame and its in-flight results cost:

- **Frame**: the lookup (`Lookup::heap_bytes()`, a new accessor: chain heads
  plus position arrays; tens of MB for a 5 Mb megablast batch), the query
  (`QueryBatch`, masks) and the kernels (`SimdQuery`/`Profile`). It is
  measured once built: `Frame::bytes`.
- **Results held**: unit results and hash logs in DONE slots
  (`held_bytes`, scheduling.md §2.5), plus batch k's `global` lists while
  k+1 runs. Those lists are bounded by `hitlist × HSPs`, which BLAST keeps
  anyway.

Rules (decisions.md "Kernel selection": input properties and in-run
measurement only):

1. **Chain mode**: depth ≤ 2 by construction (§3.3). Batch k+1's frame is
   always admitted.
2. **Unchained** (split chunks, perf mode, fixed batches): admit the next
   frame build while both of these hold:
   - (a) some helper would otherwise be idle: every open stream has no FREE
     item within its window;
   - (b) `Σ live Frame::bytes + held_bytes + est(next) ≤ budget`, where
     `est(next) = (Σ bytes / Σ query bases over frames built so far) ×
     next frame's query bases`. The query bases are an input property and
     the ratio is measured. Before the first frame is measured, depth is 2.
3. **Budget**: `-sched-mem` / `BLAST_RS_SCHED_MEM`, shared with
   scheduling.md §2.5. Default: half the 2 GB/thread target × threads,
   leaving the other half for the target, the index, the traceback and the
   output. This is a resource limit, not a data constant.
4. **Floor**: one frame is always admitted (the caller's), so a frame
   larger than the budget still runs, serially, as it does today.
5. **Count cap**: H+1 frames ahead at most. More cannot be busy at once.

Admission changes only *when* a frame is built, never its contents, so it
cannot change output. A devtools override `BLAST_RS_PIPE_DEPTH=1` disables
pipelining: the A/B switch for measuring gain, and a gate cell.

## 5. Composition with the caller-first scheduler

scheduling.md §8 S6 already names T4 as "a second stream the helpers can
claim from once batch k+1's boundary is committed". Concretely:

- **`sched::Pipeline`** (run-level, owned by `run_on`) holds the **open
  streams in serial order**: a `VecDeque` of type-erased `Arc<StreamShared>`
  (prelim units of frame k.c; traceback groups of batch k; formatting items
  of `O(k)`), plus **build items** (frame k.c, full setup k).
  - The caller opens a stream when it gets the stream's input: units when
    the frame exists, groups when `global` is merged, format items when
    traceback is done.
  - The caller closes the stream when it leaves it.
  - Build items are pushed at release (§3.2, step 3) and by admission (§4).
- **The helper loop** claims in serial priority:
  1. the caller's current stream, back-first within the window
     (scheduling.md §2.2, unchanged);
  2. then each later open stream or build item in serial order,
     **front-first**: the caller arrives at the front, and unit 0 of a fresh
     frame is adoptable (§3.1). A helper that needs a frame not yet built
     builds it (`OnceLock::get_or_init`, one builder, others move on).

  Earlier serial position always wins. So while the caller is in `T(k)`, a
  helper finishing a k+1 unit takes a free traceback group of k before
  another k+1 unit. While the caller is in `O(k)`, formatting items come
  first.
- **The caller's path when no core is idle** (`live == 0`) is today's
  1-thread loop: it builds each frame itself, runs units for real with
  merging (scheduling.md §2.4), and nothing is speculative. T4 adds no work
  when there is no idle core.
- **Helper jobs.** H as in scheduling.md §2.6. Top-up runs after every
  commit *and* after every stream open or release. Otherwise a release
  during a long `T(k)` would wait for the next commit to wake helpers.
- **Caller-pool API (T5).** A `rmblastn::call_in` caller is the caller of
  its own pipeline. Idle workers of the shared pool help its frames as they
  help its units. Nothing new.
- **Interim on today's `sched::ordered`** (if P1 lands before S3): one
  ordered stream over `(chunk, unit)` items of one batch. Its items:
  - a chunk's frame is built by the first worker to need it
    (`OnceLock`);
  - lookahead is capped at F frames;
  - commits run in order on the caller, which emits `obs.lookup` at a
    chunk's first item;
  - hash unit 0 of each chunk is adopted.

  P2/P3 need the multi-stream pipeline, so they land after S3.

## 6. Counters (`BLAST_RS_TIMING=1`)

`timing` phases today are wall-clock intervals on the caller. Under T4 they
overlap, so:

- keep them as *caller* time per phase;
- add, per run:
  - frames built by a helper vs by the caller;
  - adopted units 0;
  - the largest number of live frames and the largest live bytes, against
    the budget;
  - per batch, the prelim tail (`tail_A`, `tail_B`: from the first idle
    helper to the last A or B result);
  - helper-busy time on items of a later batch than the caller's (the
    overlap T4 buys);
  - stalls: the caller waiting on a frame not yet built.

## 7. Expected gain

### 7.1 Measurement (one run each, `nice -n 10`, ext4)

The workload is 2000 × 150 b reads, simulated from `16S_seqs.fa` with 3%
substitutions (`/tmp/claude-1000/t4/r16.fa`). It ran against db16S, megablast,
`-max_target_seqs 50`, with the release binary at 3202fb5:

| threads | wall | user | units | traceback | output | setup + lookup |
|---|---|---|---|---|---|---|
| 1 | 66.7 s | 66.7 s | 63.7 s | 2.57 s | 0.44 s | 0.02 s |
| 8 | 11.9 s | 89.6 s | 11.3 s | 0.50 s | 0.13 s | 0.02 s |

- Output was identical (md5): 96,132 lines.
- The run has about 17 batches: 544 speculative hash units / 32 units per
  setup at 8 threads.
- At 8 threads the overlappable work, `T + O + S`, is 0.65 s of 11.9 s
  (5.5%).
- The per-batch prelim tail is about 0.66 s per batch / 4 unit waves / 2 ≈
  80 ms, or about 1.4 s in total. P3 cannot recover it; P4 recovers only
  its gapped part.
- The 1.34× work inflation (user 89.6 vs 66.7 s) is hash speculation.
  That is T3's and small_calls' concern, not T4's.

### 7.2 Per workload

| Workload | What T4 recovers | Estimate at 8 threads (2–3 threads) |
|---|---|---|
| Perf mode, many short queries (rs perf: 26 setups, E 0.57) | setup tails, per-setup start-up, between-setup barriers | +20% on top of P0's +12% (array_review §3); +5–10% at 2/3 |
| Many reads vs a small db, mixer chain (r16 above) | `T(k) + O(k) + S(k+1)` | about +5%; P4 adds part of the 1.4 s tail, ≤ +10% more (unmeasured) |
| Many queries vs a genome (zf-like: traceback + output decode ≈ 40% of a batch at 8, array_review §1) | the serial output decode and traceback tail of k under k+1's prelim | up to about +30% per batch while the decode stays serial. decode_ranges.md shrinks the decode itself, and this gain with it |
| Split query vs a target of few units (`-subject` pair, short library) | chunks concurrent (today serial, about 1 core) | up to min(chunks, T)× on prelim; the traceback is unchanged |
| Split query vs a large db | chunk tails, serial chunk frame builds | +5–15% |
| One batch, unsplit | nothing | 0 (no cost: no stream ever opens) |

## 8. Staged implementation and gates

Each stage is gated byte-identical with `run_gates.py full` (seed_scan
checks digest order; e2e; check_cli gator_slice, alu_chr21_1M,
contigs_chr21_400x5k) at `-threads` 1, 2, 3 and 8, and with the 1-thread
chaos schedule.

**New e2e "pipeline" cases** (oracle outputs from stock BLAST/RMBlast, as
usual):

- **Mixer chain**: a reads-vs-db16S case with ≥ 10 batches and no
  `BATCH_SIZE`, e.g. 400 simulated reads. It checks that the chain's
  boundaries, and so the outputs, are unchanged.
- **Mixed split/unsplit**: records of mixed lengths with a small
  `CHUNK_SIZE`, so batches alternate split and unsplit, including an
  all-empty batch (a record of only Ns or of length 0).
- **Few-unit split**: `gator` vs `subj:gator` at `CHUNK_SIZE` 20000 (exists
  in `split_cases`), measured for speed too.
- **Perf mode, many queries**: check_cli `-perf-mode` rows.

**Fault injection (devtools).** `BLAST_RS_FAIL_AT=<batch>:<stage>`, with
stage one of frame, unit, tback or sink. The stdout bytes and the error text
must equal the 1-thread run's at every thread count and depth, including a
failure in batch k+1's frame while batch k is in output.

**Pipeline chaos** (extends scheduling.md §6.1). On one core, each run:

- builds frames in a seeded random order, up to a random depth, for every
  frame whose boundary is known;
- runs units of released batches before the caller arrives, shuffled;
- adopts or replays unit 0 at random;
- forces `BLAST_RS_PIPE_DEPTH` from 1 to 4.

Seeds 1..=5, md5 against the default 1-thread run.

| # | Work | Gate beyond the full set × thread grid |
|---|---|---|
| P0 | No behaviour change. `Frame` / `BatchPlan` split out of `run_on` and `run_setup` (`build_frame`); the unit split computed once per run; `WfBuffers` + `WordFinder::view` (per-worker, run-long); `obs.lookup` moved to the caller's stream start; fault-injection hook; `Lookup::heap_bytes`. Can land now, before scheduling S2/S3 | seed_scan; 1-thread wall not worse on alu/contigs/rs perf; allocation counter 0 per unit after warm-up; rs perf at 8 threads gains about +12% (array_review §3a,b) |
| P1 | Split chunks concurrent within a batch: chunk frames lazily built as items, unit 0 adoption, F-frame lookahead. On `sched::ordered` (interim, §5) or on `caller_first` if S3 has landed | e2e `split_cases` over the grid + chaos; few-unit split speed reported (expected ≥ 4× prelim at 8); peak RSS of a 50-chunk query ≤ today's |
| P2 | Needs scheduling S2 (one pool, so `TabularWriter`'s private pool doesn't oversubscribe) and S3. The multi-stream `Pipeline`, priority claiming, unchained batch release (perf mode, `$BATCH_SIZE`, after split or empty batches), admission (§4) | e2e `multibatch` (`BATCH_SIZE=7000`), `spot/*/batch`; check_cli `-perf-mode`; pipeline chaos; fault injection; peak RSS ≤ budget; rs perf E at 8 reported (target ≥ 0.75) |
| P3 | Chain release at `C(k)`; `T(k)` + `O(k)` overlapped with `S(k+1)` + `P(k+1)` | the mixer-chain and mixed cases; seed_scan (digest batch numbering across pipelined setups); fault injection at every stage; r16 at 8 reported (target ≈ +5%) |
| P4 | Optional: A/B items, release after phase A. Only if P3's `tail_B` share justifies it | as P3; recompute counters unchanged; wave-fill counter not worse |

## 9. Risks

- **Observer order** (high impact, low risk once structural). Every event
  must come from the caller at its serial point. The one event that moves
  is `obs.lookup`. It must be emitted when the caller enters the frame's
  stream, never when a helper builds the frame. A skipped chunk (no valid
  context) emits none, as now. seed_scan catches a mistake.
- **`dg` and `saved_total` are touched only in `prelim::commit`**, on the
  caller. Any future code that updates them in a helper (e.g. P4's A
  results counted where they finish) breaks digest numbering or the chain.
  Keep both behind the commit.
- **Error order and partial output.** Frame errors computed early must be
  held until the caller reaches them, after the earlier sinks have run.
  Covered by fault injection; untested paths here would change bytes
  written before an error.
- **Two pools oversubscribe.** `TabularWriter` builds its own T-thread pool
  (tabular.rs:879). Its comment says formatting never competes with the
  search, which T4 makes false. So P2/P3 depend on scheduling S2.
- **Hash logs while the caller is busy.** k+1's speculative units log while
  the caller is in `T(k)/O(k)`. Bounded by the window and `held_bytes`, but
  gator-sized logs (≈ 590 MB per window) can hit the budget and stall
  helpers. Bucket-restricted replay (small_calls §3.4) is the fix and does
  not block T4.
- **WordFinder refactor on the hot path.** `view` must not allocate or add
  per-seed indirection. Gate the 1-thread wall in P0 before anything
  concurrent lands.
- **Adoption correctness.** Unit 0 is exact only from *fresh* buffers at
  the frame's first offset, in non-speculative mode. A reused `WfBuffers`
  must be fully reset (`reset_unit`), and a debug assertion mode should
  compare an adopted state with a replayed one. Chaos adopts or replays at
  random.
- **Timing semantics change.** Phase times overlap. Compare timings across
  T4 only with `BLAST_RS_PIPE_DEPTH=1` or with the caller-time view (§6).
- **Not proposed: speculating batch k+1's boundary** (subject_axis.md §3.2
  argues the same). The mixer is continuous in the hit count except at its
  clamps, so a guess is usually wrong and the work wasted. query_region_axis
  §3.6 has an optional variant: pre-build the query layer of records that
  fall in k+1 under every possible remaining sum. Its gain is bounded by the
  frame build time, already off the critical path in P3, so it is dropped.
