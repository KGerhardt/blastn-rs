# Scheduling: caller-first units, one pool, the caller-pool API

Agent-written design, 2026-11-12, at HEAD 3202fb5 (M9 T3). Nothing was run
for this document; numbers are quoted from `small_calls.md`,
`hash_measurement.md` and `array_review.md`. It turns small_calls.md §3.1,
§3.2, §3.5 and plan M9 T5 into types, signatures and stages. Where it differs
from plan.md M9 "Scheduler" (a bounded window of spawned units, a caller that
only commits), this document is the proposal to replace it.

## 0. Summary

- **One primitive, `sched::caller_first`**, replaces `sched::ordered` for
  prelim units, traceback groups and tabular formatting. The calling thread
  works through the items **in order and for real**. Pool workers
  ("helpers") claim items **from the back of a window ahead of it**. When the
  caller reaches an item a helper has finished, it validates it (array/exact
  units, traceback groups, formatting: nothing to check; hash units: the
  existing `WordFinder::replay`) instead of running it.
- **Unit 0 of every setup is the caller's.** It is claimed before any helper
  is spawned, so it never speculates, logs or replays. A setup with one unit
  never touches the pool.
- **No idle core, no overhead.** Helper jobs that no idle worker picks up
  never run. The caller then runs every unit for real, merging consecutive
  free units into one `run_unit` call (full SIMD waves). The result is the
  1-thread path, with no log and no replay.
- **One pool per process** (CLI), **per `Libraries`** (`rmblastn::call`), or
  **the caller's** (`rmblastn::call_in`). The engine and `TabularWriter`
  share it. The per-setup query kernels (`SimdQuery` / `Profile`) are built
  once and borrowed by every worker's `WordFinder`. The per-worker `Scratch`
  and the traceback `lanes::Engine` live for the whole run.
- **Determinism**: the caller commits in order. Every committed result is
  either the result of a real run on the real state, or a speculative result
  that validated against that state. Tests: a 1-core `chaos` schedule that
  covers every claim, cancel and validation-failure path (hash included), a
  real-thread `jitter` schedule, a thread × unit-size grid, and busy-pool
  library tests.

## 1. What the code does now (the parts this changes)

| Where | Now | Problem |
|---|---|---|
| `setup.rs` `Run::new` | builds a `threads`-worker rayon pool per `run_on` call | 0.3–0.6 ms per call; plus the caller makes T+1 threads |
| `tabular.rs:879` `TabularWriter::new` | builds a second T-worker pool | 2T OS threads; 0.4–0.5 ms per call; it ignores a caller's pool |
| `prelim.rs` `run_setup` hash arm | `sched::ordered` over all units, **all speculative incl. unit 0**; the caller replays each log | unit 0 fails its replay on dense calls, so single-unit setups cost 2× their 1-thread time (small_calls §2.1); logging is +12% per unit, replay is 10–20% of the work, op-log memory up to 300 MB |
| `prelim.rs` array/exact arm | `ordered`, each unit from a recycled or fresh `WordFinder` | the caller only commits, so the T+1th thread idles and the pool is always used, even for one unit |
| `ungapped.rs` `WordFinder::new` | builds `SimdQuery` (or `Profile`) per `WordFinder`, i.e. per worker per setup | 0.04–0.46 ms each over a 100 kb query, ≤ T per setup |
| `tback.rs:123` | `ordered` over traceback groups, `lanes::Engine::default()` per group | buffers re-grown per group |
| chaos (`BLAST_RS_SCHED`) | array/exact only (`.filter(\|_\| !wf.hash_mode())`) | the hash path and its replay/rollback have no 1-core interleaving test |

## 2. The primitive: `sched::caller_first`

### 2.1 Interface (src/engine/sched.rs)

```rust
/// The threads a run may use: the pool helpers come from, and how many
/// may help at once. `pool: None` or `helpers == 0` means one thread.
#[derive(Clone, Copy)]
pub(crate) struct Threads<'p> {
    pub(crate) pool: Option<&'p rayon::ThreadPool>,
    pub(crate) helpers: usize,
}

impl<'p> Threads<'p> {
    /// helpers = min(threads - 1, workers of `pool` the caller is not)
    pub(crate) fn new(pool: Option<&'p rayon::ThreadPool>, threads: usize) -> Self;
    pub(crate) fn one() -> Threads<'static>;
}

/// A helper's view of the item it runs: its progress (read by the caller to
/// decide between waiting and taking the item over) and the cancel flag.
pub(crate) struct Progress { done: AtomicU64, state: &AtomicU8 /* the slot's */ }
impl Progress {
    pub(crate) fn advance(&self, bases: u64);
    /// true once the caller has taken the item over (or the run is closing):
    /// the helper should return at its next check
    pub(crate) fn cancelled(&self) -> bool;
}

/// How the items of one stream are run (§2.2–2.6).
pub(crate) struct Stream<'a, S, X, R> {
    /// item sizes (subject bases for units; any work proxy elsewhere): for
    /// the wait/cancel estimate and run merging. Output never depends on them.
    pub(crate) size: &'a [u64],
    /// the caller runs items `k..k+m` for real, in order, as one piece of
    /// work; returns one result per item
    pub(crate) real: &'a mut dyn FnMut(&mut S, std::ops::Range<usize>) -> Result<Vec<R>, String>,
    /// a helper runs item k (speculatively for the hash); `None` = cancelled
    pub(crate) spec: &'a (dyn Fn(usize, &Progress) -> Option<X> + Sync),
    /// the caller turns a helper's result into item k's result, or `None`
    /// when it fails validation (then the caller runs the item for real)
    pub(crate) validate: &'a mut dyn FnMut(&mut S, usize, X) -> Result<Option<R>, String>,
    /// can consecutive free items be merged into one `real` call
    pub(crate) mergeable: bool,
}

/// Run every item, committing `commit(k, result)` in item order on the
/// calling thread. `st` is the caller's state (the real word finder and its
/// scratch). The first error stops the stream; it is the error the serial
/// run would hit first (helper errors are never reported, §2.7).
pub(crate) fn caller_first<S, X: Send, R>(th: Threads, n: usize, st: &mut S,
    s: Stream<S, X, R>, commit: impl FnMut(&mut S, usize, R) -> Result<(), String>)
    -> Result<SchedStats, String>;

/// Independent items with no state (formatting, subject decode): the
/// caller takes items from the front and helpers from the back; results
/// come back in item order.
pub(crate) fn fill<T: Send>(th: Threads, n: usize, f: impl Fn(usize) -> T + Sync) -> Vec<T>;
```

`fill` is `caller_first` with `validate = identity`. Its claim is simpler: a
packed `AtomicU64` (front, back). The caller increments `front` and helpers
decrement `back`, both by CAS, until the two meet.

`sched::ordered` stays until stage S3 has moved its last user, then goes.

### 2.2 Slots and the claim protocol

One `Slot` per item, in a `Box<[Slot<X>]>` inside the stream's `Shared`:

```rust
struct Slot<X> {
    state: AtomicU8,          // FREE | REAL | SPEC | DONE | CANCEL | FAILED
    done: AtomicU64,          // helper progress (Progress::advance)
    started: OnceLock<Instant>,
    out: Mutex<Option<X>>,    // written by the helper before DONE
}
struct Shared<'a, X> {
    slots: Box<[Slot<X>]>,
    head: AtomicUsize,        // the item the caller is on
    window: AtomicUsize,      // W (§2.5)
    held_bytes: AtomicU64,    // memory of DONE results not yet consumed
    live: AtomicUsize,        // helper jobs spawned and not yet exited
    park: (Mutex<()>, Condvar), // caller waits for a DONE
    spec: &'a (dyn Fn(usize, &Progress) -> Option<X> + Sync),
}
```

Transitions. Every one is a CAS, so each item has exactly one owner at a
time:

| from | to | who | when |
|---|---|---|---|
| FREE | REAL | caller | reaches k (or merges k into a real run, §2.4) |
| FREE | SPEC | helper | claims k (below) |
| SPEC | DONE | helper | result stored in `out`, then CAS (Release); then notify `park` |
| SPEC | FAILED | helper | `spec` panicked (caught) or returned `Err` |
| SPEC | CANCEL | caller | takes k over (§2.3) or closes the stream |
| CANCEL | — | helper | sees it at a `Progress` check or at its final CAS; drops its result |

Helper claim (loop in a helper job, until nothing is claimable):

```
h = head.load(Acquire); w = window.load(Relaxed)
for k in (h+1 .. min(n, h+1+w)).rev():            // highest free first
    if slots[k].state == FREE && held_bytes < budget && CAS(FREE→SPEC): run k
if nothing claimed: live -= 1; return
```

Claiming from the back of the window keeps helpers far from the caller: the
caller meets a running item only where the two fronts cross, which is at
most once per pass through the window. The `head` a helper reads may be
stale. That is harmless, because the CAS decides ownership.

Caller loop:

```
claim slot 0 FREE→REAL                   // unit 0 is the caller's (§3.1)
if n > 1 && th.helpers > 0: spawn min(th.helpers, n-1) helper jobs
for k in 0..n (head = k, Release):
    match slots[k].state:
      REAL (claimed by a merge)   → result already in hand
      FREE → CAS REAL; merge FREE successors (§2.4); real(st, k..k+m)
      DONE → take out; validate(st, k, x) → Some(r) | None ⇒ real(st, k..k+1)
      FAILED → real(st, k..k+1)
      SPEC → wait or take over (§2.3)
    commit(st, k, r)
    top up helpers (§2.6)
close the stream (§2.7)
```

The commit order is the item order by construction. There is no reorder
buffer: results of items ahead of the caller wait in their slots.

### 2.3 Meeting a running item: wait or take over

When the caller finds `SPEC`, it compares two estimates, both measured in
this run:

- **wait cost**: the helper's remaining time, `elapsed × (size − done) / done`
  (or the mean of finished helper items' time per size unit while
  `done == 0`), plus the validation cost (the mean measured replay time per
  size unit; 0 for array/exact);
- **take-over cost**: `size × the caller's measured real time per size unit`.
  Until the caller has measured one, it waits.

If waiting is cheaper, the caller parks on `park` until `DONE`/`FAILED`.
Otherwise it CASes `SPEC→CANCEL` and runs the item for real; if that CAS
fails, the item just became `DONE`, so the caller takes it. Output is the
same either way. Both outcomes are counted.

### 2.4 Run merging (the no-idle-core path)

When the caller claims a FREE item `k` and `live == 0` (no helper job has
started, so no core was idle), it keeps CASing `k+1, k+2, …` FREE→REAL. It
stops at the first non-FREE item or at the window end, and runs `real(st,
k..k+m)` as one `run_unit` over the union of the subject ranges. Unit
boundaries never change output (T0 for array/exact; replay validation for
the hash, and a real run is BLAST's serial run for any cut). Merging
restores the wave fill that small units lose: array_review §2 measured
+1.5% to +36% at 1 thread for 316 kb to 20 kb units. With `live > 0` the
caller claims one item at a time, so helpers keep finding work.

### 2.5 Window and memory bound

- **W = max(2·(H+1), ⌈2·ρ⌉)**, where H is the number of helpers and ρ is the
  measured ratio of real-run time to validation time per size unit (∞ for
  array/exact, where validation is free, so W is capped at n).
  - **Why 2·(H+1):** while the caller runs one item for real, the H helpers
    finish about H items, and they need that many free slots beyond the
    ones already held.
  - **Why ⌈2·ρ⌉:** when the caller only validates, it consumes ρ items per
    item-time. A window shorter than that makes it run items for real while
    helpers idle.
  - Until ρ is measured, W = 2·(H+1).
- **Memory.** Speculative results held at once are at most W slots. Each
  holds `Vec<SubjOut>` plus the op log at 24 B per op. `held_bytes` counts
  both (log `len × size_of::<HashOp>()` plus the lists' lengths); a helper
  does not claim while it exceeds `budget`.
  - `budget` is a resource limit, not a data feature: a run option,
    `-sched-mem` / `BLAST_RS_SCHED_MEM`, default unlimited, so W alone
    bounds memory.
  - Helper worker state (`WordFinder` + `Scratch`) is per helper, not per
    item: at most H.
  - small_calls §3.4's bucket-restricted log is the later fix for the size
    of hash logs (gator: 24.5 M ops in flight with today's 4T window).
- **Array/exact:** a slot holds only results. Their size is bounded by the
  hit lists BLAST keeps anyway, plus the window.

### 2.6 Helper jobs and their count

- **H = `Threads::helpers`** = min(threads − 1, pool workers − (1 if the
  caller is a worker of that pool)). It honours `-threads`/`-num_threads` in
  every entry point.
- **At most H helper jobs are outstanding** (spawned but not exited:
  `live`). A job that is never picked up still counts, so a busy pool
  receives at most H no-op jobs per stream, never one per item.
- **Spawning** is `pool.spawn` ('static, §2.7). From a pool worker it goes
  into that worker's local deque (rayon `inject_or_push`, checked in
  rayon-core 1.13), so only idle workers steal it. From outside the pool it
  goes into the injector.
- **Top-up:** after each commit, if `live < H` and some slot in the window
  is FREE, the caller spawns one more job. The pool then fills as the
  caller frees slots, like today's spawn-on-commit, but with jobs in place
  of items.

### 2.7 Lifetimes, errors, panics: the gate

Helpers borrow the setup's state: `Ctx`, the lookup, the query kernels.
Rayon's scoped spawns would make the caller wait at scope end for every job
spawned, including jobs no worker has started. With a busy pool and a caller
outside it, that is a wait for another call to finish. So helper jobs are
`'static` closures that hold an `Arc<Gate>` and a lifetime-erased pointer to
`Shared`. The rules:

```rust
struct Gate { m: Mutex<(bool /*closed*/, usize /*inside*/)>, cv: Condvar }
// job:   if gate.enter() { let sh = unsafe { &*ptr }; helper_loop(sh); gate.leave(); }
// enter: lock; if closed → false; inside += 1; true      (leave: inside -= 1; notify)
// close: lock; closed = true; set every SPEC slot to CANCEL; wait until inside == 0
```

- **Invariant:** `ptr` is dereferenced only between a successful `enter` and
  its `leave`. `close` runs before the caller's frame (which owns `Shared`
  and everything it borrows) is left. It runs in a drop guard, so it also
  runs on `?` returns and unwinding. A job that starts after `close` only
  touches the `Arc<Gate>`.
- **The unsafe code is confined to this one type in sched.rs** (about 40
  lines). Its tests are in §6.3. `leave` is in a drop guard too, so a helper
  panic cannot leave `inside` stuck.
- **Alternative with no unsafe code:** make every borrowed piece `Arc`-owned
  (`Resolved`, `Target`, `QueryBatch`, `Lookup`, `QueryKernels`,
  `GapSetup`). That means more churn through `Ctx` and the batch loop. It is
  worth doing only if the gate is rejected in review.
- **Errors:** a helper never reports. `Err` or a panic (`catch_unwind`)
  makes the slot `FAILED`. The caller then runs that item for real and
  reports whatever the serial run reports, at the point the serial run
  would. A panic in the caller's own real run propagates as at 1 thread.
- **Closing:** at normal completion every slot has been consumed, so `close`
  waits only for helpers that are between claims. They see `head ≥ n` and
  exit.

### 2.8 Counters (`BLAST_RS_TIMING=1`, and a static like `SPEC_COUNTS`)

Per stream kind (prelim-hash, prelim-array, tback, fill):

- items run for real by the caller, and how many of them were merged;
- items validated; items whose validation failed (recomputed);
- waits, take-overs (cancels), FAILED slots;
- helper jobs spawned; helper jobs that ran no item;
- the largest `held_bytes`.

These are the regression counters for §6. `SPEC_COUNTS` folds into them.

## 3. The preliminary stage on `caller_first`

### 3.1 Hash setups (prelim.rs `run_setup`)

- **State `S` = the caller's real `WordFinder` + `Scratch`.** `offs[k]` (each
  unit's starting offset) is computed as now.
- **real(st, k..k+m):**
  - `debug_assert_eq!(wf.offset(), offs[k])`, then `run_unit(ctx, wf, …,
    oids[units[k].start..units[k+m-1].end], None)`;
  - the subject outputs are split back per unit by subject count;
  - no log, no replay.
- **spec(k, prog):**
  - take a worker state from the per-setup stack;
  - `w.begin_spec_unit(offs[k])`;
  - `run_unit(ctx, &mut w, …, Some(prog))`; it returns `None` if cancelled;
  - result `(outs, w.take_oplog())`, then return the state to the stack.
- **validate(st, k, (outs, log)):**
  - `wf.set_offset(offs[k])`;
  - if `wf.replay(&log)`, then `wf.set_offset(offs[k+1])` (what the real run
    would have left: `replay` applies inserts but does not advance the
    offset) and return `Some(outs)`;
  - else `None`; `replay` has already rolled the table back.
- **Unit 0** is claimed REAL before helpers exist (§2.2), so it runs on the
  true empty table exactly as at 1 thread. This is small_calls §3.1, with
  no logging and no replay for it at all.
- **One unit** (`units.len() == 1`): `caller_first` spawns nothing, so the
  pool is not touched and the setup costs its 1-thread time.
- **The serial-hash fallback** (README decision 2) is chosen by measurement,
  not by a constant.
  - A speculative unit costs the caller `c·size + p·size`, where c is the
    measured replay-to-real ratio (1/ρ) and p is the measured failure share
    over the setup's validated units so far. A real unit costs `size`.
  - Speculation stops paying when p > 1 − c (measured c ≈ 0.1–0.2, so
    p > 0.8; measured p is 0–2.3%).
  - When the running estimate crosses that, the stream switches to the
    fallback: helpers run only the scan and stage the seeds, and the caller
    runs the hash step. That is a separate `Stream` and a later stage (S6);
    until then the switch only sets W to 0, which is pure caller-first.

`run_unit` gains one parameter:

```rust
pub(crate) fn run_unit<'w>(ctx: &Ctx, wf: &mut WordFinder<'w>, hs: &mut Option<hashstat::Stat<'w>>,
                           scratch: &mut Scratch, oids: &[usize], prog: Option<&sched::Progress>)
                           -> Result<Option<Vec<SubjOut>>, String>
```

The progress check runs after each subject chunk in phase A, where it adds
`clen`, and once before phase B. Cancellation returns `Ok(None)`. The
caller passes `None` and always gets `Some`.

### 3.2 Array and exact setups

- The same stream with `validate = |_, _, outs| Ok(Some(outs))`.
- Helpers run their unit from a reset worker state (`reset_unit`), as now
  (T0 proved fresh state is exact).
- The caller continues its own `WordFinder` without resetting, which is
  BLAST's serial path. Chaos (§6.1) also exercises the reset variant on the
  caller.
- The commit closure is today's `commit(&ctx, obs, &mut writer, dg,
  saved_total, outs)`, unchanged. `dg`, `saved_total`, the observer and the
  HSP writer are applied in BLAST's order because the caller commits in
  order.

### 3.3 The four `match` arms collapse

`(None, Some(pool)) if hash`, `(None, Some(pool))` and `(None, None)` become
one `caller_first` call; `Threads::one()` covers the 1-thread case. `hashstat`
(the measurement shadow) stays as a branch taken only with
`BLAST_RS_HASHSTAT`, where it forces `Threads::one()`. `(Some(seed), _)`
becomes the chaos driver of §6.1, which now also covers the hash.

### 3.4 Traceback groups and tabular output

- **tback.rs:** `caller_first` over groups, with `validate = identity` and
  `commit = apply`. The caller traces groups in order. The `lanes::Engine`
  comes from the per-worker scratch (§4.3), not from `default()` per group.
- **tabular.rs:** the three `pool.install(par_iter…)` calls (`SubjectInfo`,
  `blastna`, `fmt`) become `sched::fill(th, n, f)`. `pool.install` from a
  thread outside the pool blocks until a worker is free, which breaks
  "costs one thread" under a busy caller pool. `fill` has the caller do the
  work itself.

## 4. Shared state

### 4.1 One pool

- **CLI (`src/bin/blastn.rs`, and rmblastn's binary):** `search()` builds
  one `rayon::ThreadPool` with `threads − 1` workers when `threads > 1`.
  The main thread is the caller, so a run uses T threads, not T+1 or 2T.
  Both `engine::run_with`'s new variant and `TabularWriter` take `Threads`.
- **Engine entry points:**
  ```rust
  pub fn run_on(r, recs, tgt, opts, obs, sink)        // unchanged: builds Threads from a process pool
  pub fn run_on_in(r, recs, tgt, opts, th: Threads, obs, sink)
  ```
  `run_on` uses `engine::pool::process(r.threads)`, a `OnceLock<ThreadPool>`
  built lazily with `available_parallelism() − 1` workers the first time a
  run asks for `threads > 1`. `Threads::new` caps helpers at
  `r.threads − 1`.
- **`Run`** loses `pool: Option<ThreadPool>` and gains `th: Threads<'p>`
  (`Run<'p>`). `run.threads` becomes `th.helpers + 1` wherever unit sizes
  are computed.
- **`TabularWriter`:**
  ```rust
  pub fn new(r: &'a Resolved, db_arg: &str) -> Self                  // Threads::one()
  pub fn with_threads(self, th: Threads<'a>) -> Self
  ```
  The comment at tabular.rs:854 ("they never compete with the search's
  pool") goes. Formatting runs on the same pool, between batches now and
  alongside the next batch once T4 pipelines them; one pool means that
  competition never oversubscribes.

### 4.2 Query kernels built once per setup

```rust
/// The exact ungapped kernels over one setup's query: a pure function of
/// (query, matrix, per-context X-drop); read-only, shared by every worker.
pub struct QueryKernels { simd: Option<SimdQuery>, prof: Option<Profile> }
impl QueryKernels { pub fn new(q: &Query, m: &[[i32; 16]; 16], x_dropoff: &[i32]) -> Self }

impl<'a> WordFinder<'a> {
    pub fn new(q: &'a Query, lookup: &'a (dyn WordTable + Sync), kern: &'a QueryKernels,
               wp: NaWordParams, matrix: [[i32; 16]; 16], reward: i32, penalty: i32, cut: NaCutoffs) -> Self
}
```

- `run_setup` builds one `QueryKernels` next to `cq` and passes `&kern` to
  `new_wf`.
- A borrow is enough: the gate (§2.7) keeps the setup frame alive while
  helpers run. If the `Arc` alternative of §2.7 is taken, `Arc<QueryKernels>`.
- Build it only when `wp.exact_extension` (an input property). Today it is
  built for every `WordFinder` although only `extend_exact_any` reads it;
  check that no other reader exists before skipping the build.

### 4.3 Per-worker scratch for the whole run

- `Run` holds `scratch: Box<[Mutex<Scratch>]>`, one per pool worker plus one
  for the caller. Entries are indexed by `pool.current_thread_index()` and
  never contended.
- `Scratch` (gapped `Workspace` + `lanes::Engine`) is query-independent
  buffers, so it survives setups. This covers array_review §3(b) and §5:
  no rebuild per setup, and none per traceback group.
- `WordFinder` stays per setup, because it borrows the setup's lookup. The
  per-setup worker-state stack keeps today's reuse within a setup.
- Recycling its diagonal buffers across setups is a later, measured item.

## 5. The caller-pool API (plan M9 T5)

```rust
// src/repeatmasker/rmblastn.rs
pub fn call(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<Vec<u8>, String>;
pub fn call_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries,
               pool: &rayon::ThreadPool) -> Result<Vec<u8>, String>;

pub struct Libraries {
    targets: Mutex<HashMap<…, Arc<Target>>>,
    pool: OnceLock<rayon::ThreadPool>,   // new, private: built on the first call with threads > 1
}

// src/lib.rs
pub use rayon;   // callers build their pool with the same rayon
```

- **`call` is unchanged in signature and behaviour** (`Libraries` gains a
  private field; `Default` still derives). It is `call_in` on the
  `Libraries` pool (`available_parallelism() − 1` workers, shared by every
  thread calling through that `Libraries`, built lazily; a 1-thread call
  never creates it). Many threads calling `call` with `-num_threads > 1`
  can still oversubscribe the machine: their own threads plus the
  `Libraries` pool. That is what `call_in` is for, and the doc comment says
  so.
- **`call_in` honours the call's thread options.** Helpers =
  min(`-threads`/`-num_threads` − 1, workers of `pool` other than the
  caller). A caller that wants the whole pool to help passes `-threads N`.
  blast-rs makes no MaskerAide-specific choice.
- **Why caller-first makes it cheap:**
  - A caller that is a worker of `pool` (MaskerAide running calls with
    `par_iter`) spawns its ≤ H helper jobs into its own local deque. Only
    idle workers steal them.
  - When every worker is running a call, nobody steals. The call is the
    serial run plus ≤ H no-op job pops later, so a call costs one thread's
    CPU.
  - When some workers are idle (the end of a genome, a few heavy calls),
    they help, and the extra CPU is only spent on those otherwise-idle
    cores: logging +12%, wasted cancels ≤ 1 item per helper per stream,
    recomputes 0–2.3%.
  - The caller's CPU grows only by the replays of items helpers finished,
    which are 5–10× cheaper than running them.
  - A caller outside the pool works the same way; its jobs go to the
    injector, and the gate means it never waits for one to start.
- **No deadlock:**
  - The caller waits only for an item in state SPEC, i.e. on a running
    helper.
  - Helpers never wait on the caller.
  - `close` waits only for helpers inside the gate.
  - Nothing blocks on an unstarted job.
- **Priorities:** rayon has none. An idle worker may steal a helper job
  before a queued call job. That costs nothing extra in CPU (the helper
  still does useful work), but it can delay starting the next call.
  `call_many(&[Call], pool)` (small_calls §3.6) is the later API that orders
  calls before helpers. It is out of scope here.
- **`tests/api.rs`** pins `call_in` next to `call`:
  ```rust
  let call_in: fn(&[String], &std::path::Path, &[u8], &blast_rs::rmblastn::Libraries,
                  &blast_rs::rayon::ThreadPool) -> Result<Vec<u8>, String> = blast_rs::rmblastn::call_in;
  ```
  `call`, `Libraries`, `version`, `makeblastdb::{run, BuildTime}` keep their
  paths and signatures.
- **Version stability:** `rayon` appears in the public API, so a rayon major
  bump would be a blast-rs breaking change. Callers on rayon "1" unify with
  ours under Cargo's semver rules; the re-export covers callers that don't
  depend on rayon directly.

## 6. Determinism: argument and tests

**Argument.**

- (a) The caller commits items in index order, and every commit applies the
  order-dependent effects (digests, `saved_total`, observer, writer, heap)
  exactly as the serial loop does.
- (b) A committed item's result is either the output of `real` on the
  caller's state, or a helper result accepted by `validate`:
  - Real on the caller's state means the serial computation, because the
    caller's state before item k is the serial state: by induction, every
    earlier item was either run for real or validated.
  - Hash validation: `replay` re-makes every decision on the real table. A
    unit's output depends on the table only through those decisions, and
    its inserts depend on the table only through the decisions too. So the
    outputs are equal, and replaying the inserts in log order leaves the
    table exactly as the real run would. The offset is then set to
    `offs[k+1]`.
  - Array/exact validation: T0 (a unit from fresh state = the serial
    unit).
- (c) A failed validation is rolled back (`Undo`) before the real run.
- (d) Unit boundaries, merging, W, H, waits and cancels choose only which
  path in (b) produces a result, never the result.
- (e) Helper errors are discarded. Errors come from the caller's real runs,
  in serial order.

### 6.1 `BLAST_RS_SCHED=chaos[:seed]`: every path on one core, deterministically

This replaces today's array-only chaos. `run_setup` drives the same
`Stream` closures through a simulator instead of `caller_first`. Unit 0 is
always real. For each unit k ≥ 1 a seeded xorshift picks one of:

| choice | what runs |
|---|---|
| real | `real(st, k..k+1)`; with probability ½, merged with following real-chosen units |
| spec → validate | `spec(k)` earlier (below), then `validate` |
| spec → cancel | `spec(k)` cancelled after a random number of chunks (`Progress` returns cancelled), then `real` |
| spec → fail | `spec(k)` returns FAILED, then `real` |
| spec → forced reject | `validate` runs `WordFinder::replay_reject(&log)` (new, `#[cfg(any(test, feature = "devtools"))]`): it replays every op, then rolls all of them back and returns false. This exercises `Undo` over a full log, then `real` |

- **Spec units run in a shuffled order before the caller reaches them**,
  each with a worker state popped from a stack in random order, which tests
  `begin_spec_unit` / `reset_unit` against leftovers from any earlier unit.
- **Array/exact:** the caller also resets its own word finder at random
  unit starts.
- **Unit cuts:** with no `BLAST_RS_UNIT_BASES`, chaos draws a unit size per
  setup from the seed, between one subject and the whole target.
- **Gate:** md5 identical to the default 1-thread run, for seeds 1..=5, on
  e2e (all cases, including the megablast > 8000 bp hash cases) and
  check_cli alu_chr21_1M and contigs_chr21_400x5k.
- The counters must show every choice taken at least once per gate run.

### 6.2 Real threads: grid and jitter

- **Grid:** `BLAST_RS_THREADS ∈ {1, 2, 3, 8, nproc}` ×
  `BLAST_RS_UNIT_BASES ∈ {unset, 65536, 1}` (1 = one subject per unit).
  Every output is compared by md5 with the 1-thread default.
- **`BLAST_RS_SCHED=jitter:<seed>`:** seeded random spins (0–200 µs) at the
  claim, the DONE store, the cancel CAS and the commit. This varies the
  interleavings real threads produce. Seeds 1..=3 at 8 threads.
- These are new `run_gates.py` sets to add when S3 lands. They are not
  added by this document. Suggested sets:
  - `grid`: e2e `--sample 20` + check_cli alu_chr21_1M and
    contigs_chr21_400x5k over the grid;
  - `chaos`: §6.1;
  - `full` gains both.

### 6.3 Library tests (`cargo test --lib`, sched.rs and rmblastn.rs)

1. **Order:** synthetic items with random durations; commits are `0..n`
   whatever the pool size (keeps today's test, for `caller_first` and `fill`).
2. **Busy pool:** a 4-worker pool with every worker blocked on a barrier.
   `caller_first` from outside the pool completes. Counters: items real ==
   n, validated == 0, merged runs ≥ 1.
3. **Late jobs after close:** the same, then release the barrier after the
   call returns and `Shared` is dropped. The late jobs run and must see the
   gate closed. Run this under a `Shared` whose Drop poisons a canary
   (debug) and under `cargo miri test -p` for this module if Miri can run
   rayon here; otherwise under a loop of 10⁴ iterations with ASan
   (`-Zsanitizer=address`) in a nightly CI job.
4. **Cancel and fail paths:** a `spec` that sleeps (cancel) or panics (FAILED).
5. **Caller inside the pool:** `pool.install(|| caller_first(...))` with the
   other workers busy, so no helper runs, then idle, so helpers run.
6. **`rmblastn::call_in`:** P threads calling concurrently on a shared pool
   of P workers (all busy). Outputs are equal to `call` at 1 thread. Sum of
   caller CPU ≤ 1.05 × the serial sum, a reported measurement rather than a
   pass/fail threshold, since load-dependent.

## 7. What decides what

All choices come from input properties or in-run measurement
(decisions.md "Kernel selection").

| Choice | Decided by |
|---|---|
| helpers H | `-threads`/`-num_threads`, pool size, whether the caller is a pool worker |
| unit 0 / 1-unit setups | structural (no speculation where state is known) |
| unit cut | target bases and H+1: `total / (4·(H+1))`, `UNIT_BASES`/`UNIT_SUBJECTS` caps as now. `MIN_UNIT_BASES` (256 kb, a data proxy) is replaced in S5 by the cost measured in this run per unit (worker state + validation) against the cost per base, plus a wave-fill counter; until then it stays |
| merging | `live == 0` (no core was idle to start a helper) |
| W | H and the measured real/validate ratio ρ; optional memory budget |
| wait vs take-over | measured helper progress and the caller's measured rate |
| speculate vs serial-hash fallback | measured failure share p against measured replay cost c |

## 8. Stages and gates

Each stage is gated by `run_gates.py quick` while in progress and by
`run_gates.py full` before commit. "Grid" and "chaos" mean §6.2 and §6.1.

| # | Work | Gate beyond quick/full |
|---|---|---|
| S1 | **Unit 0 real, one-unit bypass**, on the existing scheduler. `units.len() == 1` takes the sequential path. Otherwise `sched::ordered` gains `lead: impl FnOnce() -> Result<R, String>`, run by the caller after spawning items 1..n and committed as item 0; the hash arm passes unit 0's real `run_unit`. About 30 lines | check_cli ×3 at `BLAST_RS_THREADS` 1/2/8 identical; counter "unit-0 replays" = 0; alu and contigs check_cli wall at 8 threads ≤ the 1-thread wall (now 2.1×/2.4× over) |
| S2 | **One pool, shared state:** `Threads`, `engine::pool::process`, `run_on_in`, `TabularWriter::with_threads`, the CLI pool of T−1, `QueryKernels`, per-worker `Scratch`/`lanes::Engine`. `sched::ordered` still schedules | grid; OS thread count ≤ T (`/proc/self/status` Threads, via a devtools print); per-call wall on sinecutlib-sized calls not worse than S1 |
| S3 | **`caller_first` + gate**, used by prelim (hash and array/exact), tback, and tabular `fill`; `run_unit` takes `Progress`; chaos simulator incl. hash, `replay_reject`, jitter; `ordered` removed; counters | grid + chaos + jitter; §6.3 tests 1–5; counters show no item lost (real + validated + recomputed == n per stream) |
| S4 | **T5:** `call_in`, the `Libraries` pool, `pub use rayon`, the tests/api.rs pin | `cargo test` (api.rs), §6.3 test 6, check_cli ×3 |
| S5 | **Measured choices:** W from ρ, wait/take-over estimator, run merging, unit cut without the 256 kb floor (wave-fill counter, small_calls §3.3) | grid + chaos; recompute share ≤ hash_measurement.md's rates per unit size (a regression counter, not an identity gate); alu/contigs/gator wall and user CPU at 1/2/8 reported |
| S6 | Later, each with its own proof first: the serial-hash fallback stream; bucket-restricted replay (small_calls §3.4, after the "stale ≡ miss" proof and a full-replay assertion mode); T4 batch pipelining as a second stream the helpers can claim from once batch k+1's boundary is committed | as in plan.md T3/T4 |

S1 can land before the reorganisation work it would otherwise wait on. It
fixes the measured regression with no new mechanism. S2 and S3 are
independent of each other, but S3's tests are simpler with S2's `Threads`
in place.

## 9. Risks and open points

- **The gate's unsafe core.** It is small and has one invariant, but it is
  the only lifetime erasure in the engine. Review it alongside the `Arc`
  alternative.
- **The caller parked while it is a rayon worker** (in `call_in` from
  inside the pool): that worker runs no rayon jobs while parked. Waiting
  happens only where the caller meets a running helper, at most about once
  per window pass, and only when it is estimated cheaper than taking over.
- **Merging changes wave composition on the caller's path.** That is
  output-neutral (T0/units), but it changes timing comparisons between
  stages. Report merged counts with every timing.
- **The tabular comment's assumption** (formatting never competes with the
  search) is dropped. With T4 pipelining, formatting and search share the
  pool deliberately.
- **`replay` on a log with `Clear`** (offset wrap) always rejects, and the
  unit is recomputed. That is rare (INT4_MAX/4 bases of subject), and chaos
  should include one wrap case: a test with a tiny-offset override, if one
  can be added in devtools.
