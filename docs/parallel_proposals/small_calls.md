# Many small calls: why threads slow RepeatMasker's calls down, and what to do

Agent-written, 2026-11-12, at HEAD 3202fb5 (M9 T3). The repo was not
changed. Measurements used the release binary and an instrumented copy of
the source, built into `~/rmfast-work/build/small-calls-target`. The patch is
`/tmp/claude-1000/small_calls/instrument.patch`: timing prints (`SC_TRACE`)
plus one experiment switch (`SC_FIRST_REAL`, §2.1).

## The finding

`check_cli.sh` total wall time, 1 → 8 threads (`BLAST_RS_THREADS`):
gator_slice 85 → 48 s, alu_chr21_1M 13 → 27 s, contigs_chr21_400x5k
25 → 60 s. Output is identical at every thread count.

## 1. The workload

Every captured RepeatMasker call is a 50–76 kb query: one 60 kb fragment, or
several 5 kb contigs. Searched on both strands, that is 90–150 kb
concatenated, so every call uses the diagonal **hash**. The alu and contigs
runs search nine small libraries:

| library | subjects | bases | units at 8 threads (`units()`, 256 kb floor) |
|---|---|---|---|
| sinecutlib | 71 | 7.7 k | 1 |
| refinelib | 48 | 14 k | 1 |
| is.lib | 9 | 16 k | 1 |
| mirslib | 50 | 50 k | 1 |
| cutlib | 59 | 77 k | 1 |
| longlib | 174 | 325 k | 2 |
| shortcutlib | 695 | 404 k | 2 |
| retrolib | 101 | 618 k | 3 |
| shortlib | 1075 | 794 k | 4 |

Five of the nine libraries, and 144 of alu's 216 calls (sinecutlib alone is
72), make a **single unit**. A call's real work is 4–150 ms. The replay
harness itself (bash and awk per call) adds about 8 ms, so check_cli wall
time overstates the per-call cost of tiny calls.

## 2. Where the extra time goes

Measured on single calls, `nice -n 10`, one at a time. The machine is an
i7-12700H (6 P-cores with SMT plus 8 E-cores, 20 logical CPUs), and another
agent was running timings at the same time, so expect ±10% noise.

### 2.1 The main cause: the first unit is speculated, and always fails on dense calls

`run_setup`'s hash arm runs **every** unit speculatively, unit 0 included,
and replays its log on the calling thread. hash_measurement.md assumed the
opposite: "Only units after the first of a setup count (the first starts
from a known empty table and never speculates)". The implementation
diverged from that.

Speculating unit 0 is not just wasted work: it **fails validation** on any
call where buckets hold several cells.

- In the speculative model, a cell that is not found is pushed at the end of
  `spec_old[b]`, and the walk runs oldest first.
- The real table pushes new cells at the chain head, and the walk runs
  newest first.
- The model only matches the real table while the real chain still has old
  cells to supply. An empty starting table has none, so the first unit is
  the worst case.
- When two stale cells sit in one bucket, the two tables take over
  different cells. A cell that is stale for takeover can still decide a
  later lookup (plan.md: "a current-subject cell can be taken over while
  still informative"), so decisions differ. The replay then fails, and the
  unit is recomputed serially.

Evidence (`SC_TRACE`; "replay k ok=false" means unit k was recomputed):

| call (alu / contigs) | 1 thread, units | 8 threads, units | what happened |
|---|---|---|---|
| alu mirslib (1 unit) | 130 ms | 274 ms | unit 0 spec 146 ms (2.28 M ops logged), replay fails, recompute 130 ms |
| alu mirslib (1 unit), another batch | 48 ms | 106 ms | same |
| alu sinecutlib (1 unit) | 9 ms | 18 ms | same |
| contigs longlib (2 setups × 2 units) | 103 ms | 226 ms | second setup: unit 0 fails (87 ms recomputed), unit 1 validates |
| contigs mirslib (2 units) | 122 ms | 278 ms | unit 0 fails |
| alu shortlib (4 units) | 121 ms | 79 ms | all 4 validate (the first unit happened not to diverge) |

With `SC_FIRST_REAL=1`, unit 0 starts from the true empty table, still
logged and replayed. Unit 0's replay then validates by construction (it
replays the same ops on the same empty table; observed no failures), and
output stayed identical. alu mirslib went from 283 to
191 ms. The remaining 191 vs 138 ms is logging (about +12% on the unit) plus
the replay (28 ms, about 19% of the unit's work on this dense call).

**So a single-unit hash setup costs about twice its 1-thread time at any
thread count ≥ 2.** These are exactly the setups of the small libraries.

### 2.2 The other suspects, measured

| suspect | cost per call (8 threads) | matters? |
|---|---|---|
| rayon pool built in `Run::new` | 0.26–0.60 ms | small: 1–2% of a typical call, about 10% of a 5 ms call |
| second pool in `TabularWriter::new` | 0.38–0.49 ms | same |
| `new_wf()` + `Scratch::default()` per worker, first use (`SimdQuery` over a 100–120 kb query) | 0.04–0.46 ms each; ≤ 8 per setup, built in parallel | small (2–3 ms of CPU, under 0.5 ms of wall) |
| splitting a small library | none at 8 threads (floor ≥ 256 kb ⇒ 1 unit); the problem is the opposite: too few units, §3.3 | — |
| replay on the calling thread (serial) | 10–20% of the prelim work: gator heaviest call 264 ms of replay against 2.67 s of 1-thread prelim; shortlib 24 ms against 121 ms | **yes for big calls**: caps prelim speedup near 5–10× |
| speculative logging | about +12% per unit (mirslib alone) | moderate |
| op-log memory (`HashOp` 24 B, every lookup and insert) | maxrss 7 MB → 63–91 MB (alu), gator 53 → 300 MB (24.5 M ops, a window of 4×T units in flight) | yes, at scale (2 GB/thread on Anvil, many calls at once) |
| traceback groups, `lanes::Engine::default()` per group | traceback stays 2–20 ms and rarely parallelises (few lists) | small |
| thread wake-up | not separately measurable here; inside the pool numbers above | negligible |

Per-unit wall time also inflates under threads. In the gator heaviest call,
the sum of unit times was 4.13 s at 8 threads against 2.67 s serial
(1.55×), and user CPU was 2.29 → 3.94 s. Part of that is logging; part is
the hardware (E-cores and SMT siblings at 8 threads, consistent with the
~0.73 efficiency).

### 2.3 The full-set ratio

On samples I measured smaller slowdowns than the full check_cli runs show:

- 9 alu calls: 515 → 686 ms (1.33×).
- 9 contigs calls: 500 → 711 ms (1.42×).
- 18 alu calls: 925 → 992 ms.

All include about 8 ms per call of harness. The full-set ratios (2.1× and
2.4×) are probably amplified by concurrent load during those runs: the
speculative and recomputed work competes for cores. The mechanism is the
same either way, and it is deterministic: which units fail does not depend
on timing.

## 3. Proposals, in order

Every proposal keeps output byte-identical. The ones whose exactness rests
on a new argument rather than on the existing replay are marked **(risk)**.

### 3.1 Unit 0 is never speculative (fixes the regression; no identity risk)

In the hash arm, the calling thread runs unit 0 itself on the real table:
no log, no replay, exactly the 1-thread path. Workers speculate units 1… in
the meantime. When there is only one unit, the pool is not used at all.

- Effect, measured as an upper bound with `SC_FIRST_REAL`, which still logs
  and replays unit 0: the 2× case disappears.
- Running unit 0 directly also removes its logging (+12%) and replay
  (10–20%).
- Single-unit setups then cost their 1-thread time.

### 3.2 Caller-first claiming: speculate only on cores that would otherwise idle

A generalisation of 3.1, and the core of the proposal for this workload.

- **The caller.** It claims units from the front and runs each one for
  real: no log, no replay. When it reaches a unit a helper has already
  finished, it replays that unit's log, which costs roughly 5–10× less
  than recomputing it.
- **Helpers.** Pool workers claim units from the back and run them
  speculatively, logging as they go. If the caller meets a unit a helper
  is still running, it waits; the meeting point is the tail, about one
  unit.
- **Claiming.** Units are claimed through an atomic per-unit claim word:
  each unit is run once, plus the rare recompute.
- **No idle core, no overhead.** When no core is idle (MaskerAide running
  a call per core, or the CLI oversubscribed by RepeatMasker's
  `-num_threads 4` × `-pa`), helper tasks are never stolen or find nothing
  left to claim. The call is then the pure serial run.
- **Overhead scales with idle cores.** With idle cores, the overhead is
  paid only on work that idle cores did.
- **No size rule is needed for the overhead to stay bounded.** The worst
  case is a helper speculating a unit the caller would have finished soon.
- **It is how the caller-pool variant (M9 T5, README decision 1) should
  behave.** "With every core busy a call still costs one thread" then holds
  in CPU as well as in threads.
- **Identity.** Unchanged: the caller's order and the replay validator are
  the existing ones. The schedule is non-deterministic, so it needs the
  chaos schedule extended (a random claim interleaving at one thread).

### 3.3 Unit size from work, not from subject bases

`units()` cuts libraries by subject bases with a 256 kb floor, so "keep the
SIMD waves full". With a 100–120 kb query, a 50 kb library is 100+ ms of
work and yet one unit. The floor is a data feature (subject bytes as a
proxy for work) and does not fit the kernel-selection rule.

What I measured, with unit size set to bases/(4·T) and no floor
(`BLAST_RS_UNIT_BASES` per call), plus `SC_FIRST_REAL`; all outputs
identical:

| sample | 1 thread | 8 threads, now | 8 threads, 3.1 + no floor |
|---|---|---|---|
| 9 alu calls (net of harness) | 443 ms | 614 ms | 243 ms (1.8×) |
| 9 contigs calls | 428 ms | 639 ms | 265 ms (1.6×) |
| 18 alu calls | 781 ms | 848 ms | 443 ms (1.76×) |

Recomputes: 4–5 per 9 calls, consistent with hash_measurement.md's rates
for later units.

Speed-up is capped by **atomic subjects**. In alu mirslib at 11 units, the
largest unit was still 31 ms of 146 ms: one consensus with many hits. It is
also capped by the serial replay (§3.4) and by fixed per-call costs (lookup
2–3 ms, query read, output).

Proposed rule, from input properties and in-run measurement only:

- **Before the run:** an estimate of work per subject base from the batch:
  concatenated query length × lookup density (words in the table per
  query base).
- **In the run:** with 3.2, the caller's first unit measures time per
  subject base and per seed, and the remaining subjects are cut into units
  of at least K × the measured per-unit fixed cost (worker state build
  plus replay setup). The goal is about 4 units per *available* worker.
- **The unit floor follows from that measured overhead**, not from 256 kb.
  The SIMD-wave argument needs checking separately: waves fill per unit,
  so a tiny unit has thinner waves. The wave fill rate should be measured
  next to the cut.

Output never depends on the cut: replay validates any boundary. The recompute
rate does depend on it, and should be counted per cut (the existing
`SPEC_COUNTS`).

### 3.4 Cheaper validation: bucket-restricted, bucket-parallel replay **(risk)**

Replay is the serial fraction left for big calls: gator's heaviest call has
264 ms of replay behind 568 ms of 8-thread prelim. The validation argument
for this proposal:

- **Buckets are independent sub-tables.** A `Main` or `Ins` op touches one
  bucket. An `Off` op touches two (diag ± delta), but logs `plus` and
  `minus` separately, so each half can be checked in its own bucket.
- **Most buckets need no replay.** In a bucket where the unit took no more
  old cells than the real chain held (u_b ≤ L_b, both known at commit),
  the speculative run took the same cells in the same walk order. The
  bucket's real state after the unit is then the real chain with its first
  u_b cells overwritten by `spec_old[b]`: an O(u_b) install, not a replay.
- **The rest are replayed.** Only buckets with u_b > L_b need it. This
  uses the dropped count rule as a filter, not as a recompute trigger:
  measured, it flags 4–25% of chunk units, and only some buckets in each.
- **Replay can be partitioned by bucket.** P partitions of the 512 buckets
  each keep their own ordered sequencer, so even the remaining replay runs
  on P threads.
- **The log can shrink.** Each bucket's L_b only grows, so a worker can
  skip logging a bucket until its u_b exceeds the lower bound on L_b
  known at its start (the last committed state). At that moment it keeps a
  snapshot of the bucket and logs from there on.
- **Memory follows.** The 7 → 90 MB and 53 → 300 MB op-log growth would
  then fall to the overflow tails.

**Risk:** the install shortcut is exact only if an untaken old cell always
decides like a miss ("stale ≡ miss"), for `Main` (skip and enter) and for
`Off` (plus and minus). The current full replay *checks* this; the shortcut
*assumes* it. Prove it from the offset arithmetic first: old levels are
below the subject's start offset minus window. Then keep the full replay
as an assertion mode with a zero-difference counter on the corpus, as T0
does for array/exact tables.

### 3.5 One pool, shared per-setup state (small, no identity risk)

- **One pool per process.** `Run` and `TabularWriter` share it, built
  lazily: a call with one unit and few traceback groups never starts
  threads. The library API passes the caller's pool (T5). This saves about
  1 ms per call, which matters only for the about-5 ms calls (sinecutlib,
  is.lib, refinelib: half of alu's calls).
- **`SimdQuery` built once per setup**, borrowed (or `Arc`) by all workers'
  `WordFinder`s, instead of one per worker. It is a pure function of
  query, matrix and X-drop, and is read-only.
- **Traceback `lanes::Engine` per worker**, from the same state stack as
  prelim's `Scratch`, not `Engine::default()` per group.

### 3.6 Across calls: the right primary axis for RepeatMasker

These calls are 5–150 ms each, hundreds to thousands per genome, and nearly
independent. One thread per call, calls in parallel, has no speculation,
no replay, and no log, so it scales to cores with no CPU overhead. That is
what MaskerAide already does (`-pa`). Within-call threads should only fill
idle cores (the tail, or a few heavy calls), which is exactly what 3.2 plus
the caller-pool API gives.

blast-rs stays a general tool: `rmblastn` and `blastn` honour
`-num_threads`/`-threads`. With 3.1–3.3, honouring them no longer costs more
than one thread on small calls.

A possible later API: `rmblastn::call_many(&[Call], pool)`. It would
schedule calls as top-level tasks on one pool, with within-call helpers at
lower priority (calls first, helpers only when the call queue is empty).
That is useful for any caller with many queries against shared libraries,
not only MaskerAide.

### 3.7 The query axis within a call **(risk)**

RepeatMasker batches are one 60 kb fragment or a handful of 5 kb contigs, on
both strands. Splitting by query region or record would give units even for
a 9-subject library, and would split the dominant consensus (the
atomic-subject cap in §3.3). Re-scanning a tiny library once per region is
cheap: it is kilobases.

The problem is the hash. All contexts share the table, keyed by
concatenated-query diagonal, and ops from different regions interleave in
the same buckets in BLAST's scan order: subject position, then lookup-list
order. A region unit would therefore need:

- a log keyed by (chunk, scan position, rank in the lookup list);
- a k-way merge of the regions' logs into true order before replay;
- on failure, a serial recompute of the whole subject range for all
  regions.

That is feasible on the same validator, but it is a new ordering contract,
so it carries more risk than 3.1–3.4.

Perf mode's regions are exact only because perf mode uses exact
per-diagonal state, not BLAST's hash. That gave identical output on the
corpus, but as a measured result, not a proof (history/performance_mode.md).
So perf mode does not transfer to the default identical path.

Plus/minus strand as two units is the same problem with R = 2.

### 3.8 Not recommended for the hash: cuts inside a subject (T6)

Cells from the same subject are not stale at a mid-subject cut, so the
"unlimited stale cells" model is wrong there and recomputes would be
common. Atomic-subject skew is better attacked by 3.7, or accepted.

## 4. Suggested order

1. 3.1, a few lines in `prelim.rs`. It removes the slowdown, and check_cli
   at 1/2/8 threads gates it. Re-run the full-set timings on a quiet
   machine.
2. 3.5: the shared pool and shared `SimdQuery`. Mechanical.
3. 3.2 with the T5 caller-pool API: the scheduling change that makes
   threads free when cores are busy.
4. 3.3: the unit cut from measured work, with the wave fill and recompute
   counters.
5. 3.4, after the stale ≡ miss proof and assertion mode: lowers the serial
   fraction and memory of big (gator-sized) calls.
6. 3.7, only if atomic-subject skew still matters after 1–5.

## 5. Reproducing

- `/tmp/claude-1000/small_calls/replay1.sh <run> <meta> [VAR=val …]`
  replays one captured call. It uses the check_cli argument rewriting, and
  `RMBLASTN` picks the binary.
- Samples: `/tmp/claude-1000/small_calls/sample_alu.txt` (every 24th alu
  call), `/tmp/claude-1000/small_calls/sample_ctg.txt`,
  `/tmp/claude-1000/small_calls/s18.txt`.
- The instrumented copy is `/tmp/claude-1000/small_calls/src-copy`.
  `SC_TRACE=1` prints the pool, `new_wf`, per-unit run time and op count,
  and per-replay result and time. `SC_FIRST_REAL=1` runs unit 0 from the
  real empty table (still logged).
