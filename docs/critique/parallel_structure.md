# Critique: parallel efficiency structure (M9, HEAD efe6eb3)

Reviewer: agent, 2026-11-13. Scope: how work is split, scheduled, committed,
and where threads serialise or wait. Nothing under src/, tests/ or
Cargo.toml was changed. Measured on the laptop (i7-12700H) with the release
binaries in ~/rmfast-work/build/blast_rs-target/release (built 10:14, after
a98458f), `nice -n 10`, at most 8 threads, one measurement at a time. Three
other review agents were running (load average 5-11), so single timings are
noisy: paired runs and CPU seconds are given. Every output compared was
md5-identical across thread counts.

## Summary (ranked by expected gain at scale)

| # | Finding | Expected gain | Effort | Identity risk |
|---|---|---|---|---|
| 1 | **Decision flag:** default-mode multi-query blastn runs serially (one big hash batch) | 3-7x at 8 threads for the "many queries" blastn class; it is the class the no-speculation decision counted on | M-L | real (hash), gate exists in history |
| 2 | Binaries run T+1 threads, and the main thread blocks at scope ends on helper jobs sitting in the injector | honest `-num_threads`; removes commit stalls (perf-mode output phase 0.07 s -> 1.7-1.9 s at 8); fixes inflated E at low T | S | none |
| 3 | Units never split a subject: one array/exact setup over a genome is capped at total/largest-subject | zf: cap ~14x, so E <= 0.22 at 64 and <= 0.11 at 128 | M | low (needs the T0 proof at chunk cuts) |
| 4 | `call_many` takes a slice: a barrier per call set, tail = longest indivisible (hash) call | gator_slice-sized sets: E <= 0.82 at 64, <= 0.41 at 128 from the tail alone | M (API) | none |
| 5 | Output formatting runs on the committing caller in the batch-parallel path (fill degenerates on a busy pool) | Amdahl bound ~125-170x from output alone; matters only at 128 | M | none |
| 6 | `spawn_up_to` spawns T-1 helper jobs per stream even for 2-item streams | small (<= 0.2% per call at 128 by estimate); removes wasted job churn | S | none |
| 7 | Join-based parallelism (`build_lookup` par sort) still starts inside `call_in`/`call_many` calls | <= 2% CPU on contigs; removes a stall hazard for external pools | S | none |
| 8 | Default-mode batch k traceback not overlapped with batch k+1 prelim | <= traceback share (c2k: 12%) | M | none |
| 9 | Housekeeping: an unused process pool per `call_in` run, pools never freed, `timing total` unset in library mode, rayon idle spin in `call` mode | small | S | none |

Not a bottleneck (measured): the commit path for array units. Callgrind of
16S-bn at 1 thread: `Writer::write` (the hit-list heap updates the caller
does in `commit`) is 0.21% of instructions, `TabularWriter::batch` 0.76%;
`run_unit` is 83.6% and traceback 15.4%, both parallel. The caller's serial
share is well under 1%, which leaves room past 100 threads. The
caller-first protocol itself is sound (see "Protocol review").

## 1. Default-mode multi-query blastn is serial (decision flag)

**Evidence.**

| workload (default mode) | T=1 wall / CPU | T=8 wall / CPU | units share |
|---|---|---|---|
| c2k: 300 x 2 kb chr21 reads, `-task blastn`, edta | 2.52-2.73 s / 2.5-2.7 | 2.14-2.37 s / 2.6-2.8 | 82-84% at T=1 |
| g1k: 199 x 1 kb gator reads, `-task megablast`, zf | 1.64 s / 1.62 | 1.58 s / 1.55 | 98.8% |

E at 8 = 0.13-0.15. Scheduler counters at 8 show helpers only in traceback
and formatting.

**Why.** `query/batch.rs`: the mixer starts at `target_hits / 200` = 5000
bases. When the first batch saves fewer than about 5000 ungapped extensions,
`batch_size` exceeds `chunk - 1000` and clamps to 999,000 (blastn) or
4,999,000 (megablast). Every later batch then has that size while
`saved + 1 < target_hits`. So a run of many queries is a 5 kb batch followed
by ~1 Mb / 5 Mb multi-query batches. Each one is a single setup whose
concatenated length is far over 8000, so it is a **hash setup**, which
`prelim.rs:510-514` runs on one thread. I inferred the batch count from the
mixer code and did not instrument it. The multi-batch chain is not the
problem here. The problem is that "many queries" in default mode becomes
"one big hash setup".

The 2026-11-13 decision ("realistically the parallelism in real tasks is
still going to likely be per-query… blastn: many queries") assumes that many
queries give parallel work. In default mode they do not: batching merges
them into exactly the setups that run serially. The only parallel query
axes are `-perf-mode` and `$BATCH_SIZE`:

- `-perf-mode` on c2k: identical output, 11.0-12.9 s at T=1 and 1.9-2.2 s
  at T=8. That is **4.5x the CPU of the default mode**,
  because each query rescans the database. At 8 threads it barely beats the
  default at 1 thread, which runs against efficiency over scale.
- `BATCH_SIZE=50000`: T=1 3.22 s, T=8 0.67 s (3.5x faster than the default
  at 8), CPU +28%. `BATCH_SIZE=20000`: T=8 0.82 s, CPU +47%. The output
  was identical to the default here, but that is not guaranteed in general:
  batch composition changes table and diagonal choices.

**Memory argument re-checked.** Speculation was dropped for 236 MB of logs
in flight on chr21 at 8 threads (peak 411 MB). That is about 30-51 MB per
thread against the Anvil budget of 2048 MB per thread, so memory alone does
not justify dropping it. The log size per unit is also controllable: cut
units by logged ops, or use the bucket-restricted log in small_calls §3.4.

**Options (for the user; not built on here):**
(a) Reinstate decision-level hash validation with a per-unit log cap (the
measured recompute need was 0-2.3%). (b) The exact fallback of decision 2
(2026-11-12): parallel scan per unit, a serial hash + ungapped step in
subject order, then gapped and reap in parallel. No waste, but the serial
step includes the ungapped X-drop (54% of rmblastn CPU in rmblast-profile),
so it gives at most ~1.6-2x. (c) Leave it, and say in the docs that blastn
on many queries scales only in `-perf-mode` (4.5x CPU here) or with
`$BATCH_SIZE`.

Gate for (a): the history gates (HASHCHECK check_cli at 8 threads, grid +
chaos) plus a recompute counter. Workload to add to tests/bench/threads.py:
c2k (`-task blastn`, default mode). Its inputs are cut from
blastn-corpus/q/chr21_1p2M.fa (first 600 kb, 2 kb records).

## 2. Binaries run T+1 threads; the main thread blocks on injected jobs

**Code.** `seq/pool.rs:57-59`: `Threads::process(T)` gets a pool of **T**
workers and sets helpers = T-1. The binaries call `engine::run_with` from
the main thread, which is outside the pool. So the main thread is the
caller, and the pool's T-th worker runs nested helper jobs and
`install(build_lookup)`. scheduling.md §4.1 intended a pool of T-1 workers
(main thread = caller, T threads total). plan.md step 6 says "-num_threads N
now means N working threads".

**Evidence.** c2k `-perf-mode`, two pairs:

| T | wall s | user s | cores busy | speedup vs T=1 |
|---|---|---|---|---|
| 1 | 12.86 / 11.04 | 12.64 / 11.02 | 1.0 | 1 |
| 2 | 5.20 / 4.31 | 13.73 / 11.34 | **2.63** | **2.47 / 2.56** |
| 8 | 2.18 / 1.91 | 16.89 / 14.67 | 7.7 | 5.9 / 5.8 |

`-num_threads 2` keeps 2.6 cores busy and is more than 2x faster. This
inflates the bench's E at low T, and on Anvil it oversubscribes a cpuset by
one thread.

**Second effect: commit stalls.** `caller_first` uses `in_place_scope`. From
a thread outside the pool, rayon's scope waits on a blocking `LockLatch`
until every spawned job has run (rayon-core 1.13 `scope/mod.rs:667`,
`latch.rs` CountLatchKind). Helper jobs spawned from outside go to the
injector, and workers drain the injector only between jobs. In the
batch-parallel path (`engine/mod.rs:148`), the sink runs on main inside
`step`, and its two `sched::fill` calls (`tabular.rs:984`, `:1124`) each
inject up to T-1 jobs. Main then sleeps until workers finish their current
*batch* and pick up the injected no-ops. The `output` phase (sink time on
main) grows from 0.07-0.10 s at T=1 to 0.47-0.52 s at T=2 and **1.68-1.91 s
at T=8, out of 1.91-2.18 s of wall**. Main is blocked about 85% of the run,
and the window, not the workers, paces commits. Throughput survives because
the pool has T workers, so finding 2's two halves cancel by accident.

**Change.** Run the search inside the pool, so the caller is a worker:
`pool.install(|| run_with(..))` with `Threads::in_pool(pool, T)`, which
gives helpers = T-1 because the caller is a worker. Scope ends then pop the
caller's own unstarted jobs, and there is never a blocking latch. Do the
same in the rmblastn binary and `rmblastn::call` (process pool). Then fix
the plan text or the code so the two agree. Identity: scheduling only.
Gate: thread grid + chaos, and check CPU/wall <= T at T=2.
Effort: S (binaries and `call`).

## 3. Subject-level units cap one array/exact setup over a genome

`prelim.rs:95-114` cuts units between subjects only. zf has 84 subjects in
2.16 Gb, and the largest are 152.5 Mb (two of them, 7% each). One setup
over zf is therefore capped at about 14x, which gives E <= 0.22 at 64
threads and <= 0.11 at 128. This applies to every array setup (a query of
4 kb or less) and every perf-mode exact setup, which is the only many-query
mode that parallelises (finding 1), against a chromosome-scale database. In
perf mode with many queries, the query axis hides the cap. For a few queries
it does not.

The user dropped chunk units with tail balancing ("the tail only matters on
small test sets"). At 64-128 threads this is a structural cap, not a tail.
**Change:** units at 5 Mb subject-chunk boundaries for array/exact. BLAST
resets diagonal state at the chunk offset jump (plan "Preliminary design"
§2). The T0 assertion mode (fresh diagonal state per unit) would need to
cover chunk cuts, as would the per-subject merge of chunk results
(`run_unit`'s per-subject chunk merge must then happen in commit).
Identity risk: low and gateable with T0 + chaos with random cut points
(stage T6). Effort: M.

## 4. `call_many` is a slice API: a barrier and an indivisible tail per set

`rmblastn.rs:206-234`. Calls are ordered longest first by
`query.len() x .nsq bytes`, one call per worker, and helpers only go into
running calls. Measured at 8 threads (callcheck/callmany):

| run | 1-thread wall | call_many at 8 | E | E_rel (ceiling 0.7) | CPU |
|---|---|---|---|---|---|
| contigs_chr21_400x5k (324 calls) | 23.8 / 26.1 s | 4.28 / 3.84 s | 0.70 / 0.85 | ~1.0 | 30-34 s vs 24-26 s (1.3x, the laptop ceiling) |
| gator_slice (106 calls) | ~105 s (call mode wall) | 19.8 s | ~0.66 | ~0.95 | 153.5 s |

`call_many` meets the target on the laptop. At scale, the tail is the
longest call. RepeatMasker calls are 60 kb queries, so they are hash
setups, and idle workers can help only with traceback and formatting. The
heaviest gator call is ~2.0 s, and the set is ~105 CPU-s. At 64 threads the
ideal wall is 1.64 s, so the heaviest call bounds E <= 0.82; at 128,
E <= 0.41. Whole-genome sets are far larger, so this matters only per
barrier. But a slice API makes MaskerAide put a barrier at every stage
(-lib family, species, TRF-adjacent stages, and so on).

**Change:** a streaming variant. Calls are submitted as the driver produces
them (an iterator or channel), each result is delivered as its call
finishes (or in order by a sequence number), and the pool stays fed across
stages. Keep longest-first within what is queued. Also validate the size
estimate: callcheck could print per-call 1-thread time against the
estimate. I did not verify that the heaviest call is ranked first.
Identity: none, since every call is independent. Effort: M (API plus
MaskerAide adoption).

## 5. Output formatting on the committing caller (batch-parallel path)

In the `-perf-mode` / `$BATCH_SIZE` path the sink runs inside `step` on the
caller (`engine/mod.rs:151-160`). On a busy pool `fill` finds no started
helper and formats everything on the caller. Formatting is 0.6-0.8% of
1-thread time on c2k, which bounds speedup at ~125-170x, so it does not
matter at 64 and is borderline at 128 together with finding 2.
**Change:** format each batch inside its item (spec) into bytes, and leave
only the `write_all` in the commit. This needs `SubjectInfo`/`TaxCols`
caches that are per batch or concurrent, and `QueryIds::all` computed once
up front instead of lazily on the first batch (`tabular.rs:924`). Taxonomy
reads one connection, so keep that in commit when tax columns are asked
for. Identity: none (pure formatting). Gate: e2e at grid. Effort: M.

## 6. Helper-job churn: T-1 jobs per stream regardless of item count

`sched.rs:182-193`: `spawn_up_to` loops while `live < helpers` and *some*
slot in the window is FREE. A spawned job has not claimed yet, so the slot
stays FREE, and a 2-item stream spawns all T-1 jobs. `fill` (`sched.rs:258`)
over 2-3 blocks does the same. At T=128 that is 127 heap-allocated jobs
pushed and later popped per stream. Most of them run only `claim -> None`,
and on an idle pool each one wakes a sleeping worker (futex) that then spins
and finds nothing. Estimate: ~10 streams per call x 127 x ~100 ns, or
<= 0.2% of a 74 ms contigs call (not measured at 128). **Change:** cap
`live` at the number of FREE slots in the window (count them in the same
scan) or at `n - 1 - committed`. Identity: none. Effort: S.

## 7. Join-based parallelism inside library calls

`seq/pool.rs:36` `join_ok()` is false only inside blast-rs's own items.
Inside `call_in` (callcheck's busy mode: `pool.install(par_iter(call_in))`)
and inside `call_many` calls, the caller is a pool worker that is not in an
item. So `seed/scan.rs:184-216` splits and par-sorts the lookup words, and
ULTRA (`query/mask/ultra.rs:172`) does the same. A worker that waits in a
join steals arbitrary work. In MaskerAide's own par_iter that can be a whole
other RepeatMasker batch, which is exactly the stall `join_ok` was written
to prevent. Weak evidence of cost from callmany contigs at 8: the lookup
phase inflates 1.45-1.78x over 1 thread, units 1.15-1.39x. Lookup is ~4% of
CPU, so the gain is <= 2%. **Change:** enter `ItemGuard` for the whole call
in `call_with` when a caller pool is given (or always), or build the lookup
with `sched::fill` and a k-way merge, which costs nothing on a busy pool.
Identity: none (any sort gives the same table). Effort: S.

## 8. Default-mode batch pipelining (within decisions)

Not done (plan step 8). Batch k+1's boundary needs only batch k's saved
extensions, which are known when its prelim units end. Batch k's traceback,
pipes and output could run on helpers while the caller starts batch k+1's
setup and prelim. The gain is bounded by the traceback + output share: c2k
12% + 1.7% at 1 thread, g1k ~0.1%. It is worth doing only together with
finding 1. Identity: none if commits stay in order. Effort: M.

## 9. Housekeeping

- `TabularWriter::new` (`tabular.rs:881`) calls `Threads::process(r.threads)`
  before `with_threads` replaces it. In `call_in` this builds an unused
  process pool of `-num_threads` workers (idle OS threads). Make `new`
  default to one thread, as scheduling.md §4.1 specified.
- `pool::get` keeps one pool per distinct thread count forever. A library
  caller that varies `-num_threads` accumulates pools.
- `timing::report` divides by NS[7] (total), which only `run_with` sets. In
  library mode (callcheck/callmany) the percentages read 1e12%.
- `call` mode (sequential calls, `-num_threads 8`): contigs 19.6 s wall for
  30.6 CPU-s, against 24-26 CPU-s at 1 thread. That is ~5-7 CPU-s (~25%)
  spent for a 1.2x speedup. The likely cause is rayon idle spinning around
  short helper streams, plus fill/tback helpers on mostly serial calls. I
  did not profile it. It does not affect `call_many`.
- Not verified at 128 threads: glibc malloc and `mmap_lock` contention (no
  custom allocator; per-call `Run` scratch and the diagonal arrays are
  reallocated every call; sys time was 0.1-0.25 s at 8), and NUMA placement
  on Anvil's 2-socket EPYC (one pool and random stealing). Measure `sys`
  time and per-NUMA process splits on Anvil before changing anything.

## Protocol review: `seq::sched::caller_first`

- **Ordering and wake-ups: sound.** Results are published under the slot
  mutex before the `Release` store of DONE. The caller checks `SPEC` under
  `park` and waits, and the helper stores the state before locking `park` to
  notify, so no wake-up is lost. Items never return to FREE, so a stale
  `head` read in `claim` only fails a CAS. Commit order is the caller's loop
  order, so output cannot depend on timing. The unit tests cover helpers
  0/1/3, windows 1/4/50, a helper panic and an error stop.
- **Window / memory:** 4T items ahead, highest claimed first, so results
  for up to 4T units are held. That is bounded and matches the design.
- **Waiting:** the caller runs another free item rather than park. Parks
  are rare (callmany: 3-8 waits; gator call mode: 131 over 6000+ items).
  While parked, the caller's OS thread is blocked rather than stealing, so
  it cannot help with the nested helper jobs of the item it waits for. This
  matters only at window ends.
- **`started` is sticky.** One helper start disables run merging for the
  rest of the stream, even after the pool becomes busy. Minor.
- **Panics.** If `step` panics on the caller, `closed` is never set (the
  closure unwinds before `sh.closed.store`, `sched.rs:247`). Helpers keep
  claiming up to the window end before the scope rethrows. The waste is
  bounded; a drop guard would fix it. A panicking tback helper returns its
  `ScratchGuard` to the run's stack mid-use (`setup.rs` Drop), so later
  items may reuse partially written scratch. That is harmless if all scratch
  is overwritten before it is read, which I did not check. It matters only
  after a bug has already panicked.
- **Foreign callers.** `call` from a worker of a *different* rayon pool:
  `in_place_scope` and `install` on the process pool wait with a stealing
  latch on the foreign worker (rayon CountLatchKind::Stealing "not
  necessarily part of the same registry"), so that worker may run unrelated
  outer jobs before returning. `call_in` from a non-worker with a busy pool
  blocks at every scope end until workers drain the injected jobs (as in
  finding 2). The `call_in` docs ("helper jobs that no idle worker picks up
  never run: the call then costs its one-thread time") hold only when the
  caller is a worker of that pool. Document this, or route outside callers
  through `pool.install`.
- **Libraries:** two threads opening the same library race. Both open it
  and one copy is dropped. It is mmap-backed, so this is benign.

## What I did not verify

- Exact batch counts in finding 1 (inferred from the mixer code).
- Anvil-scale behaviour (64-128 threads, NUMA, allocator), and the
  E-at-64/128 figures, which are Amdahl/tail arithmetic from laptop
  numbers.
- Whether `call_many`'s size estimate ranks gator's heaviest call first.
- The cause of the CPU overhead in `call` mode (rayon spin assumed).
- Whether the `output`-phase growth in perf mode is entirely scope-end
  blocking: it is consistent with the code and with CPU/wall (7.7 cores at
  T=8), but I did not trace it.

## Commands (reproducible; inputs in the reviewer's scratchpad, cut as described)

```
B=~/rmfast-work/build/blast_rs-target/release; C=~/rmfast-work/blastn-corpus
# c2k: chr21_1p2M.fa first 600 kb as 300 x 2 kb records; g1k: gator_200k.fa as 199 x 1 kb
BLAST_RS_TIMING=1 $B/blastn -task blastn -query c2k.fa -db $C/db/edta -outfmt 6 -num_threads {1,8}
BLAST_RS_TIMING=1 $B/blastn -task megablast -query g1k.fa -db $C/db_big/zf -outfmt 6 -num_threads {1,8}
BLAST_RS_TIMING=1 $B/blastn -task blastn -perf-mode -query c2k.fa -db $C/db/edta -outfmt 6 -num_threads {1,2,8}
BATCH_SIZE={50000,20000} $B/blastn -task blastn -query c2k.fa -db $C/db/edta -outfmt 6 -num_threads {1,8}
BLAST_RS_TIMING=1 $B/callmany contigs_chr21_400x5k -threads {1,8}
BLAST_RS_TIMING=1 $B/callcheck {gator_slice,contigs_chr21_400x5k} 8
valgrind --tool=callgrind $B/blastn -task blastn -query bench/inputs/16S_2.fa -db $C/db16S/16S_ribosomal_RNA -num_threads 1
```
