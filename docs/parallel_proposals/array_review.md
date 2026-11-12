# Array mode under threads: a critical review (HEAD 3202fb5, 2026-11-12)

Scope: setups that use the diagonal array (concatenated query ≤ 8000) or the
exact table (`-perf-mode`), i.e. `run_setup`'s `(None, Some(pool))` arm
(src/engine/prelim.rs:471), traceback groups (src/engine/tback.rs:123) and
parallel tabular formatting (src/output/tabular.rs:974-1121).

Short version: on the 16S benchmark the implementation is close to what
this laptop can deliver, but that benchmark is the easiest case there is
(18k uniform ~1.5 kb subjects, one setup, few hits per subject). Measured
honestly, E_rel at 8 threads is about 0.89, not 0.95-0.99. On a genome-sized
database the biggest cost is not parallel at all: traceback and output decode
whole chromosomes to report 16 kb of alignment, which is 41% of single-thread
time and scales poorly. On many small setups (perf mode) per-setup serial
work and barriers keep E at 8 threads at 0.57.

Output: every run below was checked with md5 against the 1-thread output
(r.sh). All were identical at every thread count and unit size tried.

## How this was measured

- Release binary `~/rmfast-work/build/blast_rs-target/release/blastn`,
  `nice -n 10`, one experiment at a time, inputs on ext4.
- An instrumented copy (source copied to `~/rmfast-work/array-review-src`,
  built into `~/rmfast-work/build/array-review-target`; patch in
  `~/rmfast-work/array-review-src/instrumentation.patch`; the repo was not
  touched). It logs (`BLAST_RS_UNITLOG=file`) for every unit and traceback
  group: worker index, start and end time, bases; how long each commit takes
  on the calling thread; and phase marks: unit split, worker-state build,
  `writer.finish`, groups, pipes, subject decode and formatting in the sink.
  Analysis script: `~/rmfast-work/array-review-src/an.py`. It reports
  util = Σ busy / (T × span), the tail (from the first worker going idle to
  the last unit ending), and total commit time.
- No `perf` in this WSL kernel (no linux-tools for 6.18), so there are no
  hardware counters. CPU time comes from `/usr/bin/time`.

Workloads:

| name | query | target | T=1 wall |
|---|---|---|---|
| 16S bn / mb / dc | 16S_2.fa (2 queries, 2380 b) | db16S (18k subjects, 40.5 Mb) | 1.93 / 0.63 / 2.02 s |
| zf bn | 3 kb of gator_200k.fa (ar/g3k.fa) | db_big/zf (84 seqs, 2.16 Gb, the largest 153 Mb) | 9.77 s |
| rs perf | reads_short.fa (26 × 150 b), `-perf-mode` | db16S | 0.73 s |

## Where the time goes at T=8 (instrumented)

| workload | wall | units span / util / tail | tback span / util | serial and other |
|---|---|---|---|---|
| 16S bn | 376 ms | 324 ms / 0.90 / 57 ms | 44 ms / 0.95 | unit split 2.0 ms, output 5 ms |
| 16S mb | ~120 ms | 106 ms / 0.89 / 14 ms; **commit thread busy 34 ms (32% of span)** | 12 ms / 0.91 | |
| 16S dc | ~365 ms | 344 ms / 0.87 / 59 ms | 44 ms / 0.96 | |
| zf bn | 2135 ms | 1228 ms / 0.91 / 207 ms | 386 ms / **0.83** | **output subject decode 484 ms**, format 33 ms |
| rs perf | 170 ms | 26 setups × ~6.2 ms, util **0.75**, ~1 ms tail each | — | 10 ms between setups; unit split 0.54 ms per setup |

Work inflation: on 16S bn, Σ worker busy in the units phase is 1720 ms
(T=1 phase), 1859 ms (T=2) and 2376 ms (T=8). User+sys CPU at T=8 (2.68 s)
equals Σ busy (2.71 s), so **rayon idle spinning is negligible** (that
hypothesis is ruled out).

## Ranked opportunities

Gains are for the workload named. "E" is wall(1)/(T·wall(T)), with the
T=1 run being the same code. Where the fix also speeds up T=1, the
CPU-seconds saved are given as well, because E alone hides it.

### 1. Whole-subject decoding in traceback and tabular output (genome-scale subjects)

- **Evidence.** zf bn at T=1: traceback 1.87 s plus output 2.11 s of 9.77 s
  total, i.e. 41%. The output is 423 lines on 54 subjects, 16,304 aligned
  subject bases. Even so:
  - `trace` decodes each group's whole subject (`tgt.blastna_search(oid)`,
    src/engine/tback.rs:98-99). Single-list groups take 150-210 ms each,
    which is one 115-153 Mb chromosome decoded per alignment group.
  - Output decodes every hit subject whole a second time and keeps all of
    them at once (`sblastna: HashMap<u32, Vec<u8>>`, src/output/tabular.rs:989).
    `Row::new` only reads `s[h.s_off..h.s_end]`.

  Measured cost: output decode takes 1246 ms at T=2 and 484 ms at T=8, a
  2.6× gain from 4× the threads (memory-bandwidth and page-fault bound).
  Traceback util at T=8 is 0.83, the worst of any phase. Sys time is 1.64 s
  at T=1 and 2.19 s at T=8, from zeroing and faulting GBs. RSS is
  2.49 GB (T=1) and 3.18 GB (T=8) for a 3 kb query. That is above the
  2 GB/thread Anvil budget at T=1.
- **Gain.** zf T=1 ≈ 9.8 → ~5.9 s; T=2 5.7 → ~3.4 s; T=3 → ~2.4 s;
  T=8 1.85 → ~1.15 s. E itself barely moves (~0.66 → ~0.65 at 8, because
  T=1 gains as much). About 4-5 CPU-s are saved per run, roughly half of
  the CPU, and RSS drops by about 2 GB. No effect on 16S (short subjects).
- **Cost/risk.** Output: decode only the HSP spans (or one span per list).
  This is low effort and zero output risk, since coordinates are known.
  Traceback: decode a padded range per list. The pad has to bound how far
  the X-drop DP can reach in the subject. BLAST itself fetches subject
  ranges for long subjects in traceback (partial fetching through
  BlastSeqSrcSetRangesArg; check the exact padding rule in the 2.17 source
  before copying it).
- **Can change output: YES (traceback part)** if the range is too narrow.
  Gate it with a debug mode that decodes both ways and asserts identical
  traced HSPs, and fall back to the whole subject when the bound cannot be
  proven. The output part cannot change output.

### 2. Tail imbalance in the units phase: indivisible subjects and heterogeneous cores

- **Evidence.**
  - 16S bn T=8: 32 units of equal bases take **60-105 ms**. That is
    heterogeneous cores (P/E, SMT, clocks), not content. util is 0.90-0.93
    and the tail is 42-57 ms of a 325 ms phase.
  - Smaller fixed units do fix util (316 kb: 0.95; 80 kb: 0.99), but busy
    time rises (2376 → 2626 ms) and wall does not improve (0.36-0.38 s at
    every size). At T=1 the same unit sizes cost +1.5% (316 kb), +11%
    (80 kb) and +36% (20 kb). That is fixed cost per unit, from partly
    filled SIMD gapped waves (the reason `MIN_UNIT_BASES` exists).
  - zf T=8: `units()` (prelim.rs:93) never splits a subject, which gives 25
    units of 64-153 Mb. util is 0.91 and the tail is 207 ms of 1228 ms.
    The largest unit is 66% of one thread's share. Replaying the measured
    unit times: in-order list scheduling gives 0.91, and longest-first
    (LPT) gives 0.89. **Reordering does not help; only splitting does.**
  - The plan (M9 "Units": "a setup's subject chunks, in runs sized by bases")
    calls for chunk units. The code cuts on subject boundaries only.
- **Fix.**
  - (a) Decreasing unit sizes ("guided"): large units first, then units
    shrinking toward `MIN_UNIT_BASES` for roughly the last 1-2 rounds. This
    keeps wave fill where it matters and kills the tail.
  - (b) For long subjects, units made of runs of subject chunks, with the
    per-subject chunk merge, prelim e-values and reap moved to commit
    (a per-subject finalize after its last chunk-unit).
- **Gain.** Units phase util 0.90 → ~0.97 at 8, about +6-7% wall on 16S
  (≈0.376 → ~0.355 s). zf T=8 units 1228 → ~1130 ms. At 3 threads +1-4%
  (zf in-order sim 0.96 → 0.99). At 2 threads ~0-2%.
- **Cost/risk.** (a) is a few lines in `units()`. It cannot change output:
  output is already shown not to depend on unit boundaries, and identical
  md5s at 5 unit sizes confirm it. Boundaries must stay a function of
  (target, threads) only.
  (b) is moderate. Chunk-fresh state is covered by the T0 assertion
  (per chunk). Output risk: **YES unless the merge order is kept exactly**
  (`merge_subject_chunk` in chunk order, early best-hit under
  `-warts-and-all`, ungapped re-evaluation on the whole subject).

### 3. Per-setup serial work and barriers (perf mode, many setups)

- **Evidence.** rs perf T=8: E = 0.73/(8·0.166) = **0.57**, against a
  hardware cap of ~0.70. For each of the 26 setups:
  - `units()` is recomputed serially every time: 0.54 ms each (2.0 ms the
    first time, cold index), even though it depends only on (target,
    threads).
  - Worker states (`states`, prelim.rs:475) are local to `run_setup`, so
    every setup builds 8 fresh WordFinder+Scratch (30-100 µs each).
  - Workers wake staggered over ~0.2-0.3 ms.
  - All of this adds up to the first unit starting 0.8-1.0 ms after
    `run_setup` reaches the units phase.
  - The setup's tail is 1.0-1.3 ms; util per setup is 0.63-0.76.
  - 10 ms of the 170 ms run falls between setups (lookup build, traceback,
    output: all barriers).
- **Fix.**
  - (a) Compute the unit split once per run. Zero risk.
  - (b) Keep worker allocations across setups, re-binding the query and
    lookup. Low risk.
  - (c) Plan T4 (batch pipelining): one ordered stream over (setup, unit)
    items, so setup k+1's units fill setup k's tail and serial gaps.
    Commits stay in order.
- **Gain.** (a)+(b): ~0.8 ms × 26 ≈ 20 ms of 170 ms, about +12% wall at 8
  and +3-5% at 2/3. (c): util 0.75 → ~0.95, a further +20% at 8, +5-10% at
  2/3. Nothing changes for one-setup runs.
- **Cost/risk.** (c) can change output **only if** order-dependent chains
  are touched: the `dg` digest numbering, `saved_total` and the batch-size
  chain (`batcher.next(saved_total)`) must be applied in setup order.
  Outside perf mode, batch k+1's boundary depends on batch k's ungapped
  results, so it cannot start before those are committed.
- **Aside.** Perf mode costs 10× the CPU of normal mode here (0.73 vs
  0.07 s for 26 reads, the same output). One scan per read instead of one
  per batch. Not a threading problem, but this is the workload where the
  threading looks worst.

### 4. The commit thread: serial work, plus a T+1th thread

- **Evidence.** 16S mb T=8: commits take 33.6 ms of the 106 ms units span,
  about 1 ms per unit (writer.write → HitHeap update per query,
  src/hits/writers.rs:38; src/hits/list.rs:175; observer no-op). It is
  hidden today (only 0.2 ms after the last unit ends). Amdahl caps the
  units phase at about 0.55 s / 34 ms ≈ 16×, so megablast on hit-dense
  databases stops scaling around 16 threads.
  The calling thread is not a pool worker, so `-threads 8` runs 9 busy
  threads. On a node where MaskerAide gives exactly T cores, that is
  oversubscription.
  Tabular output builds a second T-thread pool (tabular.rs:879), which is
  2T OS threads and goes against the plan's "one rayon pool". It matters
  for the caller-pool API (T5).
- **Fix.** Move the pure per-list preparation into the worker: split the
  list by query, `sort_by_evalue` and `best_evalue`. The commit then does
  only the heap decision. Let the commit thread be a pool worker
  (`pool.install` around `ordered`, or drain from whichever worker
  finishes the head, as the plan describes). Pass the run's pool to
  `TabularWriter`.
- **Gain.** ~0 at 2/3/8 threads on this machine. It lifts the cap at
  ≥16 threads (Anvil) and removes the extra thread.
- **Cost/risk.** **Can change output if done naively.** Lists that arrive
  before the heap fills stay unsorted until `heapify`, and stay unsorted
  for good if it never fills (list.rs:177-188). Those lists feed traceback
  order. Precomputing the sort is safe only if the commit keeps the
  original list whenever the heap is not yet heapified.

### 5. Small items

- A new `lanes::Engine::default()` per traceback group (tback.rs:124)
  re-grows its buffers per group; it should be kept per worker like
  `states`. <1%, zero risk.
- Work inflation T=1 → T=2 is +8% Σ busy (1720 → 1859 ms), against +2-4%
  for 2 independent copies. That leaves ~4% unexplained (cache sharing?
  first-touch of new worker state?). It is within the T=1 run-to-run noise
  measured (1.90-2.12 s), and settling it needs hardware counters.
- Window `4 × threads` never limits anything in these workloads: `units()`
  makes ≤ ~4T units by construction, and zf has 25 < 32. The "bounded
  memory" property of the window is therefore untested. With guided units
  (item 2) it will start to matter.

### Considered and rejected

- **Rayon idle spinning.** CPU equals Σ busy within 1% (above).
- **Longest-first unit order.** Unit times aren't known up front. Replaying
  the measured times gives no gain on zf (0.89 vs 0.91) and is not needed
  on 16S.
- **Core pinning.** WSL shows 10 cores × 2 SMT (`lscpu -e`), not
  6P(×2)+8E, and taskset to sibling vs non-sibling vCPUs made no
  difference (0.36-0.39 s either way). The guest cannot choose P vs E
  cores.

## The hardware ceiling, and weaknesses in how efficiency was assessed

1. **The ceiling uses the slowest copy.** eff2.py's ceiling is
   solo / max(copy). The threaded run balances work dynamically, so the
   fair comparator is mean copy throughput. 5-run medians, same machine,
   16S bn:

   | T | E | ceiling (mean copy) | ceiling (slowest) | E_rel (mean) | E_rel (slowest) |
   |---|---|---|---|---|---|
   | 2 | 0.92 | 0.98 | 0.95 | 0.94 | 0.97 |
   | 3 | 0.88 | 0.93 | 0.89 | 0.95 | 0.98 |
   | 8 | 0.64 | 0.72 | 0.68 | **0.89** | 0.94 |

   The slowest-copy method overstates E_rel by 3-5 points.
2. **The ceiling itself is real, and it is about clocks and cores, not
   memory.** 8 copies of single-thread blastn run 1.43× slower than one
   copy, and 8 copies of a pure-compute awk loop run 1.40× slower. So the
   ~0.70 cap at 8 comes from clocks and E-cores, and process copies versus
   threads sharing caches makes no material difference here. But "8 real
   cores" does not exist on a 6P+8E part: placement is up to Windows (copy
   times spread 2.61-2.89 s, ~10%), and it is not reproducible run to run.
3. **Single runs, sequential configs, coarse timer.** eff2.py runs each
   configuration once. w1 comes from one run and is reused. The T copies
   run right before the threaded run (heat). `/usr/bin/time` and
   Python wall at 10 ms resolution is ±1.4% at 0.37 s. T=1 alone varied
   1.90-2.12 s across runs here.
   Use ≥5 interleaved repetitions and medians, and report min/max.
4. **Too small and too easy.** 0.37 s at T=8, one setup, uniform short
   subjects. The benchmark cannot show:
   - indivisible long subjects (zf: units util 0.91, tail 17%);
   - whole-subject decoding (zf: 41% of T=1);
   - per-setup fixed costs (perf mode: E 0.57);
   - commit-thread saturation (megablast at high T).

   Add at least one genome-target run (zf or chr-level) and one many-setup
   run (perf mode or many small batches) to the efficiency grid.
5. **E alone hides what is serial versus slow.** Record CPU (user+sys),
   RSS and per-unit/group timelines, and decompose wall(T) into:
   - work inflation: Σ busy(T) / busy(1), to compare with the copies test;
   - scheduling util: Σ busy / (T·span);
   - serial gaps.

   `BLAST_RS_TIMING` reports wall per phase only, which cannot tell a tail
   from slow work. The instrumentation patch above could become a devtools
   feature.
6. **Per-thread hardware differences are folded into "E_rel".** At T=8,
   units of equal size took 60-105 ms. Some of what E_rel credits to "the
   hardware" is tail cost that finer late units would recover (item 2).
7. **Identity was not part of the efficiency script.** eff2.py discards
   output. Checking md5 per run costs nothing. I checked here (identical
   everywhere), but the script should do it.
