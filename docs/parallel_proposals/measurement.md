# M9 threading benchmark: measurement design (2026-11-12, HEAD 3202fb5)

Agent-written design for the harness that measures M9 parallel efficiency.
It answers the measurement weaknesses listed in array_review.md and
small_calls.md. Nothing in the repo was changed. The script is given in full
in §10. It is meant to go into `tests/bench/threads.py`, and it was checked
only with `py_compile`, a dry `list` run and a synthetic `summarize` run.
No benchmark was run.

**Target (user).** E = wall(1) / (T · wall(T)) ≥ 0.9 on the test set,
approaching 1.0 at real scale. Locally, raw E at 8 threads cannot exceed
the machine's ceiling of about 0.72 (§3), so the local criterion is
E_rel = E / ceiling ≥ 0.90. Raw E ≥ 0.9 is the criterion on Anvil (§9).

## 1. What the harness has to do (and what the old scripts missed)

| weakness (source) | answer here |
|---|---|
| ceiling from the slowest copy overstates E_rel by 3–5 points (array_review §1) | throughput ceiling: mean per-copy rate under constant load (§3.1) |
| one run per config, w1 reused, configs run in sequence (§3) | n rounds; each round runs every config in a seeded random order; E is paired per round (§4) |
| 10 ms timer | `perf_counter_ns` around `Popen`/`wait4`; rusage from `wait4` (§5) |
| 1-thread wall varied 1.90–2.12 s | T=1 is measured in every round; its CV is reported; differences under 2×CV are reported as noise (§4) |
| 16S too small and too uniform | genome subjects (zf), hash (chr21, gator), many setups (perf), small calls (RM) (§2) |
| no CPU, RSS or utilisation breakdown | per run: user, sys, RSS, phase times, recompute counts; E split into utilisation × inflation (§6) |
| no identity check | md5 of every output of every run against the 1-thread reference; any difference fails the run (§5) |
| concurrent load from other agents inflated timings (small_calls §2.3) | lock file, quiet-machine wait, foreign CPU measured per run, noisy runs repeated (§4, §8) |
| ~8 ms of bash+awk per call (check_cli) | calls are spawned directly from Python; per-call wall excludes the harness (§2.3) |

## 2. Workloads

Every input is on ext4 (`~/rmfast-work`). The harness refuses `/mnt/*`
and 9p/drvfs paths. Two inputs that used to live in a scratchpad are cut
from the corpus by the script into `~/rmfast-work/bench/inputs`:

- `16S_2.fa`: the first 2 records of `q/16S_q.fa`. Same sequences as
  array_review's file; the line wrapping differs, which cannot affect
  output.
- `g3k.fa`: `gator_200k.fa[50000:53000]`. Identical to array_review's
  `ar/g3k.fa`.

1-thread walls marked * were measured today (single runs, nice 19, quiet
machine). The others are from array_review.md or small_calls.md.

| name | tier | kind | command | T=1 wall | what it exercises |
|---|---|---|---|---|---|
| 16S-bn | quick | single | blastn 16S_2 vs db16S | 1.93 s | array, one setup, uniform short subjects; the old baseline, for continuity |
| 16S-mb | full | single | megablast, same | 0.63 s | array; commit-thread load (34 ms of 106 ms at 8) |
| 16S-dc | full | single | dc-megablast, same | 2.02 s | array, discontiguous templates |
| zf-bn | quick | single | blastn g3k vs db_big/zf (2.16 Gb) | 9.77 s | indivisible 64–153 Mb units, whole-subject decode (41% of T=1), RSS 2.5–3.2 GB |
| chr21-bn-edta | quick | single | blastn chr21_1p2M vs db/edta | 3.44 s* | hash: speculation + replay; units 95% of the run |
| g200k-mb-zf | quick | single | megablast gator_200k vs db_big/zf | 3.82 s* | hash megablast over 8000 bp; traceback 28% + output 32%; RSS 1.66 GB |
| gator-heavy | quick | single | gator_slice's heaviest rmblastn call | ~3 s (est.) | hash; replay is serial (264 ms of 568 ms at 8) |
| rs-perf | quick | single | default task, reads_short vs db16S, `-perf-mode` | 0.73 s | 26 setups: per-setup serial work and barriers (E 0.57 at 8) |
| alu-calls | quick | calls | all 216 alu_chr21_1M calls | ~11 s | small single-unit hash calls; currently slower with threads |
| contigs-calls | full | calls | all 324 contigs_chr21_400x5k calls | ~23 s | as above, 5 kb contigs |
| gator-calls | full | calls | every 8th gator_slice call + the heaviest (14) | ~14 s (est.) | 60 kb gator fragments: the real RM call mix |
| alu-calls-perf | full | calls | the alu calls with `-perf-mode` | to calibrate | perf mode on RM calls (T7) |

Notes:

- **Sizes.** The singles are 0.6–10 s at T=1, so at 8 threads the shortest
  are about 0.1 s. That is fine with ns timers and paired rounds (§4).
  The shortest (16S-mb, rs-perf) have the widest intervals; trust their
  full-tier (5-round) numbers over quick ones.
- **Hash megablast.** gator_200k vs edta finishes in 0.04 s, too small, so
  g200k-mb-zf replaces it.
- **Later candidates, once their M9 stage exists:**
  - T4 batch pipelining: `ecoli.fa` or `paeru_6M.fa` megablast vs
    `db/bact` (query splitting, many batches).
  - T6 few units: one huge list.

  Add them to `workloads()` and run `calibrate` first.
- **Changing the set.** Adding or resizing a workload means one line in
  `workloads()` and a `calibrate` run.

### 2.1 Call sets (the RepeatMasker shape)

A call set's jobs run one after another, each with `-threads T`. Its wall
is the sum of the per-call walls. Process start is included, because
RepeatMasker pays it too. Gaps between calls (Python's hashing and
bookkeeping) are not. CPU, phases and recompute counts are summed. RSS is
the largest of any call.

Call sets also get a **pool** configuration: the same calls spread over T
one-thread processes from a longest-first queue (the MaskerAide `-pa`
model). E_pool = wall(1) / (T · wall_pool(T)) serves as the call set's
ceiling, because it is the best this machine does on these calls with T
cores and no within-call parallelism (small_calls §3.6). For call sets the
honest targets are:

- now: wall(T) ≤ wall(1) and CPU inflation I ≤ 1.10 at every T;
- after T5 (caller pool): within-call threads only fill what the pool
  leaves idle, so the measure becomes MaskerAide's whole-run wall.

The calls' output is compared with the 1-thread blast-rs output, not with
the captured rmblastn output. check_cli.sh already gates the latter.

## 3. The ceiling

### 3.1 Definition: throughput under constant load

For a single workload, T copies of the 1-thread job start together. Each
copy (slot) re-runs the job as soon as its previous iteration ends, until
one of its iterations ends after the deadline D = max(6 s, 3.5 · w1). Every
slot is therefore busy for the whole of [start, D], and only iterations
that end before D are counted. In those, the machine held exactly T busy
processes the whole time.

- rate_i = (iterations of slot i) / (their summed wall)
- ceiling(T) = w1 · mean_i rate_i (w1 is the median 1-thread wall of the
  threaded rounds)
- C(T) = (CPU per copy iteration) / cpu(1), the copies' CPU inflation

Why this and not the old methods:

- **A threaded run balances work dynamically.** Its ideal wall is the job
  divided by the summed speed of the T workers, which is the mean of the
  rates, not the slowest copy. In the old one-shot copies run, the first
  copies to finish left the rest running on a lighter machine, which
  muddies even the mean. With constant load, both problems are gone.
- **The ceiling is per workload.** array_review found blastn copies slow
  by 1.43× and an awk loop by 1.40× at 8. Memory-bound phases (zf's
  decode, g200k's 1.7 GB) may differ, and the copies method captures that.

The cost is 6–35 s per (workload, T). The quick tier therefore measures
the ceiling only at the largest T, in round 1. The full tier measures
every T > 1, in rounds 1–2. `--ceiling reuse:DIR` copies a previous run's
ceiling rows; use it when the 1-thread code path is unchanged (same
`blastn_sha256` in env.json, or a threads-only change). `--ceiling skip`
reports E alone.

A memory guard skips a copies run when T × RSS(1) > 70% of MemAvailable.
For example, zf at 8 is 8 × 2.5 GB = 20 GB of 29 GB.

### 3.2 Raw E and E_rel are both reported

- **Raw E** is the user's metric, and the one that counts on Anvil.
- **E_rel = E / ceiling** removes what no code change can recover on this
  machine: E-cores, all-core turbo, and SMT siblings past 6 threads.
  Locally, the target applies to E_rel. Raw E ≥ 0.90 is also expected
  where the ceiling is ≥ 0.95 (T = 2, likely 3).
- **E_rel > 1 is possible.** The threaded run shares one page-cache image
  and caches; copies thrash more. It is reported as measured, never
  capped.

### 3.3 P/E cores, turbo, SMT

WSL2 presents 10 cores × 2 SMT, not 6P(×2) + 8E, and the guest cannot
choose P or E cores; taskset made no difference (array_review). Placement
belongs to Windows and is not reproducible run to run. The harness
therefore does not pin. It cancels placement and turbo drift statistically
(interleaving, pairing) and records a drift sentinel: `probe()`, a fixed
0.2 s single-thread loop at the start of each round, logged in runs.tsv.

Checklist before a sign-off run (manual, noted with `--note`):

- on AC power, Windows power mode "Best performance";
- no heavy Windows applications running;
- `/proc/loadavg` quiet.

"8 usable cores" is a budget, not a topology. At T = 8 the threads land
on some mix of P, SMT and E cores, and the ceiling measures exactly that
mix.

### 3.4 Same-process ceiling: not now

A ceiling made from T threads each running an independent 1-thread search
in one process would also include allocator contention and shared mappings.
It would need a devtools entry point. It is not needed:

- array_review found processes and threads equivalent for compute.
- The database pages are shared through the page cache either way.
- Allocator contention belongs to our code, so it should show as inflation
  (I/C > 1), not be absorbed into the ceiling.

Revisit on Anvil if E_rel and I/C disagree.

## 4. Repetition and statistics

- **Tiers.**
  - quick: T ∈ {1, 2, 4, 8}, 3 rounds, ceiling at 8 only.
    About 8 minutes.
  - full: T ∈ {1, 2, 3, 4, 6, 8} (the plan's grid 1/2/3/8 plus 4 and 6),
    5 rounds, ceilings at every T. About 60 minutes today; about
    35 minutes once the small calls stop slowing down with threads.
  - `calibrate` prints a per-workload estimate from one 1-thread run.
- **Warm-up.** One 1-thread run of every workload before round 1. It fills
  the page cache, saves the reference outputs (md5 and file under `ref/`),
  and gives w1 for the deadlines and the pool order. Its timings are
  discarded. Every database fits in RAM together: 0.3 + 0.5 + 0.02 GB,
  plus the RM libraries.
- **Interleaving.** A round is every (workload, mode, T) item in a seeded
  random order (seed 1000 + round), so slow drift (thermal, Windows
  background, another agent finishing) is spread over all configs instead
  of hitting one.
- **Pairing.** E is computed per round, E_r = w1_r / (T · wT_r), using that
  round's T=1 run, and reported as the median over rounds. The same holds
  for I.
- **Interval.** For the median: min–max for n ≤ 6 (≈ 94% coverage at
  n = 5), 2nd to (n−1)th value from n = 7 (≈ 87%).
- **Noise floor.** The CV of the T=1 walls is reported per workload. A
  before/after difference (`compare`) counts only if it exceeds
  max(2 × CV, 2%) and the intervals do not overlap.
- **Quiet machine.** Before warm-up and before every round, the harness
  samples `/proc/stat` for 1 s and waits (up to `--max-wait`, 600 s) until
  other load is under `--noise` (0.5 CPU).
- **Foreign CPU, per run.** Machine busy time over the run, from
  `/proc/stat`, minus the child's and the harness's own CPU. A run with
  foreign/wall > 0.5 is flagged noisy and repeated once at the end of its
  round. The summary uses clean runs when it has them and counts the noisy
  ones.
- **Limit.** `/proc/stat` sees only the WSL VM, not Windows. Windows-side
  load shows up only through the probe and through the T=1 CV.

## 5. Per-run collection

| field | how |
|---|---|
| wall | `time.perf_counter_ns()` around `Popen` … `os.wait4(pid)` |
| user, sys, peak RSS | `os.wait4` rusage of that child (exact, per process; no `/usr/bin/time`) |
| phases | `BLAST_RS_TIMING=1` stderr: read queries, open target, setup, lookup, units, traceback, output, total (s) |
| recompute | the `timing speculative hash units N recomputed M` line |
| identity | md5 of the output file vs the 1-thread warm-up reference, per job; on mismatch the output is kept in `differ/` and the run exits 1 |
| rc | exit status (non-zero at warm-up aborts the run) |
| foreign | §4 |
| probe | the round's sentinel |
| copies / pool | slot iterations, `rate_mean`, `cpu_iter`, `partial` (= some slot had no iteration before D, so all iterations were used) |

`BLAST_RS_TIMING` is on in every run, including T=1. It costs a few
`Instant::now()` calls per setup.

Output goes to a file on ext4 (`out/`) and is hashed after the clock stops.
`BLAST_RS_THREADS` is removed from the environment, and `-threads T` is
appended. That is blast-rs's own flag, and it overrides the captured
calls' `-num_threads 4`.

**Later (devtools feature, not in this harness):** array_review's
per-unit log (`BLAST_RS_UNITLOG`: worker, start/end, bases per unit and
group). It turns the phase-level picture into a units-phase util and
tail. Once it exists, the harness should set it under `--unitlog` and keep
the logs.

## 6. Derived metrics

Per (workload, T), all medians over rounds:

- E = w1 / (T · wT), with its interval;
- ceiling, and E_rel = E / ceiling;
- U = cpu(T) / (T · wall(T)): utilisation, i.e. how busy T cores were;
- I = cpu(T) / cpu(1): work inflation (paired);
- C: the copies' CPU inflation (the hardware's share of I);
  I/C is the algorithmic overhead (speculation, logging, recomputes,
  per-unit fixed costs);
- the identity E = U(T) / (I(T) · U(1)): every efficiency loss is either
  idle cores (U) or extra work (I);
- worst phase: the phase p with the largest loss_p = p(T) − p(1)/T. That is
  the wall-clock seconds the phase spends above perfect scaling, so it
  names the phase to work on;
- recompute % = recomputed / speculative units;
- RSS, and RSS / T: on Anvil the budget is 2 GB per thread, and RSS(1)
  alone must also fit in 2 GB;
- identical (all runs), and the count of noisy runs.

For example, today's zf at 8 would read U high, I ≈ C, worst phase
`output`. 16S-mb would show a high U with the commit thread hidden.
alu-calls would read I ≫ C (recompute of unit 0) with worst phase `units`.

## 7. Output, location, invocation

- **Script.** `tests/bench/threads.py` (new directory). It is not a gate,
  and run_gates.py does not call it. The binary is built into its own
  target, `~/rmfast-work/build/bench-target` (`--build` runs
  `nice cargo build --release -j 4 --target-dir …`), never into
  `blast_rs-target`, which the gates and other agents use.
- **Results.** `~/rmfast-work/bench/threads/<YYYYmmdd-HHMM>-<rev>[-dirty]/`:
  - `runs.tsv`: one row per run, with every field of §5;
  - `summary.tsv`: one row per (workload, T), §6;
  - `summary.md`: the table below plus the E_rel verdict lines;
  - `env.json`: git rev and dirty flag, sha256 of blastn and rmblastn,
    uname, nproc, MemAvailable, loadavg, args, note, start and end times;
  - `ref/`, `out/`, `differ/`.

  `latest` links the newest results directory. `BENCH_ROOT` and
  `RMFAST_WORK` override the roots (for Anvil).
- **Invocation:**

```
python3 -I tests/bench/threads.py list quick            # what would run
python3 -I tests/bench/threads.py calibrate full        # 1-thread walls and a time estimate
python3 -I tests/bench/threads.py run quick --build     # ~8 min, during M9 work
python3 -I tests/bench/threads.py run full --note "AC, best perf"   # milestone sign-off
python3 -I tests/bench/threads.py run quick --only zf-bn,alu-calls --ceiling reuse:<dir>
python3 -I tests/bench/threads.py compare <dir_before> <dir_after>
```

Summary table (columns):

```
| workload | T | wall s [int] | E [int] | ceiling | E_rel | U | I | I/C | RSS MB (/T) | worst phase | recompute | ident |
```

## 8. CPU budget (local)

- The busy threads of the benchmark never exceed `--max-threads`
  (default 8): the threaded runs use T ≤ 8, and copies and pools use T
  one-thread processes. The harness refuses a larger grid.
- Note: at `-threads 8` the binary currently runs a 9th busy thread, the
  calling thread doing commits (array_review §4). U > 1.0 in the summary
  shows it.
- Everything runs at nice 10 (the harness renices itself; children
  inherit). cargo builds use `-j 4`.
- **One benchmark at a time.** The harness takes an exclusive `flock` on
  `~/rmfast-work/bench/.lock`, and waits if another holder exists. Other
  timing scripts should take the same lock.
- **Announce full runs**: about an hour of 8 busy threads. Don't start one
  while other agents are timing. The quiet-machine wait catches most cases,
  but it only sees the VM.
- Memory: the guard in §3.1. Locally there are no other limits.

## 9. Path to real scale (Anvil; deferred)

The same script, with a different grid and inputs:

- **Node and job.** AMD EPYC, uniform cores (check `lscpu` for SMT).
  sbatch with `--cpus-per-task` = the largest T, ideally the whole node,
  threads only and never `--mem` (memory follows at 2 GB per core). Use
  `BENCH_ROOT` and `RMFAST_WORK` in the project or scratch working
  directory, not node-local tmp.
- **Grid.** `--threads 1,2,4,8,16,32,64,128 --max-threads 128`.
- **Workloads (real scale).**
  - whole chromosomes (chr21 at 46 Mb) vs edta and the Dfam libraries;
  - genome vs genome megablast;
  - a full gator RepeatMasker call capture as a call set, measured both
    ways: threads per call and pool.

  T=1 may be too long. Then report relative efficiency from a base
  T0 ≥ 8: E_T0(T) = T0 · wall(T0) / (T · wall(T)), on top of a T=1 subset
  measurement.
- **Ceiling.** It still comes from copies. Uniform cores still lose
  all-core boost and memory bandwidth, so the ceiling at 128 is not 1.0,
  and it is measured, not assumed.
- **Targets.** Raw E ≥ 0.90; RSS(T)/T ≤ 2 GB and RSS(1) ≤ 2 GB; I/C ≤ 1.05.
- **Code to add then:** an `anvil` tier in `workloads()` and a sample
  sbatch wrapper (threads only).

## 10. The script (`tests/bench/threads.py`)

```python
#!/usr/bin/env python3
"""threads.py: M9 threading benchmark (design: docs/parallel_proposals/measurement.md).

    threads.py run [quick|full] [--only W,..] [--threads 1,2,4,8] [--reps N]
                   [--ceiling measure|skip|reuse:DIR] [--bin DIR] [--build] [--note TEXT]
    threads.py list [quick|full]        resolve the workloads and print them; runs nothing
    threads.py calibrate [quick|full]   one 1-thread run per workload; estimated run time
    threads.py compare DIR_A DIR_B      per (workload, T): change in wall, E, CPU

Results go to $BENCH_ROOT/threads/<stamp>-<rev>/ (BENCH_ROOT default
~/rmfast-work/bench): runs.tsv (one row per run), summary.tsv, summary.md,
env.json; `latest` links the newest. One process tree at a time, at most
--max-threads (8) busy threads, nice 10, under $BENCH_ROOT/.lock.
"""
import argparse, fcntl, glob, hashlib, json, os, random, shutil, statistics as st, subprocess, sys, time
from collections import defaultdict

HOME = os.path.expanduser("~")
W = os.environ.get("RMFAST_WORK", f"{HOME}/rmfast-work")
C = f"{W}/blastn-corpus"
ORACLE = f"{W}/oracle/blastprof"
ROOT = os.environ.get("BENCH_ROOT", f"{W}/bench")
REPO = os.path.dirname(os.path.dirname(os.path.dirname(os.path.abspath(__file__))))
HZ = os.sysconf("SC_CLK_TCK")
PHASES = ["read queries", "open target", "setup", "lookup", "units", "traceback", "output", "total"]
PH = [p.replace(" ", "_") for p in PHASES]
HEAVY = "1790303248847426255-881844-3359"  # gator_slice's heaviest rmblastn call
QUICK_T, FULL_T = [1, 2, 4, 8], [1, 2, 3, 4, 6, 8]


# ---------------------------------------------------------------- workloads

class Job:
    """One process: argv without -threads; env additions; cwd."""
    def __init__(self, name, argv, env=None, cwd=None):
        self.name, self.argv, self.env, self.cwd = name, argv, env or {}, cwd


def fasta(path):
    recs, h, s = [], None, []
    for line in open(path):
        line = line.rstrip("\n")
        if line.startswith(">"):
            if h is not None:
                recs.append((h, "".join(s)))
            h, s = line, []
        else:
            s.append(line)
    if h is not None:
        recs.append((h, "".join(s)))
    return recs


def derived():
    """Inputs cut from the corpus, rebuilt identically every time."""
    d = f"{ROOT}/inputs"
    os.makedirs(d, exist_ok=True)
    want = {
        "16S_2.fa": "".join(f"{h}\n{s}\n" for h, s in fasta(f"{C}/q/16S_q.fa")[:2]),  # array_review's 16S_2
        "g3k.fa": ">g3k\n" + fasta(f"{C}/q/gator_200k.fa")[0][1][50000:53000] + "\n",  # array_review's zf query
    }
    for name, text in want.items():
        p = f"{d}/{name}"
        if not os.path.exists(p) or open(p).read() != text:
            with open(p, "w") as f:
                f.write(text)
    return {n: f"{d}/{n}" for n in want}


def rm_calls(binr, run, perf=False, keep=None):
    """RepeatMasker's captured rmblastn calls of <run>, as check_cli.sh replays them."""
    E = f"{W}/runs/{run}/oracle/engine"
    jobs = []
    for m in sorted(glob.glob(f"{E}/rmblastn/*.meta")):
        c = os.path.basename(m)[:-5]
        if not os.path.exists(f"{E}/rmblastn/{c}.out.zst"):
            continue
        args, sha, mat = [], None, None
        for line in open(m):
            k, _, v = line.rstrip("\n").partition("\t")
            if k == "arg":
                args.append(v)
            elif k == "query_sha1":
                sha = v
            elif k == "BLASTMAT":
                mat = v
        for i, a in enumerate(args[:-1]):
            if a == "-query":
                args[i + 1] = f"{E}/blobs/{sha}"
            if a == "-db" and os.path.basename(args[i + 1]) == "edta_gator.fa":
                args[i + 1] = "db/edta_gator.fa"
        jobs.append(Job(c, [binr] + args + (["-perf-mode"] if perf else []), {"BLASTMAT": mat}, ORACLE))
    return [j for k, j in enumerate(jobs) if keep is None or keep(k, j)]


def workloads(bin_dir):
    d = derived()
    bn = lambda *a: [f"{bin_dir}/blastn", *a, "-outfmt", "6"]
    rm = f"{bin_dir}/rmblastn"
    s16, zf, edta = f"{C}/db16S/16S_ribosomal_RNA", f"{C}/db_big/zf", f"{C}/db/edta"
    one = lambda name, tiers, why, argv: dict(name=name, kind="single", tiers=tiers, why=why, jobs=[Job(name, argv)])
    calls = lambda name, tiers, why, jobs: dict(name=name, kind="calls", tiers=tiers, why=why, jobs=jobs)
    return [
        one("16S-bn", "qf", "array; one setup, 18k short subjects (array_review baseline)",
            bn("-task", "blastn", "-query", d["16S_2.fa"], "-db", s16)),
        one("16S-mb", "f", "array; commit-thread load", bn("-task", "megablast", "-query", d["16S_2.fa"], "-db", s16)),
        one("16S-dc", "f", "array; discontiguous", bn("-task", "dc-megablast", "-query", d["16S_2.fa"], "-db", s16)),
        one("zf-bn", "qf", "array; genome subjects: indivisible units, whole-subject decode, RSS",
            bn("-task", "blastn", "-query", d["g3k.fa"], "-db", zf)),
        one("chr21-bn-edta", "qf", "hash; speculation + replay, prelim 95%",
            bn("-task", "blastn", "-query", f"{C}/q/chr21_1p2M.fa", "-db", edta)),
        one("g200k-mb-zf", "qf", "hash megablast; traceback+output 60%, RSS 1.7 GB",
            bn("-task", "megablast", "-query", f"{C}/q/gator_200k.fa", "-db", zf)),
        dict(name="gator-heavy", kind="single", tiers="qf", why="hash rmblastn; the heaviest captured call",
             jobs=rm_calls(rm, "gator_slice", keep=lambda k, j: j.name == HEAVY)),
        one("rs-perf", "qf", "perf mode; 26 setups (per-setup serial work)",
            bn("-query", f"{C}/q/reads_short.fa", "-db", s16, "-perf-mode")),
        calls("alu-calls", "qf", "216 small hash calls (9 libraries)", rm_calls(rm, "alu_chr21_1M")),
        calls("contigs-calls", "f", "324 small hash calls, 5 kb contigs", rm_calls(rm, "contigs_chr21_400x5k")),
        calls("gator-calls", "f", "every 8th gator_slice call + the heaviest",
              rm_calls(rm, "gator_slice", keep=lambda k, j: k % 8 == 0 or j.name == HEAVY)),
        calls("alu-calls-perf", "f", "the alu calls in perf mode", rm_calls(rm, "alu_chr21_1M", perf=True)),
    ]


# ---------------------------------------------------------------- measuring

def proc_busy():
    """Busy CPU-seconds of the whole (WSL) machine since boot."""
    with open("/proc/stat") as f:
        v = list(map(int, f.readline().split()[1:9]))
    return (sum(v) - v[3] - v[4]) / HZ  # minus idle and iowait


def self_cpu():
    t = os.times()
    return t.user + t.system


def md5(path):
    h = hashlib.md5()
    with open(path, "rb") as f:
        for b in iter(lambda: f.read(1 << 20), b""):
            h.update(b)
    return h.hexdigest()


def parse_timing(err):
    r = dict.fromkeys(PH, 0.0)
    r["spec_units"] = r["spec_recomputed"] = 0
    for line in err.splitlines():
        if line.startswith("timing speculative hash units"):
            f = line.split()
            r["spec_units"] += int(f[4])
            r["spec_recomputed"] += int(f[6])
        elif line.startswith("timing ") and line[7:20].strip() in PHASES:
            r[line[7:20].strip().replace(" ", "_")] += float(line[20:].split()[0])
    return r


def spawn(job, T, out):
    env = dict(os.environ, **job.env, BLAST_RS_TIMING="1")
    env.pop("BLAST_RS_THREADS", None)
    fo, fe = open(out, "wb"), open(out + ".err", "wb+")
    p = subprocess.Popen(job.argv + ["-threads", str(T)], stdout=fo, stderr=fe, env=env, cwd=job.cwd)
    return p, fo, fe


def reaped(p, fo, fe, status, ru, out):
    """The run's record once wait4 has reaped it (p must stay referenced until then)."""
    p.returncode = os.waitstatus_to_exitcode(status)
    fo.close()
    fe.seek(0)
    err = fe.read().decode(errors="replace")
    fe.close()
    r = dict(user=ru.ru_utime, sys=ru.ru_stime, cpu=ru.ru_utime + ru.ru_stime, rss_kb=ru.ru_maxrss,
             rc=p.returncode, md5=md5(out))
    r.update(parse_timing(err))
    return r


def run_job(job, T, out):
    b0, s0 = proc_busy(), self_cpu()
    t0 = time.perf_counter_ns()
    p, fo, fe = spawn(job, T, out)
    _, status, ru = os.wait4(p.pid, 0)
    wall = (time.perf_counter_ns() - t0) / 1e9
    r = reaped(p, fo, fe, status, ru, out)
    r["wall"] = wall
    r["foreign"] = max(0.0, proc_busy() - b0 - r["cpu"] - (self_cpu() - s0))
    return r


SUM = ["wall", "user", "sys", "cpu", "foreign", "spec_units", "spec_recomputed"] + PH


def run_threads(wl, T, odir, ref):
    """Every job of the workload in order, each with -threads T."""
    rows = [run_job(j, T, f"{odir}/out/{wl['name']}.{k}") for k, j in enumerate(wl["jobs"])]
    a = {k: sum(r[k] for r in rows) for k in SUM}
    a.update(rss_kb=max(r["rss_kb"] for r in rows), rc=max(abs(r["rc"]) for r in rows), n=len(rows))
    bad = [k for k, r in enumerate(rows) if r["md5"] != ref[k]]
    for k in bad:
        shutil.copy(f"{odir}/out/{wl['name']}.{k}", f"{odir}/differ/{wl['name']}.{k}.T{T}.{time.time_ns()}")
    a["identical"] = int(not bad)
    return a


def run_parallel(wl, T, odir, ref, deadline=None, order=None):
    """T one-thread processes at once. Copies (deadline set): every slot reruns job 0
    until an iteration ends after the deadline, so the machine holds T busy processes
    throughout [start, deadline]; only iterations ending before it count. Pool
    (order set): the workload's jobs from a shared queue, longest first."""
    jobs, queue = wl["jobs"], list(order or [])
    running, its = {}, []
    b0, s0 = proc_busy(), self_cpu()
    t0 = time.perf_counter_ns()
    dl = t0 + int(deadline * 1e9) if deadline else None

    def start(slot, k):
        out = f"{odir}/out/{wl['name']}.par{slot}"
        p, fo, fe = spawn(jobs[k], 1, out)
        running[p.pid] = (p, fo, fe, slot, k, time.perf_counter_ns(), out)

    for s in range(T):
        if deadline:
            start(s, 0)
        elif queue:
            start(s, queue.pop(0))
    while running:
        pid, status, ru = os.wait4(-1, 0)
        p, fo, fe, slot, k, ts, out = running.pop(pid)
        te = time.perf_counter_ns()
        r = reaped(p, fo, fe, status, ru, out)
        r.update(slot=slot, wall=(te - ts) / 1e9, full_load=int(dl is None or te <= dl), ok=int(r["md5"] == ref[k]))
        its.append(r)
        if deadline and te <= dl:
            start(slot, 0)
        elif not deadline and queue:
            start(slot, queue.pop(0))
    wall = (time.perf_counter_ns() - t0) / 1e9
    a = dict(wall=wall, cpu=sum(r["cpu"] for r in its), rss_kb=max(r["rss_kb"] for r in its),
             rc=max(abs(r["rc"]) for r in its), identical=int(all(r["ok"] for r in its)), n=len(its),
             foreign=max(0.0, proc_busy() - b0 - sum(r["cpu"] for r in its) - (self_cpu() - s0)))
    if deadline:
        good = [r for r in its if r["full_load"]]
        flag = len({r["slot"] for r in good}) < T
        use = its if flag else good
        per = defaultdict(list)
        for r in use:
            per[r["slot"]].append(r)
        # throughput of each slot (jobs/s), and CPU per iteration
        a["rate_mean"] = st.mean(len(v) / sum(r["wall"] for r in v) for v in per.values())
        a["cpu_iter"] = st.mean(r["cpu"] for r in use)
        a["partial"] = int(flag)
    return a


def quiet_wait(limit, max_wait):
    """Wait until the machine's other load is under `limit` CPUs (1 s samples)."""
    t_end = time.monotonic() + max_wait
    while True:
        b0, s0 = proc_busy(), self_cpu()
        time.sleep(1.0)
        load = proc_busy() - b0 - (self_cpu() - s0)
        if load < limit or time.monotonic() > t_end:
            return load


def probe():
    """A fixed single-thread compute loop: clock and placement drift sentinel."""
    t0 = time.perf_counter()
    x = 0
    for i in range(3_000_000):
        x += i * i
    return time.perf_counter() - t0


# ---------------------------------------------------------------- driver

def fs_type(path):
    best, typ = "", "?"
    for line in open("/proc/mounts"):
        _, mnt, t = line.split()[:3]
        if path.startswith(mnt) and len(mnt) > len(best):
            best, typ = mnt, t
    return typ


def check_paths(wls, bin_dir):
    paths = [bin_dir, ROOT] + [a for wl in wls for j in wl["jobs"] for a in j.argv if a.startswith("/")]
    for p in paths:
        rp = os.path.realpath(p)
        if rp.startswith("/mnt/") or fs_type(rp) in ("9p", "v9fs", "drvfs", "fuse"):
            sys.exit(f"refusing {p}: not on a Linux filesystem (ext4 only, never /mnt/c)")


def env_info(args, bin_dir):
    g = lambda *c: subprocess.run(["git", "-C", REPO, *c], capture_output=True, text=True).stdout.strip()
    sha = lambda p: hashlib.sha256(open(p, "rb").read()).hexdigest() if os.path.exists(p) else None
    mem = {l.split(":")[0]: l.split()[1] for l in open("/proc/meminfo")}
    return dict(rev=g("rev-parse", "--short", "HEAD"), dirty=bool(g("status", "--porcelain", "--untracked-files=no")),
                bin=bin_dir, blastn_sha256=sha(f"{bin_dir}/blastn"), rmblastn_sha256=sha(f"{bin_dir}/rmblastn"),
                uname=os.uname()._asdict(), nproc=os.cpu_count(), mem_available_kb=int(mem["MemAvailable"]),
                loadavg=open("/proc/loadavg").read().split(), args=vars(args), start=time.strftime("%F %T"))


def lock():
    os.makedirs(ROOT, exist_ok=True)
    f = open(f"{ROOT}/.lock", "w")
    try:
        fcntl.flock(f, fcntl.LOCK_EX | fcntl.LOCK_NB)
    except BlockingIOError:
        print("waiting for another benchmark to release the lock", file=sys.stderr)
        fcntl.flock(f, fcntl.LOCK_EX)
    return f


COLS = ["round", "workload", "mode", "T", "seq", "wall", "user", "sys", "cpu", "rss_kb", "foreign", "noisy",
        "rate_mean", "cpu_iter", "partial", "spec_units", "spec_recomputed", *PH, "rc", "identical", "n", "probe"]


def run(args):
    bin_dir = args.bin
    if args.build:
        tgt = os.path.dirname(bin_dir.rstrip("/"))
        subprocess.run(["nice", "-n", "10", "cargo", "build", "--release", "-j", "4", "--target-dir", tgt],
                       cwd=REPO, check=True)
    wls = select(args, bin_dir)
    check_paths(wls, bin_dir)
    Ts = args.threads or (FULL_T if args.tier == "full" else QUICK_T)
    if max(Ts) > args.max_threads:
        sys.exit(f"thread grid {Ts} exceeds --max-threads {args.max_threads}")
    reps = args.reps or (5 if args.tier == "full" else 3)
    ceil_ts = [t for t in Ts if t > 1] if args.tier == "full" else [max(Ts)]
    ceil_rounds = 0 if args.ceiling != "measure" else (2 if args.tier == "full" else 1)
    lk = lock()
    info = env_info(args, bin_dir)
    odir = f"{ROOT}/threads/{time.strftime('%Y%m%d-%H%M')}-{info['rev']}{'-dirty' if info['dirty'] else ''}"
    for sub in ("out", "ref", "differ"):
        os.makedirs(f"{odir}/{sub}", exist_ok=True)
    json.dump(info, open(f"{odir}/env.json", "w"), indent=1)
    tsv = open(f"{odir}/runs.tsv", "w")
    tsv.write("\t".join(COLS) + "\n")

    def emit(row):
        tsv.write("\t".join(str(round(row.get(c, ""), 4) if isinstance(row.get(c), float) else row.get(c, ""))
                            for c in COLS) + "\n")
        tsv.flush()

    # warm-up: page cache, the 1-thread reference md5s, the job order for pools
    quiet_wait(args.noise, args.max_wait)
    ref, order, w1est, rss1 = {}, {}, {}, {}
    for wl in wls:
        rows = [run_job(j, 1, f"{odir}/out/{wl['name']}.{k}") for k, j in enumerate(wl["jobs"])]
        ref[wl["name"]] = [r["md5"] for r in rows]
        for k in range(len(rows)):
            shutil.copy(f"{odir}/out/{wl['name']}.{k}", f"{odir}/ref/{wl['name']}.{k}")
        order[wl["name"]] = sorted(range(len(rows)), key=lambda k: -rows[k]["wall"])
        w1est[wl["name"]] = sum(r["wall"] for r in rows)
        rss1[wl["name"]] = max(r["rss_kb"] for r in rows)
        bad = [k for k, r in enumerate(rows) if r["rc"] != 0]
        if bad:
            sys.exit(f"{wl['name']}: job {wl['jobs'][bad[0]].name} exited {rows[bad[0]]['rc']} at 1 thread")
        print(f"warm-up {wl['name']:16} {w1est[wl['name']]:7.2f} s  rss {rss1[wl['name']] / 1024:7.0f} MB", flush=True)
    avail = int(open("/proc/meminfo").read().split("MemAvailable:")[1].split()[0])

    for rnd in range(reps):
        items = [(wl, "threads", T) for wl in wls for T in Ts]
        if rnd < ceil_rounds:
            for wl in wls:
                for T in ceil_ts:
                    if T * rss1[wl["name"]] < 0.7 * avail:
                        items.append((wl, "pool" if wl["kind"] == "calls" else "copies", T))
                    else:
                        print(f"skip {wl['name']} ceiling at {T}: memory", file=sys.stderr)
        random.Random(1000 + rnd).shuffle(items)
        load = quiet_wait(args.noise, args.max_wait)
        pr = probe()
        print(f"round {rnd + 1}/{reps}: {len(items)} runs, other load {load:.2f} CPU, probe {pr:.3f} s", flush=True)
        retry = []
        for seq, (wl, mode, T) in enumerate(items):
            n = wl["name"]
            if mode == "threads":
                r = run_threads(wl, T, odir, ref[n])
            elif mode == "copies":
                r = run_parallel(wl, T, odir, ref[n], deadline=max(6.0, 3.5 * w1est[n]))
            else:
                r = run_parallel(wl, T, odir, ref[n], order=order[n])
            r.update(round=rnd, workload=n, mode=mode, T=T, seq=seq, probe=round(pr, 4))
            r["noisy"] = int(r["foreign"] / r["wall"] > args.noise)
            emit(r)
            if r["noisy"]:
                retry.append((wl, mode, T))
            if not r["identical"]:
                print(f"  DIFFER {n} {mode} T={T}", flush=True)
        for wl, mode, T in retry:  # once, at the end of the round
            n = wl["name"]
            r = (run_threads(wl, T, odir, ref[n]) if mode == "threads" else
                 run_parallel(wl, T, odir, ref[n], deadline=max(6.0, 3.5 * w1est[n])) if mode == "copies" else
                 run_parallel(wl, T, odir, ref[n], order=order[n]))
            r.update(round=rnd, workload=n, mode=mode, T=T, seq=len(items), probe=round(pr, 4))
            r["noisy"] = int(r["foreign"] / r["wall"] > args.noise)
            emit(r)
    tsv.close()
    if args.ceiling.startswith("reuse:"):
        reuse = args.ceiling[6:]
        with open(f"{odir}/runs.tsv", "a") as f:
            for line in open(f"{reuse}/runs.tsv").read().splitlines()[1:]:
                if line.split("\t")[2] in ("copies", "pool"):
                    f.write(line + "\n")
    info["end"] = time.strftime("%F %T")
    json.dump(info, open(f"{odir}/env.json", "w"), indent=1)
    ok = summarize(odir, Ts)
    link = f"{ROOT}/threads/latest"
    if os.path.islink(link):
        os.unlink(link)
    os.symlink(odir, link)
    lk.close()
    sys.exit(0 if ok else 1)


# ---------------------------------------------------------------- statistics

def read_runs(odir):
    lines = open(f"{odir}/runs.tsv").read().splitlines()
    head = lines[0].split("\t")
    rows = []
    for l in lines[1:]:
        r = dict(zip(head, l.split("\t")))
        for k, v in r.items():
            if k not in ("workload", "mode"):
                r[k] = float(v) if v not in ("", "None") else None
        rows.append(r)
    return rows


def interval(xs):
    """Median and an order-statistic interval for it: min..max for n <= 6
    (n = 5: ≈ 94%), 2nd..(n-1)th from n = 7 (≈ 87%)."""
    s = sorted(xs)
    return st.median(s), (s[1], s[-2]) if len(s) >= 7 else (s[0], s[-1])


def summarize(odir, Ts):
    rows = read_runs(odir)
    by = defaultdict(list)
    for r in rows:
        by[(r["workload"], r["mode"], int(r["T"]))].append(r)
    clean = lambda rs: [r for r in rs if not r["noisy"]] or rs
    out, ok = [], all(r["identical"] for r in rows)
    for wl in dict.fromkeys(r["workload"] for r in rows):
        t1 = {r["round"]: r for r in clean(by[(wl, "threads", 1)])}
        if not t1:
            continue
        w1 = st.median(r["wall"] for r in t1.values())
        cpu1 = st.median(r["cpu"] for r in t1.values())
        w1cv = st.pstdev([r["wall"] for r in t1.values()]) / w1
        ph1 = {p: st.median(r[p] for r in t1.values()) for p in PH[:-1]}
        for T in Ts:
            rs = [r for r in clean(by[(wl, "threads", T)]) if r["round"] in t1]
            if not rs:
                continue
            wall, wlh = interval([r["wall"] for r in rs])
            E, Elh = interval([t1[r["round"]]["wall"] / (T * r["wall"]) for r in rs])
            I = st.median(r["cpu"] / t1[r["round"]]["cpu"] for r in rs)
            U = st.median(r["cpu"] / (T * r["wall"]) for r in rs)
            ceil = cpi = None
            if T == 1:
                ceil, cpi = 1.0, 1.0
            elif by[(wl, "copies", T)]:
                cs = clean(by[(wl, "copies", T)])
                ceil = st.median(w1 * c["rate_mean"] for c in cs)
                cpi = st.median(c["cpu_iter"] for c in cs) / cpu1
            elif by[(wl, "pool", T)]:
                ps = clean(by[(wl, "pool", T)])
                ceil = st.median(w1 / (T * p["wall"]) for p in ps)
                cpi = st.median(p["cpu"] for p in ps) / cpu1
            loss = {p: st.median(r[p] for r in rs) - ph1[p] / T for p in PH[:-1]}
            top = max(loss, key=loss.get)
            su = sum(r["spec_units"] for r in rs)
            out.append(dict(
                workload=wl, T=T, n=len(rs), wall=wall, wall_lo=wlh[0], wall_hi=wlh[1], E=E, E_lo=Elh[0], E_hi=Elh[1],
                ceiling=ceil, E_rel=E / ceil if ceil else None, U=U, I=I, C=cpi, I_over_C=I / cpi if cpi else None,
                rss_mb=st.median(r["rss_kb"] for r in rs) / 1024,
                rss_per_thread_mb=st.median(r["rss_kb"] for r in rs) / 1024 / T,
                top_loss=f"{top} {loss[top]:+.3f}s", recompute_pct=100 * sum(r["spec_recomputed"] for r in rs) / su if su else 0.0,
                w1_cv=w1cv, identical=int(all(r["identical"] for r in by[(wl, "threads", T)])),
                noisy=sum(int(r["noisy"]) for r in by[(wl, "threads", T)])))
    keys = list(out[0]) if out else []
    f3 = lambda v: f"{v:.3f}" if isinstance(v, float) else str(v)
    with open(f"{odir}/summary.tsv", "w") as f:
        f.write("\t".join(keys) + "\n")
        for o in out:
            f.write("\t".join(f3(o[k]) for k in keys) + "\n")
    md = ["| workload | T | wall s [int] | E [int] | ceiling | E_rel | U | I | I/C | RSS MB (/T) | worst phase | recompute | ident |",
          "|---|---|---|---|---|---|---|---|---|---|---|---|---|"]
    g = lambda v, p=2: "–" if v is None else f"{v:.{p}f}"
    for o in out:
        md.append(f"| {o['workload']} | {o['T']} | {o['wall']:.3f} [{o['wall_lo']:.3f}–{o['wall_hi']:.3f}] | "
                  f"{o['E']:.2f} [{o['E_lo']:.2f}–{o['E_hi']:.2f}] | {g(o['ceiling'])} | {g(o['E_rel'])} | "
                  f"{o['U']:.2f} | {o['I']:.2f} | {g(o['I_over_C'])} | {o['rss_mb']:.0f} ({o['rss_per_thread_mb']:.0f}) | "
                  f"{o['top_loss']} | {o['recompute_pct']:.2f}% | {'yes' if o['identical'] else '**NO**'} |")
    tmax = max(Ts)
    for o in out:
        if o["T"] == tmax and o["E_rel"] is not None:
            md.append(f"\n{o['workload']}: E_rel at {tmax} = {o['E_rel']:.2f} "
                      f"({'meets' if o['E_rel'] >= 0.9 else 'below'} 0.90); 1-thread wall CV {100 * o['w1_cv']:.1f}%")
    open(f"{odir}/summary.md", "w").write("\n".join(md) + "\n")
    print("\n".join(md))
    print(f"\nresults: {odir}")
    if not ok:
        print("OUTPUT DIFFERS from the 1-thread reference (see differ/)")
    return ok


# ---------------------------------------------------------------- other commands

def select(args, bin_dir):
    wls = [wl for wl in workloads(bin_dir) if (args.tier[0] in wl["tiers"])]
    if args.only:
        keep = args.only.split(",")
        wls = [wl for wl in workloads(bin_dir) if wl["name"] in keep]
    for wl in wls:
        if not wl["jobs"]:
            sys.exit(f"{wl['name']}: no jobs (missing captured calls?)")
    return wls


def list_cmd(args):
    for wl in select(args, args.bin):
        j = wl["jobs"][0]
        print(f"{wl['name']:16} {wl['kind']:6} {len(wl['jobs']):4} jobs  {wl['why']}")
        print(f"{'':16} e.g. {' '.join(j.argv[:12])}{' ...' if len(j.argv) > 12 else ''}  (cwd {j.cwd or '.'})")


def calibrate(args):
    wls = select(args, args.bin)
    check_paths(wls, args.bin)
    lk = lock()
    tmp = f"{ROOT}/calibrate"
    os.makedirs(tmp, exist_ok=True)
    Ts = args.threads or (FULL_T if args.tier == "full" else QUICK_T)
    reps = args.reps or (5 if args.tier == "full" else 3)
    total = 0.0
    for wl in wls:
        rows = [run_job(j, 1, f"{tmp}/o") for j in wl["jobs"]]
        w = sum(r["wall"] for r in rows)
        # a round costs ~ w × Σ 1/(T·E) with E ≈ 0.7 guessed, plus the ceiling
        est = reps * w * sum(1 / (T * (1 if T == 1 else 0.7)) for T in Ts) + max(6, 3.5 * w) * (len(Ts) - 1)
        total += est
        ph = {p: sum(r[p] for r in rows) for p in PH}
        print(f"{wl['name']:16} 1-thread {w:7.2f} s  cpu {sum(r['cpu'] for r in rows):7.2f} s  "
              f"rss {max(r['rss_kb'] for r in rows) / 1024:6.0f} MB  units {ph['units']:.2f} traceback "
              f"{ph['traceback']:.2f} output {ph['output']:.2f}  est {est / 60:5.1f} min", flush=True)
    print(f"estimated {args.tier} run: {total / 60:.0f} min")
    lk.close()


def compare(a, b):
    load = lambda d: {(r["workload"], r["T"]): r for r in
                      (dict(zip(open(f"{d}/summary.tsv").readline().rstrip("\n").split("\t"), l.split("\t")))
                       for l in open(f"{d}/summary.tsv").read().splitlines()[1:])}
    A, B = load(a), load(b)
    print("workload          T   wall A → B (Δ%)            E A → B      E_rel A → B")
    for k in A:
        if k in B:
            x, y = A[k], B[k]
            dw = 100 * (float(y["wall"]) / float(x["wall"]) - 1)
            print(f"{k[0]:16} {k[1]:>2}  {float(x['wall']):7.3f} → {float(y['wall']):7.3f} ({dw:+5.1f}%)  "
                  f"{x['E']} → {y['E']}  {x['E_rel']} → {y['E_rel']}")


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("cmd", choices=["run", "list", "calibrate", "compare"])
    ap.add_argument("rest", nargs="*")
    ap.add_argument("--only")
    ap.add_argument("--threads", type=lambda s: [int(x) for x in s.split(",")])
    ap.add_argument("--reps", type=int)
    ap.add_argument("--ceiling", default="measure", help="measure | skip | reuse:DIR")
    ap.add_argument("--bin", default=f"{W}/build/bench-target/release")
    ap.add_argument("--build", action="store_true", help="cargo build --release into the --bin target first")
    ap.add_argument("--max-threads", type=int, default=8)
    ap.add_argument("--noise", type=float, default=0.5, help="foreign CPUs above which a run is noisy")
    ap.add_argument("--max-wait", type=float, default=600, help="seconds to wait for a quiet machine")
    ap.add_argument("--note", default="")
    args = ap.parse_args()
    args.tier = next((r for r in args.rest if r in ("quick", "full")), "quick")
    if os.getpriority(os.PRIO_PROCESS, 0) < 10:
        os.nice(10 - os.getpriority(os.PRIO_PROCESS, 0))
    if args.cmd == "compare":
        compare(*args.rest[:2])
    elif args.cmd == "list":
        list_cmd(args)
    elif args.cmd == "calibrate":
        calibrate(args)
    else:
        run(args)


if __name__ == "__main__":
    main()
```

## 11. Open points

- gator-heavy and alu-calls-perf 1-thread walls are estimates; run
  `calibrate full` before the first full run.
- `-perf-mode` on rmblastn is assumed accepted (scratchpad check_cli runs
  `cli_perf_*` suggest so); `calibrate` aborts on a non-zero exit at warm-up.
- The 2 GB/thread check is reported, not enforced.
- Per-unit util/tail needs the devtools unit log (§5); until then the
  worst-phase column is the finest attribution.
