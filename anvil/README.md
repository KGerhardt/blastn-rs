# blast-rs on Anvil: real-scale tests

The tests of blast-rs's plan `docs/plans/anvil_tests.md` (with the five ways of
`docs/plans/parts_parallel.md` §4) and MaskerAide's old-vs-new engine runs.
Upload and the exact commands: [UPLOAD.md](UPLOAD.md).

Root: `/anvil/scratch/x-gerhardt/blastrs` (written once, in `bt_env.sh`):
everything this test builds, downloads, runs and logs, including the two
MaskerAide builds and their runs. `/anvil/scratch/x-gerhardt/tetrimmer_work`
is only read (gator `.mod` genome, EDTA library, `runs/rm_edta_lib`, the
RepeatMasker env). These scripts live in the blast-rs repo as `anvil/` and
are uploaded to `<root>/anvil`.

## Rules every script follows

- `shared` partition, `--cpus-per-task` only: memory is 2 GB per core and never
  requested. A job gets N cores for N threads or N partitions, or the
  workload's `mincpu` when one thread needs more than 2 GB (below).
- Databases are built once, before any run, and timed apart (the dataset
  builder's `logs/makeblastdb_seconds.tsv`; `dbcheck.sbatch` times blast-rs's
  makeblastdb on the same inputs and `cmp`s every volume file). Each run job
  first reads its database once, untimed (the job may land on a cold node).
- Every process runs under `/usr/bin/time -v`; a sampler (`bt.py pss`) records
  the peak of summed PSS over the job's process tree every 0.5 s (partitioned
  runs map the same database P times; summed RSS would overcount).
- blast-rs runs with `BLAST_RS_TIMING=1`: phase times and the partition
  diagnostics on stderr (below). stdout is never touched.
- Identity runs use `-warts-and-all`; performance runs use the default mode.
- No full-size T=1 runs: byte identity with stock is shown on a small slice
  per workload (stock T=1 vs blast-rs `-warts-and-all` T=1 and T=16);
  full-size runs are compared with stock T=16 (informational) and with
  blast-rs T=16 in the same mode (must be identical).
- One row per run in `results/runs.tsv`.

## Order of operations

1. `setup_blastrs.sh [--python]`: check out the pinned commit in the clone
   `<root>/blast-rs`, build it (offline, vendored crates in `<root>/vendor-crates`,
   `--features tantan`), unpack stock BLAST 2.17.0, check RMBlast 2.17.1 in
   `$TT_RM_ENV`, put the pinned 16S tarball and the EDTA library into `cache/`,
   optional venv with polars. Smoke test: stock vs blast-rs `-warts-and-all`.
2. The large dataset tier (`bench/datasets` of this repo, its README) into
   `<root>/datasets`: downloads on the login node (`<root>/cache` and
   `<root>/datasets` are reused as they are if already there), then
   `build_datasets.sbatch` (8 cores). Its `datasets/cases.tsv` is the workload
   menu here.
3. `sbatch dbcheck.sbatch`: blast-rs makeblastdb on every genome, timed, `cmp`
   with stock's volumes (`.nin`/`.njs` with their build dates masked).
4. `bash submit_grid.sh --dry`, then `bash submit_grid.sh`: the grid below.
   The identity slices' stock T=1 runs are submitted first, then the
   full-size references (stock, blast-rs at T=16), then the rest by core count. Resubmitting one run: `sbatch --cpus-per-task=N --time=H:00:00
   --export=ALL,BT_HOME=$PWD/anvil anvil/run_task.sbatch WID WAY N`
   (the newest row per run wins in compare.sh).
5. `bash maskers.sh submit`: M1 (16 cores), M2 (7 jobs of 32 cores) and the
   evaluation (`results/maskers.txt`).
6. MaskerAide: `MA_BUILD=A|B bash anvil/maskeraide/setup_maskeraide.sh`, then
   the three `anvil/maskeraide/run_ma_*.sbatch`.
7. `bash compare.sh`: the tables (also `results/report.txt`,
   `results/runs_final.tsv`); exit 1 if a gate fails. `compare.sh --prune`
   afterwards deletes outputs identical to their reference (keeps the md5).

## The grid (user, 2026-11-14: no full-size T=1 runs)

Full-size workloads (`kind = full` in workloads.tsv):

| way | what | N |
|---|---|---|
| `st` | stock blastn/rmblastn, `-num_threads N` | T in 16 32 64 |
| `sp` | stock, the query in N disk partitions (contiguous, balanced by bases, `derive.py partition`), N concurrent 1-thread processes, outputs concatenated in order | P in 16 32 64 |
| `bt` | blast-rs default mode, `-num_threads N` (default `-part-rule measure`: measured part sizes, big subjects cut at chunk boundaries) | 16 32 64 |
| `bl` | blast-rs default mode, `-num_threads N -part-rule load` (the part-count trial: at least one part per 256 kb of unmasked query, up to 4T) | 16 32 64 |
| `bp` | blast-rs default mode, N disk partitions | 16 32 64 |
| `bw` | blast-rs `-warts-and-all`, `-num_threads N` | 16 32 64 |
| `bwp` | blast-rs `-warts-and-all`, N disk partitions (the same part files as `sp`) | 16 32 64 |
| `bq` | blast-rs default, `-outfmt "parquet <cols>" -out`, then `blastres view` back to text and a polars read (w05 only) | 64 |

Identity slices (`kind = id`, one per workload, stock T=1 about 30 min or
less): `st` T=1 and `bw` T=1 and T=16.

`T_LIST`, `P_LIST`, `W_LIST`, `ID_W_LIST`, `BQ_T` override the lists;
`--only w01,w01i` and `--ways st,bt` narrow a submission. The efficiency
baseline is T0 = 16: E(T) = 16·wall(16) / (T·wall(T)) (compare.sh uses each
way's smallest N).

**Gates** (compare.sh exits 1 on any):
- identity slices: `bw` at T=1 and T=16 byte-identical to stock T=1;
- full size (self-consistency): `bt` and `bl` at every T and `bp` at every P
  identical to `bt` T=16 (the default mode searches each query as if alone, so
  its output depends neither on threads, nor on partitions, nor on the part
  rule); `bq` viewed as text identical to `bt` at the same T;
- `-warts-and-all` is stock on P = T partitions: `bw` at T and `bwp` at P
  byte-identical to stock disk partitions `sp` at the same P (`bw`: else `bwp`
  at that P); with no finished reference the row is reported unchecked.

Reported, not gated: every full-size run's differing lines vs stock T=16 whole
file (stock's output depends on its thread count), stock partitions vs stock
T=16, and `bt` vs `bw` at the same T (the default mode's wart effects: lines
and queries that differ).

`-warts-and-all` at scale (user, 2026-11-14): kept for users who run it for
continuity. In process, warts mode keeps BLAST's batches, which run serially
in hash mode, so `bw`'s E(T) may be poor; that is the measurement, reported
as is, next to `bwp` (the same mode scaled by disk partitions).

**Reported:** wall, CPU-s, E(T) per way; speed-up of blast-rs over stock at
equal T; at equal cores, blast-rs threads vs stock disk partitions vs blast-rs
disk partitions; max RSS, peak PSS, and memory per core against 2 GB; the
partition diagnostics; database output (Parquet size, write overhead vs `bt`
at the same T, `blastres view` time, polars read time).

### Partition diagnostics (blast-rs, `BLAST_RS_TIMING`)

From blast-rs commit fad9766 (branch feat/anvil-diag), each default-mode run
prints:

```
timing parts G <axis-rule target> parts <run> split <queries split alone> threads <T> window <4T> db_bases <..> min_unit <..>
timing part <k> recs <first>+<n> bases <..> unmasked <..> split <0|1> start <s> secs <s> by caller|helper rss_mb <..>
timing parts done <n> secs sum <..> min <..> median <..> max <..> in_flight_peak <..> wall <..>
timing commit wait <s>     (callers parked on a helper's head item, summed over every caller-first stream: parts and units)
timing peak rss <MB>       (VmHWM)
```

`runs.tsv` keeps G, parts, split, the part-time median/max/sum, the peak parts
in flight (each its own lookup table), the commit wait, VmHWM and the units,
lookup and traceback phase times; `err.txt` in each run directory has every
part's line, for retuning the axis rule (part size vs database size, tails,
tables in flight vs RSS).

## Workload sizes (calibration)

Full size: stock T=16 at most about 4-6 h on Anvil; identity slices: stock
T=1 at most about 30 min. Calibrated on the workstation (stock 2.17.0 and
blast-rs, one thread, under `flock`, on 1/50 to 1/1000 slices;
`calibration.tsv`), extrapolated linearly in the query, x1.3 for Anvil's
slower cores (EPYC 7763 at 2.45 GHz vs the workstation's boost clocks), and
stock T=16 assumed at E = 0.6 (wall16 ~ W/10, W = stock T=1 hours). The gator
slices used the EDTA `.mod` genome; the datasets use NCBI's rAllMis1 assembly
of the same animal, so these are estimates.

| wid | case | full-size query | task / db | slice: T1 stock, blast-rs | est. W (stock T1) | est. stock T16 | identity slice (est. stock T1) |
|---|---|---|---|---|---|---|---|
| w01 | l13 | edta.8301 (whole library), +btop | blastn / gator | 20 TEs: 81 s, 36 s | 11.7 h | 1.2 h | edta.200 (0.3 h) |
| w02 | l12 | edta.8301 | dc-megablast / zebra finch | 20 TEs: 16 s, 4.4 s | 2.4 h | 0.25 h | edta.1k (0.3 h) |
| w03 | l16 | first 10000 gator probes | blastn-short / gator | 100 probes: 111 s, 84 s | 4.0 h | 0.4 h | first 500 probes (0.2 h) |
| w04 | l10 | ncbi16s_recs.20k | blastn / 16S | 20 records: 49 s, 27 s | 17.8 h | 1.9 h | 500 records (0.45 h) |
| w05 | l21 | gator_rnaseq.4M | megablast / gator | 1000 76-bp windows: 11 s, 6 s | <= 16 h | <= 1.7 h | gator_rnaseq.100k (0.4 h) |
| w06 | l05 | gator_rnaseq.10M | megablast / gator | same | <= 40 h | <= 4.2 h | (w05i: nested) |
| w07 | l03 | athal_illumina.4M | megablast / athal | 1000 150-bp windows: 0.56 s, 0.18 s | 0.8 h | 5 min | athal_illumina.100k |
| w08 | l01 | ecoli_illumina.1M | megablast / ecoli | 100k reads: 5.3 s, 1.4 s | 0.1 h | 1 min | the full 1M itself |
| w09 | l18 | gator_slices.36M | rmblastn / EDTA lib | 3 x 60 kb: 32 s, 15 s | 2.4 h | 0.25 h | first 100 slices, 6 Mb (0.4 h) |
| w10 | l06 | gator_hifi.10k | megablast / gator | 10 x 22 kb windows: 35 s, 16 s | 13 h | 1.4 h | first 100 reads (0.15 h) |

Choices and reasons:
- The largest sets the dataset builder makes are the limit for most rows:
  the whole EDTA library (w01, w02), 20k 16S records (w04), 10M RNA-seq reads
  (w06, the 4-6 h target), 36 Mb of slices (w09). Their stock T=16 runs are
  0.25-4 h; w02 and w09 are short at T=64 (minutes), which shows the fixed
  costs at that scale.
- **w01** keeps `btop` so the traceback letters are compared at scale
  (self-consistency) and on the slice (identity); ~13 GB per output.
- **w03**: probes hit repeats ~13,500 times each (100 probes: 1.35 M lines);
  10000 probes give 135 M lines per run. More would be disk, not compute.
- **Read sets (w05-w08, w10)** run with `-max_target_seqs 5 -max_hsps 5`
  (workloads.tsv column `extra_args`, both programs, all ways): read mapping as
  it is usually run, and the proxy (random 76-bp genome windows) gave 367 lines
  per read, which uncapped would be ~1.5 G lines (110 GB) per w05 output. The
  caps keep outputs at <= 25 lines per read; search cost is about the same.
  They also put `-max_target_seqs` (and its documented BLAST behaviour) under
  the identity gate on the slices. w05 carries the database-output case (`bq`).
- **w07, w08**: cheap massive sets: many tiny queries against a mid-size and a
  tiny database, where partition overhead dominates.
- **w09**: rmblastn's threads (RepeatMasker's parameters; stock = RMBlast).
- **mincpu** (identity slices' T=1 runs only): one-thread RSS on the slices:
  stock blastn-short on the probes 4.5 GB (blast-rs 5.1 GB), gator megablast
  2.4 GB (blast-rs 2.9 GB), gator TE blastn 1.6 GB (blast-rs 2.2 GB). Those
  jobs get 3 or 6 cores so they are not killed; RSS per thread vs 2 GB is
  reported regardless.
- **w10**: long queries (HiFi reads) against their own genome, a distinct use
  case and the traceback-memory case: on the workstation blast-rs at 43e3955
  needed 10.5 GB RSS at one thread here (stock 2.1 GB; the decoded subject
  windows of one traceback group pass 4 GiB, and develop panicked on a u32
  offset). A fix of that memory is in progress; run w10 only with a build
  that has it (16 threads = 32 GB).
- **Left out** (user): the plan's T2 (one scaffold vs the genome).

Not run: chicken transcripts vs zebra finch (l11) and the SILVA cases (l08,
l09) had no local proxy to calibrate on; l14/l15/l19/l20 duplicate what
w01-w02 and w09 show.

## Expected cost

`submit_grid.sh --dry`: 208 jobs, an upper bound of ~29,900 core-hours (every
job running to its limit; the `bw` limits alone are ~20,900 because they
allow the warts-mode batch chain to stay serial at 2x W).

Expected from the calibration (full-size W summed ~108 h, r = blast-rs/stock
at T=1 0.3-0.8, rW summed ~57 h):

| ways | core-hours |
|---|---|
| stock `st` + `sp` (~8.5 W) | ~900 |
| blast-rs `bt` + `bp` (~8.5 rW) | ~500 |
| blast-rs `bwp` (~3.5 rW) | ~200 |
| blast-rs `bl` (~4 rW, like `bt`) | ~250 |
| blast-rs `bw` 16/32/64 | ~300 if it scales like `bt`; up to ~6,400 if the in-process batch chain stays serial (112 cores held for ~rW per workload) |
| identity slices | ~15 |
| maskers / MaskerAide (3 runs at -pa 64) | ~150 / ~200 |

**About 2,000 to 8,000 core-hours in all**; the spread is `bw`. To bound it,
submit `--ways bw` on one or two workloads first (e.g. `--only w02,w09`).

Disk: 19 outputs per workload: ~250 GB for w01 (with btop), ~340 GB for w03,
up to ~500 GB for w05 + w06 (capped reads), under 10 GB each for the rest;
datasets ~40 GB; ~1.1 TB in all before pruning. `compare.sh --prune` (after
`compare.sh`) deletes every output identical to its reference (bt/bp to bt
T0, bl to bt T0, bw and bwp to sp at the same P, stock threads/parts to stock T0), which
should leave about a third.

## Maskers (`maskers.sh`, `masker_eval.py`)

Genome and truth: the EDTA `.mod` gator and `runs/rm_edta_lib/*.out` (its
Simple_repeat, Low_complexity and Satellite rows).

- **M1 coverage.** blast-rs has no masking-only mode. `-mask-out FILE` writes
  the final masks (BED) before the search starts; with `BLAST_RS_DIGEST=/dev/null`
  (the front-end gate's switch) blastn then exits (status 1, expected) before
  any search. Maskers: dust, sdust, longdust, tantan, dust+longdust, and dust
  with `-warts-and-all`; stock `dustmasker` as DUST's reference (and compared
  interval by interval with blast-rs dust). Table: masked bases, overlap with
  the truth set, recall, precision, recall on long (>= 1 kb) and short truth
  intervals and per class, wall, max RSS.
- **M2 search quality.** w01i's query (200 EDTA TEs) vs a database of the
  `.mod` genome (built in the M1 job), blastn, 32 threads, once per masker:
  stock `-dust yes` (baseline), blast-rs `-dust no`, dust, sdust, longdust,
  tantan, dust+longdust. Hits whose subject span is >= 50% in the truth set
  are artefacts; hits >= 50% inside RM's annotation of the query's own family
  are kept signal. A masker helps if it removes artefacts without losing
  family hits. (Consensus queries have no truth of their own, so artefacts
  are judged on the subject side.)
- M3 (tantan on the heavy rmblastn call) is not scripted.

## MaskerAide (A old engine vs B current blast-rs)

| build | source | blast-rs in process |
|---|---|---|
| A | master 998c733 | a8ed076 (the 0:56:55 whole-gator engine) |
| B | feat/blastrs-hits e6b1c5d | dbf2146 (typed hits, per-query parts) |

`maskeraide/setup_maskeraide.sh` and `maskeraide/run_maskeraide.sbatch` are
copies of new_tetrimmer/anvil's scripts with `MA_BUILD=A|B` added (tarball
`<root>/maskeraide_src_X.tar.gz`, install `<root>/maskeraide_X`, runs and
metrics in `<root>/maskeraide_runs/`, toolchain, caches and tmp under
`<root>`); `maskeraide/env_sandbox.sh` is the unchanged copy they source.
Without `MA_BUILD` they behave as the originals. For B, blast-rs's standalone drop-ins build without default
features (MaskerAide vendors blast-rs without its `store` feature, so the
arrow/parquet crates are not in its vendor set). Runs at -pa 64:
`run_ma_A_pa64` (timing + prove_equal), `run_ma_B_warts_pa64`
(`RMFAST_BLAST_WARTS=1`: the identity gate), `run_ma_B_pa64` (default mode:
timing; prove_equal differences are wart effects, listed). -pa 64 only
(user, 2026-11-14).
Results: `<root>/maskeraide_runs/metrics/<MA_RUN>.{time,report,prove_equal.txt}`.

## Thread-stall diagnostic (`stall_diag.sh`, `stall_sample.py`)

Why threads mode idles at T=64 (w07: CPU flat, 62% busy). One job runs the
same bt run as base / gdb snapshots / glibc tunables / jemalloc / mimalloc /
base again, with a per-thread state sampler (run, futex, D, other + wait
channel). Rows in `results/stall_diag.tsv`, not runs.tsv.

    bash stall_diag.sh alloc          # login node, once (conda: jemalloc, mimalloc)
    bash stall_diag.sh submit w07 64  # ~25 core-hours
    bash stall_diag.sh report         # after it finishes

## Allocator comparison (`alloc_grid.sh`)

The thread stall (job 22277497: glibc arena growth/trim on the mmap lock)
tested as builds: plain glibc, `--features mallopt` (no trim, 32 MiB mmap
threshold, 256 MiB top pad) and `--features jemalloc`, same commit. Timing
only; each variant runs into `alloc/<variant>/{runs,results}`.

    bash setup_blastrs.sh            # pinned commit, plain build
    bash alloc_grid.sh build         # mallopt + jemalloc builds
    bash alloc_grid.sh submit --dry  # then without --dry
    bash alloc_grid.sh report

## Files

| file | |
|---|---|
| `bt_env.sh` | paths (Anvil, or the workstation with `BT_LOCAL=1`) |
| `setup_blastrs.sh`, `fetch_stock.sh` | builds and tools |
| `workloads.tsv` | wid, case (cases.tsv id), query override (`FILE` or `FILE@N`), outfmt, kind (full / id), est. stock T1 h, mincpu, note, extra_args |
| `prepare.sh` | query prefixes and disk partitions (`work/`) |
| `run_task.sbatch WID WAY N` (WAY st sp bt bp bw bwp bq bl) | one run -> `runs/WID/WAY_N/` + a `results/runs.tsv` row |
| `rerun_default.sh` | resubmit blast-rs default mode only (`bt bl bp bq`), after a default-mode change; stock and warts runs untouched (`--dry` to list) |
| `table.sh` | a short table of the finished triplets (stock / blast-rs / warts per workload and N), by workload: wall, RAM, warts = stock (`bash table.sh [N] [--lines]`) |
| `submit_grid.sh` | the grid (`--dry`, `--local`, `--only`, `--ways`) |
| `compare.sh`, `bt.py` | tables and gates; the sampler and parsers |
| `dbcheck.sbatch` | blast-rs makeblastdb vs stock |
| `maskers.sh`, `masker_eval.py` | M1, M2 |
| `maskeraide/` | MaskerAide: `setup_maskeraide.sh`, `run_maskeraide.sbatch` (MA_BUILD-aware), `env_sandbox.sh`, the three `run_ma_*.sbatch` |
| `calibration.tsv` | the local calibration runs |
| `dryrun_local.sh`, `workloads_local.tsv` | the workstation dry run (small tier; T 2 4, P 2 4, warts 2 4; slices T 1, warts 1 2) |
| `pack_upload.sh` | builds `upload/` (UPLOAD.md; git-ignored) |

### runs.tsv columns

`wid case task prog way n mode cpus wall_s user_s sys_s maxrss_kb rss_sum_kb
peak_pss_kb exit lines md5 diff_stock_ref diff_brs_ref G parts split part_med_s
part_max_s part_sum_s in_flight commit_wait_s vmhwm_kb units_s lookup_s
traceback_s extra host jobid date outdir`. For partitioned runs, user/sys
are summed over the processes, maxrss_kb is the largest process and
rss_sum_kb the sum; the diagnostics are summed (counts, times) or maxed
(peaks) over the processes. The diff columns written by a run count only
against references (stock and blast-rs at T0, or stock T=1 for slices) that already existed; `compare.sh` recomputes them all
(multiset line differences: `comm -3` of the sorted outputs).
