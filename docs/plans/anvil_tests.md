# Anvil real-scale tests (plan, 2026-11-13)

What blast-rs has to show on Anvil before the project closes, and how.
User direction (2026-11-13): MaskerAide is one of the tests, on the
alligator run as before, comparing a MaskerAide built on the old engine
with one built on current blast-rs; the other tasks run on real-scale data
at several `--threads`, compared with stock blastn on the same tasks and
settings; identity checks use `-warts-and-all`, performance runs do not;
memory is recorded; the new maskers (tantan, longdust) are shown to work
and, where possible, to improve results.

Scripts live with the other Anvil scripts (new_tetrimmer/anvil, uploaded
by hand, `sha256sum -c MANIFEST`), not in this repo.

## 0. Common rules

- **Node.** Anvil `shared` partition, AMD EPYC (128 cores per node, uniform
  cores). sbatch sets `--cpus-per-task` only; memory follows at 2 GB per
  core and is never requested.
- **Every run** goes through `/usr/bin/time -v` (wall, user, sys, max RSS,
  page faults, context switches), plus blast-rs's `BLAST_RS_TIMING` phase
  lines. One results row per run in `runs.tsv`. RSS/T is checked against
  2 GB; RSS at T=1 must also fit in 2 GB.
- **Identity** means byte-identical stdout. The reference is stock BLAST
  at `-num_threads 1`, because stock multi-threaded output depends on the
  thread count (docs/blast_threading_research.md). blast-rs output does not
  depend on threads, so every blast-rs run's output is also compared with
  blast-rs T=1 in the same mode.
- **Modes.** Identity runs use `-warts-and-all`. Performance runs use the
  default mode, and their output is compared with the warts-mode output.
  Any difference is reported as wart effects (the register in
  decisions.md), not as failures.
- **Builds.** blast-rs develop at a fixed commit, built on Anvil
  (`cargo build --release --offline --locked`, vendored crates). It needs
  `cc`/`c++` for the vendored maskers (`module load gcc`). Stock = NCBI
  `ncbi-blast-2.17.0+-x64-linux` (needs glibc 2.28, which matches Anvil's
  EL8). Stock rmblastn = RMBlast 2.17.1 from `$TT_RM_ENV`.

## 1. MaskerAide on the whole alligator (existing harness)

`run_maskeraide.sbatch` + `prove_equal.sh` against `rm_edta_lib`, as in
runs 1–2. Two builds, installed side by side (`TT_MA` per build):

| build | MaskerAide | blast-rs in process |
|---|---|---|
| A (old) | master as released | the vendored copy at a8ed076 (2026-10-01), the engine of the 0:56:55 whole-gator run |
| B (new) | master + `update_blast_rs.sh` at the develop commit (builds unchanged; checked 2026-11-13) | develop |

Runs at `-pa 64` (each search one thread; MaskerAide's own parallelism, as
designed):

1. A: timing and identity (repeats the old result on today's node).
2. B with `-warts-and-all`: the identity gate.
3. B in default mode: timing. Also compared; any difference is a wart
   effect and gets listed.
4. Optional: A and B at `-pa 128`.

**Needs in MaskerAide:** a switch that adds `-warts-and-all` to the
in-process rmblastn arguments (an env var read in `ncbi::cmdline`, e.g.
`RMFAST_BLAST_WARTS=1`). It is a few lines, not the call_hits work, which
stays deferred. Also needed: commit the pending `update_blast_rs.sh` edit
(it copies `build.rs` and `vendor/`).

Expectation: no wart in the register should fire on RepeatMasker's calls.
They use `-dust no`, no culling, no best-hit, no id lists, and libraries
far too small for the search-space overflow. The 646 captured calls are
identical in default mode. Run 2 is the check at scale.

## 2. blastn tasks at real scale

Data on Anvil already: the gator genome (2.35 Gb, 195 sequences) and the
EDTA library (8,301 records, 17 Mb). To fetch on Anvil: the stock BLAST
tarball, NCBI's 16S_ribosomal_RNA database, and the zebra finch genome
(GCF_003957565.2; already the local `zf` db) for cross-species searches.
Databases are built with stock makeblastdb. blast-rs's makeblastdb builds
the same databases, and `cmp` on every volume file is one more identity
check at genome scale.

| id | task | query | database | what it exercises |
|---|---|---|---|---|
| T1 | blastn | EDTA subset (sized by calibration, §4) | gator genome | TE-vs-genome search (TEtrimmer's front search); hash mode, split queries, big subjects |
| T2 | megablast | gator scaffold `_J00000f` (35.7 Mb) | gator genome | genome-vs-genome; greedy, very many HSPs; RSS |
| T3 | dc-megablast | EDTA subset | zebra finch genome | cross-species, discontiguous seeds |
| T4 | blastn-short | 100k probes (25–40 bp, drawn from the genome) | gator genome | short queries, many hits per query |
| T5 | blastn (array) | 20k records of the 16S db | 16S db | many queries, many short subjects |
| T6 | rmblastn | `_J00000f` | EDTA library, RepeatMasker's parameters | the rmblastn program, threaded (stock = RMBlast 2.17.1) |

Default output: `-outfmt 6` std; T1 and T6 also print `qseq sseq btop`, so
the traceback letters are checked at scale.

**Superseded by §2a** (user, 2026-11-13). The workload table stays a menu;
the runs per workload are §2a's four ways.

## 2a. Four ways to run the same search (user, 2026-11-13)

Threading in blast-rs is meant to replace the usual trick of splitting the
query file into partitions and running one 1-thread search per partition
against a database built once. So each workload is run every way a user
would think of:

1. stock blastn, its own threading: `-num_threads` T ∈ {1, 4, 16, 64};
2. blast-rs, its own threading: the same T;
3. stock, partitioned: the query file cut into P ∈ {4, 16, 64} parts
   (contiguous records, balanced by bases), P concurrent 1-thread
   processes, outputs concatenated in order;
4. blast-rs, partitioned the same way.

- **Database built once**, before any run, with timing reported apart.
  Runs read it warm (one untimed read pass first) so no config pays the
  first page-cache fill.
- **Workloads must be many-query** (partitioning needs records to split),
  and small enough for stock T=1 in the time budget: TE library subset vs
  genome (blastn, dc-megablast), 16S records vs the 16S db (megablast,
  blastn), probes vs genome (blastn-short), reads vs genome (megablast).
  The single-scaffold megablast and the rmblastn workload (T2, T6) drop
  out; rmblastn is covered by §1.
- **Memory.** Partitioned runs are P processes mapping the same database,
  so summed max RSS overcounts the shared pages. A sampler records the
  peak of summed PSS over the job's process tree (`/proc/*/smaps_rollup`,
  every 0.5 s), alongside `/usr/bin/time -v` max RSS for single-process
  runs.
- **Identity.** Reference = stock, whole file, T=1. Every config's
  output is compared with it, as identical or as a count of differing
  lines. The expectation is checked locally first (§4, item 0):
  - blast-rs whole-file is identical at every T (warts mode);
  - stock threaded may differ (its per-thread DiagHash);
  - partitioned runs, stock and blast-rs alike, may differ from the
    whole-file run, because BLAST couples queries in a batch at the seed
    stage (plan.md "Where BLAST couples queries": batch table parameters,
    array vs hash by concatenated length, diagonal state at context
    boundaries). Partitioned blast-rs should equal partitioned stock.
- **Reported:** wall, CPU-s, E(T), peak memory, and identity per config.
  Whole-file vs partitioned at equal core counts is the headline.

**Reported per task:** wall and speed-up over stock at the same T, raw
efficiency E(T) = wall(1)/(T·wall(T)) for both programs (from T0 = 8 where
T=1 is too long, measurement.md §9), CPU-s, max RSS and RSS/T, phase
times, identical (yes/no), and wart differences.

## 3. Maskers: they work, and where they help

Truth set: RepeatMasker's own annotation of the whole gator (from
`rm_edta_lib`, rows classed `Simple_repeat`, `Low_complexity`, `Satellite`),
which come from TRF and RM's low-complexity search.

- **M1 coverage.** blast-rs masking alone, on the gator genome as queries,
  for each of `dust`, `sdust`, `longdust`, `tantan`, `dust,longdust`:
  masked bases, overlap with the truth set (recall/precision in bases),
  wall and RSS. Expectation from the papers: longdust finds the long
  VNTR/satellite stretches DUST and sdust miss, and tantan covers short
  tandem periods that DUST misses.
- **M2 search quality.** T1 (EDTA subset vs gator) with each masker. Count
  hits whose query or subject span is ≥ 50% inside truth-set intervals
  (low-complexity artefacts), and hits inside RM's TE annotation of the
  same family (kept signal). A masker helps if it removes artefact hits
  without losing family hits. Stock `-dust yes` is the baseline.
- **M3 (optional) RM-style use.** tantan was built to stop tandem repeats
  posing as homology. Rerun the heavy gator rmblastn call with
  `-mask-algo tantan` and compare the hits with RepeatMasker's
  simple-repeat annotation. This is a demonstration, not a proposal to
  change RM's output.

No identity gate applies to M1–M3: stock has no tantan/longdust.

## 4. Before uploading (local, small)

0. **Partition coupling, measured** (scratchpad part/run.sh): stock T=1
   whole vs 4 and 16 partitions vs `-num_threads 4`, on 64 16S records
   (blastn, megablast) and 208 EDTA records (blastn vs edta, megablast vs
   zf). Superseded by the full local four-way run (scratchpad
   part/fourway.py; 5 cases × 11 configs × 3 reps, at 8ff8fa7): 0 differing
   lines anywhere (stock threads, stock and blast-rs partitions, warts).
   blast-rs's own threads give nothing on all five cases: every case is a
   hash-mode batch, and the units phase runs serially (te-dc-zf at T=8:
   29.4 of 29.5 s). blast-rs at T=1 is slower than stock on
   dc-megablast vs zf (29.1 vs 22.1 s) and equal on megablast vs zf.
   Partitioning loses where the database dominates (te-dc-zf: stock at
   P=8 18.4 s vs its 8 threads 4.6 s).

1. **Calibrate sizes.** Run stock blastn T=1 locally on 1/100–1/1000 of
   each T1–T6 workload, and size each one so stock T=1 finishes in at most
   ~12 h on Anvil (one job per stock reference). Where a workload must be
   larger than that, report E from T0 = 8 and run a T=1 subset.
2. **Small identity pass** of the same scripts locally (tiny slices), so
   the Anvil jobs can only fail on scale.
3. Pack: blast-rs source + `cargo vendor`, scripts, MANIFEST. Data that
   exists on Anvil is not shipped. Downloads happen in a fetch script.

## 5. Script layout (new_tetrimmer/anvil/blastrs_tests/)

- `setup_blastrs.sh`: build blast-rs, unpack stock BLAST, fetch 16S + zf,
  make the databases (stock and blast-rs, cmp), make the queries (fixed
  seeds), write `blastrs_env.sh`.
- `run_task.sbatch TASK PROG T MODE`: one run → `runs.tsv` row, output,
  time file. `submit_grid.sh` submits the grid, and the stock T=1
  references first.
- `compare.sh`: identity table, wart differences, efficiency table, RSS.
- `maskers.sh` + `masker_eval.py`: M1–M2 tables.
- MaskerAide: `setup_maskeraide.sh` with `TT_MA` per build, plus the two
  run wrappers.

## Open choices

- T2 workload: gator self-comparison (heavy, realistic for segmental
  duplication work) or a closer genome pair. Calibration will show whether
  self-comparison at 35.7 Mb fits.
- `-pa 128` MaskerAide runs (last time 128 hit its time limit on the old
  build; 64 is the stated target).
