# Upload and run (blast-rs Anvil tests)

Everything this test needs and writes on Anvil is under one root,
`/anvil/scratch/x-gerhardt/blastrs`; nothing outside it is read (the earlier
tetrimmer_work env and runs were purged from scratch). The upload carries the
EDTA-renamed gator genome and library and stock RepeatMasker's `.out` on it;
step 2 builds the stock RepeatMasker env (4.2.4, RMBlast 2.17.1) under the root.

No SSH from the workstation; the transfer is by hand. Locally,
`bash anvil/pack_upload.sh` adds the build inputs to `anvil/` itself
(git-ignored): `blast_rs_src.tar.gz` (blast-rs at the pinned, pushed commit +
vendored crates), `ncbi-blast-2.17.0+-x64-linux.tar.gz`, `cache/16S_ribosomal_RNA.tar.gz`
(the pinned 2026-11-05 build), `maskeraide_src_A.tar.gz` (old engine) and
`maskeraide_src_B.tar.gz` (current blast-rs), `inputs/` (gator genome + EDTA
library), `maskeraide_runs/rm_edta_lib/` (stock RepeatMasker `.out`, gzipped), `logs/`,
and `MANIFEST.txt`
(sha256 of every file).

> Copy the **contents** of `anvil/` into `/anvil/scratch/x-gerhardt/blastrs`.

An existing `cache/` and `datasets/` there (from `01_download_data.sh`) are
reused as they are.

## Then, on Anvil

Every step is one script, run from the root (`/anvil/scratch/x-gerhardt/blastrs`);
each writes a log under `logs/`. Nothing else is typed.

| step | command | where | what |
|---|---|---|---|
| 1 | `bash 01_download_data.sh` | login node, any time | download + md5-verify every dataset source (~14 GB) |
| 2 | `bash 02_setup.sh` | login node | check MANIFEST, build blast-rs (pinned) + Python package, stock BLAST, MaskerAide A and B |
| 3 | `bash 03_build_datasets.sh` | login node (runs here) | dataset build in the foreground (skips existing outputs); `--sbatch` for a first build from scratch, `--dbcheck` to also submit the makeblastdb check (only after a makeblastdb change) |
| 4 | `bash 04_submit.sh` | login node (submits) | small tier vs workstation checksums, the grid (dry listing first), maskers, MaskerAide runs |
| 5 | `bash 05_results.sh` | after the jobs | compare tables into `results/`, masker and MaskerAide summaries |

Step 1 needs only `anvil/` (it carries the dataset scripts in `anvil/datasets/`
and the pinned 16S build in `anvil/cache/`). Steps 2 on need the full upload.

`blast-rs/` is the git clone of blast-rs (develop); `setup_blastrs.sh` checks
out the pinned commit there (it says so, and refuses on local changes) or
unpacks the tarball's copy when there is no clone.
