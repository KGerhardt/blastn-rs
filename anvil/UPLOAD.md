# Upload and run (blast-rs Anvil tests)

Everything this test writes on Anvil is under one root,
`/anvil/scratch/x-gerhardt/blastrs`. `/anvil/scratch/x-gerhardt/tetrimmer_work`
is only read (the EDTA `.mod` gator genome and library, the stock RepeatMasker
run `runs/rm_edta_lib`, the RepeatMasker env `env_rm` with RMBlast 2.17.1).

No SSH from the workstation; the transfer is by hand. `bash anvil/pack_upload.sh`
(locally, from this repo) builds `anvil/upload/`, one tree:

| path | what |
|---|---|
| `blast_rs_src.tar.gz` | blast-rs at the pinned commit + vendored crates (offline build; its source is used only when `blast-rs/` is not a clone) |
| `ncbi-blast-2.17.0+-x64-linux.tar.gz` | stock BLAST 2.17.0 (296 MB) |
| `cache/16S_ribosomal_RNA.tar.gz` | the pinned 2026-11-05 16S build (73 MB) |
| `anvil/` | these scripts; `anvil/maskeraide/` the MaskerAide setup/run scripts (MA_BUILD-aware) and wrappers |
| `maskeraide_src_A.tar.gz`, `maskeraide_src_B.tar.gz` | MaskerAide old engine (master 998c733) and current (feat/blastrs-hits) |
| `logs/` | sbatch output |
| `MANIFEST.txt` | sha256 of every file, root-relative |

> Copy the **contents** of `anvil/upload/` into `/anvil/scratch/x-gerhardt/blastrs`.

An existing `cache/` and `datasets/` there (from a pre-download with
`build_datasets.sh --download-only`) are reused as they are; the 16S tarball
in the upload is the same pinned file.

## Then, on Anvil

Every step is one script, run from the root (`/anvil/scratch/x-gerhardt/blastrs`);
each writes a log under `logs/`. Nothing else is typed.

| step | command | where | what |
|---|---|---|---|
| 1 | `bash 01_download_data.sh` | login node, any time | download + md5-verify every dataset source (~14 GB) |
| 2 | `bash 02_setup.sh` | login node | check MANIFEST, build blast-rs (pinned) + Python package, stock BLAST, MaskerAide A and B |
| 3 | `bash 03_build_datasets.sh` | login node (submits) | dataset build job, then the makeblastdb check job after it |
| 4 | `bash 04_submit.sh` | login node (submits) | small tier vs workstation checksums, the grid (dry listing first), maskers, MaskerAide runs |
| 5 | `bash 05_results.sh` | after the jobs | compare tables into `results/`, masker and MaskerAide summaries |

Step 1 needs only `anvil/` (it carries the dataset scripts in `anvil/datasets/`
and the pinned 16S build in `anvil/cache/`). Steps 2 on need the full upload.

`blast-rs/` is the git clone of blast-rs (develop); `setup_blastrs.sh` checks
out the pinned commit there (it says so, and refuses on local changes) or
unpacks the tarball's copy when there is no clone.
