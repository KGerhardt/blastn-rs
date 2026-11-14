# Upload and run (blast-rs Anvil tests)

Everything this test writes on Anvil is under one root,
`/anvil/scratch/x-gerhardt/blastrs`. `/anvil/scratch/x-gerhardt/tetrimmer_work`
is only read (the EDTA `.mod` gator genome and library, the stock RepeatMasker
run `runs/rm_edta_lib`, the RepeatMasker env `env_rm` with RMBlast 2.17.1).

No SSH from the workstation; the transfer is by hand. `bash anvil/pack_upload.sh`
(locally, from this repo) builds `anvil/upload/`, one tree:

| path | what |
|---|---|
| `blast_rs_src.tar.gz` | blast-rs at the pinned commit + vendored crates (offline build) |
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

```bash
cd /anvil/scratch/x-gerhardt/blastrs
sha256sum -c MANIFEST.txt                       # integrity AND placement
bash anvil/setup_blastrs.sh --python            # build -> build/release (8 cores ok on the login node)
# the large dataset tier, if not downloaded yet (login node; the pinned 16S
# tarball must be in cache/ first, or the 16S fetch fails on NCBI's weekly rebuild):
BENCH_SRC_CACHE=$PWD/cache BLAST_BIN=$PWD/ncbi-blast-2.17.0+/bin \
  bash blast_rs/bench/datasets/build_datasets.sh --download-only $PWD/datasets large
sbatch blast_rs/bench/datasets/build_datasets.sbatch     # derive + makeblastdb into datasets/
(cd datasets && sha256sum --quiet -c ../blast_rs/bench/datasets/expected_small.sha256 && echo small tier identical)
sbatch anvil/dbcheck.sbatch                     # blast-rs makeblastdb vs stock, every genome
bash anvil/submit_grid.sh --dry                 # the job list and core-hour bound
bash anvil/submit_grid.sh                       # submits (identity slices, then T=16 references first)
bash anvil/maskers.sh submit                    # M1 + M2 (reads rm_edta_lib's .out)
# when the jobs are done:
bash anvil/compare.sh | tee results/compare.txt
cat results/maskers.txt

# ---- MaskerAide A (old engine) vs B (current blast-rs), -pa 64
MA_BUILD=A bash anvil/maskeraide/setup_maskeraide.sh   # -> maskeraide_A (50 kb smoke test vs stock RM)
MA_BUILD=B bash anvil/maskeraide/setup_maskeraide.sh   # -> maskeraide_B
sbatch anvil/maskeraide/run_ma_A_pa64.sbatch           # timing + identity (prove_equal vs rm_edta_lib)
sbatch anvil/maskeraide/run_ma_B_warts_pa64.sbatch     # the identity gate (RMFAST_BLAST_WARTS=1)
sbatch anvil/maskeraide/run_ma_B_pa64.sbatch           # default mode: timing; differences = wart effects
# results: maskeraide_runs/metrics/<MA_RUN>.{time,report,prove_equal.txt}
```

`blast_rs/` is the pinned source from `blast_rs_src.tar.gz` (setup unpacks it
there, where `build_datasets.sbatch` looks by default). The develop clone at
`blast-rs/` serves the same purpose for the dataset steps
(`BENCH_DATASETS_DIR=$PWD/blast-rs/bench/datasets sbatch blast-rs/bench/datasets/build_datasets.sbatch`).
