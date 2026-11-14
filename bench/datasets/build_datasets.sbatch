#!/bin/bash
#SBATCH --job-name=bench-datasets
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=8
#SBATCH --time=12:00:00
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs_bench/logs/%x_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs_bench/logs/%x_%j.err
#SBATCH --partition=shared
#SBATCH --account=bio250178         # Anvil allocation to charge

# Build the large benchmark tier on Anvil. 8 cores = 16 GB (2 GB/core, never
# --mem): the 10^7-read sample keeps ~1.5 GB of hash keys and the stock
# makeblastdb on the 2.2 Gb gator needs a few GB. The work is serial
# (download, decompress, one python process); the cores buy memory.
#
#   mkdir -p /anvil/scratch/x-gerhardt/blastrs_bench/{logs,cache}
#   # copy the pinned 16S tarball (and edta_gator.fa for l12/l13/l18) into cache/
#   sbatch build_datasets.sbatch
#
# Downloads (~14 GB) can run on the login node first instead:
#   BENCH_SRC_CACHE=... bash build_datasets.sh --download-only $OUT large

set -euo pipefail
ROOT=/anvil/scratch/x-gerhardt/blastrs_bench
HERE=${BENCH_DATASETS_DIR:-$ROOT/blast_rs/bench/datasets}
export BLAST_BIN=${BLAST_BIN:-$ROOT/ncbi-blast-2.17.0+/bin}
export BENCH_SRC_CACHE=${BENCH_SRC_CACHE:-$ROOT/cache}
exec bash "$HERE/build_datasets.sh" "$@" "$ROOT/datasets" large
