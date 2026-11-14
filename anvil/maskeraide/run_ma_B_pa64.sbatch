#!/bin/bash
#SBATCH --job-name=maB64
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=03:00:00             # LIMIT: the old build took 0:56:55 at -pa 64 (run 2).
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.err
#SBATCH --partition=shared
#SBATCH --account=bio250178

# MaskerAide build B on the whole alligator, -pa = cores (each search one
# thread): new engine, default mode (each query as if alone): timing; any difference from rm_edta_lib is a wart effect, listed, not a failure.
# Then prove_equal.sh against the stock RepeatMasker run (rm_edta_lib, read from
# tetrimmer_work), as runs 1-2. Everything this job writes is under
# /anvil/scratch/x-gerhardt/blastrs (maskeraide_X, maskeraide_runs/, logs/).
#
#   sbatch run_ma_B_pa64.sbatch

set -euo pipefail
export MA_BUILD=B
export MA_RUN=${MA_RUN:-maB_pa64}
export MA_ENGINE=inproc
unset RMFAST_BLAST_WARTS
exec bash /anvil/scratch/x-gerhardt/blastrs/anvil/maskeraide/run_maskeraide.sbatch
