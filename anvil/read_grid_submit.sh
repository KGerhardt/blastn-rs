#!/bin/bash
# Submit read_grid.sbatch for every grid blast-rs workload (one job each).
#   bash read_grid_submit.sh                 # all bt workloads at N=16
#   N=64 WIDS="w03 w12" bash read_grid_submit.sh
# env: N (16), WIDS (every non-identity workload in workloads.tsv), REPS (2),
#      TIME (6:00:00), METHODS (read_grid.sbatch's default).
D=/anvil/scratch/x-gerhardt/blastrs
N=${N:-16}; TIME=${TIME:-6:00:00}
WIDS=${WIDS:-$(awk -F'\t' 'NR > 1 && $1 !~ /i$/ {print $1}' "$D/workloads.tsv")}
mkdir -p "$D/work/dbread"
for w in $WIDS; do
  sbatch --job-name="dbread_${w}_$N" --cpus-per-task="$N" --time="$TIME" \
    --export=ALL,WID="$w",N="$N",REPS="${REPS:-2}"${METHODS:+,METHODS="$METHODS"} "$D/read_grid.sbatch"
done
