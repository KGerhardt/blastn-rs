#!/bin/bash
# Submit big_db.sbatch as one job per cell group, each within the 24 h limit:
# the cold cells, one crossover job per database size (both orders of a size
# on one node), and the full-nt read-method cells. Run once before:
#   bash big_db.sbatch aliases
# and keep the old build for cold.old (before rebuilding from the new pack):
#   mkdir -p build_old/release && cp build/release/blastn build_old/release/
#   bash big_db_submit.sh
#   bash big_db.sbatch report
D=/anvil/scratch/x-gerhardt/blastrs
mkdir -p "$D/work/big_db"
S=$D/big_db.sbatch
# `bash big_db_submit.sh util`: only the barrier-free stretch pass cells
# (util.<N>.q500 / .q1k on nt_100, then all of nt), after rebuilding from
# the new pack; worst case about 6 h
if [[ ${1:-} == util ]]; then
  sbatch --job-name=bigdb_util --time=14:00:00 --export=ALL,CELLS=util "$S"
  exit 0
fi
sbatch --job-name=bigdb_cold --time=6:00:00 --export=ALL,CELLS=cold "$S"
for n in 1 10 50 100 415; do
  sbatch --job-name="bigdb_x$n" --time=8:00:00 --export=ALL,CELLS=cross,CROSS_N=$n "$S"
done
sbatch --job-name=bigdb_huge --time=12:00:00 --export=ALL,CELLS=huge "$S"
