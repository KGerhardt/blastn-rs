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
# (util.nb.<N>.q500 / .q1k on nt_100, then all of nt; nb = no barrier, next
# to the barrier build's util.<N>.<q>), after rebuilding from
# the new pack; worst case about 6 h
# `bash big_db_submit.sh q1k`: the CURRENT build (per-stretch barrier) by
# query count, read by faults: util.100.q500 + util.100.q1k (300 GB), and
# util.415.q1k (all of nt; its 500-record twin is huge.fault). Does more
# queries (parts >= threads) remove the idle cores without the
# barrier-free pass? No rebuild needed.
if [[ ${1:-} == q1k ]]; then
  sbatch --job-name=bigdb_q1k_100 --time=6:00:00 --export=ALL,CELLS=util,UTIL_N=100,UTIL_Q="500 1k",BLAST_RS_DB_READ=fault "$S"
  sbatch --job-name=bigdb_q1k_415 --time=6:00:00 --export=ALL,CELLS=util,UTIL_N=415,UTIL_Q=1k,BLAST_RS_DB_READ=fault "$S"
  exit 0
fi
# `bash big_db_submit.sh diag`: util.diag.415.q1k only (all of nt, 1000 16S
# records, barrier-free build): its `timing stretch end` line (held prelim
# lists, RSS and the high-water mark at the end of the pass) against the
# run's `timing peak rss` says whether the ~28 GB peak comes in the pass
# (held lists: scale with the query count) or in the traceback after it
# (decoded windows sized to the budget's headroom).
# `bash big_db_submit.sh stock`: stock BLAST on the cross cells' input
# (500 16S records, megablast, 16 threads): nt_1/10/50 in one job, nt_100
# and all of nt in jobs of their own. A kill or a timeout is a result.
if [[ ${1:-} == stock ]]; then
  sbatch --job-name=bigdb_stock_s --time=12:00:00 --export=ALL,CELLS=stock,STOCK_N="1 10 50",STOCK_LIMIT=4h "$S"
  sbatch --job-name=bigdb_stock_100 --time=12:00:00 --export=ALL,CELLS=stock,STOCK_N=100,STOCK_LIMIT=11h "$S"
  sbatch --job-name=bigdb_stock_415 --time=24:00:00 --export=ALL,CELLS=stock,STOCK_N=415,STOCK_LIMIT=23h "$S"
  exit 0
fi
if [[ ${1:-} == diag ]]; then
  sbatch --job-name=bigdb_diag --time=4:00:00 --export=ALL,CELLS=util,UTIL_TAG=diag,UTIL_N=415,UTIL_Q=1k "$S"
  exit 0
fi
if [[ ${1:-} == util ]]; then
  sbatch --job-name=bigdb_util --time=14:00:00 --export=ALL,CELLS=util,UTIL_TAG=nb "$S"
  exit 0
fi
sbatch --job-name=bigdb_cold --time=6:00:00 --export=ALL,CELLS=cold "$S"
for n in 1 10 50 100 415; do
  sbatch --job-name="bigdb_x$n" --time=8:00:00 --export=ALL,CELLS=cross,CROSS_N=$n "$S"
done
sbatch --job-name=bigdb_huge --time=12:00:00 --export=ALL,CELLS=huge "$S"
