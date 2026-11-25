#!/bin/bash
#SBATCH --job-name=je_w12
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=1:00:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/work/je_test/je_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/work/je_test/je_%j.err
# One-off: w12 (100M E. coli reads, megablast) at 64 threads with jemalloc's
# huge arena off and a 5-minute purge delay, to compare with runs/w12/bt_64
# (default allocator settings: 863% CPU, 268M minor faults, 78 GB).
#
#   sbatch je_test.sbatch
#   then: bash je_test.sbatch report

D=/anvil/scratch/x-gerhardt/blastrs
W=$D/work/je_test

if [[ ${1:-} == report ]]; then
  cd "$W" || exit 1
  grep -E 'Maximum resident|User time|System time|Percent of CPU|Elapsed|Minor|Major|Voluntary' time.txt
  grep -hE '^timing (read|setup|lookup|units|traceback|output|total|parts done|parts G|sizing|peak)' je_*.err
  cmp out.tsv "$D/runs/w12/bt_64/out.tsv" && echo "out.tsv: SAME as runs/w12/bt_64"
  exit 0
fi

mkdir -p "$W" && cd "$W" || exit 1
rm -f out.tsv out.tsv.parquet time.txt
export BLAST_RS_TIMING=1
export _RJEM_MALLOC_CONF=oversize_threshold:0,dirty_decay_ms:300000
/usr/bin/time -v -o time.txt "$D/build/release/blastn" -task megablast \
  -query "$D/datasets/q/ecoli_novaseq.100M.fa" \
  -db "$D/datasets/db/ecoli/ecoli" \
  -outfmt "6 std" -num_threads 64 -max_target_seqs 5 -max_hsps 5 -out out.tsv
