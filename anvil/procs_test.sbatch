#!/bin/bash
#SBATCH --job-name=procs_w12
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=2:00:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/work/procs_test/procs_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/work/procs_test/procs_%j.err
# One-off: w12 (100M E. coli reads, megablast) at 64 threads as K = 1 2 4 8
# worker processes (-procs K, perf/procs e1c74ca), result database only
# (-outfmt parquet), as the grid's blast-rs runs. Each K's database is viewed
# back to text afterwards, untimed; outputs must be identical for every K.
#
#   sbatch procs_test.sbatch          (after 02_setup.sh built e1c74ca)
#   then: bash procs_test.sbatch report
#
# Default K list: 1 2 4 8; PROCS_K="1 8" sbatch procs_test.sbatch for others.

D=/anvil/scratch/x-gerhardt/blastrs
W=$D/work/procs_test
KS=${PROCS_K:-1 2 4 8}

if [[ ${1:-} == report ]]; then
  cd "$W" || exit 1
  for d in k*/; do
    k=${d%/}
    echo "=== $k"
    grep -E 'User time|System time|Percent of CPU|Elapsed|Maximum resident|Minor' "$k/time.txt"
    grep -hE '^timing (procs|read|setup|total|parts done|peak)' "$k/err.txt"
    echo "  md5 $(cat "$k/out.md5" 2> /dev/null) view_s $(cat "$k/view_s" 2> /dev/null)"
  done
  echo "=== identity"
  ref=$(cat k1/out.md5 2> /dev/null)
  for d in k*/; do
    k=${d%/}
    [[ $(cat "$k/out.md5" 2> /dev/null) == "$ref" && -n $ref ]] && echo "  $k: SAME as k1" || echo "  $k: DIFFERS from k1"
  done
  g=$D/runs/w12/bt_64/out.tsv
  [[ -f $g ]] && { [[ $(md5sum < "$g" | cut -d' ' -f1) == "$ref" ]] && echo "  k1: SAME as runs/w12/bt_64" || echo "  k1: DIFFERS from runs/w12/bt_64"; }
  exit 0
fi

set -u
mkdir -p "$W" && cd "$W" || exit 1
B=$D/build/release
DB=$D/datasets/db/ecoli/ecoli
Q=$D/datasets/q/ecoli_novaseq.100M.fa
head -2 "$D/BUILD_INFO"
cat "$DB".* > /dev/null 2>&1 || true          # warm the database (untimed)
export BLAST_RS_TIMING=1
for k in $KS; do
  rm -rf "k$k"; mkdir -p "k$k"; cd "k$k" || exit 1
  echo "[$(date)] -procs $k"
  /usr/bin/time -v -o time.txt "$B/blastn" -task megablast -query "$Q" -db "$DB" \
    -outfmt "parquet std" -num_threads 64 -procs "$k" -max_target_seqs 5 -max_hsps 5 \
    -out out.parquet 2> err.txt || echo "  exit $?"
  t=$(date +%s.%N)
  "$B/blastres" view out.parquet -outfmt "6 std" -out out.tsv 2> view.err \
    && md5sum < out.tsv | cut -d' ' -f1 > out.md5
  awk -v a="$(date +%s.%N)" -v b="$t" 'BEGIN { printf "%.1f\n", a - b }' > view_s
  # keep k1's text (compared with the grid's bt_64); the rest by md5 only
  rm -f out.parquet; [[ $k == 1 ]] || rm -f out.tsv
  cd "$W"
done
echo "[$(date)] done"
