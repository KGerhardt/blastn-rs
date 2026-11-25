#!/bin/bash
# Interleaved bt vs bp (interleave.sbatch, 4 ABBA rounds on one node) for
# the cells the db2efb9 grid round left over 5%: one job per cell, side by
# side. Time limits: 4 x (bt + bp wall from table.sh) plus the untimed text
# renders, with margin.
#
#   bash ilv_cells.sh          submit
#   bash ilv_cells.sh --dry    print the sbatch lines
#   then: bash interleave.sbatch report
set -euo pipefail
cd "$(dirname "${BASH_SOURCE[0]}")"
mkdir -p work/interleave
DRY=0; [[ ${1:-} == --dry ]] && DRY=1
# wid n time
while read -r wid n t; do
  cmd=(sbatch --job-name="ilv_${wid}_$n" --cpus-per-task="$n" --time="$t" --export=ALL,WID="$wid",N="$n" interleave.sbatch)
  echo "${cmd[*]}"
  (( DRY )) || "${cmd[@]}"
done <<'EOF'
w03 16 3:00:00
w09 16 1:30:00
w11 64 2:30:00
w12 16 2:00:00
w12 64 1:30:00
EOF
