#!/bin/bash
# Step 5 (after the jobs finish): identity, speed, efficiency and memory
# tables into results/, plus the masker and MaskerAide summaries.
#   bash 05_results.sh
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
cd "$BT_ROOT"
bash "$BT_HOME/compare.sh" | tee "$BT_RES/compare.txt"
[[ -f $BT_RES/maskers.txt ]] && cat "$BT_RES/maskers.txt"
ls maskeraide_runs/metrics/ 2> /dev/null && cat maskeraide_runs/metrics/*.prove_equal.txt 2> /dev/null || true
