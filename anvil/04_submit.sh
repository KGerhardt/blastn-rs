#!/bin/bash
# Step 4: check the datasets match the workstation's small tier, then submit
# every test: the blastn grid (identity slices and references first), the
# masker tests, and the three MaskerAide -pa 64 runs. Needs step 3 finished.
#   bash 04_submit.sh
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
cd "$BT_ROOT"
log=$BT_LOGS/04_submit.$(date +%Y%m%d_%H%M%S).log
echo "log: $log"
{
  (cd datasets && sha256sum --quiet -c "$BT_HOME/dataset_scripts/expected_small.sha256") && echo "small tier identical to the workstation"
  bash "$BT_HOME/submit_grid.sh" --dry
  bash "$BT_HOME/submit_grid.sh"
  for w in run_ma_A_pa64 run_ma_B_warts_pa64 run_ma_B_pa64; do
    echo "$w: job $(sbatch --parsable "$BT_HOME/maskeraide/$w.sbatch")"
  done
  bash "$BT_HOME/maskers.sh" submit || echo "maskers: submission FAILED (see above); everything else is submitted"
} 2>&1 | tee "$log"
