#!/bin/bash
# Step 3: submit the dataset build (derive inputs + makeblastdb; 8 cores) and
# the makeblastdb check (blast-rs vs stock on every genome), the second after
# the first. Needs steps 1 and 2.
#   bash 03_build_datasets.sh
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
cd "$BT_ROOT"
j=$(sbatch --parsable "$BT_HOME/dataset_scripts/build_datasets.sbatch")
echo "build_datasets: job $j"
d=$(sbatch --parsable --dependency=afterok:$j "$BT_HOME/dbcheck.sbatch")
echo "dbcheck: job $d (after $j)"
