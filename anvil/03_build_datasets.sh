#!/bin/bash
# Step 3: build the datasets (derive inputs + makeblastdb), here on the login
# node in the foreground: the build is idempotent and skips every output that
# exists, so a refresh (e.g. a new derived query file) takes seconds to
# minutes, and a queued job would only wait for its slot.
#   bash 03_build_datasets.sh              build here (log under logs/)
#   bash 03_build_datasets.sh --sbatch     submit it as a job instead (a first
#                                          build from scratch: ~14 GB of
#                                          downloads, the 2.2 Gb makeblastdb)
#   bash 03_build_datasets.sh --dbcheck    also submit the makeblastdb check
#                                          (blast-rs vs stock on every genome;
#                                          only after a makeblastdb change)
# Needs steps 1 and 2.
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
cd "$BT_ROOT"
SB=0; DBC=0
for a in "$@"; do
  case $a in
    --sbatch) SB=1 ;;
    --dbcheck) DBC=1 ;;
    *) echo "unknown option $a" >&2; exit 2 ;;
  esac
done
dep=""
if (( SB )); then
  j=$(sbatch --parsable "$BT_HOME/dataset_scripts/build_datasets.sbatch")
  echo "build_datasets: job $j"
  dep="--dependency=afterok:$j"
else
  log=$BT_LOGS/build_datasets.$(date +%Y%m%d_%H%M%S).log
  echo "build_datasets here; log: $log"
  # (the #SBATCH lines are comments to bash)
  bash "$BT_HOME/dataset_scripts/build_datasets.sbatch" 2>&1 | tee "$log"
fi
if (( DBC )); then
  # shellcheck disable=SC2086
  d=$(sbatch --parsable $dep "$BT_HOME/dbcheck.sbatch")
  echo "dbcheck: job $d${dep:+ (after the build)}"
fi
