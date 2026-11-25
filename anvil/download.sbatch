#!/bin/bash
#SBATCH --job-name=bt_download
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=4
#SBATCH --time=4:00:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.err
# Step 1 as a batch job: 01_download_data.sh (download every large-tier
# source, verify its md5; finished sources are skipped, so a rerun fetches
# only what is missing). Memory follows the cores (2 GB each).
#
#   sbatch download.sbatch

set -euo pipefail
BT_HOME=${BT_HOME:-/anvil/scratch/x-gerhardt/blastrs}
echo "[$(date)] download on $(hostname), BT_HOME=$BT_HOME"
bash "$BT_HOME/01_download_data.sh"
echo "[$(date)] done"
