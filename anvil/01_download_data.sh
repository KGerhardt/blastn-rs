#!/bin/bash
# Step 1 (Anvil login node): download every dataset source of the large tier
# into <root>/datasets/src and verify its md5. Nothing is derived or built.
# Rerun to fetch whatever is still missing (finished sources are skipped).
#   bash 01_download_data.sh
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
mkdir -p "$BT_ROOT/cache" "$BT_ROOT/datasets" "$BT_LOGS"
# the pinned 16S build (NCBI rebuilds it weekly and keeps no old copies)
[[ -f $BT_ROOT/cache/16S_ribosomal_RNA.tar.gz ]] || cp "$BT_HOME/cache/16S_ribosomal_RNA.tar.gz" "$BT_ROOT/cache/"
# the EDTA library (read from tetrimmer_work); without it cases l12 l13 l18 are skipped
[[ -f $BT_ROOT/cache/edta_gator.fa || ! -f ${BT_TE_LIB:-/nonexistent} ]] || cp "$BT_TE_LIB" "$BT_ROOT/cache/edta_gator.fa"
log=$BT_LOGS/01_download_data.$(date +%Y%m%d_%H%M%S).log
echo "log: $log"
BENCH_SRC_CACHE=$BT_ROOT/cache bash "$BT_HOME/dataset_scripts/build_datasets.sh" --download-only "$BT_ROOT/datasets" large 2>&1 | tee "$log"
