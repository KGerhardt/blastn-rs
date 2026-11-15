#!/bin/bash
# Resubmit only blast-rs default mode (bt, bl, bp, bq) for every full-size
# workload: after a change to the default mode alone (e.g. the part sizing,
# 6a985e0). Stock and -warts-and-all runs are left as they are; their
# pending jobs stay queued. Rebuild first (bash 02_setup.sh).
#   bash rerun_default.sh            submit
#   bash rerun_default.sh --dry      list the jobs only
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
cd "$BT_ROOT"
log=$BT_LOGS/rerun_default.$(date +%Y%m%d_%H%M%S).log
echo "log: $log"
{
  echo "blast-rs: $(cat "$BT_SRC/BLAST_RS_COMMIT" 2> /dev/null || git -C "$BT_SRC" log -1 --format='%H %s' 2> /dev/null || echo '?')"
  bash "$BT_HOME/submit_grid.sh" --ways bt,bl,bp,bq "$@"
} 2>&1 | tee "$log"
