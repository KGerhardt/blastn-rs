#!/bin/bash
# The timing summary of finished runs (BLAST_RS_TIMING lines in err.txt, the
# per-part lines left out), plus their runs.tsv wall/CPU/RSS.
#   bash diag.sh w10 bt 16            one run
#   bash diag.sh w10 bt               every N of that way
#   bash diag.sh w10                  every blast-rs threads run of w10 (bt, bl, bw)
#   (BT_LOCAL=1 for the dry run's root)
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
WID=${1:?usage: bash diag.sh WID [WAY [N]]}; WAYS=${2:-"bt bl bw"}; NS=${3:-}
shopt -s nullglob
for way in $WAYS; do
  dirs=()
  if [[ -n $NS ]]; then dirs=("$BT_RUNS/$WID/${way}_$NS"); else dirs=("$BT_RUNS/$WID/${way}"_*); fi
  for d in "${dirs[@]}"; do
    [[ -d $d ]] || { echo "== $(basename "$d"): no run directory"; continue; }
    echo "== $WID $(basename "$d")"
    [[ -f $d/row.tsv ]] && awk -F'\t' -v h="$(head -1 "$BT_RES/runs.tsv")" 'BEGIN{n=split(h,c,"\t")}
      {for(i=1;i<=n;i++) v[c[i]]=$i}
      END{printf "row: exit %s wall %s s user %s s sys %s s maxrss %.1f GB host %s\n", v["exit"], v["wall_s"], v["user_s"], v["sys_s"], v["maxrss_kb"]/1048576, v["host"]}' "$d/row.tsv"
    if [[ -f $d/err.txt ]]; then
      grep -E '^timing ' "$d/err.txt" | grep -v -E '^timing part [0-9]' | head -60
      np=$(grep -c -E '^timing part [0-9]' "$d/err.txt" || true)
      echo "(per-part lines: $np)"
      # the slowest parts
      grep -E '^timing part [0-9]' "$d/err.txt" | sort -t' ' -k15,15gr 2> /dev/null | head -5 | sed 's/^/slowest: /' || true
      grep -v -E '^timing ' "$d/err.txt" | tail -5 | sed 's/^/stderr: /'
    else
      echo "(no err.txt)"
    fi
  done
done
