#!/bin/bash
# Disk partitions of every workload's query (contiguous records, balanced by
# bases: bench/datasets/derive.py partition, the dataset builder's own rule),
# for the sp/bp ways. Reuses the builder's q/parts/NAME/P{p} when present.
# Idempotent; submit_grid.sh runs it first.
#
#   bash prepare.sh [P_LIST]        (default: $P_LIST or "4 16 64")

set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
P_LIST=${1:-${P_LIST:-16 32 64}}
WL=${BT_WORKLOADS:-$BT_HOME/workloads.tsv}
DERIVE=$BT_HOME/dataset_scripts/derive.py
bt_need "$WL" "$BT_DATA/cases.tsv" "$DERIVE" || exit 1

while IFS=$'\t' read -r wid case qovr _outfmt kind _rest; do
  [[ -z $wid || $wid == \#* || $wid == wid ]] && continue
  crow=$(awk -F'\t' -v c="$case" '$1==c' "$BT_DATA/cases.tsv")
  if [[ -z $crow ]]; then echo "  $wid: case $case not in cases.tsv (skipped)"; continue; fi
  q=$(cut -f5 <<< "$crow"); [[ $qovr != - ]] && q=$qovr
  qf=$BT_DATA/$q
  name=$(basename "$q" .fa)
  if [[ $q == *@* ]]; then
    # FILE@N: the first N records of FILE (contiguous, deterministic)
    src=$BT_DATA/${q%@*}; k=${q##*@}; qf=$BT_WORK/q/$wid.fa; name=""
    bt_need "$src" || { echo "  $wid: query missing" >&2; continue; }
    mkdir -p "$BT_WORK/q"
    [[ -s $qf ]] || awk -v k="$k" '/^>/{if (++n > k) exit} {print}' "$src" > "$qf"
  fi
  bt_need "$qf" || { echo "  $wid: query missing" >&2; continue; }
  [[ $kind == id ]] && { echo "  $wid: identity slice, $(grep -c '>' "$qf") records (no partitions)"; continue; }
  dst=$BT_WORK/parts/$wid
  mkdir -p "$dst"
  need=()
  for p in $P_LIST; do
    [[ -d $dst/P$p ]] && continue
    if [[ -n $name && -d $BT_DATA/q/parts/$name/P$p ]]; then
      ln -sfn "$BT_DATA/q/parts/$name/P$p" "$dst/P$p"
    else
      need+=("$p")
    fi
  done
  if (( ${#need[@]} )); then
    echo "  $wid: partition $q -> P=${need[*]}"
    python3 -I "$DERIVE" partition "$qf" "$dst" --parts "$(IFS=,; echo "${need[*]}")"
  fi
  echo "  $wid: $(grep -c '>' "$qf") records; parts in $dst ($(ls "$dst" | tr '\n' ' '))"
done < "$WL"
