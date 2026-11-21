#!/bin/bash
# One-off: recut w11's partitions (the old ones were cut from the empty
# query of 2026-11-18) and resubmit w11's stock and partition ways.
#
#   bash w11_rebuild.sh [--dry]

set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
cd "$BT_HOME"
source "$BT_HOME/bt_env.sh"

Q=$BT_DATA/q/gator_hifi.10k.nosat.fa
n=$(grep -c '>' "$Q" || true)
[[ $n -gt 0 ]] || { echo "w11 query $Q is empty: rebuild it first" >&2; exit 1; }
echo "w11 query: $n records"

rm -rf "$BT_WORK/parts/w11"
B=$BT_DATA/q/parts/gator_hifi.10k.nosat
if [[ -d $B ]] && find -L "$B" -name 'part*.fa' -empty | grep -q .; then
  echo "removing the builder's empty partitions in $B"
  rm -rf "$B"
fi

bash prepare.sh | grep w11
for p in "$BT_WORK"/parts/w11/P*; do
  echo "  $(basename "$p"): $(cat "$p"/part*.fa | grep -c '>') records"
done

bash submit_grid.sh --only w11 --ways st,sp,bp,bwp --redo-stock "$@"
