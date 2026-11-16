#!/bin/bash
# The diag summaries (diag.sh) of the cases where default mode trails warts
# or ran out of memory, into one file:
#   partition runs: w02 at 16/32/64, w06 at 64, w09 at 16, w04 at 64, w10 at 16
#   threads runs:   w07 and w10 at 16 (default and warts)
#
#   bash gaps.sh            -> gaps_out.txt (next to this script)
set -uo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
OUT=$BT_HOME/gaps_out.txt
{
  for c in "w02 16" "w02 32" "w02 64" "w06 64" "w09 16" "w04 64" "w10 16"; do
    set -- $c
    bash "$BT_HOME/diag.sh" "$1" "bp bwp" "$2"
    echo
  done
  for w in w07 w10; do
    bash "$BT_HOME/diag.sh" "$w" "bt bw" 16
    echo
  done
} > "$OUT" 2>&1
echo "wrote $OUT ($(wc -l < "$OUT") lines)"
