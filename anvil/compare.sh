#!/bin/bash
# The comparison tables from results/runs.tsv (one row per run): identity
# (with the gates), wart effects, wall/E(T)/CPU-s, speed-up vs stock at equal
# T and vs disk partitions at equal cores, memory per core vs 2 GB, and the
# blast-rs partition diagnostics. Diffs are recomputed from the outputs.
# Writes results/runs_final.tsv and results/report.txt; exit 1 if a gate fails.
#
#   bash compare.sh            (BT_LOCAL=1 for the dry run's root)
#   bash compare.sh --prune    afterwards: delete outputs identical (md5) to their
#                              way's T0 reference, keeping out.md5
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
bt_need "$BT_RES/runs.tsv" || exit 1
if [[ ${1:-} == --prune ]]; then
  for d in "$BT_RUNS"/*/*/; do
    w=$(basename "$(dirname "$d")"); r=$(basename "$d")
    if [[ $r == bwp_* ]]; then ref=$BT_RUNS/$w/sp_${r#bwp_}       # bwp's reference: sp at the same P
      [[ -f $d/out.tsv && -f $ref/out.tsv ]] && cmp -s "$d/out.tsv" "$ref/out.tsv" && { md5sum < "$d/out.tsv" > "$d/out.md5"; rm "$d/out.tsv"; echo "pruned $d"; }
      continue; fi
    case $r in st_*|sp_*) way=st ;; bw_*) way=bw ;; *) way=bt ;; esac
    # the way's reference: its smallest N (T0)
    ref=$(ls -d "$BT_RUNS/$w/${way}"_* 2> /dev/null | sort -t_ -k2,2n | head -1)
    [[ -n $ref ]] || continue
    [[ $d == "$ref/" || ! -f $d/out.tsv || ! -f $ref/out.tsv ]] && continue
    if cmp -s "$d/out.tsv" "$ref/out.tsv"; then md5sum < "$d/out.tsv" > "$d/out.md5"; rm "$d/out.tsv"; echo "pruned $d"; fi
  done
  exit 0
fi
echo "# blast-rs Anvil tests: $(date -Iseconds), $(($(wc -l < "$BT_RES/runs.tsv") - 1)) rows"
[[ -f $BT_DATA/logs/makeblastdb_seconds.tsv ]] && { echo "# database builds (stock makeblastdb, s):"; sed 's/^/#   /' "$BT_DATA/logs/makeblastdb_seconds.tsv"; }
[[ -f $BT_RES/dbcheck.tsv ]] && { echo "# blast-rs makeblastdb vs stock:"; sed 's/^/#   /' "$BT_RES/dbcheck.tsv"; }
exec $BT_PY "$BT_HOME/bt.py" report "$BT_ROOT"
