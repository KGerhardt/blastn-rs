#!/bin/bash
# The comparison tables from results/runs.tsv (one row per run): identity
# (with the gates), wart effects, wall/E(T)/CPU-s, speed-up vs stock at equal
# T and vs disk partitions at equal cores, memory per core vs 2 GB, and the
# blast-rs partition diagnostics. Diffs are recomputed from the outputs.
# First: jobs Slurm killed (time limit, cancel, OOM; from logs/*.err) and grid
# runs with no row (vs submit_grid.sh --dry); either makes the exit status 1.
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
    if [[ $r == bwp_* || $r == bw_* ]]; then ref=$BT_RUNS/$w/sp_${r#*_}   # -warts-and-all's reference: sp at the same P
      [[ -f $d/out.tsv && -f $ref/out.tsv ]] && cmp -s "$d/out.tsv" "$ref/out.tsv" && { md5sum < "$d/out.tsv" > "$d/out.md5"; rm "$d/out.tsv"; echo "pruned $d"; }
      continue; fi
    case $r in st_*|sp_*) way=st ;; *) way=bt ;; esac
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

# ---- jobs Slurm killed, and grid runs with no row
# A job killed at its time limit (or cancelled, or OOM-killed as a whole) never
# writes its runs.tsv row, so the tables below cannot show it. Slurm writes
# "*** JOB N ON host CANCELLED AT t DUE TO TIME LIMIT ***" (or "... CANCELLED AT
# t ***", "oom_kill event") into the job's .err; every job log in logs/ is
# scanned. A grid job's run is "ok later" when runs.tsv has its row anyway
# (e.g. a resubmission finished).
KILLED=0; SEEN=0
key_col() { head -1 "$BT_RES/runs.tsv" | tr '\t' '\n' | grep -nx "$1" | cut -d: -f1; }
CW=$(key_col wid); CY=$(key_col way); CN=$(key_col n)
HAVE=$(awk -F'\t' -v a="$CW" -v b="$CY" -v c="$CN" 'NR > 1 {print $a "_" $b $c}' "$BT_RES/runs.tsv" | sort -u)
echo
echo "== Jobs killed by Slurm (logs/*.err) =="
for f in "$BT_LOGS"/*.err; do
  [[ -f $f ]] || continue
  why=$(grep -h -o -m1 -E 'CANCELLED AT [^ ]+ DUE TO TIME LIMIT|CANCELLED AT [^ ]+( DUE TO [A-Z ]+)?|Detected [0-9]+ oom_kill event' "$f" || true)
  [[ -n $why ]] || continue
  b=$(basename "$f" .err); job=${b%_*}; id=${b##*_}
  case $why in *"TIME LIMIT"*) what="TIME LIMIT" ;; *oom_kill*) what="OUT OF MEMORY" ;; *) what="CANCELLED" ;; esac
  later=""; [[ $job == bt_* ]] && grep -qx "${job#bt_}" <<< "$HAVE" && later="  (row present: ok later)"
  SEEN=$((SEEN + 1)); [[ -z $later ]] && KILLED=$((KILLED + 1))
  when=${why#CANCELLED AT }; when=${when%% *}; [[ $what == "OUT OF MEMORY" ]] && when=""
  printf '%-24s job %-10s %-14s %s%s\n' "$job" "$id" "$what" "$when" "$later"
done
(( SEEN )) || echo "none"
echo
echo "== Grid runs with no row in runs.tsv (expected: submit_grid.sh --dry) =="
MISSING=0
while read -r wid way n _cores lim _; do
  [[ $wid =~ ^[a-z]+[0-9] ]] || continue
  grep -qx "${wid}_${way}${n}" <<< "$HAVE" && continue
  MISSING=$((MISSING + 1))
  logs=$( { ls "$BT_LOGS"/bt_"${wid}"_"${way}${n}"_*.err 2> /dev/null || true; } | sed 's|.*_||; s|\.err$||' | tr '\n' ' ')
  printf '%-7s %-4s %4s  limit %5s h  jobs: %s\n' "$wid" "$way" "$n" "$lim" "${logs:-none (not submitted, or no log yet)}"
done < <(bash "$BT_HOME/submit_grid.sh" --dry 2> /dev/null)
(( MISSING )) || echo "none"
echo
rc=0; $BT_PY "$BT_HOME/bt.py" report "$BT_ROOT" || rc=$?
(( KILLED || MISSING )) && { echo "NOTE: $KILLED killed job(s), $MISSING grid run(s) without a row (see above)"; rc=1; }
exit $rc
