#!/bin/bash
# Submit the grid for every workload in workloads.tsv: the identity slices
# stock T=1 first, then the full-size references (stock and blast-rs at the
# smallest T), then the rest by core count.
#
#   bash submit_grid.sh [--dry] [--local] [--redo-stock] [--only w01,w03] [--ways st,sp,bt,bp,bw,bwp,bq,bl]
#
#   --dry    print the jobs (cores, time limit, core-hour bound) and submit nothing
#   --local  run every job here, one after another, under bash (the dry run)
#   --redo-stock  also resubmit stock runs that are done or queued (below)
#
# Stock runs (st, sp) are not resubmitted when they are done (their run
# directory has its row.tsv: finished, or killed for memory, which is their
# result) or already queued or running (a job of the same name in squeue):
# stock does not change between blast-rs builds, and a resubmitted run
# would delete the finished one's output (run_task.sbatch starts from an
# empty run directory) that blast-rs runs compare against. A stock run
# killed at its time limit has no row and is submitted again. blast-rs runs
# are always submitted.
#
# Full-size workloads (kind "full"; user, 2026-11-14: no full-size T=1 runs):
#   st  stock threads           T in T_LIST (default 16 32 64)
#   sp  stock disk partitions   P in P_LIST (default 16 32 64)
#   bt  blast-rs threads        T in T_LIST (default mode)
#   bl  blast-rs threads        T in T_LIST (default mode, -part-rule load: the
#       part-count trial; output == bt)
#   bp  blast-rs disk parts     P in P_LIST (default mode)
#   bw  blast-rs threads        T in W_LIST (default 16 32 64; -warts-and-all)
#   bwp blast-rs disk parts     P in P_LIST (-warts-and-all; must equal sp at the same P)
#   bq  blast-rs threads, -outfmt parquet, T = BQ_T (default 64), workloads with
#       "bq" in their note only
#   References: stock and blast-rs (same mode) at the smallest T (T0 = 16).
# Identity slices (kind "id"): st T=1 and bw T in ID_W_LIST (default 1 16);
#   reference stock T=1: the byte-identity gate.
#
# Cores: N (threads or partitions), at least the workload's mincpu (memory:
# 2 GB per core; e.g. stock T=1 on the probes uses 4.5 GB).
# Time limits: from the workload's estimated stock T=1 hours (est_h, from the
# local calibration; README "Workload sizes"): 2 x est / (N x E) with E = 0.4
# for threads and 0.6 for partitions, 2 x est for bw at N >= 16 (the warts-mode
# batch chain may stay serial) and for T=1; at least 1 h, at most 48 h.
# A run already measured sets a shorter limit (short limits start sooner under
# backfill): the newest successful row of the same workload, way and N in
# results/runs.tsv (for a workload in PARENT, its parent's when it has none of
# its own) gives 2 x its wall + 15 min, at least 30 min, never above the
# estimate's limit. A run's own rows are skipped (a parent's still count) for
# stock runs under --redo-stock and for runs whose last attempt left no row. Unmeasured runs, and runs that failed or ran out of memory
# last time, keep the estimate's limit.

set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
DRY=0; LOCAL=0; REDO_STOCK=0; ONLY=""; WAYS="st,sp,bt,bp,bw,bwp,bq,bl"
while [[ $# -gt 0 ]]; do
  case $1 in
    --dry) DRY=1; shift ;;
    --local) LOCAL=1; export BT_LOCAL=1; shift ;;
    --redo-stock) REDO_STOCK=1; shift ;;
    --only) ONLY=$2; shift 2 ;;
    --ways) WAYS=$2; shift 2 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
source "$BT_HOME/bt_env.sh"
T_LIST=${T_LIST:-16 32 64}; P_LIST=${P_LIST:-16 32 64}; W_LIST=${W_LIST:-16 32 64}; BQ_T=${BQ_T:-64}
ID_W_LIST=${ID_W_LIST:-1 16}
REF_T=$(tr ' ' '\n' <<< "$T_LIST" | sort -n | head -1)
REF_W=$(tr ' ' '\n' <<< "$W_LIST" | sort -n | head -1)
WL=${BT_WORKLOADS:-$BT_HOME/workloads.tsv}
bt_need "$WL" "$BT_DATA/cases.tsv" "$BT_HOME/run_task.sbatch" || exit 1
if (( ! DRY )); then
  P_LIST="$P_LIST" bash "$BT_HOME/prepare.sh"
  if (( ! LOCAL )); then
    bt_need "$BT_BRS_BIN/blastn" "$BT_BRS_BIN/rmblastn" "$BT_BRS_BIN/blastres" "$BT_STOCK_BIN/blastn" || exit 1
  fi
fi

has() { [[ ",$1," == *",$2,"* ]]; }
# w11 is w10 minus one read (never slower): w10's measured walls stand in
declare -A PARENT=([w11]=w10)
# the newest successful wall (s) of (workload, way, N) in runs.tsv, or empty
measured() {
  [[ -s $BT_RES/runs.tsv ]] || return 0
  awk -F'\t' -v w="$1" -v y="$2" -v n="$3" '
    NR == 1 { for (i = 1; i <= NF; i++) c[$i] = i; next }
    $c["wid"] == w && $c["way"] == y && $c["n"] == n && $c["exit"] == "0" && $c["wall_s"] ~ /^[0-9.]+$/ { last = $c["wall_s"] }
    END { if (last != "") print last }' "$BT_RES/runs.tsv"
}
# jobs: "priority wid way n cpus limit_h ref_t"
JOBS=()
while IFS=$'\t' read -r wid case qovr outfmt kind est mincpu note; do
  [[ -z $wid || $wid == \#* || $wid == wid ]] && continue
  [[ -n $ONLY ]] && ! has "$ONLY" "$wid" && continue
  awk -F'\t' -v c="$case" '$1==c{f=1} END{exit !f}' "$BT_DATA/cases.tsv" || { echo "skip $wid: case $case not built" >&2; continue; }
  for way in st bt bw sp bp bwp bq bl; do
    has "$WAYS" "$way" || continue
    if [[ $kind == id ]]; then
      case $way in st) ns=1 ;; bw) ns=$ID_W_LIST ;; *) continue ;; esac
      ref=1
    else
      case $way in
        st|bt|bl) ns=$T_LIST ;;
        bw) ns=$W_LIST ;;
        sp|bp|bwp) ns=$P_LIST ;;
        bq) [[ $note == *bq* ]] || continue; ns=$BQ_T ;;
      esac
      ref=$REF_T; [[ $way == bw ]] && ref=$REF_W
    fi
    for n in $ns; do
      # submission order: identity stock T=1, full-size references, the rest by cores
      if [[ $kind == id && $way == st ]]; then pr=0
      elif [[ $kind != id && ( $way == st || $way == bt || $way == bw ) && $n == "$ref" ]]; then pr=1
      else pr=$((10 + n)); fi
      lim=$(awk -v e="$est" -v n="$n" -v w="$way" 'BEGIN {
        if (n == 1 || (w == "bw" && n >= 16)) l = 2 * e
        else if (w == "sp" || w == "bp" || w == "bwp") l = 2 * e / (n * 0.6)
        else l = 2 * e / (n * 0.4)
        if (l < 1) l = 1; if (l > 48) l = 48; printf "%.1f", l }')
      # not timed by its own old row when that row may be stale: a stock run
      # being redone, or a run whose last attempt left no row (killed, e.g. at
      # its limit). w11's empty-query rows gave its resubmits the 30 min floor
      m=""
      if ! [[ $REDO_STOCK == 1 && ( $way == st || $way == sp ) ]] \
         && ! [[ -d $BT_RUNS/$wid/${way}_$n && ! -f $BT_RUNS/$wid/${way}_$n/row.tsv ]]; then
        m=$(measured "$wid" "$way" "$n")
      fi
      [[ -z $m && -n ${PARENT[$wid]:-} ]] && m=$(measured "${PARENT[$wid]}" "$way" "$n")
      if [[ -n $m ]]; then
        lim=$(awk -v w="$m" -v f="$lim" 'BEGIN { l = 2 * w / 3600 + 0.25; if (l < 0.5) l = 0.5; if (l > f) l = f; printf "%.2f", l }')
      fi
      # cores: N, or more where one thread's RSS needs more than 2 GB (mincpu)
      cpus=$n; [[ $mincpu =~ ^[0-9]+$ ]] && (( mincpu > cpus )) && cpus=$mincpu
      JOBS+=("$pr $wid $way $n $cpus $lim $ref")
    done
  done
done < "$WL"

mapfile -t SORTED < <(printf '%s\n' "${JOBS[@]}" | sort -k1,1n -k2,2 -s)
# job names queued or running (stock runs already submitted)
QUEUED=""
(( LOCAL )) || QUEUED=$(squeue -u "$USER" -h -o '%j' 2> /dev/null || true)
tot_up=0; nsub=0; nskip=0
printf '%-6s %-4s %5s %6s %8s %s\n' wid way n cores limit_h "core-h bound"
for j in "${SORTED[@]}"; do
  [[ -n $j ]] || continue
  read -r _ wid way n cpus lim ref <<< "$j"
  if [[ $way == st || $way == sp ]] && (( ! REDO_STOCK )); then
    why=""
    if [[ -f $BT_RUNS/$wid/${way}_$n/row.tsv ]]; then why="done"
    elif grep -qx "bt_${wid}_${way}${n}" <<< "$QUEUED"; then why="queued"; fi
    if [[ -n $why ]]; then
      printf '%-6s %-4s %5s %6s %8s %s\n' "$wid" "$way" "$n" "$cpus" "$lim" "- (stock, $why: not resubmitted)"
      nskip=$((nskip + 1))
      continue
    fi
  fi
  nsub=$((nsub + 1))
  ch=$(awk -v c="$cpus" -v l="$lim" 'BEGIN{printf "%.0f", c*l}')
  tot_up=$((tot_up + ch))
  printf '%-6s %-4s %5s %6s %8s %s\n' "$wid" "$way" "$n" "$cpus" "$lim" "$ch"
  (( DRY )) && continue
  if (( LOCAL )); then
    BT_REF_T=$ref BT_HOME=$BT_HOME bash "$BT_HOME/run_task.sbatch" "$wid" "$way" "$n" > "$BT_LOGS/bt_${wid}_${way}${n}.local.log" 2>&1 \
      || echo "  run failed: see $BT_LOGS/bt_${wid}_${way}${n}.local.log"
    tail -1 "$BT_LOGS/bt_${wid}_${way}${n}.local.log" | cut -c1-160
  else
    h=${lim%.*}; m=$(awk -v l="$lim" 'BEGIN{printf "%d", (l - int(l)) * 60}')
    sbatch --job-name="${BT_JOB_PREFIX:-bt}_${wid}_${way}${n}" --cpus-per-task="$cpus" --time="$(printf '%d:%02d:00' "$h" "$m")" \
      --export=ALL,BT_HOME="$BT_HOME",BT_REF_T="$ref" "$BT_HOME/run_task.sbatch" "$wid" "$way" "$n"
  fi
done
echo "$nsub jobs ($nskip stock runs done or queued, not resubmitted); core-hours charged at most $tot_up (every job to its limit; expected use: README "Expected cost")"
