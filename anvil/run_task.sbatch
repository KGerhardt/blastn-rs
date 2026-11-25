#!/bin/bash
#SBATCH --job-name=bt
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.err
# --cpus-per-task and --time come from submit_grid.sh; memory follows the
# cores (2 GB each) and is never requested.

# One run of one workload, one way -> one row of results/runs.tsv.
#
#   run_task.sbatch WID WAY N
#
#   WAY  st  stock BLAST, its own threads      (-num_threads N)
#        sp  stock BLAST, N disk partitions    (N concurrent 1-thread processes)
#        bt  blast-rs default mode, threads    (-num_threads N)
#        bl  blast-rs default mode, threads, -part-rule load (the part-count trial; == bt)
#        bp  blast-rs default mode, N disk partitions
#        bw  blast-rs -warts-and-all, threads  (the identity runs)
#        bwp blast-rs -warts-and-all, N disk partitions (must equal sp N byte for byte)
#        bq  blast-rs default mode, threads, as bt, keeping its database for
#            `blastres info` and a polars read
#
#   Every blast-rs way writes only the result database (-outfmt parquet) in
#   its timed run; out.tsv is rendered from it afterwards, untimed (view_s in
#   the row's extra), and the database is then removed (except bq).
#   BT_BRS_TEXT=1 restores text written by the timed run.
#
# The workload (workloads.tsv) names a case of the dataset's cases.tsv (task,
# database, arguments) and optionally another query file of the same dataset.
# Every run: the database read once untimed (warm page cache), then the timed
# command under /usr/bin/time -v (one per process) with a PSS sampler over
# the process tree; blast-rs runs with BLAST_RS_TIMING=1 (stderr: phases and
# the partition diagnostics). Outputs in runs/WID/WAY_N/.
#
# Locally (dryrun_local.sh) the same file runs under bash with BT_LOCAL=1.

set -euo pipefail
BT_HOME=${BT_HOME:-/anvil/scratch/x-gerhardt/blastrs}
source "$BT_HOME/bt_env.sh"
WID=${1:?usage: run_task.sbatch WID WAY N}; WAY=${2:?}; N=${3:?}
WL=${BT_WORKLOADS:-$BT_HOME/workloads.tsv}
CASES=$BT_DATA/cases.tsv
bt_need "$WL" "$CASES" || exit 1

# ---- the workload
row=$(awk -F'\t' -v w="$WID" '$1==w' "$WL")
[[ -n $row ]] || { echo "no workload $WID in $WL" >&2; exit 2; }
IFS=$'\t' read -r _ CASE QOVR OUTFMT _T0 _EST _NOTE <<< "$row"
crow=$(awk -F'\t' -v c="$CASE" '$1==c' "$CASES")
[[ -n $crow ]] || { echo "no case $CASE in $CASES (skipped by the dataset build?)" >&2; exit 2; }
IFS=$'\t' read -r _ _ TASK _SHAPE CQ DB _ _ _ _ _ CARGS _ <<< "$crow"
Q=$CQ; [[ $QOVR != - ]] && Q=$QOVR
QF=$BT_DATA/$Q
[[ $Q == *@* ]] && QF=$BT_WORK/q/$WID.fa          # FILE@N: its first N records (prepare.sh)
PARTS=$BT_WORK/parts/$WID
DBP=$BT_DATA/$DB
bt_need "$QF" || exit 1

case $WAY in
  st|sp) PROG=stock; MODE=stock ;;
  bt|bp|bq|bl) PROG=blast-rs; MODE=default ;;
  bw|bwp) PROG=blast-rs; MODE=warts ;;
  *) echo "WAY must be st sp bt bp bw bwp bq bl" >&2; exit 2 ;;
esac
if [[ $TASK == rmblastn ]]; then
  [[ $PROG == stock ]] && EXE=$BT_RMB_BIN/rmblastn || EXE=$BT_BRS_BIN/rmblastn
  TARGS=()
else
  [[ $PROG == stock ]] && EXE=$BT_STOCK_BIN/blastn || EXE=$BT_BRS_BIN/blastn
  TARGS=(-task "$TASK")
fi
bt_need "$EXE" || exit 1
ARGS=(); [[ $CARGS != - ]] && read -r -a ARGS <<< "$CARGS"
# the workload's own extra arguments (column 9, e.g. -max_target_seqs for read sets)
XARGS=$(cut -f9 <<< "$row"); [[ -n $XARGS && $XARGS != - ]] && { read -r -a XA <<< "$XARGS"; ARGS+=("${XA[@]}"); }
[[ $MODE == warts ]] && ARGS+=(-warts-and-all)
[[ $WAY == bl ]] && ARGS+=(-part-rule load)
# blast-rs runs write only the result database (Parquet) in the timed run;
# the text for the identity checks is rendered from it afterwards, untimed
# (blastres view). Text writing is not what these runs measure.
# BT_BRS_TEXT=1: the old way (text written by the timed run itself).
DBOUT=0; FMT=$OUTFMT; OEXT=tsv
if [[ $PROG == blast-rs && ( ${BT_BRS_TEXT:-0} != 1 || $WAY == bq ) ]]; then
  DBOUT=1; FMT="parquet${OUTFMT#6}"; OEXT=parquet
fi

OUT=$BT_RUNS/$WID/${WAY}_$N
rm -rf "$OUT"; mkdir -p "$OUT"
cd "$OUT"
CPUS=${SLURM_CPUS_PER_TASK:-$N}
echo "[$(date)] $WID $WAY N=$N case=$CASE task=$TASK prog=$PROG mode=$MODE cpus=$CPUS host=$(hostname)"
echo "  query $QF ($(grep -c '>' "$QF") records)  db $DBP"
[[ -n ${SLURM_JOB_ID:-} ]] && (( CPUS < N )) && echo "WARNING: $CPUS cores for N=$N"

since() { awk -v a="$(date +%s.%N)" -v b="$1" 'BEGIN { printf "%.3f", a - b }'; }

# ---- warm the database (untimed): every volume file once through the page cache
t=$(date +%s.%N)
cat "$DBP".* "$(dirname "$DBP")"/*.n* > /dev/null 2>&1 || true
echo "  warm read $(since "$t") s"

export BLAST_RS_TIMING=1
[[ $PROG == stock ]] && unset BLAST_RS_TIMING
ENVTAG="$EXE ${TARGS[*]} -db $DBP -outfmt '$FMT' ${ARGS[*]}"
echo "$ENVTAG" > cmd.txt

# the PSS sampler watches this shell's process tree
$BT_PY "$BT_HOME/bt.py" pss $$ pss.txt &
SAMPLER=$!
EXTRA=""
T0=$(date +%s.%N)
rc=0
case $WAY in
  st|bt|bw|bl|bq)
    /usr/bin/time -v -o time.txt $BT_NICE "$EXE" "${TARGS[@]}" -query "$QF" -db "$DBP" -outfmt "$FMT" \
      -num_threads "$N" "${ARGS[@]}" -out "out.$OEXT" 2> err.txt || rc=$?
    ;;
  sp|bp|bwp)
    PD=$PARTS/P$N
    bt_need "$PD/part000.fa" || { echo "partitions missing: run prepare.sh" >&2; exit 1; }
    pids=()
    for f in "$PD"/part*.fa; do
      i=$(basename "$f" .fa)
      if [[ ! -s $f ]]; then : > "$i.tsv"; continue; fi        # an empty part (few records)
      /usr/bin/time -v -o "time.$i" $BT_NICE "$EXE" "${TARGS[@]}" -query "$f" -db "$DBP" -outfmt "$FMT" \
        -num_threads 1 "${ARGS[@]}" -out "$i.$OEXT" 2> "err.$i" &
      pids+=($!)
      if (( BT_PAR_MAX > 0 )); then
        while (( $(jobs -rp | wc -l) > BT_PAR_MAX )); do wait -n || true; done
      fi
    done
    for p in "${pids[@]}"; do wait "$p" || rc=$?; done
    (( DBOUT )) || { cat part*.tsv > out.tsv && rm -f part*.tsv; }
    ;;
esac
T1=$(date +%s.%N)
kill "$SAMPLER" 2> /dev/null || true; wait "$SAMPLER" 2> /dev/null || true
WALL=$(awk -v a="$T1" -v b="$T0" 'BEGIN { printf "%.3f", a - b }')
if (( DBOUT )) && [[ $rc == 0 ]]; then
  # untimed: the database(s) back to text, in part order (the identity checks)
  tv=$(date +%s.%N)
  if [[ -f out.parquet ]]; then DBS=(out.parquet); else shopt -s nullglob; DBS=(part*.parquet); shopt -u nullglob; fi
  PQB=0; (( ${#DBS[@]} )) && PQB=$(cat "${DBS[@]}" | wc -c)
  if [[ ${DBS[0]:-} == out.parquet ]]; then
    "$BT_BRS_BIN/blastres" view out.parquet -outfmt "$OUTFMT" -out out.tsv 2> view.err || rc=$?
  else
    : > out.tsv
    for p in "${DBS[@]}"; do
      "$BT_BRS_BIN/blastres" view "$p" -outfmt "$OUTFMT" -out "${p%.parquet}.vtsv" 2>> view.err || rc=$?
      cat "${p%.parquet}.vtsv" >> out.tsv && rm -f "${p%.parquet}.vtsv"
    done
    rm -f part*.tsv                                   # empty parts' placeholders
  fi
  VIEW=$(since "$tv")
  EXTRA="parquet_bytes=$PQB view_s=$VIEW"
  [[ $WAY == bq ]] || { [[ $rc == 0 ]] && rm -f "${DBS[@]}"; }   # bq keeps its database (read below)
fi
if [[ $WAY == bq && $rc == 0 ]]; then
  # database output: also its info and a polars read
  "$BT_BRS_BIN/blastres" info out.parquet > info.txt 2>&1 || true
  if $BT_PY -c 'import polars' 2> /dev/null; then
    PR=$($BT_PY -c "
import time, polars as pl
t = time.time(); df = pl.read_parquet('out.parquet'); r = time.time() - t
print(f'polars_rows={df.height} polars_read_s={r:.3f}')" 2> polars.err || echo polars=error)
    EXTRA="$EXTRA $PR"
  else
    EXTRA="$EXTRA polars=absent"
  fi
fi

# ---- the row
if [[ -f time.txt ]]; then TF=(time.txt); else TF=(time.part*); fi
read -r USER_S SYS_S MAXRSS RSSSUM WEXIT <<< "$($BT_PY "$BT_HOME/bt.py" timev "${TF[@]}")"
[[ $rc != 0 ]] && WEXIT=$rc
read -r PSS _ _ < pss.txt || PSS=-
LINES=$(wc -l < out.tsv 2> /dev/null || echo -)
MD5=$(md5sum < out.tsv 2> /dev/null | cut -d' ' -f1 || echo -)
DIAG=""
if [[ $PROG == blast-rs ]]; then
  if [[ -f err.txt ]]; then DIAG=$($BT_PY "$BT_HOME/bt.py" diag err.txt); else DIAG=$($BT_PY "$BT_HOME/bt.py" diag err.part*); fi
fi
# quick checks against references that have finished (their row.tsv is
# written after their output): 0 = byte-identical, "differs" otherwise, "-"
# = no finished reference. A byte compare only: sorting tens of millions of
# lines here would count against this job's memory, and compare.sh
# recomputes every diff (multiset line counts) from the finished outputs.
dref() { local d=$BT_RUNS/$WID/$1; [[ -f $d/row.tsv && -f $d/out.tsv && -f out.tsv ]] || { echo -; return; }
  if cmp -s "$d/out.tsv" out.tsv; then echo 0; else echo differs; fi; }
# references: stock and blast-rs (same mode) at BT_REF_T (submit_grid.sh: 16 full size, 1 identity slices)
R=${BT_REF_T:-16}
DST=$(dref st_$R); DBR=-
if [[ $PROG == blast-rs ]]; then
  if [[ $WAY == bwp ]]; then DBR=$(dref sp_$N)          # the same partition files, BLAST's semantics per part
  elif [[ $MODE == warts ]]; then DBR=$(dref sp_$N); [[ $R == 1 ]] && DBR=$(dref st_1)   # stock on P = T partitions
  else DBR=$(dref bt_$R); fi
fi
ROW=$($BT_PY "$BT_HOME/bt.py" row wid="$WID" case="$CASE" task="$TASK" prog="$PROG" way="$WAY" n="$N" mode="$MODE" \
  cpus="$CPUS" wall_s="$WALL" user_s="$USER_S" sys_s="$SYS_S" maxrss_kb="$MAXRSS" rss_sum_kb="$RSSSUM" \
  peak_pss_kb="$PSS" exit="$WEXIT" lines="$LINES" md5="$MD5" diff_stock_ref="$DST" diff_brs_ref="$DBR" \
  $DIAG extra="${EXTRA// /;}" host="$(hostname -s)" jobid="${SLURM_JOB_ID:-local}" date="$(date -Iseconds)" outdir="$OUT")
echo "$ROW" > row.tsv
(
  flock 9
  [[ -s $BT_RES/runs.tsv ]] || $BT_PY "$BT_HOME/bt.py" header > "$BT_RES/runs.tsv"
  echo "$ROW" >> "$BT_RES/runs.tsv"
) 9> "$BT_RES/.runs.lock"
echo "[$(date)] done: wall ${WALL}s exit $WEXIT lines $LINES maxRSS ${MAXRSS} kB peakPSS ${PSS} kB vs stock T$R: $DST vs blast-rs ref: $DBR"
grep -E '^timing (parts|commit|peak)' err.txt 2> /dev/null || true
exit 0
