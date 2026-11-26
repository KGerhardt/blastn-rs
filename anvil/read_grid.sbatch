#!/bin/bash
#SBATCH --job-name=dbread
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=6:00:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/work/dbread/dbread_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/work/dbread/dbread_%j.err
# The grid's blast-rs threads runs (bt) retimed by database read method
# (BLAST_RS_DB_READ: fault = the old one-load-per-page touch, willneed,
# pread, populate; fault is the default since the nt measurement). One cell = one workload at N
# threads, REPS rounds of every method, the method order rotated each round
# so drift on the node cancels. Each run is the grid's own run_task.sbatch
# (same command, database read once untimed, Parquet-only timed run) into
# work/dbread/WID_N/rR/METHOD/: the grid's runs/ and results/ are untouched.
# Threads only (2 GB/thread comes with them).
#
#   bash read_grid_submit.sh            (every bt workload at 16; see there)
#   sbatch --cpus-per-task=16 --export=ALL,WID=w03,N=16 read_grid.sbatch
#   bash read_grid.sbatch report
#
# env: WID (w03), N (16; give --cpus-per-task=N too), REPS (2),
#      METHODS ("fault willneed pread populate").

BT_HOME=/anvil/scratch/x-gerhardt/blastrs
WID=${WID:-w03}; N=${N:-16}; REPS=${REPS:-2}
METHODS=(${METHODS:-fault willneed pread populate})

if [[ ${1:-} == report ]]; then
  for W in "$BT_HOME"/work/dbread/*_*/; do
    W=${W%/}
    ls "$W"/r*/*/results/runs.tsv > /dev/null 2>&1 || continue
    echo "=== $W  $(sed -n 2p "$W/build_info.txt" 2>/dev/null | cut -c1-60)"
    head -1 "$(ls "$W"/r*/*/results/runs.tsv | head -1)" > "$W/header.tsv"
    for r in "$W"/r*/*/results/runs.tsv; do
      m=$(basename "$(dirname "$(dirname "$r")")")
      tail -n +2 "$r" | sed "s/^/$m\t/"
    done > "$W/rows.tsv"
    python3 - "$W/header.tsv" "$W/rows.tsv" <<'PY'
import sys, statistics as st
h = ['method'] + open(sys.argv[1]).read().rstrip('\n').split('\t')
rows = [dict(zip(h, l.rstrip('\n').split('\t'))) for l in open(sys.argv[2]) if l.strip()]
by = {}
for r in rows:
    by.setdefault(r['method'], []).append(r)
base = None
for m in ['fault', 'willneed', 'pread', 'populate']:
    if m not in by:
        continue
    v = by[m]
    wall = [float(r['wall_s']) for r in v]
    sysv = [float(r['sys_s']) for r in v]
    rss = max(int(r['maxrss_kb']) for r in v)
    base = base or st.median(wall)
    print(f"{m:9s} n {len(v)}  wall median {st.median(wall):8.2f} s (min {min(wall):.2f} max {max(wall):.2f})"
          f"  vs fault {st.median(wall) / base - 1:+6.1%}  sys median {st.median(sysv):7.2f} s  maxrss {rss} kB")
md5 = {r['md5'] for r in rows if r['exit'] == '0'}
bad = [r for r in rows if r['exit'] != '0']
print("outputs:", "all identical" if len(md5) == 1 else f"{len(md5)} different md5s", f"; {len(bad)} failed" if bad else "")
PY
  done
  exit 0
fi

set -u
W=$BT_HOME/work/dbread/${WID}_$N
mkdir -p "$W"
head -2 "$BT_HOME/BUILD_INFO" | tee "$W/build_info.txt"
echo "cell $WID N=$N, $REPS rounds, methods ${METHODS[*]}, ${SLURM_CPUS_PER_TASK:-?} cpus, $(hostname)"
k=${#METHODS[@]}
for r in $(seq 1 "$REPS"); do
  for i in $(seq 0 $((k - 1))); do
    m=${METHODS[$(((i + r - 1) % k))]}
    echo "[$(date)] round $r $m"
    BLAST_RS_DB_READ=$m BT_RUNS=$W/r$r/$m/runs BT_RES=$W/r$r/$m/results \
      bash "$BT_HOME/run_task.sbatch" "$WID" bt "$N" > "$W/r$r.$m.log" 2>&1 || echo "  exit $?"
    grep -h 'done: wall' "$W/r$r.$m.log"
    rm -f "$W/r$r/$m/runs/$WID/bt_$N"/out.tsv
  done
done
echo "[$(date)] done"
