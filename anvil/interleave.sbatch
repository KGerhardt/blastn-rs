#!/bin/bash
#SBATCH --job-name=ilv_w12
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64
#SBATCH --time=1:30:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/work/interleave/ilv_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/work/interleave/ilv_%j.err
# Interleaved blast-rs threads (bt) vs disk partitions (bp) on one node:
# REPS rounds of run_task.sbatch WID bt N and WID bp N, alternating which
# goes first (bt bp, bp bt, ...) so drift on the node cancels. Each run is
# the grid's own (same command, warm database, Parquet-only timed run, text
# rendered afterwards untimed), into work/ilv/WID_N/rR/ with its own
# results table: the grid's runs/ and results/ are not touched. Cells run
# as separate jobs side by side (cores and time limit on the command line):
#
#   mkdir -p work/interleave && sbatch interleave.sbatch          (w12, 64)
#   sbatch --cpus-per-task=16 --time=1:30:00 --export=ALL,WID=w09,N=16 interleave.sbatch
#   then: bash interleave.sbatch report
#
# env: WID (default w12), N (64; give --cpus-per-task=N too), REPS (4);
# TEXT=1: timed runs write text (BT_BRS_TEXT=1: blastn renders its text at
# the end, partitions write theirs per process), into work/ilv_text/WID_N/.
# work/interleave/ (w12 at 64, 3384271) is the first round's, kept for report.

BT_HOME=/anvil/scratch/x-gerhardt/blastrs
WID=${WID:-w12}; N=${N:-64}; REPS=${REPS:-4}
W=$BT_HOME/work/ilv/${WID}_$N; [[ ${TEXT:-0} == 1 ]] && W=$BT_HOME/work/ilv_text/${WID}_$N

if [[ ${1:-} == report ]]; then
  for W in "$BT_HOME/work/interleave" "$BT_HOME/work/interleave_text" "$BT_HOME"/work/ilv/*/ "$BT_HOME"/work/ilv_text/*/; do
    W=${W%/}
    [[ -d $W ]] || continue
    echo "=== $W"
    [[ -f $W/build_info.txt ]] && sed -n 2p "$W/build_info.txt" | cut -c1-70
    # one line per run (round order), then means and bt - bp per round
    ls "$W"/r*/results/runs.tsv > /dev/null 2>&1 || { echo "  no runs yet"; continue; }
    for r in "$W"/r*/results/runs.tsv; do tail -n +2 "$r"; done > "$W/rows.tsv"
    head -1 "$(ls "$W"/r*/results/runs.tsv | head -1)" > "$W/header.tsv"
    python3 - "$W/header.tsv" "$W/rows.tsv" <<'EOF'
import sys, statistics as st
h = open(sys.argv[1]).read().rstrip('\n').split('\t')
rows = [dict(zip(h, l.rstrip('\n').split('\t'))) for l in open(sys.argv[2]) if l.strip()]
by = {}
for r in rows:
    print(f"{r['wid']} {r['way']}_{r['n']}  wall {float(r['wall_s']):8.2f} s  user {r['user_s']:>9}  sys {r['sys_s']:>7}  "
          f"maxrss_kb {r['maxrss_kb']:>10}  rss_sum_kb {r['rss_sum_kb']:>11}  exit {r['exit']}  md5 {r['md5']}  {r['outdir'].split('/')[-4]}")
    by.setdefault(r['way'], []).append(float(r['wall_s']))
for w, v in by.items():
    print(f"{w}: n {len(v)}  mean {st.mean(v):.2f} s  median {st.median(v):.2f} s  min {min(v):.2f}  max {max(v):.2f}")
if 'bt' in by and 'bp' in by and len(by['bt']) == len(by['bp']):
    d = [a - b for a, b in zip(by['bt'], by['bp'])]
    print(f"bt - bp per round: {' '.join(f'{x:+.2f}' for x in d)}  mean {st.mean(d):+.2f} s")
md5 = {r['md5'] for r in rows if r['exit'] == '0'}
print("outputs:", "all identical" if len(md5) == 1 else f"{len(md5)} different md5s")
EOF
  done
  exit 0
fi

set -u
mkdir -p "$W"
head -2 "$BT_HOME/BUILD_INFO" | tee "$W/build_info.txt"
echo "cell $WID N=$N, $REPS rounds, ${SLURM_CPUS_PER_TASK:-?} cpus"
for r in $(seq 1 "$REPS"); do
  if (( r % 2 )); then ways="bt bp"; else ways="bp bt"; fi
  for way in $ways; do
    echo "[$(date)] round $r $way"
    BT_RUNS=$W/r$r/runs BT_RES=$W/r$r/results BT_BRS_TEXT=${TEXT:-0} \
      bash "$BT_HOME/run_task.sbatch" "$WID" "$way" "$N" > "$W/r$r.$way.log" 2>&1 || echo "  exit $?"
    grep -h 'done: wall' "$W/r$r.$way.log"
    # keep the run's small files; the text output only by its md5 (row.tsv)
    rm -f "$W/r$r/runs/$WID/${way}_$N"/out.tsv
  done
done
echo "[$(date)] done"
