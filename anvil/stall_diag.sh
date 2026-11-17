#!/bin/bash
# Where do blast-rs's threads wait at high thread counts? (w07 bt64: user+sys
# CPU flat at ~6.25k s for T = 16/32/64, but only 62% of 64 threads busy, and
# each part runs ~85 s at T=64 against ~56 s at T=16 for the same work.)
#
# One job, one node, the same threads run (bt, default mode) in several
# variants back to back:
#   base      as run_task.sbatch bt, plus the per-thread state sampler
#             (stall_sample.py: R / futex / D / other per thread every 0.5 s,
#             with the kernel wait channel and syscall)
#   gdb       as base, plus `thread apply all bt` snapshots at 25/50/75% of
#             base's wall (pauses the process ~1-2 s each; its time is not a
#             timing result): which of our functions the waiting threads are in
#   tune      glibc malloc without trimming or dynamic mmap threshold
#             (GLIBC_TUNABLES trim_threshold max, mmap_threshold 32 MiB, top_pad 256 MiB)
#   jemalloc  LD_PRELOAD jemalloc   (if `bash stall_diag.sh alloc` installed it)
#   mimalloc  LD_PRELOAD mimalloc   (likewise)
#   base2     base again: the node's drift over the job
# Every variant must give base's output byte for byte (md5 in the table).
#
#   bash stall_diag.sh alloc                 login node, once: conda env with jemalloc + mimalloc
#   bash stall_diag.sh submit [WID] [N]      default w07 64; one job, N cores, 1 h
#   bash stall_diag.sh report [JOBID]        the table + sampler summaries + gdb stacks (default: newest)
#
# Outputs: runs/WID/stall_<jobid>/<variant>/ ; one row per variant in
# results/stall_diag.tsv (not runs.tsv: these are diagnostics, not grid cells).
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
ALLOC_ENV=$BT_ROOT/env_alloc
CMD=${1:?usage: bash stall_diag.sh alloc | submit [WID] [N] | report [JOBID] | run WID N}

case $CMD in
alloc)
  conda create -y -p "$ALLOC_ENV" -c conda-forge jemalloc mimalloc
  ls -l "$ALLOC_ENV"/lib/libjemalloc.so* "$ALLOC_ENV"/lib/libmimalloc.so*
  exit 0 ;;
submit)
  WID=${2:-w07}; N=${3:-64}
  sbatch --job-name="stall_${WID}_${N}" --nodes=1 --ntasks=1 --partition=shared --account=bio250178 \
    --cpus-per-task="$N" --time=1:00:00 \
    --output="$BT_LOGS/%x_%j.out" --error="$BT_LOGS/%x_%j.err" \
    --export=ALL,BT_HOME="$BT_HOME" "$BT_HOME/stall_diag.sh" run "$WID" "$N"
  exit 0 ;;
report)
  RES=$BT_RES/stall_diag.tsv
  [[ -s $RES ]] || { echo "no $RES yet"; exit 1; }
  J=${2:-$(tail -1 "$RES" | cut -f1)}
  echo "== results (job $J)"
  { head -1 "$RES"; awk -F'\t' -v j="$J" '$1 == j' "$RES"; } | column -t -s $'\t'
  D=$(awk -F'\t' -v j="$J" '$1 == j {print $NF; exit}' "$RES")
  D=$(dirname "$D")
  ref=$(awk -F'\t' 'NR == 1 {for (i = 1; i <= NF; i++) h[$i] = i; next}
    $h["wid"] == "w07" && $h["way"] == "bt" && $h["exit"] == 0 {m = $h["md5"]} END {print m}' "$BT_RES/runs.tsv" 2> /dev/null || true)
  echo "(newest w07 bt md5 in runs.tsv: ${ref:--})"
  for v in "$D"/*/; do
    v=${v%/}
    [[ -f $v/sample.summary.txt ]] || continue
    echo; echo "== $(basename "$v"): sampler"
    cat "$v/sample.summary.txt"
    grep -E '^timing (parts done|commit|scheduled|units|traceback|output|setup|lookup|read)' "$v/err.txt" 2> /dev/null || true
  done
  if compgen -G "$D/gdb/gdb.*.txt" > /dev/null; then
    echo; echo "== gdb: threads per (innermost frame | first blast_rs frame), all snapshots"
    $BT_PY - "$D"/gdb/gdb.*.txt << 'EOF'
import collections, re, sys
c = collections.Counter(); nthr = 0
fn = re.compile(r'^#\d+\s+(?:0x[0-9a-f]+ in )?(\S+)')
for p in sys.argv[1:]:
    blocks = re.split(r'\n(?=Thread \d+ )', open(p, errors='replace').read())
    for b in blocks:
        if not b.startswith('Thread '):
            continue
        nthr += 1
        frames = [m.group(1) for l in b.splitlines() if (m := fn.match(l))]
        if not frames:
            continue
        own = next((f for f in frames if 'blast_rs' in f), '-')
        short = lambda s: re.sub(r'::h[0-9a-f]{16}$', '', s)[-90:]
        c[(short(frames[0]), short(own))] += 1
print(f"thread stacks: {nthr}")
for (a, b), n in c.most_common(25):
    print(f"{n:5d}  {a:40s} | {b}")
EOF
  fi
  exit 0 ;;
run) ;;
*) echo "unknown command $CMD" >&2; exit 2 ;;
esac

# ---------------------------------------------------------------- the job
WID=${2:?}; N=${3:?}
WL=${BT_WORKLOADS:-$BT_HOME/workloads.tsv}
CASES=$BT_DATA/cases.tsv
bt_need "$WL" "$CASES" "$BT_HOME/stall_sample.py" || exit 1
row=$(awk -F'\t' -v w="$WID" '$1==w' "$WL")
[[ -n $row ]] || { echo "no workload $WID in $WL" >&2; exit 2; }
IFS=$'\t' read -r _ CASE QOVR OUTFMT _T0 _EST _NOTE <<< "$row"
crow=$(awk -F'\t' -v c="$CASE" '$1==c' "$CASES")
IFS=$'\t' read -r _ _ TASK _SHAPE CQ DB _ _ _ _ _ CARGS _ <<< "$crow"
Q=$CQ; [[ $QOVR != - ]] && Q=$QOVR
QF=$BT_DATA/$Q
[[ $Q == *@* ]] && QF=$BT_WORK/q/$WID.fa
DBP=$BT_DATA/$DB
EXE=$BT_BRS_BIN/blastn
[[ $TASK == rmblastn ]] && EXE=$BT_BRS_BIN/rmblastn
bt_need "$QF" "$EXE" || exit 1
TARGS=(); [[ $TASK != rmblastn ]] && TARGS=(-task "$TASK")
ARGS=(); [[ $CARGS != - ]] && read -r -a ARGS <<< "$CARGS"
XARGS=$(cut -f9 <<< "$row"); [[ -n $XARGS && $XARGS != - ]] && { read -r -a XA <<< "$XARGS"; ARGS+=("${XA[@]}"); }

JOB=${SLURM_JOB_ID:-local$$}
TOP=$BT_RUNS/$WID/stall_$JOB
mkdir -p "$TOP"
COMMIT=$(cat "$BT_SRC/BLAST_RS_COMMIT" 2> /dev/null || git -C "$BT_SRC" log -1 --format=%h 2> /dev/null || echo '?')
echo "[$(date)] stall diag $WID N=$N host=$(hostname) cpus=${SLURM_CPUS_PER_TASK:-?} blast-rs $COMMIT"
echo "  $EXE ${TARGS[*]} -query $QF -db $DBP -outfmt '$OUTFMT' ${ARGS[*]} -num_threads $N"
echo "  glibc $(ldd --version | head -1 | awk '{print $NF}')  kernel $(uname -r)  gdb $(command -v gdb || echo absent)"
echo "  ptrace_scope $(cat /proc/sys/kernel/yama/ptrace_scope 2> /dev/null || echo -) (must be 0: the sampler's syscall column and gdb attach)"
lscpu | grep -E '^(Model name|Socket|NUMA node)' | sed 's/^/  /'
numactl --show 2> /dev/null | grep -E 'cpubind|membind' | sed 's/^/  /' || true
cat "$DBP".* "$(dirname "$DBP")"/*.n* > /dev/null 2>&1 || true

RES=$BT_RES/stall_diag.tsv
[[ -s $RES ]] || echo -e "job\twid\tN\tvariant\tcommit\thost\twall_s\tuser_s\tsys_s\tbusy_pct\tmaxrss_gb\tvcsw\tivcsw\tmd5\tsame_as_base\trun_pct\tfutex_pct\tD_pct\tother_pct\toutdir" > "$RES"
tv() { awk -F': ' -v k="$2" 'index($0, k) {print $2; exit}' "$1" | tr -d ' \t'; }
BASE_MD5=""; BASE_WALL=0
JE=$(ls "$ALLOC_ENV"/lib/libjemalloc.so.2 2> /dev/null || true)
MI=$(ls "$ALLOC_ENV"/lib/libmimalloc.so 2> /dev/null || ls "$ALLOC_ENV"/lib/libmimalloc.so.* 2> /dev/null | head -1 || true)

one() { # VARIANT: one timed run
  local v=$1 d=$TOP/$1 envs=() pid tp t0 t1 wall
  case $v in
    tune) envs=(GLIBC_TUNABLES=glibc.malloc.trim_threshold=18446744073709551615:glibc.malloc.mmap_threshold=33554432:glibc.malloc.top_pad=268435456) ;;
    jemalloc) [[ -n $JE ]] || { echo "  $v: skipped (no libjemalloc; bash stall_diag.sh alloc)"; return; }; envs=(LD_PRELOAD=$JE) ;;
    mimalloc) [[ -n $MI ]] || { echo "  $v: skipped (no libmimalloc; bash stall_diag.sh alloc)"; return; }; envs=(LD_PRELOAD=$MI) ;;
    gdb) command -v gdb > /dev/null || { echo "  $v: skipped (no gdb)"; return; } ;;
  esac
  mkdir -p "$d"; cd "$d"
  echo "[$(date)] $v ${envs[*]}"
  t0=$(date +%s.%N)
  env BLAST_RS_TIMING=1 "${envs[@]}" /usr/bin/time -v -o time.txt "$EXE" "${TARGS[@]}" -query "$QF" -db "$DBP" \
    -outfmt "$OUTFMT" -num_threads "$N" "${ARGS[@]}" -out out.tsv 2> err.txt &
  tp=$!
  pid=""
  for _ in $(seq 200); do pid=$(pgrep -P "$tp" -x "$(basename "$EXE")" || true); [[ -n $pid ]] && break; sleep 0.05; done
  [[ -n $pid ]] || { echo "  no process under $tp" >&2; wait "$tp" || true; return; }
  $BT_PY "$BT_HOME/stall_sample.py" "$pid" sample 0.5 &
  local sp=$!
  if [[ $v == gdb ]]; then
    mkdir -p "$TOP/gdb"
    (
      for k in 1 2 3; do
        at=$(awk -v w="$BASE_WALL" -v k="$k" 'BEGIN { x = w > 0 ? w * k / 4 : 40 * k; printf "%.0f", x }')
        while :; do
          now=$(awk -v a="$(date +%s.%N)" -v b="$t0" 'BEGIN { printf "%.0f", a - b }')
          (( now >= at )) && break
          kill -0 "$pid" 2> /dev/null || exit 0
          sleep 1
        done
        kill -0 "$pid" 2> /dev/null || exit 0
        timeout 120 gdb -p "$pid" -batch -nx -ex 'set pagination off' -ex 'thread apply all bt 25' \
          > "$TOP/gdb/gdb.$k.txt" 2>&1 || true
      done
    ) &
  fi
  local rc=0
  wait "$tp" || rc=$?
  t1=$(date +%s.%N)
  wait "$sp" 2> /dev/null || true
  wait 2> /dev/null || true
  wall=$(awk -v a="$t1" -v b="$t0" 'BEGIN { printf "%.3f", a - b }')
  local u s rss vc ic md5 same busy
  u=$(tv time.txt 'User time (seconds)'); s=$(tv time.txt 'System time (seconds)')
  rss=$(tv time.txt 'Maximum resident set size (kbytes)')
  vc=$(tv time.txt 'Voluntary context switches'); ic=$(tv time.txt 'Involuntary context switches')
  md5=$(md5sum < out.tsv | cut -d' ' -f1)
  if [[ $v == base ]]; then BASE_MD5=$md5; BASE_WALL=$wall; fi
  same=-; [[ -n $BASE_MD5 ]] && { [[ $md5 == "$BASE_MD5" ]] && same=yes || same=NO; }
  busy=$(awk -v u="$u" -v s="$s" -v n="$N" -v w="$wall" 'BEGIN { printf "%.1f", 100 * (u + s) / (n * w) }')
  shares=$(awk '/^  (run|futex|D|other) /{gsub("%", "", $2); printf "%s\t", $2}' sample.summary.txt 2> /dev/null || true)
  [[ -n $shares ]] || shares=$'-\t-\t-\t-\t'
  echo -e "$JOB\t$WID\t$N\t$v\t$COMMIT\t$(hostname -s)\t$wall\t$u\t$s\t$busy\t$(awk -v r="$rss" 'BEGIN{printf "%.1f", r/1048576}')\t$vc\t$ic\t$md5\t$same\t${shares}$d" >> "$RES"
  echo "  exit $rc wall ${wall}s user ${u}s sys ${s}s busy ${busy}% md5 $md5 same_as_base $same"
  grep -E '^timing (parts done|commit)' err.txt || true
  rm -f out.tsv out.tsv.parquet      # the md5 is kept; the outputs are GBs
  cd "$TOP"
}

for v in base gdb tune jemalloc mimalloc base2; do one "$v"; done
echo "[$(date)] done; bash $BT_HOME/stall_diag.sh report $JOB"
