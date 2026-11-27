#!/bin/bash
#SBATCH --job-name=big_db
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=16
#SBATCH --time=24:00:00
#SBATCH --partition=shared
#SBATCH --account=bio250178
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/work/big_db/big_db_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/work/big_db/big_db_%j.err
# Databases larger than memory (docs/plans/big_db.md): measures the read
# methods and the loop-order crossover on NCBI nt ($BT_ROOT/ncbi_nt, v5,
# 415 volumes). Threads only (2 GB/thread comes with them).
#
#   bash big_db.sbatch aliases     # once: the alias files and query sets
#   sbatch big_db.sbatch           # every cell (CELLS="cold cross" to pick)
#   bash big_db.sbatch report      # the table
#
# Binaries: BT_BRS_BIN (feat/big-db build, default $BT_ROOT/build/release)
# and BT_OLD_BIN (74d07e7, the old touch; default $BT_ROOT/build_old/release).
#
# Cells (one line each in results.tsv: cell, wall, user, sys, maxrss_kb,
# majflt, minflt, exit, and the timing lines' read/touch/stretch figures):
#
# cold.*: a 200 kb random query (no hits: read cost alone) vs a FRESH 5-volume
#   subset of nt per cell (never read before in this job; also fadvise-evicted
#   first), so every cell reads cold:
#   cold.old            the old binary: touch = one load per 4 kB page
#   cold.q.<m>          query-major (resident subset): the pre-read by method m
#   cold.s.<m>          stretch-major forced: stretch read-ahead by method m
#   m in fault, willneed, pread, populate
# cross.<N>.<order>: 500 16S records (megablast, hits) vs nt's first N volumes
#   (N = 1, 10, 50, 100, 415), order query or stretch forced, default read
#   method; outputs compared between the orders (must be identical). Query-
#   major on large N reads the db once per part: each cell has a time limit
#   (CROSS_LIMIT, default 3 h); a timeout is a result; past 10 volumes only
#   stretch runs by default (query-major there is measured). CROSS_N picks the
#   sizes (default all five), ORDERS the orders (default "stretch query"):
#   one job per size keeps both orders of a size on one node.
# huge.<m>: the cross.415 stretch cell (all of nt, hits) by read method m
#   (HUGE_METHODS, default "fault pread populate"; fault = the default).
#
# util[.TAG].<N>.<q> (UTIL_TAG names the build, e.g. nb = barrier-free): the
#   stretch pass of the build in BT_BRS_BIN (any build; the
#   barrier-free one is prelim::scan_stretched) on
#   nt's first N volumes (UTIL_N, default "100 415": nt_100 first, all of nt
#   if time allows), stretch-major, default read method, by query count
#   (UTIL_Q, default "500 1k": the 500-record 16S set, 14 parts at 16
#   threads, and all 1000 records of ncbi16s_recs.1k.fa, about 28 parts --
#   fewer and more parts than threads); compare with cross.<N>.stretch /
#   huge.fault (the per-stretch barrier build). report: wall, utilisation
#   (user + sys) / (T x wall), and the timing stretch parts / setups / waits
#   / pass ("use") lines. Only when CELLS names util.
#
# stock.<N>.q<q>: stock BLAST 2.17 ($BT_STOCK_BIN/blastn) on the cross cells'
#   input: megablast, 16 threads, nt's first N volumes (STOCK_N, default
#   "1 10 50 100 415"), 500 16S records (STOCK_Q, default 500; 1k = all 1000).
#   A kill or a timeout is a result (STOCK_LIMIT, default 6 h). report: rows
#   and agreement with blast-rs's cell (identical only under -warts-and-all:
#   blast-rs's default mode corrects BLAST's defects, so a difference is not
#   an error).
#
# Submit with big_db_submit.sh (one job per cell group, so no job outlives
# the 24 h wall limit).

set -u
D=/anvil/scratch/x-gerhardt/blastrs
source "$D/bt_env.sh"
W=$D/work/big_db
NT=$D/ncbi_nt
NEW=${BT_BRS_BIN:-$D/build/release}/blastn
OLD=${BT_OLD_BIN:-$D/build_old/release}/blastn
T=${SLURM_CPUS_PER_TASK:-16}
mkdir -p "$W" && cd "$W" || exit 1

vol() { printf '%s/nt.%03d' "$NT" "$1"; }

if [[ ${1:-} == aliases ]]; then
  mkdir -p aliases q
  # nt's first N volumes
  for N in 1 10 50 100 415; do
    { echo "TITLE nt first $N volumes"; printf 'DBLIST'; for ((i = 0; i < N; i++)); do printf ' %s' "$(vol $i)"; done; echo; } \
      > aliases/nt_$N.nal
  done
  # fresh 5-volume subsets for the cold cells: volumes 300.. in fives
  k=0
  for c in old q.fault q.willneed q.pread q.populate s.fault s.willneed s.pread s.populate; do
    { echo "TITLE cold $c"; printf 'DBLIST'; for ((i = 0; i < 5; i++)); do printf ' %s' "$(vol $((300 + 5 * k + i)))"; done; echo; } \
      > aliases/cold_$c.nal
    k=$((k + 1))
  done
  # queries: 200 kb random (no hits) and 500 16S records (hits)
  "$BT_PY" - > q/rand200k.fa <<'PY'
import random
random.seed(11)
for i in range(200):
    print(f">r{i}\n" + "".join(random.choices("ACGT", k=1000)))
PY
  awk '/^>/{k++} k<=500' "$BT_DATA/q/ncbi16s_recs.1k.fa" > q/16s500.fa
  grep -c '>' q/rand200k.fa q/16s500.fa
  ls aliases
  exit 0
fi

if [[ ${1:-} == report ]]; then
  column -t -s $'\t' results.tsv
  echo
  for N in 1 10 50 100 415; do
    a=cross.$N.query/out.tsv; b=cross.$N.stretch/out.tsv
    [[ -s $a && -s $b ]] && { cmp -s "$a" "$b" && echo "cross.$N: query == stretch" || echo "cross.$N: query != stretch (DIFF)"; }
  done
  for N in 100 415; do
    b=cross.$N.stretch/out.tsv
    for d in util.$N.q500 util.*.$N.q500; do
      a=$d/out.tsv
      [[ -s $a && -s $b ]] && { cmp -s "$a" "$b" && echo "$d == cross.$N.stretch" || echo "$d != cross.$N.stretch (DIFF)"; }
    done
    [[ -s util.$N.q1k/out.tsv ]] && for d in util.*.$N.q1k; do
      [[ -s $d/out.tsv ]] && { cmp -s "$d/out.tsv" util.$N.q1k/out.tsv && echo "$d == util.$N.q1k" || echo "$d != util.$N.q1k (DIFF)"; }
    done
  done
  # utilisation (user + sys) / (T x wall) of every stretch-major cell
  echo
  awk -F'\t' -v T="$T" 'NR > 1 && $1 ~ /^(util|cross\.[0-9]+\.stretch|huge|stock)/ {
      n = split($2, p, ":"); w = 0; for (i = 1; i <= n; i++) w = w * 60 + p[i]
      u = ($3 + $4) / (T * w)
      pass = ""; if (match($9, /stretch pass [0-9.]+ s( cpu [0-9.]+ s use [0-9.]+)?/)) pass = substr($9, RSTART, RLENGTH)
      parts = ""; if (match($9, /stretch parts [0-9]+ setups [0-9]+ stretches [0-9]+/)) parts = substr($9, RSTART, RLENGTH)
      printf "%-20s wall %9.1f s  util %5.1f%%  %s; %s\n", $1, w, 100 * u, parts, pass }' results.tsv
  for m in fault pread populate; do
    a=huge.$m/out.tsv; b=cross.415.stretch/out.tsv
    [[ -s $a && -s $b ]] && { cmp -s "$a" "$b" && echo "huge.$m == cross.415.stretch" || echo "huge.$m != cross.415.stretch (DIFF)"; }
  done
  # stock vs blast-rs (default mode: may differ by design)
  for d in stock.*.q*; do
    [[ -d $d ]] || continue
    N=${d#stock.}; N=${N%%.*}; q=${d##*.}
    b=cross.$N.stretch/out.tsv; [[ $q == q1k ]] && b=util.nb.$N.q1k/out.tsv
    [[ $q == q500 && $N == 415 && -s util.nb.415.q500/out.tsv ]] && b=util.nb.415.q500/out.tsv
    if [[ -s $d/out.tsv && -s $b ]]; then
      if cmp -s "$d/out.tsv" "$b"; then r=identical; else r="differs (blast-rs default mode)"; fi
      echo "$d: stock rows $(wc -l < "$d/out.tsv"), blast-rs rows $(wc -l < "$b") ($(dirname "$b")): $r"
    else
      echo "$d: no output (see results.tsv exit/wall: a kill or timeout is a result)"
    fi
  done
  exit 0
fi

# drop a database's .nsq/.nhr pages from the page cache (clean pages, no root)
evict() {
  "$BT_PY" - "$@" <<'PY'
import os, sys, glob
for nal in sys.argv[1:]:
    for line in open(nal):
        if line.startswith("DBLIST"):
            for v in line.split()[1:]:
                for p in glob.glob(v + ".n[sh][qr]"):
                    fd = os.open(p, os.O_RDONLY)
                    os.posix_fadvise(fd, 0, 0, os.POSIX_FADV_DONTNEED)
                    os.close(fd)
PY
}

# run <cell> <bin> <db alias> <query> <task> <limit> [env...]
run() {
  local cell=$1 bin=$2 db=$3 q=$4 task=$5 limit=$6
  shift 6
  mkdir -p "$cell" && pushd "$cell" > /dev/null || return
  rm -f out.tsv out.tsv.parquet time.txt err.txt
  env BLAST_RS_TIMING=1 "$@" /usr/bin/time -v -o time.txt timeout "$limit" "$bin" -task "$task" -query "$q" \
    -db "$db" -outfmt "6 std" -num_threads "$T" -out out.tsv 2> err.txt
  local ex=$?

  g() { grep -m1 "$1" time.txt | awk -F': ' '{print $2}'; }
  local wall user sys rss maj min
  wall=$(g 'Elapsed (wall'); user=$(g 'User time'); sys=$(g 'System time'); rss=$(g 'Maximum resident')
  maj=$(g 'Major'); min=$(g 'Minor')
  local extra
  extra=$(grep -hoE 'timing (db .*|touch [0-9.]+ s|stretch parts .*|stretch setups .*|stretch pass [0-9.]+ s( cpu [0-9.]+ s use [0-9.]+)?|stretch end .*|peak rss +[0-9.]+ MB)' err.txt | tr '\n' '; ')
  popd > /dev/null
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$cell" "$wall" "$user" "$sys" "$rss" "$maj" "$min" "$ex" "$extra" \
    >> results.tsv
}

[[ -s results.tsv ]] || printf 'cell\twall\tuser\tsys\tmaxrss_kb\tmajflt\tminflt\texit\ttiming\n' > results.tsv
echo "node $(hostname) job ${SLURM_JOB_ID:-} threads $T $(grep MemAvailable /proc/meminfo)" >> results.tsv.log

CELLS=${CELLS:-cold cross huge}
if [[ $CELLS == *cold* ]]; then
  evict aliases/cold_old.nal
  run cold.old "$OLD" "$W/aliases/cold_old" "$W/q/rand200k.fa" megablast 2h
  for m in fault willneed pread populate; do
    evict aliases/cold_q.$m.nal
    run cold.q.$m "$NEW" "$W/aliases/cold_q.$m" "$W/q/rand200k.fa" megablast 2h BLAST_RS_DB_ORDER=query BLAST_RS_DB_READ=$m
    evict aliases/cold_s.$m.nal
    run cold.s.$m "$NEW" "$W/aliases/cold_s.$m" "$W/q/rand200k.fa" megablast 2h BLAST_RS_DB_ORDER=stretch BLAST_RS_DB_READ=$m
  done
fi
if [[ $CELLS == *cross* ]]; then
  for N in ${CROSS_N:-1 10 50 100 415}; do
    # query-major only where the db is at most the budget (its failure past
    # it, thrash then the kill at the budget, is measured: 2026-11-26)
    dflt="stretch query"; (( N > 10 )) && dflt=stretch
    for order in ${ORDERS:-$dflt}; do
      run cross.$N.$order "$NEW" "$W/aliases/nt_$N" "$W/q/16s500.fa" megablast "${CROSS_LIMIT:-3h}" BLAST_RS_DB_ORDER=$order
    done
  done
fi
if [[ $CELLS == *huge* ]]; then
  for m in ${HUGE_METHODS:-fault pread populate}; do
    run huge.$m "$NEW" "$W/aliases/nt_415" "$W/q/16s500.fa" megablast "${CROSS_LIMIT:-3h}" BLAST_RS_DB_ORDER=stretch BLAST_RS_DB_READ=$m
  done
fi
if [[ $CELLS == *util* ]]; then
  for N in ${UTIL_N:-100 415}; do
    for qn in ${UTIL_Q:-500 1k}; do
      case $qn in
        500) qf=$W/q/16s500.fa ;;
        1k) qf=$BT_DATA/q/ncbi16s_recs.1k.fa ;;
        *) echo "UTIL_Q: 500 or 1k" >&2; continue ;;
      esac
      run util${UTIL_TAG:+.$UTIL_TAG}.$N.q$qn "$NEW" "$W/aliases/nt_$N" "$qf" megablast "${UTIL_LIMIT:-4h}" BLAST_RS_DB_ORDER=stretch
    done
  done
fi
if [[ $CELLS == *stock* ]]; then
  for N in ${STOCK_N:-1 10 50 100 415}; do
    for qn in ${STOCK_Q:-500}; do
      case $qn in
        500) qf=$W/q/16s500.fa ;;
        1k) qf=$BT_DATA/q/ncbi16s_recs.1k.fa ;;
        *) echo "STOCK_Q: 500 or 1k" >&2; continue ;;
      esac
      run stock.$N.q$qn "$BT_STOCK_BIN/blastn" "$W/aliases/nt_$N" "$qf" megablast "${STOCK_LIMIT:-6h}"
    done
  done
fi
echo done >> results.tsv.log
