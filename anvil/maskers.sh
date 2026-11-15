#!/bin/bash
# Maskers (anvil_tests.md §3): do the new maskers work, and where do they help.
# Truth set: RepeatMasker's annotation of the whole gator (rm_edta_lib .out;
# Simple_repeat, Low_complexity, Satellite). Genome: the EDTA .mod genome
# of that run (its coordinates), not the dataset's NCBI assembly.
#
#   bash maskers.sh submit        sbatch: m1 (16 cores), then m2 (one job per
#                                 masker, 32 cores) and eval after them
#   bash maskers.sh local         everything here, in order, at 2 threads (dry run)
#   bash maskers.sh m1 | m2 NAME | eval     the job bodies
#
# M1 coverage: blast-rs masking alone on the genome as queries, per masker
# (dust, sdust, longdust, tantan, dust+longdust; dust also -warts-and-all),
# and stock dustmasker as DUST's reference: masked bases vs the truth set.
# blast-rs has no masking-only mode: `-mask-out FILE` writes the final masks
# as BED before the search, and BLAST_RS_DIGEST=/dev/null (the front-end
# gate's switch) makes blastn exit right after them (exit status 1 by
# design), so no search runs. Timing and RSS cover reading the genome and
# masking it.
# M2 search quality: the TE workload (workloads.tsv M2_WID, default w01i: EDTA
# subset, blastn) against a database of the .mod genome, once per masker
# (stock -dust yes first = baseline; blast-rs -dust no, dust, sdust,
# longdust, tantan, dust+longdust): artefact hits (subject >= 50% in the
# truth set) and family hits (subject >= 50% in RM's annotation of the
# query's own family).

set -euo pipefail
BT_HOME=${BT_HOME:-/anvil/scratch/x-gerhardt/blastrs}
[[ ${1:-} == local ]] && export BT_LOCAL=1
[[ -f $BT_HOME/bt_env.sh ]] || BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
M=$BT_WORK/maskers
mkdir -p "$M"/{m1,m2,db}
T=${MASK_T:-${SLURM_CPUS_PER_TASK:-2}}
M2_WID=${M2_WID:-w01i}
M1_ALGOS=(dust sdust longdust tantan dust,longdust)
M2_RUNS=(stock_dust nodust dust sdust longdust tantan dust+longdust)
tv() { /usr/bin/time -v -o "$1" "${@:2}"; }

m2_query() {
  local WL=${BT_WORKLOADS:-$BT_HOME/workloads.tsv} row case q
  if [[ -n ${BT_M2_QUERY:-} ]]; then echo "$BT_M2_QUERY"; return; fi
  row=$(awk -F'\t' -v w="$M2_WID" '$1==w' "$WL"); case=$(cut -f2 <<< "$row"); q=$(cut -f3 <<< "$row")
  [[ $q == - ]] && q=$(awk -F'\t' -v c="$case" '$1==c{print $5}' "$BT_DATA/cases.tsv")
  echo "$BT_DATA/$q"
}

do_m1() {
  bt_need "$BT_GENOME" "$BT_BRS_BIN/blastn" "$BT_STOCK_BIN/dustmasker" "$BT_STOCK_BIN/makeblastdb" || exit 1
  echo "[$(date)] genome $BT_GENOME, $T threads"
  [[ -s $M/genome.lengths ]] || python3 "$BT_HOME/masker_eval.py" lengths "$BT_GENOME" "$M/genome.lengths"
  # the truth set must name the genome's sequences (a .out from another assembly would score nothing)
  nmatch=$(awk 'NR==FNR{g[$1]=1; next} FNR>3 && ($5 in g){n++} END{print n+0}' "$M/genome.lengths" "$BT_RM_OUT")
  if [[ $nmatch == 0 ]]; then
    echo "ERROR: no row of $BT_RM_OUT names a sequence of $BT_GENOME (different assembly or renamed); M1/M2 would score nothing" >&2; exit 1
  fi
  echo "truth set: $nmatch rows of $BT_RM_OUT on the genome's sequences"
  # the .mod genome's database for M2 (stock makeblastdb, timed)
  if [[ ! -f $M/db/.ok ]]; then
    tv "$M/db/makeblastdb.time" "$BT_STOCK_BIN/makeblastdb" -dbtype nucl -in "$BT_GENOME" -out "$M/db/gator_mod" > "$M/db/makeblastdb.log"
    touch "$M/db/.ok"
  fi
  printf '>tiny\nACGTACGTAAACCCGGGTTT\n' > "$M/tiny.fa"
  for a in "${M1_ALGOS[@]}" dust_warts; do
    algo=${a%_warts}; extra=(); [[ $a == *_warts ]] && extra=(-warts-and-all)
    echo "[$(date)] m1 $a"
    rc=0
    BLAST_RS_DIGEST=/dev/null tv "$M/m1/$a.time" $BT_NICE "$BT_BRS_BIN/blastn" -query "$BT_GENOME" -subject "$M/tiny.fa" \
      -mask-algo "$algo" -mask-out "$M/m1/$a.bed.tmp" "${extra[@]}" 2> "$M/m1/$a.err" || rc=$?
    # exit 1 = the digest switch's stop after the masks (expected); anything printed is an error
    if [[ $rc != 1 || -s $M/m1/$a.err ]]; then echo "  m1 $a FAILED (exit $rc):"; cat "$M/m1/$a.err"; continue; fi
    mv "$M/m1/$a.bed.tmp" "$M/m1/$a.bed"
    grep -E 'Elapsed|Maximum res' "$M/m1/$a.time" | sed 's/^\s*/  /'
  done
  echo "[$(date)] m1 dustmasker (stock, one thread)"
  tv "$M/m1/dustmasker.time" $BT_NICE "$BT_STOCK_BIN/dustmasker" -in "$BT_GENOME" -outfmt interval -out "$M/m1/dustmasker.txt"
  # interval: ">id" then "start - end" (0-based, inclusive) -> BED
  awk '/^>/{n=substr($1,2); next} {print n"\t"$1"\t"$3+1}' "$M/m1/dustmasker.txt" > "$M/m1/dustmasker.bed"
  for v in dust dust_warts; do
    if cmp -s "$M/m1/dustmasker.bed" "$M/m1/$v.bed"; then echo "  dustmasker == blast-rs $v (byte-identical BED)"
    else
      # sort and comm in one collation (C), or comm misreads the order
      n=$(LC_ALL=C comm -3 <(LC_ALL=C sort "$M/m1/dustmasker.bed") <(LC_ALL=C sort "$M/m1/$v.bed") | wc -l)
      if (( n == 0 )); then echo "  dustmasker vs blast-rs $v: same intervals, different order"
      else echo "  dustmasker vs blast-rs $v: $n differing intervals (in one file only)"; fi
    fi
  done
}

do_m2() {
  local name=$1 q; q=$(m2_query)
  bt_need "$q" "$M/db/.ok" || { echo "run m1 first (it builds the .mod database)" >&2; exit 1; }
  local db=$M/db/gator_mod exe=$BT_BRS_BIN/blastn opts=()
  case $name in
    stock_dust) exe=$BT_STOCK_BIN/blastn; opts=(-dust yes) ;;
    nodust) opts=(-dust no) ;;
    dust) opts=(-mask-algo dust) ;;
    sdust) opts=(-mask-algo sdust) ;;
    longdust) opts=(-mask-algo longdust) ;;
    tantan) opts=(-mask-algo tantan) ;;
    dust+longdust) opts=(-mask-algo dust,longdust) ;;
    *) echo "unknown m2 run $name" >&2; exit 2 ;;
  esac
  cat "$db".n* > /dev/null
  echo "[$(date)] m2 $name: $(grep -c '>' "$q") queries, $T threads"
  tv "$M/m2/$name.time" $BT_NICE "$exe" -task blastn -query "$q" -db "$db" -outfmt 6 -num_threads "$T" "${opts[@]}" \
    -out "$M/m2/$name.tsv.tmp" 2> "$M/m2/$name.err"
  mv "$M/m2/$name.tsv.tmp" "$M/m2/$name.tsv"
  grep -E 'Elapsed|Maximum res' "$M/m2/$name.time" | sed 's/^\s*/  /'
}

do_eval() {
  bt_need "$BT_RM_OUT" "$M/genome.lengths" || exit 1
  local s1=() s2=() a
  for a in dustmasker "${M1_ALGOS[@]}" dust_warts; do s1+=("$a=$M/m1/$a.bed:$M/m1/$a.time"); done
  for a in "${M2_RUNS[@]}"; do s2+=("$a=$M/m2/$a.tsv:$M/m2/$a.time"); done
  {
    echo "## M1 coverage (genome $BT_GENOME; truth $BT_RM_OUT)"
    python3 "$BT_HOME/masker_eval.py" m1 --lengths "$M/genome.lengths" --rm-out "$BT_RM_OUT" "${s1[@]}"
    echo
    echo "## M2 search quality (query $(m2_query); first row = baseline)"
    python3 "$BT_HOME/masker_eval.py" m2 --rm-out "$BT_RM_OUT" "${s2[@]}"
  } | tee "$BT_RES/maskers.txt"
}

case ${1:-} in
  m1) do_m1 ;;
  m2) do_m2 "${2:?m2 NAME}" ;;
  eval) do_eval ;;
  local)
    do_m1
    for a in "${M2_RUNS[@]}"; do do_m2 "$a"; done
    do_eval ;;
  submit)
    S=(--account=bio250178 --partition=shared --nodes=1 --ntasks=1 --export=ALL,BT_HOME="$BT_HOME"
       --output="$BT_LOGS/%x_%j.out" --error="$BT_LOGS/%x_%j.err")
    j1=$(sbatch --parsable "${S[@]}" --job-name=bt_mask_m1 --cpus-per-task=16 --time=${M1_TIME:-12:00:00} \
         --wrap="bash $BT_HOME/maskers.sh m1")
    deps=()
    for a in "${M2_RUNS[@]}"; do
      deps+=("$(sbatch --parsable "${S[@]}" --dependency=afterok:$j1 --job-name="bt_mask_m2_$a" --cpus-per-task=32 \
                --time=${M2_TIME:-12:00:00} --wrap="bash $BT_HOME/maskers.sh m2 $a")")
    done
    sbatch "${S[@]}" --dependency=afterany:$(IFS=:; echo "${deps[*]}") --job-name=bt_mask_eval --cpus-per-task=8 \
      --time=4:00:00 --wrap="bash $BT_HOME/maskers.sh eval"
    echo "submitted m1 ($j1), ${#deps[@]} m2 jobs, eval" ;;
  *) sed -n '2,30p' "$0"; exit 2 ;;
esac
