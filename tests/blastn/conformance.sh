#!/usr/bin/env bash
# conformance.sh: run blastn programs over the option matrix and compare
# their results case by case.
#
#   conformance.sh run <label> <blastn>   run every case, results in $OUT/<label>
#   conformance.sh cmp <labelA> <labelB>  compare two runs (exit 1 on any difference)
#   conformance.sh [<blastnA> <blastnB>]  run both as "a" and "b", then compare;
#                                         default: stock NCBI 2.17.0 vs RMBlast's blastn
#
# Environment: CORPUS (default ~/rmfast-work/blastn-corpus), OUT (default
# ~/rmfast-work/blastn-conformance), MATRIX (default matrix.tsv beside this
# script), JOBS (parallel cases, default 8), FILTER (regex on the matrix
# line, e.g. 'megablast|dust'), TIMEOUT (seconds per case, default 900),
# DIGEST (1: each case also writes <id>.dg, the RMB_DIGEST stage digests),
# NORMALIZE_VERSION (1: ignore the version in outfmt 7's "# BLASTN x" line).
#
# A case matches when stdout is byte-identical, the exit status is the same,
# and the stderr class is the same: "error" (non-zero exit), "warning"
# (exit 0, something on stderr) or "ok". Exact stderr text is compared too,
# and reported, but is not part of the verdict (BLAST's message wording is
# not a goal for blast-rs).
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export CORPUS=${CORPUS:-$HOME/rmfast-work/blastn-corpus}
OUT=${OUT:-$HOME/rmfast-work/blastn-conformance}
MATRIX=${MATRIX:-$HERE/matrix.tsv}
JOBS=${JOBS:-8}
STOCK=$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/blastn
RMB=$HOME/rmfast-work/tools/rmblast-2.17.1/bin/blastn

cases() { grep -v '^#' "$MATRIX" | grep -E "${FILTER:-.}" || true; }

run() {
  local label=$1 prog=$2 res=$OUT/$1
  mkdir -p "$res"
  echo "$prog" > "$res/PROGRAM"
  local n; n=$(cases | wc -l)
  echo "run $label: $n cases, $JOBS at a time ($prog)" >&2
  cases | tr '\n' '\0' | xargs -0 -P "$JOBS" -n 1 "$HERE/run_case.sh" "$prog" "$res"
}

stderr_class() {  # <result dir> <id>
  local rc; read -r rc _ < "$1/$2.rc"
  if [[ $rc != 0 ]]; then echo "error($rc)"; elif [[ -s $1/$2.err ]]; then echo warning; else echo ok; fi
}

norm() {  # <file>: stdout as compared
  if [[ ${NORMALIZE_VERSION:-1} == 1 ]]; then sed 's/^# BLASTN [0-9.]*+$/# BLASTN <version>/' "$1"; else cat "$1"; fi
}

cmp_runs() {
  local a=$OUT/$1 b=$OUT/$2 report=$OUT/cmp_$1_$2.tsv
  local same=0 diff=0 missing=0 errsame=0 stderrdiff=0
  : > "$report"
  while IFS=$'\x1f' read -r id task query target outfmt args tag; do
    if [[ ! -f $a/$id.rc || ! -f $b/$id.rc ]]; then
      missing=$((missing + 1)); printf '%s\tmissing\n' "$id" >> "$report"; continue
    fi
    local ca cb; ca=$(stderr_class "$a" "$id"); cb=$(stderr_class "$b" "$id")
    local ok=1 why=""
    if [[ $ca != "$cb" ]]; then ok=0; why="class $ca vs $cb"; fi
    if ! cmp -s <(norm "$a/$id.out") <(norm "$b/$id.out"); then
      ok=0
      local na nb; na=$(wc -l < "$a/$id.out"); nb=$(wc -l < "$b/$id.out")
      why="${why:+$why; }stdout differs ($na vs $nb lines)"
    fi
    if ! cmp -s "$a/$id.err" "$b/$id.err"; then stderrdiff=$((stderrdiff + 1)); fi
    if [[ $ok == 1 ]]; then
      same=$((same + 1)); [[ $ca == error* ]] && errsame=$((errsame + 1))
      printf '%s\tsame\t%s\t%s\n' "$id" "$ca" "$tag" >> "$report"
    else
      diff=$((diff + 1))
      printf '%s\tDIFF\t%s\t%s\n' "$id" "$why" "$tag" >> "$report"
      echo "== $id [$task $query $target $args] ($tag): $why"
      diff <(norm "$a/$id.out") <(norm "$b/$id.out") | head -4 | cut -c1-300 || true
      if [[ $ca != "$cb" ]]; then head -c 300 "$a/$id.err"; head -c 300 "$b/$id.err"; fi
    fi
  done < <(cases | tr '\t' '\037')
  echo "summary $1 vs $2: $same same ($errsame of them refused by both), $diff different, $missing missing;" \
       "stderr text differs in $stderrdiff cases; per-case report: $report"
  [[ $diff == 0 && $missing == 0 ]]
}

case ${1:-} in
  run) run "$2" "$3" ;;
  cmp) cmp_runs "$2" "$3" ;;
  *)   run a "${1:-$STOCK}"; run b "${2:-$RMB}"; cmp_runs a b ;;
esac
