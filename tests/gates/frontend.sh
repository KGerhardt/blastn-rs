#!/usr/bin/env bash
# frontend.sh: compares blastn option handling. Runs every command line in
# frontend.tsv (see gen_frontend.py) through a program, writing
# <id>.rc / .err / .dg, and compares two runs.
#
#   frontend.sh run <label> <blastn>   results in $OUT/<label>
#   frontend.sh cmp <blast label> <ours label>
#   frontend.sh                        run instrumented BLAST and blast-rs,
#                                      then compare
#
# Environment: BLASTN_RS_TESTDATA, CASES (rmblastn_cases.tsv for rmblastn),
# CORPUS, OUT, JOBS, FILTER (regex on the case line). Instrumented BLAST
# writes digests through RMB_DIGEST and blast-rs through BLAST_RS_DIGEST.
# In a case, {C} stands for $CORPUS and {T} for $BLASTN_RS_TESTDATA.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
TD=${BLASTN_RS_TESTDATA:?set BLASTN_RS_TESTDATA (see tests/oracle/README.md)}
export CORPUS=${CORPUS:-$TD/blastn-corpus}
OUT=${OUT:-$TD/blastn-conformance}
JOBS=${JOBS:-8}
CASES=${CASES:-$HERE/cases/frontend.tsv}
# Known departures from stock blastn:
# -task rmblastn follows RMBlast; stock blastn has no -matrix and dies on 0/0
# scores. A missing -gilist/-seqidlist file makes stock die with an uncaught
# exception; blast-rs reports a database error. -window_masker_taxid without
# a counts file fails at search time in stock and up front in blast-rs.
if [[ $(basename "$CASES") == frontend.tsv ]]; then export DEPARTURES=${DEPARTURES:--task rmblastn|-window_masker_taxid 9606|-gilist x$}; fi
DIGEST_BLAST=$TD/tools/rmblast-src/blastn.digest
OURS=${OURS:-$TD/build/blast_rs-target/release/blastn}

one() {  # <program> <result dir> <case line>
  local prog=$1 res=$2 line=$3 id args a
  id=${line%%$'\t'*}
  args=${line#*$'\t'}
  local -a cmd=("$prog")
  read -r -a parts <<< "$args"
  for a in "${parts[@]}"; do a=${a//\{C\}/$CORPUS}; a=${a//\{T\}/$BLASTN_RS_TESTDATA}; cmd+=("${a//\\x20/ }"); done
  : > "$res/$id.dg"
  RMB_DIGEST=$res/$id.dg BLAST_RS_DIGEST=$res/$id.dg timeout 300 "${cmd[@]}" > /dev/null 2> "$res/$id.err" < /dev/null
  echo $? > "$res/$id.rc"
}
export -f one

run() {
  local res=$OUT/$1
  mkdir -p "$res"
  grep -v '^#' "$CASES" | grep -E "${FILTER:-.}" | tr '\n' '\0' |
    xargs -0 -P "$JOBS" -I{} bash -c 'one "$0" "$1" "$2"' "$2" "$res" {}
}

case ${1:-} in
  run) run "$2" "$3" ;;
  cmp) python3 -I "$HERE/frontend_cmp.py" "$CASES" "$OUT/$2" "$OUT/$3" ;;
  *)   run fb "$DIGEST_BLAST"; run fo "$OURS"; python3 -I "$HERE/frontend_cmp.py" "$CASES" "$OUT/fb" "$OUT/fo" ;;
esac
