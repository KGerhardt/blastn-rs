#!/usr/bin/env bash
# frontend.sh: the blastn front-end gate (M0.6). Runs every case of
# frontend.tsv (complete command lines, see gen_frontend.py) through a
# program, writing <id>.rc / .err / .dg, and compares two runs.
#
#   frontend.sh run <label> <blastn>   results in $OUT/<label>
#   frontend.sh cmp <blast label> <ours label>
#   frontend.sh                        run "fb" (blastn.digest) and "fo"
#                                      (blast-rs), then compare
#
# Environment: CASES (default frontend.tsv; rmblastn_cases.tsv for the
# rmblastn program), CORPUS (default ~/rmfast-work/blastn-corpus), OUT (default
# ~/rmfast-work/blastn-conformance), JOBS (default 8), FILTER (regex on the
# case line). The instrumented BLAST writes its O lines through RMB_DIGEST,
# blast-rs through BLAST_RS_DIGEST; both are set per case.
set -euo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
export CORPUS=${CORPUS:-$HOME/rmfast-work/blastn-corpus}
OUT=${OUT:-$HOME/rmfast-work/blastn-conformance}
JOBS=${JOBS:-8}
CASES=${CASES:-$HERE/cases/frontend.tsv}
# blastn -task rmblastn follows RMBlast's rmblastn program (BLAST's blastn
# has no -matrix and dies on its 0/0 scores): a deliberate departure
# a missing -gilist/-seqidlist file: stock dies with an uncaught exception
# (exit 255); blast-rs reports a database error naming the file (exit 2)
# -window_masker_taxid with no counts file: stock accepts the options and dies
# at search time (engine error); blast-rs refuses up front (docs/decisions.md)
if [[ $(basename "$CASES") == frontend.tsv ]]; then export DEPARTURES=${DEPARTURES:--task rmblastn|-window_masker_taxid 9606|-gilist x$}; fi
DIGEST_BLAST=$HOME/rmfast-work/tools/rmblast-src/blastn.digest
OURS=${OURS:-$HOME/rmfast-work/build/blast_rs-target/release/blastn}

one() {  # <program> <result dir> <case line>
  local prog=$1 res=$2 line=$3 id args a
  id=${line%%$'\t'*}
  args=${line#*$'\t'}
  local -a cmd=("$prog")
  read -r -a parts <<< "$args"
  for a in "${parts[@]}"; do a=${a//\{C\}/$CORPUS}; cmd+=("${a//\\x20/ }"); done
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
