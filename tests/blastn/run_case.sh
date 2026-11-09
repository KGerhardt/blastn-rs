#!/usr/bin/env bash
# run_case.sh <blastn> <result dir> <matrix line>: one conformance case.
# Writes <id>.out (stdout), <id>.err (stderr), <id>.rc (exit status and
# seconds) and <id>.cmd (the command line, one argument per line).
# With DIGEST=1, also <id>.dg: the RMB_DIGEST stage digests (needs an
# instrumented build, e.g. ~/rmfast-work/tools/rmblast-src/blastn.digest).
set -uo pipefail
PROG=$1 RES=$2 LINE=$3
C=${CORPUS:-$HOME/rmfast-work/blastn-corpus}
COLS="qseqid qgi qacc qaccver qlen sseqid sallseqid sgi sallgi sacc saccver sallacc slen qstart qend sstart send qseq sseq evalue bitscore score length pident nident mismatch positive gapopen gaps ppos frames qframe sframe btop stitle salltitles sstrand qcovs qcovhsp qcovus"
# tabs to a non-whitespace separator: read would merge empty tab fields
IFS=$'\x1f' read -r id task query target outfmt args tag <<< "${LINE//$'\t'/$'\x1f'}"
cmd=("$PROG" -task "$task" -query "$C/$query")
case $target in
  db:*)      cmd+=(-db "$C/${target#db:}") ;;
  subject:*) cmd+=(-subject "$C/${target#subject:}") ;;
esac
cmd+=(-outfmt "$outfmt $COLS" -num_threads 1)
if [[ -n ${args:-} ]]; then
  read -r -a extra <<< "$args"
  for a in "${extra[@]}"; do cmd+=("${a//\\x20/ }"); done
fi
printf '%s\n' "${cmd[@]}" > "$RES/$id.cmd"
if [[ ${DIGEST:-0} == 1 ]]; then
  : > "$RES/$id.dg"   # both programs append: start empty
  export RMB_DIGEST=$RES/$id.dg BLAST_RS_DIGEST=$RES/$id.dg
fi
t0=$(date +%s%N)
timeout "${TIMEOUT:-900}" "${cmd[@]}" > "$RES/$id.out" 2> "$RES/$id.err"
rc=$?
t1=$(date +%s%N)
ms=$(( (t1 - t0) / 1000000 ))
printf '%s %d.%03d\n' "$rc" $((ms / 1000)) $((ms % 1000)) > "$RES/$id.rc"
