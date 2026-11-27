#!/bin/bash
# check_cli.sh <run> <out.tsv>
# Replays every captured rmblastn call of <run> through blast-rs's rmblastn
# with the original arguments and BLASTMAT, and compares stdout with the
# captured RMBlast output.
#
# ORACLE is the directory the captured -db paths are relative to. RMBLASTN
# or BLAST_RS_BIN selects the binary.
run=$1; out=$(realpath -m "$2")
TD=${BLASTN_RS_TESTDATA:?set BLASTN_RS_TESTDATA (see tests/oracle/README.md)}
B=${RMBLASTN:-${BLAST_RS_BIN:-$TD/build/blast_rs-target/release}/rmblastn}
E=$TD/runs/$run/oracle/engine
cd "${ORACLE:-$TD/oracle/blastprof}" || exit 2
tmp=$(mktemp -d)
trap 'rm -rf "$tmp"' EXIT
: > "$out"
for m in $E/rmblastn/*.meta; do
  c=$(basename $m .meta); [ -f $E/rmblastn/$c.out.zst ] || continue
  mapfile -t args < <(awk -F'\t' '$1=="arg"{print $2}' $m)
  sha=$(grep '^query_sha1' $m | cut -f2); mat=$(grep '^BLASTMAT' $m | cut -f2)
  for i in "${!args[@]}"; do
    [ "${args[$i]}" = -query ] && args[$((i+1))]=$E/blobs/$sha
    [ "${args[$i]}" = -db ] && [ "$(basename ${args[$((i+1))]})" = edta_gator.fa ] && args[$((i+1))]=db/edta_gator.fa
  done
  BLASTMAT=$mat $B "${args[@]}" > "$tmp/out.tsv" 2> "$tmp/err"; rc=$?
  if zstd -dcq $E/rmblastn/$c.out.zst | cmp -s - "$tmp/out.tsv"; then r=identical; else r=DIFFER; fi
  printf '%s\trc=%s\t%s\t%s rows\t%s\n' $c $rc $r $(wc -l < "$tmp/out.tsv") "$(head -c 200 "$tmp/err" | tr '\n' ' ')" >> "$out"
done
