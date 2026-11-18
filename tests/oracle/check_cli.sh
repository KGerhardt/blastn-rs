#!/bin/bash
# check_cli.sh <run> <out.tsv>: every captured rmblastn call of <run> replayed
# through blast-rs's rmblastn binary exactly as RepeatMasker invoked it (its
# arguments, BLASTMAT; the query from the blob store), stdout compared byte
# for byte with rmblastn's captured output (.out.zst).
#
# Environment: ORACLE (the captured runs' working directory, default
# ~/rmfast-work/oracle/blastprof: the calls' -db paths are relative to it),
# RMBLASTN (default $BLAST_RS_BIN/rmblastn, BLAST_RS_BIN default
# ~/rmfast-work/build/blast_rs-target/release).
run=$1; out=$(realpath -m "$2")
B=${RMBLASTN:-${BLAST_RS_BIN:-$HOME/rmfast-work/build/blast_rs-target/release}/rmblastn}
E=$HOME/rmfast-work/runs/$run/oracle/engine
cd "${ORACLE:-$HOME/rmfast-work/oracle/blastprof}" || exit 2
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
