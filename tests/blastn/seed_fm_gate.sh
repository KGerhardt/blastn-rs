#!/usr/bin/env bash
# seed_fm_gate.sh: FM-index seeding (src/seed_fm.rs) against blastn.digest.
#
# For every case in seed_fm_cases.tsv: make the query, run the instrumented
# blastn once (digest cached in $OUT/dg), run seed_fm, and require seed
# count + seed_hash identical per word-finder call (subject chunk).
#
# Environment: CORPUS (~/rmfast-work/blastn-corpus), OUT
# (~/rmfast-work/seed-fm-gate), SEED_FM (the seed_fm binary), ORACLE
# (blastn.digest), FILTER (regex on the case line), SEED_FM_ARGS (extra
# seed_fm options, e.g. "--layout chunk").
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
C=${CORPUS:-$HOME/rmfast-work/blastn-corpus}
OUT=${OUT:-$HOME/rmfast-work/seed-fm-gate}
BIN=${SEED_FM:-$HOME/rmfast-work/build/target-seed-fm/release/seed_fm}
ORACLE=${ORACLE:-$HOME/rmfast-work/tools/rmblast-src/blastn.digest}
mkdir -p "$OUT/q" "$OUT/dg" "$OUT/res"
pass=0 fail=0
while IFS=$'\t' read -r id task ws db spec note; do
  [[ -z $id || $id == \#* ]] && continue
  [[ -n ${FILTER:-} && ! "$id $task $ws $db $spec" =~ $FILTER ]] && continue
  q=$OUT/q/$id.fa dg=$OUT/dg/$id.dg
  [[ -s $q ]] || python3 "$HERE/seed_fm_query.py" "$C" "$spec" "$q"
  if [[ ! -s $dg ]]; then
    : > "$dg.tmp"
    t0=$(date +%s%N)
    RMB_DIGEST=$dg.tmp nice "$ORACLE" -task "$task" -word_size "$ws" -query "$q" -db "$C/$db" \
      -dust no -num_threads 1 -outfmt 6 > /dev/null 2> "$OUT/dg/$id.err" || { echo "$id: oracle failed"; continue; }
    t1=$(date +%s%N)
    echo "$(( (t1 - t0) / 1000000 ))" > "$OUT/dg/$id.ms"
    mv "$dg.tmp" "$dg"
  fi
  # shellcheck disable=SC2086
  nice "$BIN" "$C/$db" "$q" "$ws" "$dg" ${SEED_FM_ARGS:-} > "$OUT/res/$id.txt" 2>&1
  rc=$?
  r=$(grep -h '^RESULT' "$OUT/res/$id.txt" | cut -f2-)
  tbl=$(grep -h '^query' "$OUT/res/$id.txt" | cut -f2- | sed 's/^qlen [0-9]*, //')
  printf '%-12s %-13s ws %-3s %-28s %-40s %s\n' "$id" "$task" "$ws" "$db" "$tbl" "${r:-crashed}"
  if [[ $rc == 0 ]]; then pass=$((pass + 1)); else fail=$((fail + 1)); fi
done < "${CASES:-$HERE/seed_fm_cases.tsv}"
echo "seed_fm gate: $pass identical, $fail different"
[[ $fail == 0 ]]
