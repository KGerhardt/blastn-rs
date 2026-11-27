#!/bin/bash
# pairwise.sh <bin-dir>
# Compares stock `blastn -outfmt 0` with `blastres view -outfmt 0` of the
# results file blast-rs keeps for the same search. Uses small databases only.
#
# Fixtures come from pairwise_data.py and are built into $DATA when missing.
# Larger local databases (athal, 16S, ambiguity corpus) are used if present.
#
# A case is "<search options>|<stock-only options>|<view options>|<blast-rs
# search options>". Stock runs `blastn <search> <stock-only> -outfmt 0`;
# blast-rs runs `blastn <search> <blast-rs-only> -out x.tsv` and then
# `blastres view x.tsv.parquet -outfmt 0 <view>`. Stock's hit list size is
# max(-num_descriptions, -num_alignments), which tabular output expresses
# as -max_target_seqs.
set -u
B=$(realpath "$1")
W=${BLASTN_RS_TESTDATA:?set BLASTN_RS_TESTDATA (see tests/oracle/README.md)}
STOCK=${STOCK:-$W/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin}
DATA=${DATA:-$W/pairwise/data}
HERE=$(cd "$(dirname "$0")" && pwd)
if [ ! -f "$DATA/pwp.nin" ] || [ ! -f "$DATA/qgap.fa" ]; then
  python3 -I "$HERE/pairwise_data.py" "$DATA" || exit 2
  (cd "$DATA" && "$STOCK/makeblastdb" -in subj.fa -dbtype nucl -out pw -title "pairwise gate subjects" >/dev/null \
     && "$STOCK/makeblastdb" -in subj_ids.fa -dbtype nucl -parse_seqids -out pwp >/dev/null) || exit 2
fi
T=$(mktemp -d "$W/pairwise/gate.XXXX"); trap 'rm -rf $T' EXIT
ok=0; bad=0; failed=0

CASES=(
  "-task megablast -query q.fa -db pw||"
  "-task megablast -query q.fa -db pwp||"
  "-task blastn -query q.fa -db pw||"
  "-task blastn -query q.fa -db pwp||"
  "-task dc-megablast -query qdc.fa -db pw||"
  "-task dc-megablast -query qdc.fa -db pw -ungapped||"
  "-task blastn-short -query qshort.fa -db pw||"
  "-task blastn-short -query qshort.fa -db pwp||"
  "-task megablast -query q.fa -db pw -lcase_masking||"
  "-task blastn -query q.fa -db pw -strand minus||"
  "-task megablast -query q.fa -db pw -strand plus||"
  "-task megablast -query q.fa -db pwp -parse_deflines||"
  "-task megablast -query q.fa -db pw -query_loc 40-360||"
  "-task megablast -query q.fa -db pw -dust no||"
  "-task megablast -query q.fa -db pw -soft_masking false||"
  "-task blastn -query q.fa -db pw -max_target_seqs 2||"
  "-task blastn -query q.fa -db pw -max_target_seqs 1||"
  "-task blastn -query q.fa -db pw|-num_descriptions 1 -num_alignments 500|-num_descriptions 1 -num_alignments 500"
  "-task blastn -query q.fa -db pw|-num_descriptions 500 -num_alignments 1|-num_descriptions 500 -num_alignments 1"
  "-task megablast -query q.fa -db pw|-num_alignments 0|-num_alignments 0"
  "-task megablast -query q.fa -db pw|-num_descriptions 0|-num_descriptions 0|-max_target_seqs 250"
  "-task blastn -query q.fa -db pw -evalue 1e-30 -max_hsps 1||"
  "-task blastn -query qlong.fa -db pw||"
  "-task blastn -query qgap.fa -db pw -xdrop_gap 300 -xdrop_gap_final 400||"
  "-task blastn -query qgap.fa -db pwp -xdrop_gap 300 -xdrop_gap_final 400 -line_length 37||"
  "-task megablast -query q.fa -db pw -line_length 100||"
  "-task megablast -query qlong.fa -db pwp -word_size 16||"
  "-task blastn -query q.fa -db pw|-num_descriptions 3 -num_alignments 2|-num_descriptions 3 -num_alignments 2|-max_target_seqs 3"
)
A=$W/datasets/small/db
if [ -f "$A/athal/athal.nin" ] && [ -f "$W/alnout/q10.fa" ]; then
  CASES+=("-task megablast -query $W/alnout/q10.fa -db $A/athal/athal|-num_alignments 3|-num_alignments 3")
fi
if [ -f "$A/ncbi16s/16S_ribosomal_RNA.nin" ]; then
  # Three 16S records, which hit many subjects.
  if [ ! -f "$DATA/q16s.fa" ]; then
    "$STOCK/blastdbcmd" -db "$A/ncbi16s/16S_ribosomal_RNA" -entry all -outfmt '%f' 2>/dev/null \
      | awk '/^>/{n++} n>=1 && n<=3' > "$DATA/q16s.fa"
  fi
  # Records with several definition lines (merged identical sequences).
  if [ ! -f "$DATA/qmulti.fa" ]; then
    "$STOCK/blastdbcmd" -db "$A/ncbi16s/16S_ribosomal_RNA" -entry all -outfmt '%f' -ctrl_a 2>/dev/null \
      | awk 'BEGIN{RS=">"} /\x01/ {n++; if(n==1||n==150) printf ">%s", $0}' | sed '/^>/s/\x01.*//' > "$DATA/qmulti.fa"
  fi
  CASES+=("-task megablast -query qmulti.fa -db $A/ncbi16s/16S_ribosomal_RNA -max_target_seqs 20||")
  CASES+=("-task megablast -query q16s.fa -db $A/ncbi16s/16S_ribosomal_RNA|-num_descriptions 50 -num_alignments 5|-num_descriptions 50 -num_alignments 5|-max_target_seqs 50")
fi
AMB=$W/blastn-corpus/db_amb
if [ -f "$AMB/amb.nin" ]; then
  CASES+=("-task blastn -query $AMB/ambq.fa -db $AMB/amb||")
  CASES+=("-task megablast -query $AMB/ambq.fa -db $AMB/amb||")
fi

cd "$DATA"
for ci in "${!CASES[@]}"; do
  IFS='|' read -r search stockonly view rsonly <<< "${CASES[$ci]}"
  read -ra sa <<< "$search"; read -ra so <<< "$stockonly"; read -ra vo <<< "$view"; read -ra ro <<< "$rsonly"
  nice "$STOCK/blastn" "${sa[@]}" "${so[@]}" -outfmt 0 > $T/s.txt 2>/dev/null
  if ! nice "$B/blastn" "${sa[@]}" "${ro[@]}" -out $T/x.tsv 2>$T/err \
     || ! "$B/blastres" view $T/x.tsv.parquet -outfmt 0 "${vo[@]}" > $T/v.txt 2>>$T/err; then
    failed=$((failed+1)); echo "FAILED: case $ci: $search | $view: $(head -c 300 $T/err)"; continue
  fi
  if cmp -s $T/s.txt $T/v.txt; then
    ok=$((ok+1))
  else
    bad=$((bad+1)); echo "DIFFER: case $ci: $search | $stockonly"; diff $T/s.txt $T/v.txt | head -${DIFFLINES:-6}
  fi
done
# Must refuse: -outfmt 0 on the search itself, and a report whose hit list
# differs from the run's.
if "$B/blastn" -query q.fa -db pw -outfmt 0 >/dev/null 2>&1; then
  bad=$((bad+1)); echo "DIFFER: blastn -outfmt 0 is not refused"
else ok=$((ok+1)); fi
nice "$B/blastn" -query q.fa -db pw -out $T/x.tsv 2>/dev/null
if "$B/blastres" view $T/x.tsv.parquet -outfmt 0 -num_descriptions 10 >/dev/null 2>&1; then
  bad=$((bad+1)); echo "DIFFER: a report with another hit list is not refused"
else ok=$((ok+1)); fi
echo "pairwise: $ok identical, $bad differ, $failed failed (${#CASES[@]} cases + 2 refusals)"
[ $bad = 0 ] && [ $failed = 0 ]
