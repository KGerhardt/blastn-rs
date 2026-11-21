#!/bin/bash
# store.sh <bin-dir> [--quick]: the result-database identity gate
# (docs/plans/output_db.md, Progress). Localized: a few searches, no e2e.
#
# 1. view: `blastn -outfmt "parquet C" -query-table` rendered by `blastres
#    view -outfmt "K C"` equals `blastn -outfmt "K C"` byte for byte (K = 6,
#    7, 10, 20; several column lists C; Arrow and SQLite files too), and SAM /
#    PAF equal `alnconvert` of the direct text (SAM with the query FASTA);
#    qseq/sseq rebuilt from btop and the query file equal the search's, and
#    `-outfmt bb` equals its column list; without -query-table (the
#    default) no queries table is written, -outfmt 6 is the same and -outfmt
#    7 keeps every row (only the comment lines degrade);
# 2. round trip: Parquet -> Arrow -> SQLite -> Parquet is lossless
#    (`blastres compare`);
# 3. import: text (blast-rs's and stock BLAST's) -> `blastres import` ->
#    view in the same format and columns gives the text back;
# 4. text output: the default (the search writes its result database,
#    the text is rendered from it at the end, docs/plans/output_spill.md)
#    equals -stream (text streamed during the run) byte for byte;
# 5. rmblastn: captured RepeatMasker calls (`-outfmt=parquet …` instead of
#    6) viewed back equal RMBlast's captured output; the captured output
#    imported and viewed back equals itself; the binary's text output
#    (final pass, -stream) equals it too.
#
# Environment: STOCK (stock BLAST bin dir, default
# ~/rmfast-work/tools/rmblast-2.17.1/bin), SCRATCH (the dir holding
# g3k.fa and part/q16s.fa; cases needing it are skipped when absent),
# REPLAYS (number of rmblastn calls, default 12).
set -u
B=$(realpath "$1"); QUICK=${2:-}
W=~/rmfast-work; C=$W/blastn-corpus; A=$C/db_amb
STOCK=${STOCK:-$W/tools/rmblast-2.17.1/bin}
SCRATCH=${SCRATCH:-}
T=$(mktemp -d); trap 'rm -rf $T' EXIT
ok=0; bad=0
check() { # check <label> <file-a> <file-b>
  if cmp -s "$2" "$3"; then ok=$((ok+1)); else bad=$((bad+1)); echo "DIFFER: $1"; fi
}

CASES=(
  "-task blastn -query $A/ambq.fa -db $A/amb"
  "-task megablast -query $A/ambq.fa -db $A/amb_dust -db_hard_mask 11"
  "-task dc-megablast -query $A/ambq.fa -db $A/amb -ungapped"
  "-task blastn-short -query $W/plan-prelim-data/q120.fa -db $A/amb"
  "-task megablast -query $C/q/gator_200k.fa -db $C/db_big/zf -num_threads 4"
)
if [ -n "$SCRATCH" ] && [ -f "$SCRATCH/part/q16s.fa" ]; then
  CASES+=("-task megablast -query $SCRATCH/part/q16s.fa -db $C/db16S/16S_ribosomal_RNA -num_threads 4")
  CASES+=("-task blastn -query $SCRATCH/g3k.fa -db $C/db_big/zf -num_threads 4")
fi
COLS=(
  "std nident positive qseq sseq btop"
  "qseqid sseqid qlen slen sstrand evalue bitscore score cigar cigar_eqx ppos frames qframe sframe qcovs qcovhsp qcovus gaps"
  "qaccver saccver qacc sacc qgi sgi sallseqid sallacc sallgi stitle salltitles staxid staxids ssciname scomname sblastname sskingdom sscinames scomnames sblastnames sskingdoms"
  "qseqid sseqid score kdiv cpg_kdiv transi transv cpg_sites perc_sub perc_query_gap perc_db_gap"
)
[ "$QUICK" = --quick ] && CASES=("${CASES[@]:0:2}")

# text runs to stdout keep <query>.vs.<db>.parquet in the working directory
cd $T
for ci in "${!CASES[@]}"; do
  read -ra args <<< "${CASES[$ci]}"
  for k in "${!COLS[@]}"; do
    cols=${COLS[$k]}
    nice "$B/blastn" "${args[@]}" -outfmt "parquet $cols" -query-table -out $T/x.parquet || { bad=$((bad+1)); echo "FAILED: parquet $ci $k"; continue; }
    kinds="6"; [ $k = 0 ] || [ $k = 2 ] && kinds="6 7 10 20"
    for K in $kinds; do
      nice "$B/blastn" "${args[@]}" -outfmt "$K $cols" > $T/t.txt
      nice "$B/blastn" "${args[@]}" -outfmt "$K $cols" -stream -out $T/st.parquet > $T/st.txt
      check "final pass = stream $K case $ci cols $k" $T/t.txt $T/st.txt
      "$B/blastres" view $T/x.parquet -outfmt "$K $cols" > $T/v.txt; check "view $K case $ci cols $k" $T/t.txt $T/v.txt
      # text -> database -> the same text
      "$B/blastres" import $T/t.txt $T/i.parquet -from "$K $cols" && "$B/blastres" view $T/i.parquet -outfmt "$K $cols" > $T/iv.txt
      check "import $K case $ci cols $k" $T/t.txt $T/iv.txt
      # stock BLAST's text
      if [ -x "$STOCK/blastn" ] && [ $k != 3 ]; then
        # (cigar and cigar_eqx are blast-rs columns)
        sc=${cols//cigar_eqx/}; sc=${sc//cigar/}
        nice "$STOCK/blastn" "${args[@]}" -outfmt "$K $sc" > $T/s.txt 2>/dev/null
        "$B/blastres" import $T/s.txt $T/si.sqlite -from "$K $sc" && "$B/blastres" view $T/si.sqlite -outfmt "$K $sc" > $T/sv.txt
        check "stock import $K case $ci cols $k" $T/s.txt $T/sv.txt
      fi
    done
    if [ $k = 0 ]; then
      nice "$B/blastn" "${args[@]}" -outfmt "6 $cols" > $T/t.txt
      for f in arrow sqlite; do
        nice "$B/blastn" "${args[@]}" -outfmt "$f $cols" -query-table -out $T/x.$f
        "$B/blastres" view $T/x.$f -outfmt "6 $cols" > $T/v.txt; check "view $f case $ci" $T/t.txt $T/v.txt
      done
      # the default: no queries table; the same rows
      for f in parquet sqlite; do
        rm -f $T/n.$f $T/n.$f.queries
        nice "$B/blastn" "${args[@]}" -outfmt "$f $cols" -out $T/n.$f
        "$B/blastres" info $T/n.$f | grep -qx "queries_table	no" && [ ! -e $T/n.$f.queries ] && ok=$((ok+1)) \
          || { bad=$((bad+1)); echo "QUERIES TABLE WRITTEN: $f case $ci"; }
        "$B/blastres" view $T/n.$f -outfmt "6 $cols" > $T/v.txt; check "view no-qt $f case $ci" $T/t.txt $T/v.txt
        nice "$B/blastn" "${args[@]}" -outfmt "7 $cols" | grep -v '^#' > $T/t7.txt
        "$B/blastres" view $T/n.$f -outfmt "7 $cols" 2>/dev/null | grep -v '^#' > $T/v7.txt
        check "view 7 rows no-qt $f case $ci" $T/t7.txt $T/v7.txt
      done
      "$B/blastres" convert $T/x.parquet $T/r.arrow && "$B/blastres" convert $T/r.arrow $T/r.sqlite \
        && "$B/blastres" convert $T/r.sqlite $T/r.parquet && "$B/blastres" compare $T/x.parquet $T/r.parquet > $T/d.txt \
        && ok=$((ok+1)) || { bad=$((bad+1)); echo "ROUND TRIP: case $ci"; head -3 $T/d.txt; }
      "$B/blastres" compare $T/x.arrow $T/x.sqlite > /dev/null || true
      # SAM / PAF: the alignment converter on the same columns
      ac="6 qseqid sseqid qlen slen qstart qend sstart send sstrand evalue bitscore score qseq sseq"
      nice "$B/blastn" "${args[@]}" -outfmt "$ac" > $T/a.txt
      # (SAM's SEQ: blastres takes it from the search's recorded query
      # file, alnconvert from --query-fasta)
      qf=""; for ((a = 0; a < ${#args[@]}; a++)); do [ "${args[$a]}" = -query ] && qf=${args[$((a+1))]}; done
      for f in sam paf; do
        qa=(); [ $f = sam ] && [ -n "$qf" ] && qa=(--query-fasta "$qf")
        "$B/alnconvert" --from tabular --fields "$ac" --to $f "${qa[@]}" < $T/a.txt > $T/a.$f 2>/dev/null
        "$B/blastres" view $T/x.parquet -outfmt $f > $T/v.$f; check "view $f case $ci" $T/a.$f $T/v.$f
      done
      # qseq / sseq rebuilt from btop and the query file
      # (docs/plans/alignment_output.md §2): a default store (no qseq,
      # sseq) viewed with them equals the search's own text
      nice "$B/blastn" "${args[@]}" -outfmt "6 std qseq sseq" > $T/q.txt
      nice "$B/blastn" "${args[@]}" -outfmt bb -out $T/bb.txt
      "$B/blastres" view $T/bb.txt.parquet -outfmt "6 std qseq sseq" > $T/qv.txt; check "rebuilt qseq sseq case $ci" $T/q.txt $T/qv.txt
      nice "$B/blastn" "${args[@]}" -outfmt "6 std qlen slen score btop" > $T/bb2.txt; check "bb preset case $ci" $T/bb2.txt $T/bb.txt
      "$B/blastres" view $T/bb.txt.parquet -outfmt bb > $T/bbv.txt; check "view bb case $ci" $T/bb.txt $T/bbv.txt
    fi
  done
done

# rmblastn: captured RepeatMasker calls
E=$W/runs/alu_chr21_1M/oracle/engine
n=0
if [ -d "$E" ]; then
  cd ${ORACLE:-$W/oracle/blastprof}
  for m in $E/rmblastn/*.meta; do
    [ $n -ge ${REPLAYS:-12} ] && break
    c=$(basename $m .meta); [ -f $E/rmblastn/$c.out.zst ] || continue
    n=$((n+1))
    mapfile -t args < <(awk -F'\t' '$1=="arg"{print $2}' $m)
    sha=$(grep '^query_sha1' $m | cut -f2); mat=$(grep '^BLASTMAT' $m | cut -f2)
    cols=""
    for i in "${!args[@]}"; do
      [ "${args[$i]}" = -query ] && args[$((i+1))]=$E/blobs/$sha
      case "${args[$i]}" in -outfmt=6*) cols=${args[$i]#-outfmt=6 }; args[$i]="-outfmt=parquet $cols";; esac
    done
    zstd -dcq $E/rmblastn/$c.out.zst > $T/cap.txt
    # the text output: the final pass and -stream, both = RMBlast's
    text=()
    for a in "${args[@]}"; do case "$a" in -outfmt=parquet*) text+=("-outfmt=6 $cols");; *) text+=("$a");; esac; done
    BLASTMAT=$mat "$B/rmblastn" "${text[@]}" -store $T/rmk.parquet > $T/t.txt
    check "rmblastn final pass $c" $T/cap.txt $T/t.txt
    BLASTMAT=$mat "$B/rmblastn" "${text[@]}" -stream -out $T/rms.parquet > $T/t.txt
    check "rmblastn stream $c" $T/cap.txt $T/t.txt
    BLASTMAT=$mat "$B/rmblastn" "${args[@]}" -out $T/rm.parquet
    "$B/blastres" view $T/rm.parquet -outfmt "6 $cols" > $T/v.txt; check "rmblastn view $c" $T/cap.txt $T/v.txt
    "$B/blastres" import $T/cap.txt $T/ri.arrow -from "6 $cols" && "$B/blastres" view $T/ri.arrow -outfmt "6 $cols" > $T/v.txt
    check "rmblastn import $c" $T/cap.txt $T/v.txt
  done
fi
echo "store gate: $ok identical, $bad differ ($n rmblastn calls)"
[ $bad = 0 ]
