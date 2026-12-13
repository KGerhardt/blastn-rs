#!/usr/bin/env bash
# compare_reference.sh: rerun each patched site on blast-rs from a reference EDTA run's own
# inputs, and diff the outputs against that run's (unpatched EDTA, NCBI BLAST+).
#
#   compare_reference.sh --ref DIR --edta DIR --blast-rs DIR --work DIR [--threads N]
#                        [--repeatmasker DIR] [--genome NAME] [site ...]
#
#   --ref DIR       the files collected from the reference run (README.md, "Reference
#                   comparison"), laid out as in its EDTA directory:
#                     DIR/<genome>                       the genome EDTA ran on (its .mod)
#                     DIR/<genome>.EDTA.raw/TIR/...      DIR/<genome>.EDTA.raw/Helitron/...
#                     DIR/<genome>.EDTA.combine/...      DIR/<genome>.EDTA.final/...
#   --edta DIR      an EDTA copy patched with patch_edta_blastrs.sh (bin/ is used)
#   --blast-rs DIR  directory holding blast-rs blastn and makeblastdb (static builds)
#   --work DIR      scratch directory (inputs are copied here; the reference is never written)
#   --threads N     threads for every step [4]; every step runs under taskset -c 0..N-1
#   --repeatmasker DIR  directory with the RepeatMasker that TE_purifier.pl runs first (the
#                   same one the reference used, or MaskerAide's wrapper); needed for "te"
#   --genome NAME   the genome file name [RICE_GENOME_MSU7.fa.mod]
#   sites           fftir ffhel te cn ltr (default: all whose reference files are present)
#
# Sites and calls are those of EDTA 2.3.5 (EDTA_raw.pl, EDTA_processK.pl, EDTA.pl) with
# their default options. A reference run with other -mindiff_*, --wholeelement etc. needs
# the matching edits below. Exit status: 0 if every compared output is identical.
set -uo pipefail
die() { echo "compare_reference: $*" >&2; exit 2; }
REF="" EDTA="" RS="" WORK="" THREADS=4 RMDIR="" G=RICE_GENOME_MSU7.fa.mod SITES=()
while (( $# )); do
  case "$1" in
    --ref) REF=$(readlink -f "$2"); shift 2 ;;
    --edta) EDTA=$(readlink -f "$2"); shift 2 ;;
    --blast-rs) RS=$(readlink -f "$2"); shift 2 ;;
    --work) WORK=$2; shift 2 ;;
    --threads) THREADS=$2; shift 2 ;;
    --repeatmasker) RMDIR=$(readlink -f "$2"); shift 2 ;;
    --genome) G=$2; shift 2 ;;
    -h|--help) sed -n '2,/^set -uo/p' "$0" | sed '$d' | sed 's/^# \{0,1\}//'; exit 0 ;;
    -*) die "unknown option $1" ;;
    *) SITES+=("$1"); shift ;;
  esac
done
[[ -d $REF && -d $EDTA && -d $RS && -n $WORK ]] || die "need --ref, --edta, --blast-rs and --work (see --help)"
"$RS/blastn" -version 2>&1 | grep -q blast_rs || die "$RS/blastn is not blast-rs"
grep -q "blast-rs batch patch" "$EDTA/bin/flanking_filter.pl" || die "$EDTA is not patched (patch_edta_blastrs.sh --edta $EDTA)"
mkdir -p "$WORK"; WORK=$(readlink -f "$WORK")
TS="taskset -c 0-$((THREADS-1))"
RAW=$REF/$G.EDTA.raw COMB=$REF/$G.EDTA.combine FIN=$REF/$G.EDTA.final
FAIL=0
log() { echo "$*" | tee -a "$WORK/summary.txt"; }
timed() { local label=$1; shift; local t0=$(date +%s.%N); "$@"; local rc=$?
  printf '%s\t%.1f\t%s\n' "$label" "$(echo "$(date +%s.%N) - $t0" | bc)" "$rc" >> "$WORK/timings.tsv"; return $rc; }
# same ours reference label [sorted]: byte compare (sorted rows for files whose row order follows thread timing)
same() {
  local a=$1 b=$2
  [[ -e $b ]] || { log "  MISSING    reference $b"; FAIL=1; return; }
  [[ -e $a ]] || { log "  MISSING    our $a"; FAIL=1; return; }
  if [[ ${4:-} == sorted ]]; then sort "$a" > "$a.sorted"; sort "$b" > "$WORK/ref.sorted"; a=$a.sorted; b=$WORK/ref.sorted; fi
  local n=$(grep -c '^>' "$a"); [[ $n -gt 0 ]] && n="$n records" || n="$(wc -l < "$a") lines"
  if cmp -s "$a" "$b"; then log "  IDENTICAL  $3 ($n)"; else log "  DIFFERENT  $3: $a vs $b"; FAIL=1; fi
}
have() { local f; for f in "$@"; do [[ -s $f ]] || return 1; done; }

# ---- flanking_filter.pl (EDTA_raw.pl: TIR -maxct 20, Helitron -maxct 5) ----
ff() { # name dir query maxct
  local d=$WORK/$1; rm -rf "$d"; mkdir -p "$d"
  ln -s "$REF/$G" "$d/$G"; cp "$2/$3" "$d/"
  log "== flanking_filter.pl $1 ($(grep -c '>' "$d/$3") candidates)"
  (cd "$d" && timed "flanking_filter $1" $TS perl "$EDTA/bin/flanking_filter.pl" -genome "$G" -query "$3" \
     -miniden 90 -mincov 0.9 -maxct "$4" -blastplus "$RS" -t "$THREADS" -overwrite 1 2> ff.err)
  same "$d/$3.pass.fa" "$2/$3.pass.fa" "$3.pass.fa"
  same "$d/$3.cov0.9iden90.tabout" "$2/$3.cov0.9iden90.tabout" "$3.cov0.9iden90.tabout (rows sorted)" sorted
  rm -f "$d/$G".n* "$d/$G".blastrs.arrow
}
site_fftir() { ff fftir "$RAW/TIR" "$G.TIR.ext30.fa" 20; }
site_ffhel() { ff ffhel "$RAW/Helitron" "$G.HelitronScanner.filtered.ext.fa" 5; }

# ---- TE_purifier.pl (EDTA_processK.pl's Purifier calls whose inputs survive the run) ----
# Each call: TE1, TE2, -mindiff. LTR.HQ and TIR.HQ (TE1 of calls 2 and 6) are overwritten later in
# the run, so they are rebuilt from the reference's own outputs exactly as Purifier() makes them.
purify() { # TE1 TE2 mindiff
  local d=$WORK/te; local t1=$1 t2=$2
  [[ -s $COMB/$t1-$t2.fa ]] || { log "  -- TE1 $t1, TE2 $t2: skipped, no reference $t1-$t2.fa"; return; }
  log "  -- TE1 $t1, TE2 $t2, -mindiff $3"
  (cd "$d" && rm -f "$t1"-"$t2".* "$t1".out && PATH=$RS:$PATH timed "TE_purifier $t1 vs $t2" $TS perl "$EDTA/bin/TE_purifier.pl" \
     -TE1 "$t1" -TE2 "$t2" -t "$THREADS" -mindiff "$3" -repeatmasker "$RMDIR/" -blastplus "$RS/" > /dev/null 2> te.err)
  same "$d/$t1-$t2.fa" "$COMB/$t1-$t2.fa" "$t1-$t2.fa"
  same "$d/$t1-$t2.stat" "$COMB/$t1-$t2.stat" "$t1-$t2.stat (rows sorted)" sorted
}
site_te() {
  [[ -n $RMDIR && -x $RMDIR/RepeatMasker ]] || { log "== TE_purifier.pl: SKIPPED (--repeatmasker DIR with RepeatMasker is needed)"; return; }
  local d=$WORK/te; rm -rf "$d"; mkdir -p "$d"
  local L=$G.LTR.raw.fa T=$G.TIR.intact.raw.fa H=$G.Helitron.intact.raw.fa I=$G.LTR.intact.raw.fa
  for f in $L $T $H $I $T.cln; do [[ -s $COMB/$f ]] && cp "$COMB/$f" "$d/"; done
  local ct="perl $EDTA/bin/cleanup_tandem.pl -misschar l -Nscreen 1 -nc 50000 -nr 0.8 -minlen 80 -cleanN 1 -cleanT 1 -minrm 1 -trf 0 -f"
  log "== TE_purifier.pl"
  have "$d/$L" "$d/$T" && purify $L $T 1                                      # step1_LTR_vs_TIR
  # (cleanup_tandem.pl runs on a copy, so nothing is written next to the reference)
  if have "$COMB/$L-$T.fa" "$d/$H"; then cp "$COMB/$L-$T.fa" "$d/ref.LTR-TIR.fa"; (cd "$d" && $ct ref.LTR-TIR.fa > $L.HQ); purify $L.HQ $H 1; fi   # step2_LTR_vs_HEL
  have "$d/$H" "$d/$T" && purify $H $T 1.5                                    # step3_HEL_vs_TIR
  have "$d/$T" "$d/$L" && purify $T $L 1                                      # step5_TIR_vs_LTR
  if have "$COMB/$T-$L.fa" "$d/$H"; then cp "$COMB/$T-$L.fa" "$d/ref.TIR-LTR.fa"; (cd "$d" && $ct ref.TIR-LTR.fa > $T.HQ); purify $T.HQ $H 1; fi   # step6_TIR_vs_HEL
  have "$d/$I" "$d/$T.cln" && purify $I $T.cln 10                             # step7_LTRint_vs_TIR
}

# ---- cleanup_nested.pl (EDTA.pl final step) ----
site_cn() {
  local d=$WORK/cn; rm -rf "$d"; mkdir -p "$d"; cp "$FIN/$G.EDTA.raw.fa.cln" "$d/"
  log "== cleanup_nested.pl ($(grep -c '>' "$d/$G.EDTA.raw.fa.cln") entries)"
  (cd "$d" && timed "cleanup_nested" $TS perl "$EDTA/bin/cleanup_nested.pl" -in "$G.EDTA.raw.fa.cln" -threads "$THREADS" \
     -minlen 80 -cov 0.95 -blastplus "$RS/" > cn.log 2>&1)
  same "$d/$G.EDTA.raw.fa.cln.cln" "$FIN/$G.EDTA.raw.fa.cln.cln" "$G.EDTA.raw.fa.cln.cln"
  same "$d/$G.EDTA.raw.fa.cln.stat" "$FIN/$G.EDTA.raw.fa.cln.stat" "$G.EDTA.raw.fa.cln.stat"
}

# ---- ltrbound_denovo.py (EDTA.pl final step, only with --wholeelement 1) ----
site_ltr() {
  local d=$WORK/ltr; rm -rf "$d"; mkdir -p "$d"
  log "== ltrbound_denovo.py"
  (cd "$d" && EDTA_BLASTN=$RS/blastn timed "ltrbound_denovo" $TS python3 "$EDTA/bin/ltrbound_denovo.py" \
     "$FIN/$G.EDTA.TElib.fa" "$G.EDTA.TElib.LTRbound" "$THREADS" 2> ltr.err)
  same "$d/$G.EDTA.TElib.LTRbound" "$FIN/$G.EDTA.TElib.LTRbound" "$G.EDTA.TElib.LTRbound (rows sorted; written in completion order)" sorted
}

if (( ${#SITES[@]} == 0 )); then
  have "$REF/$G" "$RAW/TIR/$G.TIR.ext30.fa" && SITES+=(fftir)
  have "$REF/$G" "$RAW/Helitron/$G.HelitronScanner.filtered.ext.fa" && SITES+=(ffhel)
  have "$COMB/$G.LTR.raw.fa" && SITES+=(te)
  have "$FIN/$G.EDTA.raw.fa.cln" && SITES+=(cn)
  have "$FIN/$G.EDTA.TElib.fa" "$FIN/$G.EDTA.TElib.LTRbound" && SITES+=(ltr)
fi
for s in "${SITES[@]}"; do site_$s; done
log "timings (s): $(tr '\t' ' ' < "$WORK/timings.tsv" | paste -sd ';')"
exit $FAIL
