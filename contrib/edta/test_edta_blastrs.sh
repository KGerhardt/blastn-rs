#!/usr/bin/env bash
# test_edta_blastrs.sh: prove that patch_edta_blastrs.sh changes no EDTA output.
#
#   test_edta_blastrs.sh [site ...]       sites: inputs ffa ffb fftir ffhel (= ff) te cn cn0 ltr (default: all)
#
# Environment (defaults in brackets):
#   EDTA_SRC  an EDTA checkout, read only [/mnt/d/kenji_side_hustles/edta_scripts/EDTA]
#   NCBI_BIN  directory with NCBI blastn + makeblastdb [/mnt/d/conda_envs/curate/bin]
#   RS_BIN    directory with blast-rs blastn + makeblastdb (static builds) [required]
#   GENOME    rice MSU7 [~/data/rice/RICE_GENOME_MSU7.fa]
#   STD_OUT   rice std annotation [$EDTA_SRC/database/Rice_MSU7.fasta.std7.0.1.out.gz]
#   LIB       rice standard library [~/data/rice/rice7.0.1.liban]
#   MASKERAIDE  maskeraide binary; TE_purifier.pl's RepeatMasker step runs it
#               (`maskeraide -stock_status`, as MaskerAide's EDTA patch does) in both arms
#   WORK      work directory (RAM is best) [required]
#   THREADS   threads for everything [4]; every heavy command also runs under
#             `taskset -c 0-$((THREADS-1))`
#   FF_PERSEQ number of flanking_filter queries searched one process each [60]
#   NO_NCBI   1: fftir/ffhel run no NCBI arm (patched batched vs the original chunked path on blast-rs)
#
# For each site it compares, at the search level (blast_equiv.py):
#   batched blast-rs (one call, -num_threads THREADS)  vs  blast-rs one process per query
#                                                        vs  NCBI one process per query
# and at the script level, byte for byte:
#   patched EDTA + blast-rs  vs  unpatched EDTA + NCBI
# Wall times go to $WORK/timings.tsv, verdicts to $WORK/summary.txt.
set -uo pipefail
HERE=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
EDTA_SRC=${EDTA_SRC:-/mnt/d/kenji_side_hustles/edta_scripts/EDTA}
NCBI_BIN=${NCBI_BIN:-/mnt/d/conda_envs/curate/bin}
: "${RS_BIN:?set RS_BIN to the blast-rs bin directory}" "${WORK:?set WORK}"
GENOME=${GENOME:-$HOME/data/rice/RICE_GENOME_MSU7.fa}
STD_OUT=${STD_OUT:-$EDTA_SRC/database/Rice_MSU7.fasta.std7.0.1.out.gz}
LIB=${LIB:-$HOME/data/rice/rice7.0.1.liban}
THREADS=${THREADS:-4}
FF_PERSEQ=${FF_PERSEQ:-60}
TS="taskset -c 0-$((THREADS-1))"
EQ="python3 $HERE/blast_equiv.py"
SITES=${*:-inputs ffa ffb fftir ffhel te cn cn0 ltr}
"$RS_BIN/blastn" -version | grep -q blast_rs || { echo "RS_BIN/blastn is not blast-rs" >&2; exit 2; }
mkdir -p "$WORK"; cd "$WORK"
log() { echo "$*" | tee -a "$WORK/summary.txt"; }
timed() { local label=$1; shift; local t0=$(date +%s.%N); "$@"; local rc=$?
  printf '%s\t%.1f\t%s\n' "$label" "$(echo "$(date +%s.%N) - $t0" | bc)" "$rc" | tee -a "$WORK/timings.tsv"; return $rc; }
same() { local n=$(grep -c '^>' "$1" 2>/dev/null); [[ $n -gt 0 ]] && n="$n records" || n="$(wc -l < "$1") lines"
         if cmp -s "$1" "$2"; then log "  IDENTICAL  $3 ($n)"
         else log "  DIFFERENT  $3: $1 vs $2"; fi; }

# arm "rsseq": the patched scripts with blast-rs but EDTA_BLASTRS_BATCH=0, i.e. their original
# per-sequence / per-chunk path (and shell-built /dev/fd queries) run on blast-rs.
batchenv() { [[ $1 == rsseq ]] && echo EDTA_BLASTRS_BATCH=0 || echo EDTA_BLASTRS_BATCH=1; }

# Two copies of the scripts: unpatched, and patched by patch_edta_blastrs.sh.
setup_edta() {
  for d in edta_orig edta_patched; do
    rm -rf $d; mkdir -p $d/bin
    cp "$EDTA_SRC"/{EDTA.pl,EDTA_raw.pl,EDTA_processK.pl} $d/
    cp "$EDTA_SRC"/bin/{flanking_filter.pl,TE_purifier.pl,cleanup_nested.pl,ltrbound_denovo.py,call_seq_by_list.pl} $d/bin/
  done
  bash "$HERE/patch_edta_blastrs.sh" --edta edta_patched --no-test >/dev/null
  # a revert must restore the originals exactly
  cp -r edta_patched edta_rt; bash "$HERE/patch_edta_blastrs.sh" --edta edta_rt --revert >/dev/null
  for f in flanking_filter.pl TE_purifier.pl cleanup_nested.pl; do cmp -s edta_rt/bin/$f edta_orig/bin/$f || log "  REVERT DIFFERS: $f"; done
  rm -rf edta_rt
}

site_inputs() {
  mkdir -p inputs
  log "== inputs (make_inputs.py, fixed seed)"
  python3 "$HERE/make_inputs.py" "$GENOME" "$STD_OUT" "$LIB" inputs | tee -a summary.txt
}

# files a run left beside its outputs (blast-rs result files would show up here)
leftovers() { log "  blast-rs files left in $1: $(find $1 \( -name '*.vs.*.parquet*' -o -name '*blastrs*' \) ! -name '*.blastrs-orig' | wc -l)"; }

# ---- 1. flanking_filter.pl ----
ff_run() { # arm edta bin kind maxct
  local d=ff/$4.$1; rm -rf $d; mkdir -p $d; ln -s "$GENOME" $d/genome.fa; cp inputs/$4.ext30.fa $d/
  (cd $d && timed "flanking_filter $4 $1" env $(batchenv $1) $TS perl $WORK/$2/bin/flanking_filter.pl -genome genome.fa -query $4.ext30.fa \
     -miniden 90 -mincov 0.9 -maxct $5 -blastplus $3 -t $THREADS -overwrite 1)
  [[ -e $d/genome.fa.blastrs.arrow ]] && log "  ($4 $1: blast-rs makeblastdb's genome.fa.blastrs.arrow sidecar ($(du -h $d/genome.fa.blastrs.arrow | cut -f1)) is left beside the genome, like NCBI's .ndb/.not/.ntf/.nto)"
  rm -f $d/genome.fa.n* $d/genome.fa.blastrs.arrow
}
# flanking_filter.pl runs long under NCBI, so it is four sites: ffa (search level, sample per query),
# ffb (NCBI over all queries in the script's chunks), fftir and ffhel (the script, both arms).
site_ff() { site_ffa; site_ffb; site_fftir; site_ffhel; }
site_ffa() {
  mkdir -p ff
  log "== flanking_filter.pl"
  # search level: the end5/end3/flank queries of every candidate, made as flanking_filter.pl makes them
  python3 - inputs/tir.ext30.fa inputs/hel.ext30.fa > ff/queries.fa <<'EOF'
import sys
n = 0
for path in sys.argv[1:]:
    name = None
    for rec in open(path).read().split('>')[1:]:
        s = ''.join(rec.split('\n')[1:]).upper()
        f5, f3, s5, s3 = s[:30], s[-30:], s[30:60], s[-60:-30]
        for q in (f5 + s5, s3 + f3, f5 + f3):
            print(f">{n}\n{q}"); n += 1
EOF
  python3 -c "
import random,sys
r=open('ff/queries.fa').read().split('>')[1:]; random.Random(7).shuffle(r)
open('ff/sub.fa','w').write(''.join('>'+x for x in sorted(r[:$FF_PERSEQ], key=lambda x:int(x.split()[0]))))"
  (cd ff && ln -sf "$GENOME" g.fa && timed "makeblastdb genome NCBI" $NCBI_BIN/makeblastdb -in g.fa -out g.ncbi -dbtype nucl >/dev/null \
     && timed "makeblastdb genome blast-rs" $RS_BIN/makeblastdb -in g.fa -out g.rs -dbtype nucl >/dev/null)
  for x in nhr nin nsq; do cmp -s ff/g.ncbi.$x ff/g.rs.$x && log "  IDENTICAL  makeblastdb .$x" || log "  DIFFERENT  makeblastdb .$x"; done
  local A="-db ff/g.ncbi -outfmt 6 -word_size 7 -evalue 1e-5 -dust no"
  timed "ff batch blast-rs ($(grep -c '>' ff/queries.fa) queries)" $TS $EQ batch $RS_BIN/blastn ff/queries.fa ff/rs.batch.tsv $THREADS -- $A
  timed "ff perseq NCBI ($FF_PERSEQ queries)" $TS $EQ perseq $NCBI_BIN/blastn ff/sub.fa ff/ncbi.perseq.tsv $THREADS -- $A
  timed "ff perseq blast-rs ($FF_PERSEQ queries)" $TS $EQ perseq $RS_BIN/blastn ff/sub.fa ff/rs.perseq.tsv $THREADS -- $A
  python3 -c "
ids={l[1:].strip() for l in open('ff/sub.fa') if l[0]=='>'}
open('ff/rs.batch.sub.tsv','w').writelines(l for l in open('ff/rs.batch.tsv') if l.split('\t',1)[0] in ids)"
  log "  batched blast-rs vs NCBI per query:     $($EQ compare ff/sub.fa ff/rs.batch.sub.tsv ff/ncbi.perseq.tsv)"
  log "  batched blast-rs vs blast-rs per query: $($EQ compare ff/sub.fa ff/rs.batch.sub.tsv ff/rs.perseq.tsv)"
  log "  slowest NCBI per-query search: $(sort -k2,2gr ff/ncbi.perseq.tsv.time | head -1 | cut -f2) s"
}
site_ffb() {
  local A="-db ff/g.ncbi -outfmt 6 -word_size 7 -evalue 1e-5 -dust no"
  # NCBI over all queries, in the original script's chunks (64 queries, single-threaded, THREADS at a time)
  python3 - ff/queries.fa ff/chunks <<'EOF'
import os, sys
r = open(sys.argv[1]).read().split('>')[1:]; os.makedirs(sys.argv[2], exist_ok=True)
for i in range(0, len(r), 64):
    open(f"{sys.argv[2]}/{i//64:05d}.fa", 'w').write(''.join('>' + x for x in r[i:i+64]))
EOF
  timed "ff chunked NCBI (64/chunk, $THREADS procs)" bash -c "ls ff/chunks/*.fa | $TS xargs -P $THREADS -I{} sh -c '$NCBI_BIN/blastn -query {} $A > {}.out'"
  cat ff/chunks/*.fa.out > ff/ncbi.chunked.tsv
  log "  batched blast-rs vs NCBI chunked (all): $($EQ compare ff/queries.fa ff/rs.batch.tsv ff/ncbi.chunked.tsv)"
  rm -rf ff/chunks ff/g.ncbi.* ff/g.rs.*
}
site_fftir() { ff_kind tir 20; }
site_ffhel() { ff_kind hel 5; }
# NO_NCBI=1: skip the NCBI arm; the patched (batched) run is then compared with the original
# chunked path on blast-rs (arm rsseq) only.
ff_kind() {
    local kind=$1 maxct=$2 ref=orig
    ff_run patched edta_patched $RS_BIN $kind $maxct
    ff_run rsseq edta_patched $RS_BIN $kind $maxct
    if [[ ${NO_NCBI:-0} == 1 ]]; then ref=rsseq; log "  (NO_NCBI=1: reference arm is blast-rs on the original chunked path)"
    else ff_run orig edta_orig $NCBI_BIN $kind $maxct
      same ff/$kind.orig/$kind.ext30.fa.pass.fa ff/$kind.rsseq/$kind.ext30.fa.pass.fa "$kind .pass.fa, blast-rs on the original chunked path"; fi
    local t=$kind.ext30.fa.cov0.9iden90.tabout
    same ff/$kind.$ref/$kind.ext30.fa.pass.fa ff/$kind.patched/$kind.ext30.fa.pass.fa "$kind .pass.fa"
    leftovers ff/$kind.patched; leftovers ff/$kind.rsseq
    sort ff/$kind.$ref/$t > ff/$kind.$ref.tabout.sorted; sort ff/$kind.patched/$t > ff/$kind.patched.tabout.sorted
    same ff/$kind.$ref.tabout.sorted ff/$kind.patched.tabout.sorted "$kind tabout (sorted rows; row order follows thread timing in both)"
    log "  $kind: candidates $(grep -c '>' inputs/$kind.ext30.fa), decided $(grep -vc '^#' ff/$kind.$ref/$t), pass $(grep -c '>' ff/$kind.$ref/$kind.ext30.fa.pass.fa), flank stage $(awk -F'\t' '!/^#/ && $4!="NA"' ff/$kind.$ref/$t | wc -l), NA end counts (a KILLed chunk, $ref arm) $(awk -F'\t' '!/^#/ && ($2=="NA"||$3=="NA")' ff/$kind.$ref/$t | wc -l)"
}

# ---- 2. TE_purifier.pl ----
te_run() { # arm edta bin
  local d=te/$1; rm -rf $d; mkdir -p $d/rm; cp inputs/LTR.fa inputs/TIR.fa $d/
  printf '#!/bin/sh\nexec %s -stock_status "$@"\n' "$MASKERAIDE" > $d/rm/RepeatMasker; chmod +x $d/rm/RepeatMasker
  (cd $d && PATH=$WORK/$d/rm:$3:$PATH timed "TE_purifier $1" env $(batchenv $1) $TS perl $WORK/$2/bin/TE_purifier.pl -TE1 LTR.fa -TE2 TIR.fa \
     -t $THREADS -mindiff 1 -repeatmasker $WORK/$d/rm/ -blastplus $3/)
}
site_te() {
  [[ -n ${MASKERAIDE:-} ]] || { log "== TE_purifier.pl: SKIPPED (MASKERAIDE not set)"; return; }
  mkdir -p te; log "== TE_purifier.pl (TE1 LTR.fa, TE2 TIR.fa, -mindiff 1 as EDTA_processK.pl's first call)"
  te_run orig edta_orig $NCBI_BIN
  te_run patched edta_patched $RS_BIN
  te_run rsseq edta_patched $RS_BIN
  same te/orig/LTR.fa-TIR.fa.fa te/rsseq/LTR.fa-TIR.fa.fa "LTR.fa-TIR.fa.fa, blast-rs on the original per-region path"
  same te/orig/LTR.fa.out te/patched/LTR.fa.out "RepeatMasker .out (input to the searches, same in both arms)"
  same te/orig/LTR.fa-TIR.fa.fa te/patched/LTR.fa-TIR.fa.fa "LTR.fa-TIR.fa.fa (purified library)"
  leftovers te/patched; leftovers te/rsseq
  log "  $(grep -vc '^TE1_id' te/orig/LTR.fa-TIR.fa.stat) regions judged, $(awk 'NR>1 && $6<1' te/orig/LTR.fa-TIR.fa.stat | wc -l) marked as contaminants (fold diff < 1)"
  sort te/orig/LTR.fa-TIR.fa.stat > te/orig.stat.sorted; sort te/patched/LTR.fa-TIR.fa.stat > te/patched.stat.sorted
  same te/orig.stat.sorted te/patched.stat.sorted ".stat (sorted rows; NCBI's row order follows thread timing)"
  # search level: the regions TE_purifier.pl searches, rebuilt from the .out
  perl -e '
    my ($minlen) = (50); my %TE1; local $/ = "\n>";
    open F, "<", "te/orig/LTR.fa"; while (<F>){ chomp; s/>//g; my ($id, $s) = split /\n/, $_, 2; $id = (split " ", $id)[0]; $s =~ s/\s+//g; $TE1{$id} = uc $s; }
    $/ = "\n"; my %RM; open R, "<", "te/orig/LTR.fa.out";
    while (<R>){ s/^\s+//; my ($sw, $id, $f, $t) = (split)[0,4,5,6]; next unless defined $sw and $sw =~ /^[0-9]+$/ and $sw >= 300;
      my $len = abs($t - $f) + 1; ($f, $t) = ($t, $f) if $t < $f; next if $len < $minlen; $RM{$id} .= "$f-$t "; }
    my $n = 0; for my $id (sort keys %RM){ next unless exists $TE1{$id}; my $c = $RM{$id};
      while ($c =~ s/([0-9]+)-([0-9]+)//){ my $s = substr $TE1{$id}, $1-1, $2-$1+1; next unless defined $s and length $s; print ">q$n\n$s\n"; $n++; } }' > te/regions.fa
  # NCBI per region gets the bare sequence, as TE_purifier.pl's echo -e "$seq" gives it; blast-rs
  # refuses a query without a defline, so its per-region run gets ">qN" (the patch adds ">q" there too)
  for db in LTR TIR; do
    local A="-db te/orig/$db.fa -outfmt 6 -word_size 7 -evalue 1e-5 -dust no"
    timed "te batch blast-rs vs $db" $TS $EQ batch $RS_BIN/blastn te/regions.fa te/rs.batch.$db.tsv $THREADS -- $A
    timed "te perseq NCBI vs $db" $TS $EQ perseq $NCBI_BIN/blastn te/regions.fa te/ncbi.perseq.$db.tsv $THREADS --raw -- $A
    timed "te perseq blast-rs vs $db" $TS $EQ perseq $RS_BIN/blastn te/regions.fa te/rs.perseq.$db.tsv $THREADS -- $A
    log "  vs $db: $(grep -c '>' te/regions.fa) regions; slowest NCBI query $(sort -k2,2gr te/ncbi.perseq.$db.tsv.time | head -1 | cut -f2) s (cap 188 s)"
    log "    batched blast-rs vs NCBI per query:     $($EQ compare te/regions.fa te/rs.batch.$db.tsv te/ncbi.perseq.$db.tsv --ignore-qseqid)"
    log "    batched blast-rs vs blast-rs per query: $($EQ compare te/regions.fa te/rs.batch.$db.tsv te/rs.perseq.$db.tsv)"
  done
}

# ---- 3. cleanup_nested.pl ----
cn_run() { # arm edta bin sameclass
  local d=cn/$1.sc$4; rm -rf $d; mkdir -p $d; cp inputs/nested.fa $d/
  (cd $d && timed "cleanup_nested -sameclass $4 $1" env $(batchenv $1) $TS perl $WORK/$2/bin/cleanup_nested.pl -in nested.fa -threads $THREADS -minlen 80 -cov 0.95 -sameclass $4 -blastplus $3/ >/dev/null 2>&1)
}
site_cn() {
  mkdir -p cn; log "== cleanup_nested.pl (-minlen 80 -cov 0.95, as EDTA.pl)"
  # search level, iteration 0: the snapshot as the script writes it (first word of the ID, sorted)
  perl -e 'local $/="\n>"; my %s; while(<>){ s/>//g; my ($id,$x)=split /\n/,$_,2; $id=~s/\s+.*//; $x=~s/\s+//g; $s{$id}=$x }
           print ">$_\n$s{$_}\n" for sort keys %s' inputs/nested.fa > cn/iter0.fa
  $NCBI_BIN/makeblastdb -in cn/iter0.fa -dbtype nucl >/dev/null
  local A=(-db cn/iter0.fa -word_size 7 -evalue 1e-5 -dust no -outfmt "6 qseqid sseqid pident length mismatch gapopen qstart qend sstart send qlen slen")
  timed "cn batch blast-rs (iter0)" $TS $EQ batch $RS_BIN/blastn cn/iter0.fa cn/rs.batch.tsv $THREADS -- "${A[@]}"
  timed "cn perseq NCBI (iter0)" $TS $EQ perseq $NCBI_BIN/blastn cn/iter0.fa cn/ncbi.perseq.tsv $THREADS -- "${A[@]}"
  timed "cn perseq blast-rs (iter0)" $TS $EQ perseq $RS_BIN/blastn cn/iter0.fa cn/rs.perseq.tsv $THREADS -- "${A[@]}"
  log "  iter0: slowest NCBI query $(sort -k2,2gr cn/ncbi.perseq.tsv.time | head -1 | cut -f2) s (cap 120 s)"
  log "  batched blast-rs vs NCBI per query:     $($EQ compare cn/iter0.fa cn/rs.batch.tsv cn/ncbi.perseq.tsv)"
  log "  batched blast-rs vs blast-rs per query: $($EQ compare cn/iter0.fa cn/rs.batch.tsv cn/rs.perseq.tsv)"
  cn_sc 1
}
# -sameclass 1 is EDTA's default; -sameclass 0 (cut fragments out of their own class too) cleans more
site_cn0() { cn_sc 0; }
cn_sc() {
    local sc=$1
    cn_run orig edta_orig $NCBI_BIN $sc
    cn_run patched edta_patched $RS_BIN $sc
    cn_run rsseq edta_patched $RS_BIN $sc
    same cn/orig.sc$sc/nested.fa.cln cn/rsseq.sc$sc/nested.fa.cln "-sameclass $sc: nested.fa.cln, blast-rs on the original per-query path"
    local o=cn/orig.sc$sc/nested.fa p=cn/patched.sc$sc/nested.fa
    same $o.cln $p.cln "-sameclass $sc: nested.fa.cln"
    same $o.stat $p.stat "-sameclass $sc: nested.fa.stat"
    leftovers cn/patched.sc$sc; leftovers cn/rsseq.sc$sc
    log "  -sameclass $sc: $(grep -c '>' inputs/nested.fa) entries in, $(grep -c '>' $o.cln) out; $(grep -c Cleaned $o.stat) cleaned, $(grep -c Discarded $o.stat) discarded; iterations with events: $(grep -o 'Iter[0-9]*' $o.stat | sort -u | tr '\n' ' ')"
}

# ---- 4. ltrbound_denovo.py (not batched: per-entry self-alignment, NCBI vs blast-rs) ----
site_ltr() {
  mkdir -p ltr; log "== ltrbound_denovo.py (per-entry blastn; NCBI arm unpatched, blast-rs arm patched)"
  for arm in ncbi rs; do
    local b=$NCBI_BIN e=edta_orig; [[ $arm == rs ]] && b=$RS_BIN e=edta_patched
    mkdir -p ltr/run.$arm
    (cd ltr/run.$arm && EDTA_BLASTN=$b/blastn timed "ltrbound_denovo $arm" $TS python3 $WORK/$e/bin/ltrbound_denovo.py $WORK/inputs/ltr_lib.fa ../out.$arm $THREADS 2>/dev/null)
    sort ltr/out.$arm > ltr/out.$arm.sorted
  done
  log "  files left in the working directory: NCBI arm $(ls ltr/run.ncbi | wc -l), patched blast-rs arm $(ls ltr/run.rs | wc -l)"
  same ltr/out.ncbi.sorted ltr/out.rs.sorted "LTRbound (sorted; the script writes in completion order)"
  # search level: every entry's raw self-alignment rows
  python3 -c "
import sys
r=open('inputs/ltr_lib.fa').read().split('>')[1:]
open('ltr/q.fa','w').writelines('>q\n'+''.join(x.split('\n')[1:])+'\n' for x in r if '#LTR/' in x.split('\n')[0])"
  local A=(-subject '{q}' -evalue 1e-5 -word_size 11 -dust no -strand plus -outfmt "6 qstart qend sstart send pident length")
  timed "ltr perseq NCBI" $TS $EQ perseq $NCBI_BIN/blastn ltr/q.fa ltr/ncbi.tsv $THREADS -- "${A[@]}"
  timed "ltr perseq blast-rs" $TS $EQ perseq $RS_BIN/blastn ltr/q.fa ltr/rs.tsv $THREADS -- "${A[@]}"
  same ltr/ncbi.tsv ltr/rs.tsv "raw self-alignment rows of all $(grep -c '>' ltr/q.fa) entries, in entry order"
}

setup_edta
for s in $SITES; do site_$s; done
