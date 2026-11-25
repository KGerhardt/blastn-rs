#!/bin/bash
# Build the blast-rs vs stock BLAST benchmark datasets, reproducibly.
#
#   bash build_datasets.sh [options] OUTDIR small|large
#
#   small   ~0.6 GB of downloads; laptop-sized query sets and databases
#   large   small + ~13.5 GB of downloads (Anvil); 10^5..10^7-record query
#           sets, 1-2.2 Gb genomes. A superset of small: same files, same bytes.
#
# Options
#   --makeblastdb PATH   build databases with this makeblastdb (e.g. blast-rs's);
#                        default: stock 2.17.0 ($BLAST_BIN/makeblastdb)
#   --parts LIST         disk partitions per query file (default small 4,16;
#                        large 4,16,64)
#   --check-urls         HEAD every source of the tier, compare sizes, exit
#   --download-only      fetch and verify sources, derive nothing
#   --verify             sha256sum -c OUTDIR/MANIFEST.sha256 and exit
#
# Environment
#   BLAST_BIN            stock BLAST bin dir (blastdbcmd always comes from here)
#   BENCH_SRC_CACHE      colon-separated dirs searched (by file name, md5 checked)
#                        before downloading; how the pinned 16S tarball and the
#                        private EDTA library get in
#   BENCH_ALLOW_DRIFT=1  accept a source whose md5 no longer matches sources.tsv
#                        (recorded in sources.verified.tsv; derived checksums
#                        will then differ from other sites)
#   BENCH_SEED           sampling seed (default 20261114)
#
# Idempotent and resumable: every output is written to *.tmp and renamed, so an
# existing output is complete and is skipped; downloads are one-shot (a failed one is removed and the run stops).
# Derivations are pure functions of (source bytes, seed, sizes) -- see derive.py.
# MANIFEST.sha256 lists every derived file; compare it across sites with
# `--verify` or diff. Databases: .nin and .njs embed makeblastdb's build time
# (minute resolution) and are left out of the manifest; every other volume
# file is in it.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
DERIVE=(python3 -I "$HERE/derive.py")
SOURCES="$HERE/sources.tsv"
UA="blast-rs-bench-datasets/1.0"           # generic; no personal info
BLAST_BIN=${BLAST_BIN:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin}
SEED=${BENCH_SEED:-20261114}

MAKEBLASTDB="$BLAST_BIN/makeblastdb"
PARTS=""
MODE=build
while [[ $# -gt 0 && $1 == --* ]]; do
  case $1 in
    --makeblastdb) MAKEBLASTDB=$2; shift 2 ;;
    --parts) PARTS=$2; shift 2 ;;
    --check-urls) MODE=check; shift ;;
    --download-only) MODE=download; shift ;;
    --verify) MODE=verify; shift ;;
    -h|--help) sed -n '2,36p' "$0"; exit 0 ;;
    *) echo "unknown option $1" >&2; exit 2 ;;
  esac
done
OUT=${1:?usage: build_datasets.sh [options] OUTDIR small|large}
TIER=${2:-small}
[[ $TIER == small || $TIER == large ]] || { echo "tier must be small or large" >&2; exit 2; }
[[ -z $PARTS ]] && { [[ $TIER == small ]] && PARTS=4,16 || PARTS=4,16,64; }

renice -n 10 $$ > /dev/null 2>&1 || true    # children inherit; CPU-polite on shared hosts
mkdir -p "$OUT"
OUT="$(cd "$OUT" && pwd)"
cd "$OUT"

log() { echo "[$(date '+%F %T')] $*" >&2; }

if [[ $MODE == verify ]]; then
  sha256sum --quiet -c MANIFEST.sha256 && log "MANIFEST.sha256: all files match"
  exit
fi

# ---------------------------------------------------------------- sources
# tiers included: small -> small; large -> small + large
in_tier() { [[ $1 == small || $TIER == large ]]; }

declare -A S_TIER S_KIND S_URL S_BYTES S_MD5 S_ACC
NAMES=()
while IFS=$'\t' read -r name tier kind acc url bytes md5 _lic _use; do
  [[ -z $name || $name == \#* ]] && continue
  S_TIER[$name]=$tier; S_KIND[$name]=$kind; S_URL[$name]=$url
  S_BYTES[$name]=$bytes; S_MD5[$name]=$md5; S_ACC[$name]=$acc
  NAMES+=("$name")
done < "$SOURCES"

src_file() { echo "src/$(basename "${S_URL[$1]#local:}")"; }

if [[ $MODE == check ]]; then
  bad=0
  for n in "${NAMES[@]}"; do
    in_tier "${S_TIER[$n]}" || continue
    u=${S_URL[$n]}
    if [[ $u == local:* ]]; then printf '%-18s local (BENCH_SRC_CACHE)\n' "$n"; continue; fi
    len=$(curl -sIL -A "$UA" --max-time 60 "$u" | tr -d '\r' | awk 'tolower($1)=="content-length:"{l=$2} END{print l}')
    st=OK
    if [[ $len != "${S_BYTES[$n]}" ]]; then
      if [[ $n == ncbi16s_db ]]; then st="CHANGED UPSTREAM (weekly rebuild; pinned copy comes from BENCH_SRC_CACHE)"
      else st="SIZE MISMATCH (expected ${S_BYTES[$n]})"; bad=1; fi
    fi
    printf '%-18s %12s  %s  %s\n' "$n" "${len:-?}" "$st" "$u"
  done
  exit $bad
fi

mkdir -p src logs fa q db
VERIFIED=sources.verified.tsv
[[ -f $VERIFIED ]] || printf 'name\taccession\tfile\tbytes\tmd5\tsha256\tdrift\n' > $VERIFIED

# fetch NAME -> verified file under src/; returns 1 when a local-only source is missing
fetch() {
  local n=$1 f; f=$(src_file "$n")
  [[ -f $f && -f src/.ok.$n ]] && return 0
  local want=${S_MD5[$n]} u=${S_URL[$n]} base; base=$(basename "$f")
  if [[ ! -f $f ]]; then
    local d IFS=:
    for d in ${BENCH_SRC_CACHE:-}; do
      if [[ -f $d/$base ]] && [[ $(md5sum < "$d/$base" | cut -d' ' -f1) == "$want" ]]; then
        log "fetch $n: from cache $d/$base"
        cp "$d/$base" "$f.part" && mv "$f.part" "$f"; break
      fi
    done
  fi
  if [[ ! -f $f ]]; then
    if [[ $u == local:* ]]; then
      log "fetch $n: local-only source $base not found in BENCH_SRC_CACHE; its cases are skipped"
      return 1
    fi
    log "fetch $n: $u (${S_BYTES[$n]} bytes)"
    rm -f "$f.part"
    wget -q -O "$f.part" "$u" || { log "ERROR $n: download failed"; rm -f "$f.part"; exit 1; }
    mv "$f.part" "$f"
  fi
  local got drift=no; got=$(md5sum < "$f" | cut -d' ' -f1)
  if [[ $got != "$want" ]]; then
    if [[ ${BENCH_ALLOW_DRIFT:-0} == 1 ]]; then
      log "WARNING $n: md5 $got != pinned $want (accepted: BENCH_ALLOW_DRIFT=1)"; drift=yes
    else
      mv "$f" "$f.bad"
      log "ERROR $n: md5 $got != pinned $want; moved to $f.bad"
      [[ $n == ncbi16s_db ]] && log "  NCBI rebuilds this db weekly: copy the pinned tarball into a BENCH_SRC_CACHE dir, or set BENCH_ALLOW_DRIFT=1"
      exit 1
    fi
  fi
  printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$n" "${S_ACC[$n]}" "$f" "$(stat -c %s "$f")" "$got" \
    "$(sha256sum < "$f" | cut -d' ' -f1)" "$drift" >> $VERIFIED
  touch src/.ok.$n
}

HAVE=()                                      # sources fetched OK
for n in "${NAMES[@]}"; do
  in_tier "${S_TIER[$n]}" || continue
  if fetch "$n"; then HAVE+=("$n"); fi
done
have() { local x; for x in "${HAVE[@]}"; do [[ $x == "$1" ]] && return 0; done; return 1; }
[[ $MODE == download ]] && { log "download-only: done"; exit 0; }

# ---------------------------------------------------------------- derivations
# step OUTPUT CMD...: run CMD (which writes OUTPUT atomically) unless OUTPUT exists
step() {
  local o=$1; shift
  [[ -e $o ]] && return 0
  log "make $o"
  "$@" 2> >(tee -a logs/derive.log >&2)
  [[ -e $o ]] || { log "ERROR: $o not produced"; exit 1; }
}
gunz() { gzip -dc "$1" > "$2.tmp" && mv "$2.tmp" "$2"; }
# sample NAME SRC KLIST: q/NAME.<k>.fa for every k (nested; file order; id-only)
sample() {
  local name=$1 src=$2 ks=$3 k missing=0
  for k in ${ks//,/ }; do [[ -e q/$name.$(klabel "$k").fa ]] || missing=1; done
  [[ $missing == 0 ]] && return 0
  log "sample $name k=$ks"
  "${DERIVE[@]}" sample "$src" "q/$name" --k "$ks" --seed "$SEED" --id-only 2>> logs/derive.log
}
# sra_fasta NAME OUT: read 1 of a pinned SRA run (.sra, kind reads_sra) as
# one-line FASTA, via sra-tools' fasterq-dump (split-3; read 2 is dropped).
# Read ids are <run>.<spot>, as in ENA's FASTQ, so sampling picks the same reads.
# OUT stays in src/ (a pure function of the pinned .sra; not in the manifest).
FASTERQ_DUMP=${FASTERQ_DUMP:-fasterq-dump}
sra_fasta() {
  local n=$1 o=$2 f t; f=$(src_file "$n"); t=$o.d
  command -v "$FASTERQ_DUMP" > /dev/null \
    || { log "ERROR $n: fasterq-dump not found (install sra-tools, or set FASTERQ_DUMP)"; exit 1; }
  rm -rf "$t"; mkdir -p "$t"
  "$FASTERQ_DUMP" --fasta --split-3 -e "${SLURM_CPUS_PER_TASK:-4}" -t "$t" -O "$t" "./$f"
  mv "$t/$(basename "$f")_1.fasta" "$o.tmp" && mv "$o.tmp" "$o" && rm -rf "$t"
}
klabel() { local k=$1; if (( k >= 1000000 && k % 1000000 == 0 )); then echo "$((k/1000000))M";
  elif (( k >= 1000 && k % 1000 == 0 )); then echo "$((k/1000))k"; else echo "$k"; fi; }
# prefix NAME FROM KLIST: q/NAME.<k>.fa = first k records of FROM (single-line FASTA)
prefix() {
  local k; for k in ${3//,/ }; do
    local o=q/$1.$(klabel "$k").fa
    [[ -e $o ]] || { head -n $((2 * k)) "$2" > "$o.tmp" && mv "$o.tmp" "$o"; }
  done
}
# mkdb NAME FASTA: db/NAME/NAME (no -parse_seqids: blast-rs's makeblastdb has no
# such option and the two builds are compared file by file)
mkdb() {
  local n=$1 fa=$2
  [[ -f db/$n/.ok ]] && return 0
  log "makeblastdb $n"
  rm -rf "db/$n"; mkdir -p "db/$n"
  local t0=$SECONDS
  "$MAKEBLASTDB" -dbtype nucl -in "$fa" -out "db/$n/$n" -title "$n" > "logs/makeblastdb.$n.log"
  echo "$n	$((SECONDS - t0))" >> logs/makeblastdb_seconds.tsv
  touch "db/$n/.ok"
}

# Sizes per tier. small: laptop; large adds the 10^5..10^7 sets.
if [[ $TIER == small ]]; then
  K_ECOLI_IL=1000,10000,100000;  K_ECOLI_ONT=200,1000;  K_ZHIFI=200,1000,10000
  K_ZMISEQ=10000,100000;         K_16SREC=1000,5000;    K_ALYR=1000,5000
  K_DFAM=200,1000;               N_APROBE=100000;       K_APROBE=10000,100000
else
  K_ECOLI_IL=1000,10000,100000,1000000; K_ECOLI_ONT=200,1000,10000,50430
  K_ZHIFI=200,1000,10000,46147;  K_ZMISEQ=10000,100000,184033; K_16SREC=1000,5000,20000
  K_ALYR=1000,5000;              K_DFAM=200,1000,5000,26292
  N_APROBE=100000;               K_APROBE=10000,100000
  K_ATH_IL=100000,1000000,4000000
  K_ECOLI_NS=10000000,30000000,100000000
  K_GRNA=100000,1000000,4000000,10000000
  K_GHIFI=1000,10000,50000
  K_CHRNA=1000,10000,50000
  K_EDTA=200,1000,8301
  N_GPROBE=1000000;              K_GPROBE=100000,1000000
fi

# genomes, transcripts, libraries -> fa/
have ecoli_genome && step fa/ecoli.fa gunz "$(src_file ecoli_genome)" fa/ecoli.fa
have athal_genome && step fa/athal.fa gunz "$(src_file athal_genome)" fa/athal.fa
have alyrata_rna && step fa/alyrata_rna.fa gunz "$(src_file alyrata_rna)" fa/alyrata_rna.fa
have dfam_curated && step fa/dfam.fa gunz "$(src_file dfam_curated)" fa/dfam.fa
if have ncbi16s_db; then
  if [[ ! -f db/ncbi16s/.ok ]]; then
    log "unpack ncbi16s"; rm -rf db/ncbi16s.tmp; mkdir -p db/ncbi16s.tmp
    tar -xzf "$(src_file ncbi16s_db)" -C db/ncbi16s.tmp
    rm -rf db/ncbi16s; mv db/ncbi16s.tmp db/ncbi16s; touch db/ncbi16s/.ok
  fi
  step fa/ncbi16s.fa bash -c "'$BLAST_BIN/blastdbcmd' -db db/ncbi16s/16S_ribosomal_RNA -entry all > fa/ncbi16s.fa.tmp && mv fa/ncbi16s.fa.tmp fa/ncbi16s.fa"
fi
if [[ $TIER == large ]]; then
  have zfinch_genome && step fa/zfinch.fa gunz "$(src_file zfinch_genome)" fa/zfinch.fa
  have gator_genome && step fa/gator.fa gunz "$(src_file gator_genome)" fa/gator.fa
  have zebrafish_genome && step fa/zebrafish.fa gunz "$(src_file zebrafish_genome)" fa/zebrafish.fa
  have chicken_rna && step fa/chicken_rna.fa gunz "$(src_file chicken_rna)" fa/chicken_rna.fa
  have silva_ssu && step fa/silva.fa "${DERIVE[@]}" fasta "$(src_file silva_ssu)" fa/silva.fa --rna2dna --wrap 80
  have edta_gator && step fa/edta.fa cp "$(src_file edta_gator)" fa/edta.fa
  have dfam_curated && step fa/dfam_danio.fa "${DERIVE[@]}" fasta fa/dfam.fa fa/dfam_danio.fa --header-regex ' @Danio(_rerio)?( |$)'
fi

# query sets -> q/
have ecoli_illumina && sample ecoli_illumina "$(src_file ecoli_illumina)" $K_ECOLI_IL
have ecoli_ont      && sample ecoli_ont      "$(src_file ecoli_ont)"      $K_ECOLI_ONT
have ecoli_novaseq  && step src/ecoli_novaseq_1.fa sra_fasta ecoli_novaseq src/ecoli_novaseq_1.fa \
                    && sample ecoli_novaseq  src/ecoli_novaseq_1.fa      $K_ECOLI_NS
have zymo16s_hifi   && sample zymo16s_hifi   "$(src_file zymo16s_hifi)"   $K_ZHIFI
have zymo16s_miseq  && sample zymo16s_miseq  "$(src_file zymo16s_miseq)"  $K_ZMISEQ
have ncbi16s_db     && sample ncbi16s_recs   fa/ncbi16s.fa                $K_16SREC
have alyrata_rna    && sample alyrata_rna    fa/alyrata_rna.fa            $K_ALYR
have dfam_curated   && sample dfam_te        fa/dfam.fa                   $K_DFAM
if have athal_genome; then
  step q/athal_probes.all.fa "${DERIVE[@]}" probes fa/athal.fa q/athal_probes.all.fa --n $N_APROBE --seed "$SEED"
  prefix athal_probes q/athal_probes.all.fa $K_APROBE
  # RepeatMasker-style queries: 2 Mb of TAIR10 in 60 kb records
  step q/athal_slices.2M.fa "${DERIVE[@]}" slices fa/athal.fa q/athal_slices.2M.fa --bases 2000000 --size 60000
fi
if [[ $TIER == large ]]; then
  have athal_illumina && sample athal_illumina "$(src_file athal_illumina)" $K_ATH_IL
  have gator_rnaseq   && sample gator_rnaseq   "$(src_file gator_rnaseq)"   $K_GRNA
  have gator_hifi     && sample gator_hifi     "$(src_file gator_hifi)"     $K_GHIFI
  # w11: the 10k sample without the reads in exclude_reads.tsv (a centromeric
  # satellite read whose prelim alone is ~300 s: a different problem from the
  # general case; docs/plans/heavy_query_split.md)
  if [[ -e q/gator_hifi.10k.fa && ! -e q/gator_hifi.10k.nosat.fa ]]; then
    awk -F'\t' 'NR == FNR { if ($1 !~ /^#/ && $1 != "") x[$1] = 1; next }
      /^>/ { split($0, h, /[ \t]/); keep = !(substr(h[1], 2) in x) } keep' \
      "$HERE/exclude_reads.tsv" q/gator_hifi.10k.fa > q/gator_hifi.10k.nosat.fa.tmp \
      && mv q/gator_hifi.10k.nosat.fa.tmp q/gator_hifi.10k.nosat.fa
  fi
  have chicken_rna    && sample chicken_rna    fa/chicken_rna.fa            $K_CHRNA
  have edta_gator     && sample edta           fa/edta.fa                   $K_EDTA
  if have gator_genome; then
    step q/gator_probes.all.fa "${DERIVE[@]}" probes fa/gator.fa q/gator_probes.all.fa --n $N_GPROBE --seed "$SEED"
    prefix gator_probes q/gator_probes.all.fa $K_GPROBE
    # 36 Mb of chromosome-scale sequence in 60 kb records (cf. the 35.7 Mb _J00000f runs)
    step q/gator_slices.36M.fa "${DERIVE[@]}" slices fa/gator.fa q/gator_slices.36M.fa --bases 36000000 --size 60000
  fi
  have zebrafish_genome && step q/zebrafish_slices.36M.fa "${DERIVE[@]}" slices fa/zebrafish.fa q/zebrafish_slices.36M.fa --bases 36000000 --size 60000
fi

# databases -> db/
have ecoli_genome && mkdb ecoli fa/ecoli.fa
have athal_genome && mkdb athal fa/athal.fa
have dfam_curated && mkdb dfam fa/dfam.fa
if [[ $TIER == large ]]; then
  have zfinch_genome && mkdb zfinch fa/zfinch.fa
  have gator_genome && mkdb gator fa/gator.fa
  have zebrafish_genome && mkdb zebrafish fa/zebrafish.fa
  have silva_ssu && mkdb silva fa/silva.fa
  have edta_gator && mkdb edta fa/edta.fa
  have dfam_curated && mkdb dfam_danio fa/dfam_danio.fa
fi

# ---------------------------------------------------------------- cases
# id  tier  task  shape  query  db  args  purpose
# shape: query-heavy (many queries, small db) | db-heavy (few/long queries, big db)
#        | massive (>= 10^6 queries; partition-strategy tuning) | rm (rmblastn, RM-style)
# rmblastn args are a captured RepeatMasker -lib call (tests/gates/cases/rmblastn_cases.tsv);
# the matrix is RepeatMasker's (set BLASTMAT to RepeatMasker/Matrices/ncbi/nt).
RM_ARGS='-num_alignments 9999999 -gapopen 24 -gapextend 6 -mask_level 101 -complexity_adjust -word_size 8 -xdrop_ungap 450 -xdrop_gap_final 225 -xdrop_gap 112 -min_raw_gapped_score 225 -dust no'
CASES=$(cat <<EOF
s01	small	megablast	query-heavy	q/ecoli_illumina.10k.fa	db/ecoli/ecoli	-	short reads vs a tiny genome
s02	small	megablast	massive	q/ecoli_illumina.100k.fa	db/ecoli/ecoli	-	10^5 short reads vs a tiny genome (local partition tuning)
s03	small	blastn	query-heavy	q/ecoli_illumina.1k.fa	db/ecoli/ecoli	-	blastn word 11 on short reads
s04	small	megablast	db-heavy	q/ecoli_ont.200.fa	db/ecoli/ecoli	-	long noisy reads, many HSPs per read
s05	small	blastn	db-heavy	q/ecoli_ont.200.fa	db/ecoli/ecoli	-	long noisy reads, blastn seeds
s06	small	megablast	query-heavy	q/zymo16s_hifi.1k.fa	db/ncbi16s/16S_ribosomal_RNA	-	full-length 16S vs many short subjects (preformatted db, taxonomy)
s07	small	blastn	query-heavy	q/zymo16s_hifi.200.fa	db/ncbi16s/16S_ribosomal_RNA	-	16S blastn: very many HSPs per query
s08	small	megablast	query-heavy	q/zymo16s_miseq.10k.fa	db/ncbi16s/16S_ribosomal_RNA	-	V4 amplicons vs 16S
s09	small	blastn	query-heavy	q/ncbi16s_recs.1k.fa	db/ncbi16s/16S_ribosomal_RNA	-	db records vs their own db (plan T5)
s10	small	dc-megablast	db-heavy	q/alyrata_rna.1k.fa	db/athal/athal	-	cross-species transcripts, discontiguous seeds
s11	small	blastn	db-heavy	q/dfam_te.200.fa	db/athal/athal	-	TE consensi vs a plant genome
s12	small	blastn-short	query-heavy	q/athal_probes.10k.fa	db/athal/athal	-	25-40 bp probes
s13	small	rmblastn	rm	q/athal_slices.2M.fa	db/dfam/dfam	$RM_ARGS -matrix 20p37g.matrix	RepeatMasker-style: 60 kb genome slices vs the curated Dfam library
s14	small	megablast	query-heavy	q/athal_probes.100k.fa	db/athal/athal	-	10^5 short queries, megablast
l01	large	megablast	massive	q/ecoli_illumina.1M.fa	db/ecoli/ecoli	-	10^6 reads vs a tiny db: query-side cost only
l02	large	megablast	massive	q/athal_illumina.1M.fa	db/athal/athal	-	10^6 reads vs a 119 Mb genome
l03	large	megablast	massive	q/athal_illumina.4M.fa	db/athal/athal	-	4x10^6 reads: partition size and RAM
l04	large	megablast	massive	q/gator_rnaseq.1M.fa	db/gator/gator	-	10^6 76 bp RNA-seq reads vs a 2.2 Gb genome
l05	large	megablast	massive	q/gator_rnaseq.10M.fa	db/gator/gator	-	10^7 reads: partition tails, RAM ceiling
l06	large	megablast	db-heavy	q/gator_hifi.10k.fa	db/gator/gator	-	HiFi reads vs their own genome (repeats: many HSPs)
l07	large	megablast	db-heavy	q/ecoli_ont.50430.fa	db/ecoli/ecoli	-	whole ONT run vs E. coli
l08	large	megablast	query-heavy	q/zymo16s_hifi.46147.fa	db/silva/silva	-	all full-length 16S vs SILVA NR99 (510k subjects)
l09	large	megablast	query-heavy	q/zymo16s_miseq.184033.fa	db/silva/silva	-	all V4 amplicons vs SILVA NR99
l10	large	blastn	query-heavy	q/ncbi16s_recs.20k.fa	db/ncbi16s/16S_ribosomal_RNA	-	plan T5 at scale
l11	large	dc-megablast	db-heavy	q/chicken_rna.10k.fa	db/zfinch/zfinch	-	cross-species transcripts vs a bird genome
l12	large	dc-megablast	db-heavy	q/edta.1k.fa	db/zfinch/zfinch	-	plan T3: gator TEs vs zebra finch
l13	large	blastn	db-heavy	q/edta.1k.fa	db/gator/gator	-	plan T1: TE library subset vs its genome
l14	large	blastn	db-heavy	q/dfam_te.1k.fa	db/gator/gator	-	public alternative to l13 (Dfam curated subset)
l15	large	blastn	db-heavy	q/dfam_te.1k.fa	db/zebrafish/zebrafish	-	TE consensi vs a >50%-TE genome
l16	large	blastn-short	query-heavy	q/gator_probes.100k.fa	db/gator/gator	-	plan T4: probes vs gator
l17	large	blastn-short	massive	q/gator_probes.1M.fa	db/gator/gator	-	10^6 probes
l18	large	rmblastn	rm	q/gator_slices.36M.fa	db/edta/edta	$RM_ARGS -matrix 20p43g.matrix	plan T6: RepeatMasker-style gator slices vs the EDTA library
l19	large	rmblastn	rm	q/gator_slices.36M.fa	db/dfam/dfam	$RM_ARGS -matrix 20p43g.matrix	public alternative to l18
l20	large	rmblastn	rm	q/zebrafish_slices.36M.fa	db/dfam_danio/dfam_danio	$RM_ARGS -matrix 20p37g.matrix	species library vs its own genome (zebrafish, Dfam Danio families)
l21	large	megablast	massive	q/gator_rnaseq.4M.fa	db/gator/gator	-	4x10^6 reads
l22	large	megablast	massive	q/ecoli_novaseq.100M.fa	db/ecoli/ecoli	-	10^8 NovaSeq reads vs a tiny db: query-side cost at a scale that runs for minutes
EOF
)

# per-file stats (cached, deterministic) for cases.tsv
fstats() { local f=$1 s=$1.stats; [[ -f $s ]] || { "${DERIVE[@]}" stats "$f" > "$s.tmp" && mv "$s.tmp" "$s"; }; cat "$s"; }
dbstats() {   # records, bases from blastdbcmd -info (works for every db incl. the preformatted one)
  local d=$1 s=$1.dbstats
  [[ -f $s ]] || "$BLAST_BIN/blastdbcmd" -db "$d" -info | awk '/sequences;/{gsub(",","");print $1"\t"$3}' > "$s"
  cat "$s"
}

{
  printf 'id\ttier\ttask\tshape\tquery\tdb\tq_records\tq_bases\tdb_records\tdb_bases\tparts\targs\tpurpose\n'
  while IFS=$'\t' read -r id ct task shape qf dbp args purpose; do
    in_tier "$ct" || continue
    [[ -f $qf && -f $(dirname "$dbp")/.ok ]] || { log "case $id skipped: missing $qf or $dbp"; continue; }
    qs=$(fstats "$qf"); ds=$(dbstats "$dbp")
    pdir=q/parts/$(basename "$qf" .fa)
    printf '%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\t%s\n' "$id" "$ct" "$task" "$shape" "$qf" "$dbp" \
      "$qs" "$ds" "$pdir" "$args" "$purpose"
  done <<< "$CASES"
} > cases.tsv.tmp && mv cases.tsv.tmp cases.tsv
log "cases.tsv: $(($(wc -l < cases.tsv) - 1)) cases"

# disk partitions of every case query (contiguous, balanced by bases)
tail -n +2 cases.tsv | cut -f5,11 | sort -u | while IFS=$'\t' read -r qf pdir; do
  need=0; for p in ${PARTS//,/ }; do [[ -d $pdir/P$p ]] || need=1; done
  [[ $need == 1 ]] || continue
  log "partition $qf -> $pdir P=$PARTS"; mkdir -p "$pdir"
  "${DERIVE[@]}" partition "$qf" "$pdir" --parts "$PARTS" 2>> logs/derive.log
done

# ---------------------------------------------------------------- manifest
log "checksumming"
{
  find fa q -type f -name '*.fa' | LC_ALL=C sort
  find db -type f ! -name '*.nin' ! -name '*.njs' ! -name '.ok' ! -name '*.dbstats' | LC_ALL=C sort
  echo cases.tsv
} | xargs -d '\n' sha256sum > MANIFEST.sha256.tmp && mv MANIFEST.sha256.tmp MANIFEST.sha256

ver() { "$1" -version 2>/dev/null | head -1 | sed 's/^[^:]*: //'; }
{
  printf 'key\tvalue\n'
  printf 'tier\t%s\nseed\t%s\nparts\t%s\n' "$TIER" "$SEED" "$PARTS"
  printf 'script_commit\t%s\n' "$(git -C "$HERE" rev-parse --short HEAD 2>/dev/null || echo unknown)$(git -C "$HERE" diff --quiet -- . 2>/dev/null || echo -dirty)"
  printf 'derive.py_sha256\t%s\n' "$(sha256sum < "$HERE/derive.py" | cut -d' ' -f1)"
  printf 'sources.tsv_sha256\t%s\n' "$(sha256sum < "$SOURCES" | cut -d' ' -f1)"
  printf 'python\t%s\n' "$(python3 -c 'import sys; print(sys.version.split()[0])')"
  printf 'makeblastdb\t%s (%s)\n' "$MAKEBLASTDB" "$(ver "$MAKEBLASTDB")"
  printf 'blastdbcmd\t%s (%s)\n' "$BLAST_BIN/blastdbcmd" "$(ver "$BLAST_BIN/blastdbcmd")"
  printf 'gzip\t%s\n' "$(gzip --version | head -1)"
  printf 'pigz\t%s\n' "$(command -v pigz > /dev/null && pigz --version 2>&1 | head -1 || echo none)"
  printf 'curl\t%s\n' "$(curl --version | head -1 | cut -d' ' -f1-2)"
  printf 'host\t%s\n' "$(uname -srm)"
  printf 'manifest_sha256\t%s\n' "$(sha256sum < MANIFEST.sha256 | cut -d' ' -f1)"
} > build_info.tsv
log "done: $(wc -l < MANIFEST.sha256) files in MANIFEST.sha256 (sha256 $(sha256sum < MANIFEST.sha256 | cut -c1-16)); du $(du -sh . | cut -f1)"
