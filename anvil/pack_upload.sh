#!/bin/bash
# Add the build inputs for the Anvil tests to THIS directory (run LOCALLY), so
# that uploading the contents of anvil/ into /anvil/scratch/x-gerhardt/blastrs
# is the whole upload:
#
#   blast_rs_src.tar.gz                 blast-rs at BLAST_RS_REF (pushed) + vendored crates (offline build)
#   ncbi-blast-2.17.0+-x64-linux.tar.gz stock BLAST (md5 bdec1667...)
#   cache/16S_ribosomal_RNA.tar.gz      the pinned 2026-11-05 build (md5 13447ce4...)
#   maskeraide_src_A.tar.gz             MaskerAide MA_A_REF (old engine)
#   maskeraide_src_B.tar.gz             MaskerAide MA_B_REF (current blast-rs)
#   inputs/GATOR_GENOME.fa.mod.gz       the EDTA-renamed gator genome (MaskerAide runs, maskers)
#   inputs/GCF_030867095.1.fa.mod.EDTA.TElib.fa   its EDTA library
#   maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out.gz   stock RepeatMasker's .out on it
#                                       (the reference MaskerAide is proved equal to; the masker truth set)
#   logs/                               for the sbatch --output files
#   MANIFEST.txt                        sha256 of every file here, root-relative
#
#   bash pack_upload.sh            (env: BLAST_RS_REF, MA_A_REF, MA_B_REF)
#
# The tarballs, cache/, inputs/, maskeraide_runs/, logs/ and MANIFEST.txt are git-ignored.

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BLAST_RS=${BLAST_RS:-$(cd "$HERE/.." && pwd)}            # this repo
MASKERAIDE=${MASKERAIDE:-$HOME/rmfast-work/rs/rmpr}
BLAST_RS_REF=${BLAST_RS_REF:-HEAD}
MA_A_REF=${MA_A_REF:-998c733}
MA_B_REF=${MA_B_REF:-feat/blastrs-hits}
STOCK_TGZ=${STOCK_TGZ:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+-x64-linux.tar.gz}
TGZ16S=${TGZ16S:-$HOME/rmfast-work/blastn-corpus/dl/16S_ribosomal_RNA.tar.gz}
NT=/mnt/c/Users/kenji/Desktop/kenji_side_hustles/new_tetrimmer/anvil
GENOME_GZ=${GENOME_GZ:-$NT/upload/data/GATOR_GENOME.fa.mod.gz}
TE_LIB=${TE_LIB:-$NT/upload/data/GCF_030867095.1.fa.mod.EDTA.TElib.fa}
RM_REF_OUT=${RM_REF_OUT:-$NT/repeatmasker/GATOR_GENOME.fa.mod.out}
STAGE=$(mktemp -d "$HOME/rmfast-work/pack.XXXX")      # ext4 staging (cargo vendor is many small files)
trap 'rm -rf "$STAGE"' EXIT
B=$HERE; T=$HERE
mkdir -p "$B/cache" "$B/logs"
touch "$B/logs/.keep"
rm -f "$B/MANIFEST.txt"
# a tarball already built from the same commit is kept as is (same bytes, same
# sha256: nothing new to upload); only a changed commit rebuilds it
same_commit() { # TARBALL STAMP_FILE REPO REF
  [[ -f $1 ]] && [[ $(tar xzOf "$1" "./$2" 2> /dev/null | cut -d' ' -f1) == $(git -C "$3" rev-parse "$4^{commit}") ]]
}

echo "[$(date)] blast-rs $BLAST_RS_REF"
git -C "$BLAST_RS" rev-parse --verify -q "$BLAST_RS_REF^{commit}" > /dev/null
if same_commit "$B/blast_rs_src.tar.gz" BLAST_RS_COMMIT "$BLAST_RS" "$BLAST_RS_REF"; then
  echo "  unchanged, kept: $(tar xzOf "$B/blast_rs_src.tar.gz" ./BLAST_RS_COMMIT | cut -c1-90)"
else
rm -f "$B/blast_rs_src.tar.gz"
mkdir -p "$STAGE/brs"
git -C "$BLAST_RS" archive "$BLAST_RS_REF" | tar x -C "$STAGE/brs"
git -C "$BLAST_RS" log -1 --format='%H %cI %s' "$BLAST_RS_REF" > "$STAGE/brs/BLAST_RS_COMMIT"
( cd "$STAGE/brs" && nice cargo vendor --locked vendor-crates > /dev/null )
tar czf "$B/blast_rs_src.tar.gz" -C "$STAGE/brs" .
echo "  $(cut -c1-90 "$STAGE/brs/BLAST_RS_COMMIT")"
fi

echo "[$(date)] stock BLAST, pinned 16S"
[[ $(md5sum < "$STOCK_TGZ" | cut -d' ' -f1) == bdec166721de3b55f90a3badc83538e8 ]] || { echo "stock tarball md5 mismatch" >&2; exit 1; }
[[ $(md5sum < "$TGZ16S" | cut -d' ' -f1) == 13447ce4e702ca82d7148c65f4cd6fdf ]] || { echo "16S tarball md5 mismatch" >&2; exit 1; }
cmp -s "$STOCK_TGZ" "$B/$(basename "$STOCK_TGZ")" || cp "$STOCK_TGZ" "$B/"      # same file: left untouched
cmp -s "$TGZ16S" "$B/cache/$(basename "$TGZ16S")" || cp "$TGZ16S" "$B/cache/"

echo "[$(date)] gator genome, EDTA library, stock RepeatMasker .out (reference)"
mkdir -p "$B/inputs" "$B/maskeraide_runs/rm_edta_lib"
cmp -s "$GENOME_GZ" "$B/inputs/GATOR_GENOME.fa.mod.gz" || cp "$GENOME_GZ" "$B/inputs/GATOR_GENOME.fa.mod.gz"
cmp -s "$TE_LIB" "$B/inputs/$(basename "$TE_LIB")" || cp "$TE_LIB" "$B/inputs/"
[[ -f $B/maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out.gz ]] \
  || gzip -c "$RM_REF_OUT" > "$B/maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out.gz"

for build in A B; do
  ref=MA_${build}_REF; ref=${!ref}
  echo "[$(date)] MaskerAide $build = $ref"
  if same_commit "$T/maskeraide_src_$build.tar.gz" MASKERAIDE_COMMIT "$MASKERAIDE" "$ref"; then
    echo "  unchanged, kept"; continue
  fi
  rm -f "$T/maskeraide_src_$build.tar.gz"
  rm -rf "$STAGE/ma"; mkdir -p "$STAGE/ma"
  git -C "$MASKERAIDE" archive "$ref" | tar x -C "$STAGE/ma"
  git -C "$MASKERAIDE" log -1 --format='%H %cI %s' "$ref" > "$STAGE/ma/MASKERAIDE_COMMIT"
  ( cd "$STAGE/ma" && nice cargo vendor --locked vendor-crates > /dev/null )
  tar czf "$T/maskeraide_src_$build.tar.gz" -C "$STAGE/ma" .
  echo "  $(cut -c1-90 "$STAGE/ma/MASKERAIDE_COMMIT")"
  echo "  blast-rs $(cut -c1-60 "$STAGE/ma/blast-rs/BLAST_RS_COMMIT" 2> /dev/null || echo '?')"
done

( cd "$B" && find . -type f ! -name MANIFEST.txt ! -name .keep ! -path './upload/*' ! -path '*/__pycache__/*' | sed 's|^\./||' | LC_ALL=C sort | xargs -d '\n' sha256sum > MANIFEST.txt )
du -sh "$B"
echo "upload: copy the CONTENTS of this directory (anvil/) into /anvil/scratch/x-gerhardt/blastrs (UPLOAD.md)"
