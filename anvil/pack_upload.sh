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
#   logs/                               for the sbatch --output files
#   MANIFEST.txt                        sha256 of every file here, root-relative
#
#   bash pack_upload.sh            (env: BLAST_RS_REF, MA_A_REF, MA_B_REF)
#
# The tarballs, cache/, logs/ and MANIFEST.txt are git-ignored.

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BLAST_RS=${BLAST_RS:-$(cd "$HERE/.." && pwd)}            # this repo
MASKERAIDE=${MASKERAIDE:-$HOME/rmfast-work/rs/rmpr}
BLAST_RS_REF=${BLAST_RS_REF:-HEAD}
MA_A_REF=${MA_A_REF:-998c733}
MA_B_REF=${MA_B_REF:-feat/blastrs-hits}
STOCK_TGZ=${STOCK_TGZ:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+-x64-linux.tar.gz}
TGZ16S=${TGZ16S:-$HOME/rmfast-work/blastn-corpus/dl/16S_ribosomal_RNA.tar.gz}
STAGE=$(mktemp -d "$HOME/rmfast-work/pack.XXXX")      # ext4 staging (cargo vendor is many small files)
trap 'rm -rf "$STAGE"' EXIT
B=$HERE; T=$HERE
mkdir -p "$B/cache" "$B/logs"
touch "$B/logs/.keep"
rm -f "$B"/blast_rs_src.tar.gz "$B"/maskeraide_src_?.tar.gz "$B/MANIFEST.txt"

echo "[$(date)] blast-rs $BLAST_RS_REF"
git -C "$BLAST_RS" rev-parse --verify -q "$BLAST_RS_REF^{commit}" > /dev/null
mkdir -p "$STAGE/brs"
git -C "$BLAST_RS" archive "$BLAST_RS_REF" | tar x -C "$STAGE/brs"
git -C "$BLAST_RS" log -1 --format='%H %cI %s' "$BLAST_RS_REF" > "$STAGE/brs/BLAST_RS_COMMIT"
( cd "$STAGE/brs" && nice cargo vendor --locked vendor-crates > /dev/null )
tar czf "$B/blast_rs_src.tar.gz" -C "$STAGE/brs" .
echo "  $(cut -c1-90 "$STAGE/brs/BLAST_RS_COMMIT")"

echo "[$(date)] stock BLAST, pinned 16S"
[[ $(md5sum < "$STOCK_TGZ" | cut -d' ' -f1) == bdec166721de3b55f90a3badc83538e8 ]] || { echo "stock tarball md5 mismatch" >&2; exit 1; }
[[ $(md5sum < "$TGZ16S" | cut -d' ' -f1) == 13447ce4e702ca82d7148c65f4cd6fdf ]] || { echo "16S tarball md5 mismatch" >&2; exit 1; }
cp "$STOCK_TGZ" "$B/"
cp "$TGZ16S" "$B/cache/"

for build in A B; do
  ref=MA_${build}_REF; ref=${!ref}
  echo "[$(date)] MaskerAide $build = $ref"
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
