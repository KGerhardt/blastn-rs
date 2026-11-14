#!/bin/bash
# Build the upload for the blast-rs Anvil tests (run LOCALLY): one tree,
# upload/, whose CONTENTS go into /anvil/scratch/x-gerhardt/blastrs (the root
# of everything this test writes on Anvil). MANIFEST.txt has root-relative paths.
#
#   blast_rs_src.tar.gz                 blast-rs at BLAST_RS_REF + vendor-crates/ (offline build)
#   ncbi-blast-2.17.0+-x64-linux.tar.gz stock BLAST (md5 bdec1667...)
#   cache/16S_ribosomal_RNA.tar.gz      the pinned 2026-11-05 build (md5 13447ce4...)
#   anvil/                              these scripts (this directory of the repo)
#   maskeraide_src_A.tar.gz             MaskerAide MA_A_REF (old engine)
#   maskeraide_src_B.tar.gz             MaskerAide MA_B_REF (current blast-rs)
#     anvil/maskeraide/                 setup_maskeraide.sh, run_maskeraide.sbatch and
#                                       env_sandbox.sh (with MA_BUILD: writes under the
#                                       blastrs root, reads tetrimmer_work), run_ma_*.sbatch
#   logs/                               for the sbatch --output files
#
#   bash pack_upload.sh            (env: BLAST_RS_REF, MA_A_REF, MA_B_REF)
#
# Only committed code travels (git archive), so Anvil builds commits that exist.
# An existing cache/ or datasets/ on Anvil is left alone (the 16S tarball here is
# the same pinned file; copying it over an identical one changes nothing).

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
BLAST_RS=${BLAST_RS:-$(cd "$HERE/.." && pwd)}            # this repo
MASKERAIDE=${MASKERAIDE:-$HOME/rmfast-work/rs/rmpr}
BLAST_RS_REF=${BLAST_RS_REF:-HEAD}
MA_A_REF=${MA_A_REF:-998c733}
MA_B_REF=${MA_B_REF:-feat/blastrs-hits}
STOCK_TGZ=${STOCK_TGZ:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+-x64-linux.tar.gz}
TGZ16S=${TGZ16S:-$HOME/rmfast-work/blastn-corpus/dl/16S_ribosomal_RNA.tar.gz}
UP=$HERE/upload
STAGE=$(mktemp -d "$HOME/rmfast-work/pack.XXXX")      # ext4 staging (cargo vendor is many small files)
trap 'rm -rf "$STAGE"' EXIT
B=$UP; T=$UP
rm -rf "$UP"; mkdir -p "$B/cache" "$B/anvil/maskeraide" "$B/logs"
touch "$B/logs/.keep"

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

echo "[$(date)] scripts"
for f in README.md UPLOAD.md bt_env.sh bt.py setup_blastrs.sh fetch_stock.sh prepare.sh run_task.sbatch submit_grid.sh \
         compare.sh dbcheck.sbatch maskers.sh masker_eval.py workloads.tsv dryrun_local.sh workloads_local.tsv \
         calibration.tsv pack_upload.sh; do
  cp "$HERE/$f" "$B/anvil/"
done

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
cp "$HERE"/maskeraide/* "$B/anvil/maskeraide/"

( cd "$B" && find . -type f ! -name MANIFEST.txt ! -name .keep | sed 's|^\./||' | LC_ALL=C sort | xargs -d '\n' sha256sum > MANIFEST.txt )
du -sh "$B"
echo "upload: copy the CONTENTS of upload/ into /anvil/scratch/x-gerhardt/blastrs (UPLOAD.md)"
