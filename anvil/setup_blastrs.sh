#!/bin/bash
# Build and check everything the blast-rs tests run, on Anvil (login node or
# `sbatch -p shared -c 8 -t 2:00:00 --wrap "bash setup_blastrs.sh"`).
#
#   bash setup_blastrs.sh [--python]
#
# 1. blast-rs: the clone at $BT_ROOT/blast-rs, checked out at the pinned commit
#    (blast_rs_src.tar.gz's; unpacked there when no clone exists), the vendored
#    crates from the tarball into $BT_ROOT/vendor-crates, and an offline build: cargo build --release
#    --offline --locked --features tantan (tantan is GPL-3, used for the
#    masker tests; longdust and sdust are always in). Binaries in build/release.
# 2. stock BLAST 2.17.0: unpack the shipped tarball (fetch_stock.sh downloads
#    and md5-checks it when it was not shipped).
# 3. stock RMBlast 2.17.1: from $TT_RM_ENV (the RepeatMasker env of the
#    MaskerAide runs), version-checked; RepeatMasker's matrices for BLASTMAT.
# 4. the dataset builder's inputs: the pinned 16S tarball and the private
#    EDTA library (read from tetrimmer_work) into cache/; an existing cache/ and
#    datasets/ (pre-downloaded with build_datasets.sh --download-only) are reused as they are.
# 5. --python: a venv with polars (pip), for the database-output case's read;
#    and blast-rs's own Python package (maturin) if the build works offline.
# Writes $BT_ROOT/blastrs_env.sh (BLASTMAT, versions) and BUILD_INFO.
#
# Inputs (the upload, see UPLOAD.md):
#   $BT_ROOT/blast_rs_src.tar.gz  $BT_ROOT/ncbi-blast-2.17.0+-x64-linux.tar.gz
#   $BT_ROOT/cache/16S_ribosomal_RNA.tar.gz  $BT_ROOT/* (these scripts)

set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
PY=0; for a in "$@"; do case $a in --python) PY=1 ;; *) echo "unknown option $a" >&2; exit 2 ;; esac; done
cd "$BT_ROOT"
mkdir -p cache
[[ -f cache/16S_ribosomal_RNA.tar.gz ]] || cp "$BT_HOME/cache/16S_ribosomal_RNA.tar.gz" cache/ 2> /dev/null || true
bt_need blast_rs_src.tar.gz cache/16S_ribosomal_RNA.tar.gz || exit 1

# ---- 1. blast-rs
RUST_VERSION=1.94.1
if [[ ! -x $CARGO_HOME/bin/rustup ]]; then
  echo "[$(date)] installing rustup into $CARGO_HOME"
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs | sh -s -- -y --no-modify-path --profile minimal --default-toolchain "$RUST_VERSION"
fi
export PATH="$CARGO_HOME/bin:$PATH"
rustup toolchain install "$RUST_VERSION" --profile minimal
export RUSTUP_TOOLCHAIN=$RUST_VERSION
command -v cc > /dev/null && command -v c++ > /dev/null || module load gcc
command -v c++ > /dev/null || { echo "ERROR: no C/C++ compiler (module load gcc)" >&2; exit 1; }
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS
# the source tree is $BT_ROOT/blast-rs, a git clone of KGerhardt/blast-rs:
# checked out at the pinned commit (the one blast_rs_src.tar.gz was packed from);
# without a clone, the tarball's copy is unpacked there instead
PIN=$(tar xzOf blast_rs_src.tar.gz ./BLAST_RS_COMMIT | cut -d' ' -f1)
if [[ -d $BT_SRC/.git ]]; then
  if [[ $(git -C "$BT_SRC" rev-parse HEAD) == "$PIN" ]]; then
    echo "--- $BT_SRC: HEAD is the pinned commit $PIN"
  else
    git -C "$BT_SRC" cat-file -e "$PIN^{commit}" 2> /dev/null || git -C "$BT_SRC" fetch origin
    git -C "$BT_SRC" cat-file -e "$PIN^{commit}" 2> /dev/null \
      || { echo "ERROR: the pinned commit $PIN is not in $BT_SRC (pushed yet?)" >&2; exit 1; }
    [[ -z $(git -C "$BT_SRC" status --porcelain --untracked-files=no) ]] \
      || { echo "ERROR: $BT_SRC has local changes; commit or stash them first" >&2; exit 1; }
    echo "--- $BT_SRC: HEAD $(git -C "$BT_SRC" rev-parse --short HEAD) -> checking out the pinned commit $PIN (detached)"
    git -C "$BT_SRC" checkout -q --detach "$PIN"
  fi
elif [[ ! -e $BT_SRC ]]; then
  echo "[$(date)] no clone at $BT_SRC: unpacking blast_rs_src.tar.gz there"
  mkdir -p "$BT_SRC"
  tar xzf blast_rs_src.tar.gz -C "$BT_SRC" --exclude=./vendor-crates
elif [[ $(cut -d' ' -f1 "$BT_SRC/BLAST_RS_COMMIT" 2> /dev/null) == "$PIN" ]]; then
  echo "--- $BT_SRC: the tarball's copy of the pinned commit $PIN (unpacked earlier)"
else
  echo "[$(date)] $BT_SRC is neither a clone nor the pinned copy: replacing it with blast_rs_src.tar.gz's copy"
  rm -rf "$BT_SRC"; mkdir -p "$BT_SRC"
  tar xzf blast_rs_src.tar.gz -C "$BT_SRC" --exclude=./vendor-crates
fi
BR_COMMIT=$(tar xzOf blast_rs_src.tar.gz ./BLAST_RS_COMMIT)
# the vendored crates (offline build) live beside the tree, not in it; cargo
# finds them through this test's own CARGO_HOME
if [[ ! -f $BT_ROOT/vendor-crates/.ok-$PIN ]]; then
  rm -rf "$BT_ROOT/vendor-crates"
  tar xzf blast_rs_src.tar.gz -C "$BT_ROOT" ./vendor-crates
  touch "$BT_ROOT/vendor-crates/.ok-$PIN"
fi
mkdir -p "$CARGO_HOME"
cat > "$CARGO_HOME/config.toml" <<EOF
# written by setup_blastrs.sh: build from the vendored crates, offline
[source.crates-io]
replace-with = "vendored-sources"
[source.vendored-sources]
directory = "$BT_ROOT/vendor-crates"
EOF
JOBS=${SLURM_CPUS_PER_TASK:-8}
echo "[$(date)] cargo build --release --offline --locked --features tantan -j $JOBS  (blast-rs $BR_COMMIT)"
( cd "$BT_SRC" && CARGO_TARGET_DIR="$BT_ROOT/build" cargo build --release --offline --locked --features tantan -j "$JOBS" \
    --bin blastn --bin rmblastn --bin makeblastdb --bin blastres )
for b in blastn rmblastn makeblastdb blastres; do bt_need "$BT_BRS_BIN/$b" || exit 1; done

# ---- 2. stock BLAST
if [[ ! -x $BT_STOCK_BIN/blastn ]]; then
  [[ -f ncbi-blast-2.17.0+-x64-linux.tar.gz ]] || bash "$BT_HOME/fetch_stock.sh"
  tar xzf ncbi-blast-2.17.0+-x64-linux.tar.gz -C "$BT_ROOT"
fi
"$BT_STOCK_BIN/blastn" -version | grep -q 'blastn: 2.17.0+' || { echo "ERROR: $BT_STOCK_BIN/blastn is not 2.17.0" >&2; exit 1; }

# ---- 3. stock RMBlast and the matrices
# the first rmblastn that reports 2.17.1, from: $BT_RMB_BIN, the RepeatMasker env,
# RepeatMasker.conf's RMBLAST_DIR, anything named bin/rmblastn under tetrimmer_work,
# and the PATH (every candidate is listed)
cands=("$BT_RMB_BIN/rmblastn" "$TT_RM_ENV/bin/rmblastn")
for conf in "$TT_RM_ENV"/share/RepeatMasker/RepeatMasker.conf "$TT_RM_ENV"/share/repeatmasker*/RepeatMasker.conf; do
  [[ -f $conf ]] && cands+=("$(perl -0777 -ne "print \$1 if /'RMBLAST_DIR'\s*=>\s*\{.*?'value'\s*=>\s*'([^']*)'/s" "$conf")/rmblastn")
done
while IFS= read -r f; do cands+=("$f"); done < <(find "$TT_ROOT" -maxdepth 4 -path '*/bin/rmblastn' 2> /dev/null)
command -v rmblastn > /dev/null && cands+=("$(command -v rmblastn)")
RMB=""
echo "--- rmblastn candidates"
for f in "${cands[@]}"; do
  [[ -x $f ]] || { echo "  (missing) $f"; continue; }
  v=$("$f" -version 2> /dev/null | head -1); echo "  $f: $v"
  [[ -z $RMB && $v == *"rmblastn: 2.17.1+"* ]] && RMB=$(dirname "$f")
done
[[ -n $RMB ]] || { echo "ERROR: no RMBlast 2.17.1 rmblastn found (candidates above)" >&2; exit 1; }
export BT_RMB_BIN=$RMB
echo "--- stock RMBlast: $BT_RMB_BIN"
MAT=$(find "$TT_RM_ENV/share" "$BT_RMB_BIN/../share" -maxdepth 4 -type d -path '*Matrices/ncbi/nt' 2> /dev/null | head -1)
bt_need "$MAT/20p43g.matrix" || exit 1

# ---- 4. dataset builder inputs
mkdir -p cache
if [[ ! -f cache/edta_gator.fa ]]; then
  if [[ -f $BT_TE_LIB ]]; then cp "$BT_TE_LIB" cache/edta_gator.fa; else echo "NOTE: no EDTA library; cases l12 l13 l18 will be skipped"; fi
fi

# ---- 5. python (optional)
PYV=none
if (( PY )); then
  module load python 2> /dev/null || true
  python3 -m venv "$BT_ROOT/venv" && "$BT_ROOT/venv/bin/pip" install -q polars maturin && PYV=$("$BT_ROOT/venv/bin/python" -c 'import polars; print("polars", polars.__version__)')
  ( cd "$BT_SRC/python" && CARGO_TARGET_DIR="$BT_ROOT/build-py" "$BT_ROOT/venv/bin/maturin" build --release --offline -q \
      -o "$BT_ROOT/wheels" && "$BT_ROOT/venv/bin/pip" install -q "$BT_ROOT"/wheels/*.whl && PYV="$PYV + blast_rs" ) \
    || echo "NOTE: blast_rs Python package not built (polars still reads the Parquet files)"
fi

cat > "$BT_ROOT/blastrs_env.sh" <<EOF
# written by setup_blastrs.sh $(date -Iseconds)
export BLASTMAT=$MAT
export BT_RMB_BIN=$BT_RMB_BIN
$( (( PY )) && echo "export BT_PY=$BT_ROOT/venv/bin/python" )
EOF
cat > "$BT_ROOT/BUILD_INFO" <<EOF
built     $(date -Iseconds) on $(hostname)
blast-rs  $BR_COMMIT (features: tantan; $BT_BRS_BIN)
rustc     $(rustc --version)
cc        $(cc --version | head -1)
stock     $("$BT_STOCK_BIN/blastn" -version | head -1) ($BT_STOCK_BIN)
rmblast   $("$BT_RMB_BIN/rmblastn" -version | head -1) ($BT_RMB_BIN)
BLASTMAT  $MAT
python    $PYV
EOF
cat "$BT_ROOT/BUILD_INFO"
# a two-second smoke test: stock and blast-rs on 3 records of the EDTA library vs itself
if [[ -f cache/edta_gator.fa ]]; then
  S=$BT_WORK/smoke; mkdir -p "$S"
  head -6 cache/edta_gator.fa > "$S/q.fa"
  "$BT_STOCK_BIN/makeblastdb" -dbtype nucl -in "$S/q.fa" -out "$S/q" > /dev/null
  "$BT_STOCK_BIN/blastn" -query "$S/q.fa" -db "$S/q" -outfmt 6 > "$S/stock.tsv"
  "$BT_BRS_BIN/blastn" -query "$S/q.fa" -db "$S/q" -outfmt 6 -warts-and-all > "$S/brs.tsv"
  cmp "$S/stock.tsv" "$S/brs.tsv" && echo "smoke: identical ($(wc -l < "$S/stock.tsv") lines)"
fi
echo "[$(date)] ready. Next: the datasets (README step 3)."
