#!/bin/bash
# Build MaskerAide (the Rust RepeatMasker port: rmfast / rmpr / famdb-rs) on
# Anvil from the staged source, with its searches in process on blast-rs (the
# Rust rmblastn), plus blast-rs's standalone drop-in `rmblastn`; then
# smoke-test both against the stock RepeatMasker in $TT_RM_ENV.
#
#   bash setup_maskeraide.sh              # install rust if missing, build, test
#   bash setup_maskeraide.sh --no-test    # skip the parity smoke test
#   MA_BUILD=A bash setup_maskeraide.sh   # one of several builds side by side, for the
#                                         # blast-rs tests: /anvil/scratch/x-gerhardt/blastrs/
#                                         # maskeraide_src_A.tar.gz -> .../blastrs/maskeraide_A;
#                                         # every write under .../blastrs (blast-rs anvil/README.md)
#
# Runs fine on a login node (the build is a few minutes on 8 cores); or submit
# it with sbatch -p shared -c 8 -t 1:00:00.
#
# Inputs (placed by the upload mirror, see collect_inputs.sh):
#   $TT_ROOT/maskeraide_src.tar.gz   git archive of the crate + vendored crates
#                                    (in vendor-crates/; vendor/ is the crate's own)
#                                    (the build is --offline: no crates.io, no
#                                    GitHub access needed)
#                                    (blast-rs is included, in src/blast-rs/)
#   $TT_RM_ENV                       stock RepeatMasker env (setup_rm_env.sh);
#                                    MaskerAide uses its RepeatMaskerConfig.pm,
#                                    Matrices, rmblastn, trf and FamDB data, and
#                                    links the libhdf5 FamDB's h5py already
#                                    uses there. The env is only read, never
#                                    modified: no conda solve happens here.
#                                    Its hdf5 package lacks headers (a corrupt
#                                    pkgs-cache extraction), so the exact package
#                                    it records is downloaded for them.
#
# Outputs:
#   $RUSTUP_HOME, $CARGO_HOME        rust 1.94.1 via rustup (minimal profile)
#   $TT_MA/hdf5/                     that hdf5 package (checksum-verified) and
#                                    the build prefix: its headers + a link to
#                                    $TT_RM_ENV/lib
#   $TT_MA/src                       unpacked source. KEEP IT: the binaries read
#                                    src/data/repeat_annotation_data.json from
#                                    here (path compiled in; RMPR_DATA overrides)
#   $TT_MA/target/release/           rmfast, rmpr, famdb-rs
#   $TT_MA/target-blast-rs/release/  rmblastn, makeblastdb (blast-rs's drop-ins)
#   $TT_MA/bin/                      symlinks to the above
#   $TT_MA/rmblast_blastrs/          an RMBLAST_DIR for STOCK RepeatMasker:
#                                    blast-rs's rmblastn and makeblastdb + links
#                                    to the other stock RMBlast tools
#   $TT_MA/maskeraide_env.sh         source this in run scripts (PATH, RMFAST_RM_DIR)
#   $TT_MA/BUILD_INFO                commit, toolchain and library versions
#
# The rust toolchain is pinned to the one parity was measured with (1.94.1).
# libhdf5 is whatever $TT_RM_ENV has (the bindings accept 1.8.5 - 2.2.0); it
# only serves FamDB reads, and the rpath points the binaries at that copy.

set -euo pipefail

HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module load anaconda
CONDA_BASE="$(conda info --base)"
source "$CONDA_BASE/etc/profile.d/conda.sh"
source "$HERE/env_sandbox.sh"
sandbox_assert || exit 1
sandbox_report

TEST=1
for a in "$@"; do
  case "$a" in
    --no-test)  TEST=0 ;;
    *) echo "unknown option $a" >&2; exit 2 ;;
  esac
done

TARBALL="$TT_ROOT/maskeraide_src.tar.gz"
# MA_BUILD=X: a build of its own under the blast-rs test root (without it: as before)
if [[ -n ${MA_BUILD:-} ]]; then
  # this build belongs to the blast-rs test root: everything it writes goes
  # there (install, caches, toolchain, tmp); tetrimmer_work is only read
  MA_ROOT=/anvil/scratch/x-gerhardt/blastrs
  export TT_MA="$MA_ROOT/maskeraide_${MA_BUILD}"
  export TMPDIR="$MA_ROOT/tmp" TMP="$MA_ROOT/tmp" TEMP="$MA_ROOT/tmp"
  export CARGO_HOME="$MA_ROOT/.cargo" RUSTUP_HOME="$MA_ROOT/.rustup"
  export XDG_CACHE_HOME="$MA_ROOT/.cache" PIP_CACHE_DIR="$MA_ROOT/.cache/pip"
  export PYTHONPYCACHEPREFIX="$MA_ROOT/.cache/pycache" MPLCONFIGDIR="$MA_ROOT/.cache/matplotlib"
  mkdir -p "$TMPDIR" "$CARGO_HOME" "$RUSTUP_HOME" "$PIP_CACHE_DIR" "$PYTHONPYCACHEPREFIX" "$MPLCONFIGDIR"
  TARBALL="$MA_ROOT/maskeraide_src_${MA_BUILD}.tar.gz"
  echo "--- build $MA_BUILD: $TARBALL -> $TT_MA"
fi
layout_check "$TARBALL" "$TT_RM_ENV" || exit 1

# ---- 1. toolchain -------------------------------------------------------------
RUST_VERSION=1.94.1

# libhdf5: $TT_RM_ENV's own library, plus the headers from the very package it
# was installed from (conda-meta records its URL and checksums).
H5META=$(ls "$TT_RM_ENV"/conda-meta/hdf5-[0-9]*.json 2>/dev/null | head -1)
[[ -n "$H5META" ]] || { echo "ERROR: no hdf5 package recorded in $TT_RM_ENV/conda-meta" >&2; exit 1; }
H5PKG="$TT_MA/hdf5/pkg"
H5=$TT_MA/hdf5/prefix
mkdir -p "$TT_MA/hdf5"
"$CONDA_BASE/bin/python" - "$H5META" "$TT_MA/hdf5" <<'PY'
import hashlib, json, os, sys, urllib.request
meta, out = json.load(open(sys.argv[1])), sys.argv[2]
url = meta["url"]
fn = os.path.join(out, url.rsplit("/", 1)[1])
want = meta.get("sha256"), meta.get("md5")
def ok(path):
    if not os.path.exists(path):
        return False
    b = open(path, "rb").read()
    if want[0]:
        return hashlib.sha256(b).hexdigest() == want[0]
    return hashlib.md5(b).hexdigest() == want[1]
print(f"--- hdf5 {meta['version']} {meta['build']} ({url})")
if not ok(fn):
    print(f"[download] {url}")
    urllib.request.urlretrieve(url, fn)
    if not ok(fn):
        sys.exit(f"ERROR: checksum mismatch for {fn}")
pkg = os.path.join(out, "pkg")
stamp = os.path.join(pkg, ".extracted-" + meta["build"])
if not os.path.exists(stamp):
    import shutil
    from conda_package_handling import api
    shutil.rmtree(pkg, ignore_errors=True)
    api.extract(fn, dest_dir=pkg)
    open(stamp, "w").close()
print("  package verified and extracted")
PY
rm -rf "$H5"; mkdir -p "$H5"
ln -s "$H5PKG/include" "$H5/include"
ln -s "$TT_RM_ENV/lib" "$H5/lib"
layout_check "$H5/include/hdf5.h" "$H5/include/H5pubconf.h" || exit 1
H5SO=$(ls "$TT_RM_ENV"/lib/libhdf5.so* 2>/dev/null | head -1)
[[ -n "$H5SO" ]] || { echo "ERROR: no libhdf5.so in $TT_RM_ENV/lib" >&2; exit 1; }
HDF5_VER=$(awk '/#define H5_VERSION /{gsub(/"/,"",$3); print $3}' "$H5/include/H5pubconf.h")
echo "--- libhdf5 $HDF5_VER: headers $H5PKG/include, library $TT_RM_ENV/lib"

if [[ ! -x "$CARGO_HOME/bin/rustup" ]]; then
  echo "[$(date)] installing rustup into $CARGO_HOME / $RUSTUP_HOME"
  curl --proto '=https' --tlsv1.2 -sSf https://sh.rustup.rs \
    | sh -s -- -y --no-modify-path --profile minimal --default-toolchain "$RUST_VERSION"
fi
export PATH="$CARGO_HOME/bin:$PATH"
rustup toolchain install "$RUST_VERSION" --profile minimal
export RUSTUP_TOOLCHAIN="$RUST_VERSION"
# The linker and the C code in mimalloc/ring need a C compiler.
if ! command -v cc > /dev/null; then module load gcc; fi
command -v cc > /dev/null || { echo "ERROR: no C compiler (cc); try: module load gcc" >&2; exit 1; }
# RUSTFLAGS in the environment would replace the rpath set in config.toml.
unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS
echo "--- toolchain"
rustc --version
cargo --version
echo "  cc: $(cc --version | head -1)"

# ---- 2. source ----------------------------------------------------------------
SRC="$TT_MA/src"
echo "[$(date)] unpacking $TARBALL -> $SRC"
rm -rf "$SRC"
mkdir -p "$SRC"
tar xzf "$TARBALL" -C "$SRC"
COMMIT=$(cat "$SRC/MASKERAIDE_COMMIT" 2>/dev/null || echo unknown)
echo "  commit $COMMIT"
BR_SRC="$SRC/blast-rs"
layout_check "$BR_SRC/Cargo.toml" || { echo "ERROR: this MaskerAide does not include blast-rs" >&2; exit 1; }
BR_COMMIT=$(cat "$BR_SRC/BLAST_RS_COMMIT" 2>/dev/null || echo unknown)
echo "  blast-rs commit $BR_COMMIT"

# The repo's .cargo/config.toml names the workstation's conda env; replace it
# with this env, and build from the vendored crates.
mkdir -p "$SRC/.cargo"
cat > "$SRC/.cargo/config.toml" <<EOF
# Written by setup_maskeraide.sh on Anvil.
[env]
HDF5_DIR = "$H5"

[target.x86_64-unknown-linux-gnu]
rustflags = ["-C", "link-args=-Wl,-rpath,$TT_RM_ENV/lib"]

[source.crates-io]
replace-with = "vendored-sources"

[source.vendored-sources]
directory = "vendor-crates"
EOF

# ---- 3. build -----------------------------------------------------------------
export CARGO_TARGET_DIR="$TT_MA/target"
JOBS=${SLURM_CPUS_PER_TASK:-8}
echo "[$(date)] cargo build --release --offline --locked -j $JOBS"
( cd "$SRC" && cargo build --release --offline --locked -j "$JOBS" )
REL="$CARGO_TARGET_DIR/release"
mkdir -p "$TT_MA/bin"
for b in rmfast rmpr famdb-rs; do
  [[ -x "$REL/$b" ]] || { echo "ERROR: $REL/$b was not built" >&2; exit 1; }
  ln -sf "$REL/$b" "$TT_MA/bin/$b"
done
# Builds with trf-server/ (TRF as an in-memory server) put it beside rmfast,
# where rmfast looks for it; without it rmfast would quietly run the trf program.
if [[ -d "$SRC/trf-server" ]]; then
  [[ -x "$REL/trf-server" ]] || { echo "ERROR: $REL/trf-server was not built" >&2; exit 1; }
  echo "  trf-server: $REL/trf-server"
fi

# blast-rs's standalone rmblastn. Cargo resolves optional dependencies even
# with their features off, so a blast-rs with a `store` feature (arrow/parquet,
# which MaskerAide's vendor set lacks) is built from blast-rs's own vendored
# crates, unpacked to $TT_ROOT/vendor-crates by setup_blastrs.sh; an older
# blast-rs from MaskerAide's.
BR_VENDOR="$SRC/vendor-crates"
if grep -q '^store *=' "$BR_SRC/Cargo.toml"; then
  BR_VENDOR="$TT_ROOT/vendor-crates"
  [[ -d $BR_VENDOR/arrow-array ]] || { echo "ERROR: $BR_VENDOR lacks arrow-array: run setup_blastrs.sh first" >&2; exit 1; }
fi
mkdir -p "$BR_SRC/.cargo"
cat > "$BR_SRC/.cargo/config.toml" <<EOF
# Written by setup_maskeraide.sh on Anvil.
[source.crates-io]
replace-with = "vendored-sources"

[source.vendored-sources]
directory = "$BR_VENDOR"
EOF
# blast-rs's own lockfile may name patch versions the vendor set (resolved
# with MaskerAide's lockfile) lacks: without it cargo resolves against the
# vendored crates, offline.
rm -f "$BR_SRC/Cargo.lock"
# The drop-ins need no default features (store, python helpers).
BR_FEAT=(); grep -q '^store *=' "$BR_SRC/Cargo.toml" && BR_FEAT=(--no-default-features)
# its Python workspace member (python/) is not vendored either
sed -i '/^\[workspace\]/,/^members/d' "$BR_SRC/Cargo.toml"
echo "[$(date)] blast-rs: cargo build --release --offline ${BR_FEAT[*]} --bin rmblastn --bin makeblastdb"
( cd "$BR_SRC" && CARGO_TARGET_DIR="$TT_MA/target-blast-rs" cargo build --release --offline -j "$JOBS" "${BR_FEAT[@]}" --bin rmblastn --bin makeblastdb )
BR_REL="$TT_MA/target-blast-rs/release"
for b in rmblastn makeblastdb; do
  [[ -x "$BR_REL/$b" ]] || { echo "ERROR: $BR_REL/$b was not built" >&2; exit 1; }
done
ln -sf "$BR_REL/rmblastn" "$TT_MA/bin/rmblastn-blast-rs"

# libhdf5 must resolve into $TT_RM_ENV, not a system or module copy.
H5LIB=$(ldd "$REL/rmfast" | awk '/libhdf5/{print $3; exit}')
case "$H5LIB" in
  "$TT_RM_ENV"/*) echo "  libhdf5 -> $H5LIB" ;;
  *) echo "ERROR: rmfast links libhdf5 from '$H5LIB', expected $TT_RM_ENV/lib" >&2; exit 1 ;;
esac

# ---- 4. run environment ---------------------------------------------------------
# The stock RepeatMasker directory (RepeatMaskerConfig.pm, Matrices/,
# Libraries/). MaskerAide reads the configured rmblastn/trf/FamDB paths from
# it and shares its library cache, so both runs use the same is.lib.
RM_CONF=$(find "$TT_RM_ENV/share" -maxdepth 3 -name RepeatMaskerConfig.pm | head -1)
[[ -n "$RM_CONF" ]] || { echo "ERROR: no RepeatMaskerConfig.pm under $TT_RM_ENV/share" >&2; exit 1; }
RM_DIR=$(dirname "$RM_CONF")
# The engine paths stock RepeatMasker is configured with ('value' entries in
# RepeatMaskerConfig.pm), falling back to this env's copies if a configured
# path is absent. They are exported under RepeatMasker's own override names,
# which MaskerAide honours too, so both runs use the same binaries and data.
cfg_value() { perl -0777 -ne "print \$1 if /'$1'\s*=>\s*\{.*?'value'\s*=>\s*'([^']*)'/s" "$RM_CONF"; }
RMBLAST=$(cfg_value RMBLAST_DIR); TRF=$(cfg_value TRF_PRGM); FAMDB=$(cfg_value FAMDB_DIR)
[[ -x "$RMBLAST/rmblastn" ]] || RMBLAST="$TT_RM_ENV/bin"
[[ -x "$TRF" ]] || TRF="$TT_RM_ENV/bin/trf"
[[ -e "$FAMDB/famdb.py" ]] || FAMDB=$(dirname "$(find "$TT_RM_ENV/share" -maxdepth 2 -name famdb.py | head -1)")
for f in "$RMBLAST/rmblastn" "$RMBLAST/makeblastdb" "$TRF" "$FAMDB/famdb.py"; do
  [[ -e "$f" ]] || { echo "ERROR: $f not found (from $RM_CONF or $TT_RM_ENV)" >&2; exit 1; }
done
# An RMBLAST_DIR that gives STOCK RepeatMasker blast-rs's rmblastn and
# makeblastdb, and the stock RMBlast for anything else its config checks for.
BRDIR="$TT_MA/rmblast_blastrs"
rm -rf "$BRDIR"; mkdir -p "$BRDIR"
for f in "$RMBLAST"/*; do
  case "$(basename "$f")" in rmblastn|makeblastdb) ;; *) ln -s "$f" "$BRDIR/$(basename "$f")" ;; esac
done
ln -s "$BR_REL/rmblastn" "$BRDIR/rmblastn"
ln -s "$BR_REL/makeblastdb" "$BRDIR/makeblastdb"
"$BRDIR/rmblastn" -version | grep -q 'rmblastn: 2.17.1+' \
  || { echo "ERROR: $BRDIR/rmblastn -version is not what RepeatMasker expects" >&2; exit 1; }

cat > "$TT_MA/maskeraide_env.sh" <<EOF
# Written by setup_maskeraide.sh ($(date -Iseconds)). Source after env_sandbox.sh.
export PATH="$TT_MA/bin:\$PATH"
export RMFAST_RM_DIR="$RM_DIR"
export RMBLAST_DIR="$RMBLAST"
export TRF_PRGM="$TRF"
export FAMDB_DIR="$FAMDB"
# For stock RepeatMasker on blast-rs (run_rm_blastrs.sbatch): its RMBLAST_DIR
export BLASTRS_RMBLAST_DIR="$BRDIR"
EOF
cat > "$TT_MA/BUILD_INFO" <<EOF
built      $(date -Iseconds) on $(hostname)
commit     $COMMIT
blast-rs   $BR_COMMIT
searches   rmfast: in process on blast-rs (RMFAST_RMBLASTN=external: $RMBLAST/rmblastn)
rmblastn   blast-rs drop-in $BR_REL/rmblastn (stock RepeatMasker: RMBLAST_DIR=$BRDIR)
rustc      $(rustc --version)
libhdf5    $HDF5_VER ($H5LIB; headers from $(basename "$H5META" .json))
rm_dir     $RM_DIR
rmblast    $RMBLAST ($("$RMBLAST/rmblastn" -version 2>&1 | head -1))
trf        $TRF
famdb      $FAMDB
EOF
cat "$TT_MA/BUILD_INFO"

# ---- 5. parity smoke test ---------------------------------------------------------
# 50 kb from the start of the genome through both stock RepeatMasker and
# MaskerAide with the production options; every output must be byte-identical.
if (( TEST )); then
  layout_check "$TT_GENOME" "$TT_LIB" || exit 1
  T="$TT_MA/smoke"
  rm -rf "$T"; mkdir -p "$T/stock" "$T/maskeraide" "$T/stock_blastrs"
  # (head on the file, not a pipe: a closed pipe is a failure under pipefail)
  head -c 51000 "$TT_GENOME" > "$T/smoke.fa"
  echo >> "$T/smoke.fa"
  for d in stock maskeraide stock_blastrs; do cp "$T/smoke.fa" "$T/$d/"; done
  OPTS=(-pa 4 -lib "$TT_LIB" -gff -xsmall)
  echo "[$(date)] smoke test: stock RepeatMasker"
  ( conda activate "$TT_RM_ENV" && cd "$T/stock" && RepeatMasker "${OPTS[@]}" smoke.fa > rm.log 2>&1 )
  echo "[$(date)] smoke test: MaskerAide (searches in process on blast-rs)"
  ( source "$TT_MA/maskeraide_env.sh" && unset RMFAST_RMBLASTN && cd "$T/maskeraide" && rmfast "${OPTS[@]}" smoke.fa > rm.log 2>&1 )
  echo "[$(date)] smoke test: stock RepeatMasker on blast-rs's rmblastn"
  ( conda activate "$TT_RM_ENV" && cd "$T/stock_blastrs" && RMBLAST_DIR="$BRDIR" RepeatMasker "${OPTS[@]}" smoke.fa > rm.log 2>&1 )
  fail=0
  for run in maskeraide stock_blastrs; do
    for x in out out.gff tbl masked cat; do
      # (.cat: compared where both runs wrote one; MaskerAide M1+ writes none)
      if [[ $x == cat && ! ( -e "$T/stock/smoke.fa.cat" && -e "$T/$run/smoke.fa.cat" ) ]]; then
        continue
      elif [[ ! -e "$T/stock/smoke.fa.$x" ]]; then
        echo "  $run $x: stock produced none"; fail=1
      elif cmp -s "$T/stock/smoke.fa.$x" "$T/$run/smoke.fa.$x"; then
        echo "  $run $x: identical"
      else
        echo "  $run $x: DIFFERENT"; fail=1
      fi
    done
  done
  if (( fail )); then
    echo "SMOKE TEST FAILED: see $T/stock, $T/maskeraide and $T/stock_blastrs" >&2
    exit 1
  fi
  echo "[$(date)] smoke test passed ($(grep -c . "$T/stock/smoke.fa.out") .out lines)"
fi
echo "[$(date)] ready: source $TT_MA/maskeraide_env.sh"
