#!/bin/bash
# Build the stock RepeatMasker env for the blast-rs Anvil tests (login node),
# under the blastrs root: RepeatMasker 4.2.4 and whatever rmblast and TRF its
# bioconda package depends on (the earlier whole-gator reference run's env
# reported RMBlast 2.17.1+; bioconda has no rmblast=2.17.1 package label, so
# rmblast is not pinned). Skipped when env_rm/bin/rmblastn exists.
# setup_blastrs.sh then requires an rmblastn reporting 2.17.1+.
#   bash maskeraide/setup_rm_env.sh
set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
module load anaconda
CONDA_BASE="$(conda info --base)"
source "$CONDA_BASE/etc/profile.d/conda.sh"
source "$HERE/env_sandbox.sh"            # AFTER the module load: its cache paths win
sandbox_assert || exit 1
if [[ -x $TT_RM_ENV/bin/rmblastn ]]; then
  echo "--- $TT_RM_ENV exists"
else
  rm -rf "$TT_RM_ENV"
  echo "[$(date)] creating $TT_RM_ENV"
  conda create -y -p "$TT_RM_ENV" -c conda-forge -c bioconda repeatmasker=4.2.4
fi
conda list -p "$TT_RM_ENV" | grep -E '^(repeatmasker|rmblast|trf|hdf5|h5py) ' || true
conda activate "$TT_RM_ENV"
# FamDB: RepeatMasker 4.2.4 runs `famdb.py info` at startup even with -lib, and
# the bioconda package ships no data and no FAMDB_DATA_DIR. Give it the Dfam 4.0
# root file (as the earlier whole-gator reference run had: root only) in
# $TT_ROOT/famdb, md5-checked, and set FAMDB_DATA_DIR in the env's famdb.conf.
FAMPY=$(ls "$TT_RM_ENV"/share/famdb-*/famdb.py | head -1)
if ! python "$FAMPY" info > /dev/null 2>&1; then
  FD=$TT_ROOT/famdb
  mkdir -p "$FD"
  if [[ ! -s $FD/dfam40.0.h5 ]]; then
    U=https://www.dfam.org/releases/Dfam_4.0/families/FamDB/dfam40.0.h5.gz
    echo "[$(date)] FamDB: fetching $U"
    wget -q -O "$FD/dfam40.0.h5.gz" "$U" || { rm -f "$FD/dfam40.0.h5.gz"; echo "ERROR: download failed: $U" >&2; exit 1; }
    [[ $(md5sum < "$FD/dfam40.0.h5.gz" | cut -d' ' -f1) == 234d177775f1bf3445b1fe146bc6e65e ]] \
      || { rm -f "$FD/dfam40.0.h5.gz"; echo "ERROR: md5 mismatch: $U" >&2; exit 1; }
    gunzip "$FD/dfam40.0.h5.gz"
  fi
  CONF=$(dirname "$FAMPY")/famdb.conf
  if grep -q '^[[:space:]]*FAMDB_DATA_DIR[[:space:]]*=' "$CONF" 2> /dev/null; then
    sed -i "s|^[[:space:]]*FAMDB_DATA_DIR[[:space:]]*=.*|FAMDB_DATA_DIR = $FD|" "$CONF"
  else
    { grep -q '^\[famdb\]' "$CONF" 2> /dev/null || echo '[famdb]'; echo "FAMDB_DATA_DIR = $FD"; } >> "$CONF"
  fi
  python "$FAMPY" info > /dev/null || { echo "ERROR: famdb.py info still fails with FAMDB_DATA_DIR=$FD" >&2; exit 1; }
  echo "--- FamDB: $FD (Dfam 4.0 root), set in $CONF"
fi
echo "--- versions"
rmblastn -version | head -1
RepeatMasker -v 2>&1 | head -1 || true
command -v trf
