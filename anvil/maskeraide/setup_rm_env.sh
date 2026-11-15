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
echo "--- versions"
rmblastn -version | head -1
RepeatMasker -v 2>&1 | head -1 || true
command -v trf
