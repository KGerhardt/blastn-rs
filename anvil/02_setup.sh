#!/bin/bash
# Step 2 (Anvil login node): verify the upload, unpack the gator inputs, build the
# stock RepeatMasker env, build blast-rs (pinned commit, offline) and the Python
# package, unpack stock BLAST, and install MaskerAide builds A (old engine) and B.
#   bash 02_setup.sh
set -euo pipefail
BT_HOME=$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)
source "$BT_HOME/bt_env.sh"
cd "$BT_ROOT"
log=$BT_LOGS/02_setup.$(date +%Y%m%d_%H%M%S).log
echo "log: $log"
{
  [[ -f MANIFEST.txt ]] && sha256sum --quiet -c MANIFEST.txt && echo "MANIFEST ok"
  # inputs shipped gzipped: the gator genome and the stock RepeatMasker .out (reference + truth set)
  [[ -s inputs/GATOR_GENOME.fa.mod ]] || gunzip -k inputs/GATOR_GENOME.fa.mod.gz
  [[ -s maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out ]] || gunzip -k maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out.gz
  bash "$BT_HOME/maskeraide/setup_rm_env.sh"      # stock RepeatMasker 4.2.4 + its rmblast/trf -> env_rm/
  bash "$BT_HOME/setup_blastrs.sh" --python
  MA_BUILD=A bash "$BT_HOME/maskeraide/setup_maskeraide.sh"
  MA_BUILD=B bash "$BT_HOME/maskeraide/setup_maskeraide.sh"
} 2>&1 | tee "$log"
