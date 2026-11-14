#!/bin/bash
# The local dry run (anvil_tests.md §4.2): the same scripts on the small
# dataset tier with tiny query slices (workloads_local.tsv), small T and P
# (T0 = 2; identity slices at T 1 and 2),
# no sbatch, so the Anvil jobs can only fail on scale. Workstation only.
#
#   bash dryrun_local.sh [grid|dbcheck|maskers|compare|all]   (default all)
#
# Root ~/rmfast-work/bt_dry (ext4); datasets/ there links the small tier
# (~/rmfast-work/datasets/small) and adds q/tiny/. blast-rs: the
# feat/anvil-diag build with tantan (~/rmfast-work/build/agent-anvil-tt).
# Maskers: the first 20 Mb of the gator's longest scaffold and the rows of the
# local RepeatMasker .out on it; M2 query = 20 EDTA records (every 50th of edta.1k).

set -euo pipefail
HERE="$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)"
export BT_LOCAL=1 BT_HOME=$HERE
export BT_WORKLOADS=$HERE/workloads_local.tsv
export BT_BRS_BIN=${BT_BRS_BIN:-$HOME/rmfast-work/build/agent-anvil-tt/release}
export T_LIST="2 4" P_LIST="2 4" W_LIST="2 4" ID_W_LIST="1 2" BQ_T=4 MASK_T=2
source "$HERE/bt_env.sh"
what=${1:-all}
GATOR=${GATOR:-/mnt/c/Users/kenji/Desktop/c_code_test/claude/gator}

if [[ $what == all || $what == grid ]]; then
  rm -f "$BT_RES/runs.tsv"
  bash "$HERE/submit_grid.sh" --local
fi
if [[ $what == all || $what == dbcheck ]]; then
  bash "$HERE/dbcheck.sbatch"
fi
if [[ $what == all || $what == maskers ]]; then
  I=$BT_ROOT/maskers_in; mkdir -p "$I"
  if [[ ! -s $I/gator_slice.fa.out ]]; then
    python3 - "$GATOR/GATOR_GENOME.fa.mod" "$I/gator_slice.fa" <<'EOF'
import sys
src, out = sys.argv[1:3]
need, got = 20_000_000, 0
with open(src) as f, open(out, 'w') as o:
    name = f.readline().split()[0]
    o.write(name + '\n')
    for line in f:
        if line.startswith('>') or got >= need:
            break
        s = line.strip()[: need - got]
        o.write(s + '\n'); got += len(s)
print(name[1:], got)
EOF
    n=$(head -1 "$I/gator_slice.fa" | cut -c2- | cut -d' ' -f1)
    awk -v n="$n" 'NR<=3 || ($5==n && $7<=20000000)' "${RM_OUT_LOCAL:-/mnt/c/Users/kenji/Desktop/kenji_side_hustles/new_tetrimmer/anvil/repeatmasker/GATOR_GENOME.fa.mod.out}" > "$I/gator_slice.fa.out"
    cp "$HOME/rmfast-work/bt_cal/q/edta_s20.fa" "$I/edta_s20.fa"
  fi
  rm -rf "$BT_WORK/maskers"
  BT_M2_QUERY=$I/edta_s20.fa bash "$HERE/maskers.sh" local
fi
if [[ $what == all || $what == compare ]]; then
  bash "$HERE/compare.sh" || echo "compare.sh: a gate failed (exit $?)"
fi
