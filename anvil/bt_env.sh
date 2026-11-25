# Paths of the blast-rs Anvil tests. Sourced by every script here; the only
# place the roots are written. BT_LOCAL=1 selects the workstation layout for
# the local dry run (dryrun_local.sh); nothing else differs between the two.
#
# Every path below is literal: Anvil defines $WORK, $SCRATCH and $PROJECT as
# project-allocation paths, so nothing here derives from them.

if [[ ${BT_LOCAL:-0} == 1 ]]; then
  export BT_ROOT=${BT_ROOT:-$HOME/rmfast-work/bt_dry}
  export BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
  export BT_DATA=${BT_DATA:-$BT_ROOT/datasets}           # a link to the small tier
  export BT_SRC=${BT_SRC:-$(cd "$BT_HOME/.." && pwd)}       # this repo (derive.py)
  export BT_BRS_BIN=${BT_BRS_BIN:-$HOME/rmfast-work/build/agent-anvil/release}
  export BT_STOCK_BIN=${BT_STOCK_BIN:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin}
  export BT_RMB_BIN=${BT_RMB_BIN:-$HOME/rmfast-work/tools/rmblast-2.17.1/bin}
  export BLASTMAT=${BLASTMAT:-$HOME/rmfast-work/src/RepeatMasker/Matrices/ncbi/nt}
  export BT_GENOME=$BT_ROOT/inputs/GATOR_GENOME.fa.mod
  export BT_RM_OUT=$BT_ROOT/maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out   # maskeraide/run_rm_ref.sbatch
  export BT_TE_LIB=$BT_ROOT/inputs/GCF_030867095.1.fa.mod.EDTA.TElib.fa
  export BT_PY=${BT_PY:-python3}
  export BT_PAR_MAX=${BT_PAR_MAX:-2}       # local: at most 2 partition processes at once
  export BT_NICE=${BT_NICE:-nice -n 10}
else
  export BT_ROOT=/anvil/scratch/x-gerhardt/blastrs
  export BT_HOME=$BT_ROOT                       # these scripts sit in the root
  export BT_DATA=$BT_ROOT/datasets
  # the source tree: the git clone of blast-rs, at the pinned commit
  # (setup_blastrs.sh); its bench/datasets builds the datasets
  export BT_SRC=$BT_ROOT/blast-rs
  export BT_BRS_BIN=${BT_BRS_BIN:-$BT_ROOT/build/release}   # alloc_grid.sh: another build
  export BT_STOCK_BIN=$BT_ROOT/ncbi-blast-2.17.0+/bin
  # stock RMBlast 2.17.1, RepeatMasker's matrices, and the MaskerAide-run inputs
  # (the tetrimmer_work root; read only)
  export TT_ROOT=$BT_ROOT                       # the RepeatMasker env, inputs and reference run live here too
  export TT_RM_ENV=$BT_ROOT/env_rm              # built by maskeraide/setup_rm_env.sh
  export BT_RMB_BIN=$TT_RM_ENV/bin
  # sra-tools (conda env): fasterq-dump turns the pinned .sra of ecoli_novaseq into FASTA
  export FASTERQ_DUMP=${FASTERQ_DUMP:-$BT_ROOT/env_ncbi_tk/bin/fasterq-dump}
  export BT_GENOME=$BT_ROOT/inputs/GATOR_GENOME.fa.mod
  export BT_RM_OUT=$BT_ROOT/maskeraide_runs/rm_edta_lib/GATOR_GENOME.fa.mod.out   # maskeraide/run_rm_ref.sbatch
  export BT_TE_LIB=$BT_ROOT/inputs/GCF_030867095.1.fa.mod.EDTA.TElib.fa
  # a rust toolchain of this test's own (nothing is written under tetrimmer_work,
  # which is only read: genome, rm_edta_lib, the RepeatMasker env)
  export CARGO_HOME=$BT_ROOT/.cargo
  export RUSTUP_HOME=$BT_ROOT/.rustup
  export XDG_CACHE_HOME=$BT_ROOT/.cache PIP_CACHE_DIR=$BT_ROOT/.cache/pip
  export BT_PY=${BT_PY:-python3}
  export BT_PAR_MAX=${BT_PAR_MAX:-0}       # 0 = every partition process at once
  export BT_NICE=${BT_NICE:-}
fi
# alloc_grid.sh runs its builds into their own runs/results (never the grid's)
export BT_RUNS=${BT_RUNS:-$BT_ROOT/runs}
export BT_RES=${BT_RES:-$BT_ROOT/results}
export BT_WORK=$BT_ROOT/work
export BT_LOGS=$BT_ROOT/logs
export TMPDIR=$BT_ROOT/tmp TMP=$BT_ROOT/tmp TEMP=$BT_ROOT/tmp
mkdir -p "$BT_RUNS" "$BT_RES" "$BT_WORK" "$BT_LOGS" "$TMPDIR"
# written by setup_blastrs.sh: BLASTMAT and the checked tool versions
[[ -f $BT_ROOT/blastrs_env.sh ]] && source "$BT_ROOT/blastrs_env.sh"
[[ -z ${BLASTMAT:-} && -n ${TT_RM_ENV:-} ]] && \
  BLASTMAT=$(find "$TT_RM_ENV/share" -maxdepth 4 -type d -path '*Matrices/ncbi/nt' 2>/dev/null | head -1) && export BLASTMAT

# bt_need FILE...: name every missing input, then fail
bt_need() {
  local miss=0 f
  for f in "$@"; do [[ -e $f ]] || { echo "  MISSING: $f" >&2; miss=1; }; done
  return $miss
}
