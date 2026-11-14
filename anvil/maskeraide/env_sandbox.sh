# Confine every write to the TEtrimmer work root. Sourced by setup_env.sh and
# run_gator.sbatch, AFTER `module load anaconda` -- the site's module sets cache
# locations of its own and whichever runs last wins.
#
# Every path below is a literal absolute path. Nothing is derived, and nothing
# falls back to a pre-existing variable: Anvil already defines $WORK, $SCRATCH
# and $PROJECT as site variables pointing at the project allocation, so any
# ${VAR:-default} here silently resolves to project space instead.
#
# To relocate this work, edit these paths. There is one place to edit.

export TT_ROOT=/anvil/scratch/x-gerhardt/tetrimmer_work

# --- what the run uses -------------------------------------------------------
export TT_ENV=/anvil/scratch/x-gerhardt/tetrimmer_work/env
# RepeatMasker lives in its own env: it brings its own rmblast/trf stack and
# must not perturb the pinned parity env above.
export TT_RM_ENV=/anvil/scratch/x-gerhardt/tetrimmer_work/env_rm
export TT_SRC=/anvil/scratch/x-gerhardt/tetrimmer_work/src
export TT_DATA=/anvil/scratch/x-gerhardt/tetrimmer_work/data
export TT_GENOME=/anvil/scratch/x-gerhardt/tetrimmer_work/data/GATOR_GENOME.fa.mod
export TT_LIB=/anvil/scratch/x-gerhardt/tetrimmer_work/data/GCF_030867095.1.fa.mod.EDTA.TElib.fa
export TT_PFAM=/anvil/scratch/x-gerhardt/tetrimmer_work/data/pfam_database
export TT_REPEATPEPS=/anvil/scratch/x-gerhardt/tetrimmer_work/data/RepeatPeps.lib
export TT_RUNS=/anvil/scratch/x-gerhardt/tetrimmer_work/runs
# MaskerAide (the Rust RepeatMasker port): the unpacked source and the build
# output. setup_maskeraide.sh builds it with rustup's toolchain (below) against
# the libhdf5 in $TT_RM_ENV.
export TT_MA=/anvil/scratch/x-gerhardt/tetrimmer_work/maskeraide

# --- caches that would otherwise land in $HOME or the project allocation ------
export TMPDIR=/anvil/scratch/x-gerhardt/tetrimmer_work/tmp
export TMP=/anvil/scratch/x-gerhardt/tetrimmer_work/tmp
export TEMP=/anvil/scratch/x-gerhardt/tetrimmer_work/tmp

# CONDARC replaces ~/.condarc rather than adding to it.
export CONDARC=/anvil/scratch/x-gerhardt/tetrimmer_work/.condarc
export CONDA_PKGS_DIRS=/anvil/scratch/x-gerhardt/tetrimmer_work/.conda/pkgs
export CONDA_ENVS_DIRS=/anvil/scratch/x-gerhardt/tetrimmer_work/.conda/envs
unset CONDA_ENVS_PATH
export MAMBA_ROOT_PREFIX=/anvil/scratch/x-gerhardt/tetrimmer_work/.mamba

export PIP_CACHE_DIR=/anvil/scratch/x-gerhardt/tetrimmer_work/.cache/pip
export PYTHONUSERBASE=/anvil/scratch/x-gerhardt/tetrimmer_work/.local
export PIP_USER=0
export PYTHONPYCACHEPREFIX=/anvil/scratch/x-gerhardt/tetrimmer_work/.cache/pycache
export XDG_CACHE_HOME=/anvil/scratch/x-gerhardt/tetrimmer_work/.cache
# matplotlib builds a font cache on first import; in a 64-way job without this
# every worker races on the same file under $HOME.
export MPLCONFIGDIR=/anvil/scratch/x-gerhardt/tetrimmer_work/.cache/matplotlib
# cargo and rustup would otherwise use ~/.cargo and ~/.rustup
export CARGO_HOME=/anvil/scratch/x-gerhardt/tetrimmer_work/.cargo
export RUSTUP_HOME=/anvil/scratch/x-gerhardt/tetrimmer_work/.rustup

mkdir -p \
  /anvil/scratch/x-gerhardt/tetrimmer_work/tmp \
  /anvil/scratch/x-gerhardt/tetrimmer_work/data \
  /anvil/scratch/x-gerhardt/tetrimmer_work/runs \
  /anvil/scratch/x-gerhardt/tetrimmer_work/logs \
  /anvil/scratch/x-gerhardt/tetrimmer_work/metrics \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.conda/pkgs \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.conda/envs \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.cache/pip \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.cache/pycache \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.cache/matplotlib \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.local \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.cargo \
  /anvil/scratch/x-gerhardt/tetrimmer_work/.rustup

if [[ ! -f "$CONDARC" ]]; then
  cat > "$CONDARC" <<'RC'
channels:
  - conda-forge
  - bioconda
pkgs_dirs:
  - /anvil/scratch/x-gerhardt/tetrimmer_work/.conda/pkgs
envs_dirs:
  - /anvil/scratch/x-gerhardt/tetrimmer_work/.conda/envs
always_yes: true
RC
fi

sandbox_report() {
  echo "--- all writes confined to: $TT_ROOT"
  for v in TMPDIR CONDARC CONDA_PKGS_DIRS CONDA_ENVS_DIRS MAMBA_ROOT_PREFIX \
           PIP_CACHE_DIR PYTHONUSERBASE XDG_CACHE_HOME MPLCONFIGDIR CARGO_HOME RUSTUP_HOME \
           TT_ENV TT_RM_ENV TT_MA TT_SRC TT_GENOME TT_LIB TT_PFAM TT_REPEATPEPS TT_RUNS; do
    printf '      %-18s %s\n' "$v" "${!v}"
  done
}

sandbox_assert() {
  local bad=0 v
  for v in TMPDIR CONDARC CONDA_PKGS_DIRS CONDA_ENVS_DIRS MAMBA_ROOT_PREFIX \
           PIP_CACHE_DIR PYTHONUSERBASE XDG_CACHE_HOME MPLCONFIGDIR CARGO_HOME RUSTUP_HOME \
           TT_ENV TT_RM_ENV TT_MA TT_SRC TT_DATA TT_GENOME TT_LIB TT_PFAM TT_REPEATPEPS TT_RUNS; do
    case "${!v}" in
      /anvil/scratch/x-gerhardt/tetrimmer_work/*) ;;
      *) echo "ERROR: $v=${!v} is outside /anvil/scratch/x-gerhardt/tetrimmer_work" >&2; bad=1 ;;
    esac
  done
  return $bad
}

# The upload IS this root: collect_inputs.sh builds anvil/upload/ as an exact
# mirror of $TT_ROOT, and its contents are copied here as-is. So every path a
# script reads is a path the upload wrote, and MANIFEST.txt (paths relative to
# the root) doubles as a placement check. Each script calls this with the files
# it needs and gets EVERY gap named, not just the first.
layout_check() {
  local missing=0 f
  for f in "$@"; do
    if [[ ! -e "$f" ]]; then echo "  MISSING: $f" >&2; missing=1; fi
  done
  if (( missing )); then
    echo "  anvil/upload/ mirrors $TT_ROOT: copy its CONTENTS there (not the folder)," >&2
    echo "  then confirm placement with:  cd $TT_ROOT && sha256sum -c MANIFEST.txt" >&2
  fi
  return $missing
}
