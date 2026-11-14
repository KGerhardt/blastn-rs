#!/bin/bash
#SBATCH --job-name=gatorma
#SBATCH --nodes=1
#SBATCH --ntasks=1
#SBATCH --cpus-per-task=64          # Anvil shared partition: RAM is allocated per core (no --mem).
#SBATCH --time=03:00:00             # LIMIT: the whole genome took 1:50 at 64 cores (2026-09-25).
#SBATCH --output=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.out
#SBATCH --error=/anvil/scratch/x-gerhardt/blastrs/logs/%x_%j.err
#SBATCH --partition=shared
#SBATCH --account=bio250178         # Anvil allocation to charge

set -euo pipefail

# MaskerAide on the whole genome with exactly the stock run's inputs and
# options (run_rm.sbatch: -pa 64 -lib EDTA -gff -xsmall), then a byte-for-byte
# comparison of every output against that run.
#
#   sbatch run_maskeraide.sbatch
#   sbatch --export=ALL,MA_RUN=ma_tetrimmer,RM_RUN=rm_tetrimmer,LIB=... run_maskeraide.sbatch
#
# Searches run in process on blast-rs (MaskerAide's default build); with
# MA_ENGINE=external they run the rmblastn program instead (RMBLAST_DIR's).
# run_maskeraide_blastrs_pa64.sbatch is the blast-rs acceptance run.
#
# run_maskeraide_pa{32,64,128}.sbatch are the thread-scaling runs: each sets its
# own cores and time limit and a run name (ma_edta_lib_paN), then runs this file.
#
# Needs setup_maskeraide.sh to have run (it builds MaskerAide and writes
# maskeraide_env.sh). -pa is the core count: every rmblastn/TRF job and every
# ProcessRepeats worker is single-threaded.

HERE=/anvil/scratch/x-gerhardt/blastrs/maskeraide     # env_sandbox.sh

module load anaconda
CONDA_BASE="$(conda info --base)"
source "$CONDA_BASE/etc/profile.d/conda.sh"
source "$HERE/env_sandbox.sh"      # AFTER the module load, so its cache paths win.
sandbox_assert || exit 1
sandbox_report
# MA_BUILD=X runs the build setup_maskeraide.sh made with MA_BUILD=X
# (and writes its run, metrics and report under the blast-rs test root; the
# stock reference run and the inputs are read from tetrimmer_work)
METRICS=$TT_RUNS/metrics
MA_RUNS=$TT_RUNS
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
  METRICS=$MA_ROOT/maskeraide_runs/metrics
  MA_RUNS=$MA_ROOT/maskeraide_runs
  mkdir -p "$METRICS"
  echo "--- build $MA_BUILD: $TT_MA; outputs in $MA_RUNS"
fi
echo "--- RMFAST_BLAST_WARTS=${RMFAST_BLAST_WARTS:-unset} RMFAST_BLAST_HITS=${RMFAST_BLAST_HITS:-unset}"
layout_check "$TT_MA/maskeraide_env.sh" "$TT_GENOME" || exit 1
source "$TT_MA/maskeraide_env.sh"
cat "$TT_MA/BUILD_INFO"
MA_ENGINE=${MA_ENGINE:-inproc}
case "$MA_ENGINE" in
  inproc)   unset RMFAST_RMBLASTN ;;
  external) export RMFAST_RMBLASTN=external ;;
  *) echo "MA_ENGINE must be inproc or external, not $MA_ENGINE" >&2; exit 2 ;;
esac

MA_RUN=${MA_RUN:-ma_edta_lib}
RM_RUN=${RM_RUN:-rm_edta_lib}      # the stock run to compare against
LIB=${LIB:-$TT_LIB}
OUT=$MA_RUNS/$MA_RUN
REF=$TT_RUNS/$RM_RUN
mkdir -p "$OUT"
PA=${SLURM_CPUS_PER_TASK:-64}
echo "[$(date)] run=$MA_RUN searches=$MA_ENGINE lib=$LIB ($(grep -c '>' "$LIB") records) genome=$TT_GENOME pa=$PA"

# rmfast prints a run report (phase timings, engine CPU per stage, utilization)
# to stderr at the end; MASKERAIDE_REPORT keeps a copy with the metrics.
export MASKERAIDE_REPORT="$METRICS/${MA_RUN}.report"
/usr/bin/time -v -o "$METRICS/${MA_RUN}.time" \
  rmfast -pa "$PA" -lib "$LIB" -dir "$OUT" -gff -xsmall "$TT_GENOME"

echo "[$(date)] done; $OUT"
grep -E "Elapsed|Maximum resident|Percent of CPU" "$METRICS/${MA_RUN}.time" || true
if [[ -f "$TT_RUNS/metrics/${RM_RUN}.time" ]]; then
  echo "--- stock ($RM_RUN):"
  grep -E "Elapsed|Maximum resident|Percent of CPU" "$TT_RUNS/metrics/${RM_RUN}.time" || true
fi

cat "$MASKERAIDE_REPORT" 2>/dev/null || true

# ---- proof of equality against the stock run ------------------------------------
# prove_equal.sh (shipped in the MaskerAide source) compares every output the two
# runs share, the .cat by content; it exits non-zero on any difference and its
# report shows the first differing line with context from both sides.
if [[ ! -d "$REF" ]]; then
  echo "no stock run at $REF; skipping the comparison"
  exit 0
fi
# The final outputs only: builds before M1 (master, the run-2 build) still write
# a .cat.gz, M1 and later write none unless -legacy. Either way it's not compared.
"$TT_MA/src/tools/prove_equal.sh" "$REF" "$OUT" "$(basename "$TT_GENOME")" --skip cat \
  -o "$METRICS/${MA_RUN}.prove_equal.txt"
