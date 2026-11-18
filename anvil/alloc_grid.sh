#!/bin/bash
# Allocator comparison (src/alloc.rs): the same blast-rs commit built four
# ways, run on the grid's workloads, timing only (no identity gates: only the
# allocator differs).
#   plain     $BT_ROOT/build-plain      (--no-default-features --features store,tantan: glibc defaults)
#   mallopt   $BT_ROOT/build-mallopt    (... + mallopt: glibc, no trim, 32 MiB mmap
#                                        threshold, 256 MiB top pad)
#   jemalloc  $BT_ROOT/build            (setup_blastrs.sh: the default build)
#   mimalloc  $BT_ROOT/build-mimalloc   (--features tantan,mimalloc)
# Each variant runs into its own alloc/<variant>/{runs,results} (bt_env.sh
# BT_RUNS/BT_RES), so the grid's runs/ and results/ are never touched; job
# names ap_/ao_/aj_/ai_<wid>_<way><N>. Results of earlier rounds stay, and
# report shows every variant that has any.
#
#   bash setup_blastrs.sh                 first: the pinned commit, default (jemalloc) build
#   bash alloc_grid.sh build              the other builds (login node, ~5 min each)
#   bash alloc_grid.sh submit [--dry]     the variants in ALLOC_VARIANTS (default: all four)
#   bash alloc_grid.sh report             wall/CPU/RSS per run, variants side by side (x = vs plain)
#
#   ALLOC_VARIANTS=mimalloc bash alloc_grid.sh build && ALLOC_VARIANTS=mimalloc bash alloc_grid.sh submit
#       adds only mimalloc to an earlier round
#
# Defaults: ALLOC_ONLY=w01,w02,w07,w08,w09,w10 (the workloads with finished
# threads runs), ALLOC_WAYS=bt, T 16 32 64. ALLOC_WAYS=bt,bp adds the disk
# partitions (one-thread processes: the allocator's single-thread cost).
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
VARIANTS=(plain mallopt jemalloc mimalloc)
read -r -a SEL <<< "${ALLOC_VARIANTS:-${VARIANTS[*]}}"; SEL=("${SEL[@]//,/ }")
read -r -a SEL <<< "${SEL[*]}"
feats_of() { case $1 in plain) echo "--no-default-features --features store,tantan" ;;
  mallopt) echo "--no-default-features --features store,tantan,mallopt" ;;
  mimalloc) echo "--features tantan,mimalloc" ;; esac; }
prefix_of() { case $1 in plain) echo ap ;; mallopt) echo ao ;; jemalloc) echo aj ;; mimalloc) echo ai ;; esac; }
CMD=${1:?usage: bash alloc_grid.sh build | submit [--dry] | report}
bin_of() { [[ $1 == jemalloc ]] && echo "$BT_ROOT/build/release" || echo "$BT_ROOT/build-$1/release"; }

case $CMD in
build)
  [[ -f $CARGO_HOME/config.toml ]] || { echo "run setup_blastrs.sh first (vendored crates, cargo config)" >&2; exit 1; }
  JOBS=${SLURM_CPUS_PER_TASK:-8}
  # the toolchain setup_blastrs.sh installed (never the system cargo: older)
  RUST_VERSION=$(sed -n 's/^RUST_VERSION=//p' "$BT_HOME/setup_blastrs.sh")
  export PATH="$CARGO_HOME/bin:$PATH" RUSTUP_TOOLCHAIN=$RUST_VERSION
  command -v cc > /dev/null && command -v c++ > /dev/null || module load gcc
  unset RUSTFLAGS CARGO_ENCODED_RUSTFLAGS
  echo "toolchain: $(rustc --version)"
  [[ $(rustc --version) == "rustc $RUST_VERSION "* ]] || { echo "ERROR: rustc is not $RUST_VERSION (run setup_blastrs.sh)" >&2; exit 1; }
  for v in "${SEL[@]}"; do
    [[ $v == jemalloc ]] && continue    # setup_blastrs.sh's build
    echo "[$(date)] cargo build $(feats_of "$v") -> $BT_ROOT/build-$v  (blast-rs $(cut -c1-60 "$BT_SRC/BLAST_RS_COMMIT" 2> /dev/null || git -C "$BT_SRC" log -1 --format=%h))"
    # shellcheck disable=SC2046
    ( cd "$BT_SRC" && CARGO_TARGET_DIR="$BT_ROOT/build-$v" cargo build --release --offline --locked \
        $(feats_of "$v") -j "$JOBS" --bin blastn --bin rmblastn --bin makeblastdb --bin blastres )
  done
  for v in "${SEL[@]}"; do
    b=$(bin_of "$v")/blastn
    bt_need "$b" || exit 1
    echo "$v: $b ($(BLAST_RS_TIMING=1 "$b" -version 2>&1 | head -1))"
  done
  exit 0 ;;
submit)
  DRY=(); [[ ${2:-} == --dry ]] && DRY=(--dry)
  for v in "${SEL[@]}"; do
    bt_need "$(bin_of "$v")/blastn" || { echo "variant $v not built (bash alloc_grid.sh build)" >&2; exit 1; }
  done
  for v in "${SEL[@]}"; do
    echo "== $v"
    BT_BRS_BIN=$(bin_of "$v") BT_RUNS=$BT_ROOT/alloc/$v/runs BT_RES=$BT_ROOT/alloc/$v/results BT_JOB_PREFIX="$(prefix_of "$v")" \
      bash "$BT_HOME/submit_grid.sh" "${DRY[@]}" --only "${ALLOC_ONLY:-w01,w02,w07,w08,w09,w10}" --ways "${ALLOC_WAYS:-bt}"
  done
  exit 0 ;;
report)
  $BT_PY - "$BT_ROOT/alloc" "${VARIANTS[@]}" << 'EOF'
import os, sys
root, vs = sys.argv[1], sys.argv[2:]
rows = {}
for v in vs:
    p = os.path.join(root, v, "results", "runs.tsv")
    if not os.path.exists(p):
        continue
    lines = open(p).read().splitlines()
    h = {k: i for i, k in enumerate(lines[0].split("\t"))}
    for l in lines[1:]:
        f = l.split("\t")
        if f[h["wid"]] == "wid":
            continue
        rows[(f[h["wid"]], f[h["way"]], int(f[h["n"]]), v)] = f, h   # newest row wins
keys = sorted({k[:3] for k in rows})
def g(k, v, c):
    r = rows.get(k + (v,))
    if not r:
        return None
    f, h = r
    try:
        return float(f[h[c]]) if f[h["exit"]] == "0" else None
    except ValueError:
        return None
print("wall s (busy % = (user+sys) / (N x wall)), max RSS GB; x = plain wall / variant wall")
hdr = f"{'wid':5s} {'way':4s} {'N':>3s} | " + " | ".join(f"{v:>26s}" for v in vs)
print(hdr); print("-" * len(hdr))
tot = {v: [] for v in vs}
for k in keys:
    cells = []
    base = g(k, "plain", "wall_s")
    for v in vs:
        w, u, s, r = (g(k, v, c) for c in ("wall_s", "user_s", "sys_s", "maxrss_kb"))
        if w is None:
            cells.append(f"{'-':>26s}"); continue
        busy = 100 * ((u or 0) + (s or 0)) / (k[2] * w)
        x = f"{base / w:5.2f}x" if base else "     -"
        if base and v != "plain":
            tot[v].append(base / w)
        cells.append(f"{w:8.1f} {busy:3.0f}% {r / 1048576:5.1f}G {x}")
    print(f"{k[0]:5s} {k[1]:4s} {k[2]:3d} | " + " | ".join(cells))
for v in vs:
    if tot[v]:
        import math
        gm = math.exp(sum(math.log(x) for x in tot[v]) / len(tot[v]))
        print(f"{v}: geometric mean speed-up vs plain {gm:.3f}x over {len(tot[v])} runs, min {min(tot[v]):.2f}x max {max(tot[v]):.2f}x")
EOF
  exit 0 ;;
*) echo "unknown command $CMD" >&2; exit 2 ;;
esac
