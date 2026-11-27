#!/bin/bash
set -euxo pipefail

# the package carries no debug info (the repo's release profile keeps line tables)
export CARGO_PROFILE_RELEASE_DEBUG=0
export CARGO_PROFILE_RELEASE_STRIP=symbols
# jemalloc's page size is fixed at build time: 64 kB covers aarch64 kernels
# with 4/16/64 kB pages
if [[ "$(uname -m)" == aarch64 ]]; then export JEMALLOC_SYS_WITH_LG_PAGE=16; fi

cargo-bundle-licenses --format yaml --output THIRDPARTY.yml

# ULTRA (BSD-3) built in; tantan (GPL-3) stays out of the MIT package
cargo build --release --locked -j "${CPU_COUNT}" --features ultra \
    --bin blastn --bin rmblastn --bin makeblastdb --bin blastres --bin alnconvert

# conda's rust activation sets CARGO_BUILD_TARGET, which moves the output
out="target/${CARGO_BUILD_TARGET:+${CARGO_BUILD_TARGET}/}release"
mkdir -p "${PREFIX}/bin"
# stock names belong to the blast and rmblast packages
for b in blastn rmblastn makeblastdb; do
    install -m 755 "${out}/${b}" "${PREFIX}/bin/${b}-rs"
done
for b in blastres alnconvert; do
    install -m 755 "${out}/${b}" "${PREFIX}/bin/${b}"
done

# the Python module (maturin, built from the same workspace)
"${PYTHON}" -m pip install ./python -vv --no-deps --no-build-isolation
