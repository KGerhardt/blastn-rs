#!/bin/bash
# Download the stock NCBI BLAST 2.17.0 tarball into $BT_ROOT (only when it was
# not uploaded) and check it against the md5 of the workstation's copy.
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
F=ncbi-blast-2.17.0+-x64-linux.tar.gz
MD5=bdec166721de3b55f90a3badc83538e8
cd "$BT_ROOT"
[[ -f $F ]] || curl -fSL --retry 5 -A "blast-rs-bench/1.0" -o "$F.part" \
  "https://ftp.ncbi.nlm.nih.gov/blast/executables/blast+/2.17.0/$F" && { [[ -f $F ]] || mv "$F.part" "$F"; }
got=$(md5sum < "$F" | cut -d' ' -f1)
[[ $got == "$MD5" ]] || { echo "ERROR: $F md5 $got != $MD5" >&2; mv "$F" "$F.bad"; exit 1; }
echo "$F: md5 OK"
