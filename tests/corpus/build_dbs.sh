#!/usr/bin/env bash
# build_dbs.sh <corpus dir> [makeblastdb]: the conformance databases, built
# with stock makeblastdb 2.17.0 from the FASTAs make_corpus.py writes.
set -euo pipefail
C=${1:?usage: build_dbs.sh <corpus dir> [makeblastdb]}
MK=${2:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/makeblastdb}
D=$C/db; mkdir -p "$D"
mk() { "$MK" -dbtype nucl "$@" > /dev/null; }
mk -in "$C/dbfa/viral.fa"     -out "$D/viral"      -title viral
mk -in "$C/dbfa/viral.fa"     -out "$D/viral_ps"   -title viral_ps -parse_seqids
mk -in "$C/dbfa/bact.fa"      -out "$D/bact"       -title bact
mk -in "$C/dbfa/bact3.fa"     -out "$D/bact3"      -title bact3
# multi-volume: volumes capped at 4 MB of sequence data -> several .nsq + a .nal
mk -in "$C/dbfa/bact.fa"      -out "$D/bact_mv"    -title bact_mv -max_file_sz 4MB
mk -in "$C/dbfa/chr21_sub.fa" -out "$D/chr21_sub"  -title chr21_sub
mk -in "$HOME/rmfast-work/libs/edta_gator.fa" -out "$D/edta" -title edta
# 16S_ribosomal_RNA (NCBI preformatted, -parse_seqids) lives in $C/db16S
ls "$D" | sed -n 's/\.nal$/ (alias)/p'
