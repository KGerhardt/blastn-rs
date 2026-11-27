#!/usr/bin/env bash
# build_dbs.sh <corpus dir> [makeblastdb]
# Builds the conformance databases with stock makeblastdb 2.17.0 from the
# FASTA files make_corpus.py writes.
set -euo pipefail
C=${1:?usage: build_dbs.sh <corpus dir> [makeblastdb]}
TD=${BLASTN_RS_TESTDATA:?set BLASTN_RS_TESTDATA (see tests/oracle/README.md)}
MK=${2:-$TD/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/makeblastdb}
D=$C/db; mkdir -p "$D"
mk() { "$MK" -dbtype nucl "$@" > /dev/null; }
mk -in "$C/dbfa/viral.fa"     -out "$D/viral"      -title viral
mk -in "$C/dbfa/viral.fa"     -out "$D/viral_ps"   -title viral_ps -parse_seqids
mk -in "$C/dbfa/bact.fa"      -out "$D/bact"       -title bact
mk -in "$C/dbfa/bact3.fa"     -out "$D/bact3"      -title bact3
# Multi-volume: 4 MB volumes give several .nsq files and a .nal alias.
mk -in "$C/dbfa/bact.fa"      -out "$D/bact_mv"    -title bact_mv -max_file_sz 4MB
mk -in "$C/dbfa/chr21_sub.fa" -out "$D/chr21_sub"  -title chr21_sub
mk -in "$TD/libs/edta_gator.fa" -out "$D/edta" -title edta
# NCBI's preformatted 16S_ribosomal_RNA database is expected in $C/db16S.
ls "$D" | sed -n 's/\.nal$/ (alias)/p'
