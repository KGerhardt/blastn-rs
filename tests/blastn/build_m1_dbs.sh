#!/usr/bin/env bash
# build_m1_dbs.sh <corpus dir> [makeblastdb]: extra databases for the M1
# (database layer) gate, built with stock makeblastdb 2.17.0 into
# <corpus>/db_m1. Inputs come from the corpus (build_dbs.sh, make_corpus.py).
set -euo pipefail
C=${1:?usage: build_m1_dbs.sh <corpus dir> [makeblastdb]}
MK=${2:-$HOME/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/makeblastdb}
D=$C/db_m1; mkdir -p "$D"
mk() { "$MK" -dbtype nucl "$@" > /dev/null; }
# format version 4
mk -in "$C/dbfa/viral.fa" -out "$D/viral_v4" -title viral_v4 -blastdb_version 4
mk -in "$C/dbfa/bact3.fa" -out "$D/bact3_v4" -title bact3_v4 -blastdb_version 4
# multi-volume with -parse_seqids
mk -in "$C/dbfa/bact.fa" -out "$D/bact_mv_ps" -title bact_mv_ps -parse_seqids -max_file_sz 4MB
# adversarial records: IUPAC codes, lower case, odd titles, duplicates
python3 -I - "$D/adv.fa" "$D/longid.fa" <<'PY'
import random, sys
rng = random.Random(7)
def seq(n, amb=0.0):
    return ''.join(rng.choice('RYSWKMBDHVN') if rng.random() < amb else rng.choice('ACGT') for _ in range(n))
recs = [
    ('plain1', seq(500)),
    ('amb_heavy some description', seq(700, 0.2)),
    ('lower', seq(300).lower()),
    ('mixed_case', seq(200) + seq(100).lower() + seq(50)),
    ('n_run', 'ACGT' * 20 + 'N' * 200 + 'TTGCA' * 30),
    ('dup', seq(150)),
    ('dup', seq(160)),
    ('tabs\tin\ttitle', seq(120)),
    ('unicode_é_title', seq(90)),
    ('tiny', 'ACG'),
    ('one', 'A'),
    ('all_n', 'N' * 64),
    ('long_' + 'x' * 40 + ' ' + 'description ' * 30, seq(400)),
    ('gb|AB000001.1| genbank-like', seq(250)),
    ('lcl|local_one', seq(260)),
]
with open(sys.argv[1], 'w') as f:
    for t, s in recs:
        f.write('>' + t + '\n')
        for i in range(0, len(s), 61):
            f.write(s[i:i + 61] + '\n')
with open(sys.argv[2], 'w') as f:
    for i in range(5):
        f.write('>' + ('id%d_' % i) + 'L' * (45 + 10 * i) + ' title %d\n' % i + seq(300) + '\n')
PY
mk -in "$D/adv.fa" -out "$D/adv" -title adv
mk -in "$D/longid.fa" -out "$D/longid" -title longid
# empty title line and a record with no sequence are rejected or kept as makeblastdb decides
printf '>\nACGTACGTAC\n>notempty\nACGT\n' > "$D/empty_title.fa"
mk -in "$D/empty_title.fa" -out "$D/empty_title" -title empty_title || echo "makeblastdb refused empty_title.fa" >&2
ls "$D" | sed -n 's/\.nin$//p; s/\.nal$/ (alias)/p'
