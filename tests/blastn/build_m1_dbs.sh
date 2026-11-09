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

# -parse_seqids with every Seq-id kind, several ids per line, Ctrl-A joined
# definition lines (one OID, several Blast-def-lines), bare accessions
python3 -I - "$D/ids.fa" <<'PY'
import random, sys
rng = random.Random(11)
def seq(n):
    return ''.join(rng.choice('ACGT') for _ in range(n))
ids = [
    'lcl|local_str', 'lcl|12345', 'gb|AB000001.1|NAMEGB', 'gb|AB000002|', 'emb|X00001.3|', 'dbj|D00001.1|',
    'sp|P12345.2|PROT_HUMAN', 'pir||S00001', 'prf||1234567A', 'pdb|1ABC|A', 'pdb|2XYZ|BB', 'pat|US|1234567|8',
    'ref|NM_000001.2|', 'tpg|DAA00001.1|', 'tpe|BN000001.1|',
    'tpd|FAA00001.1|', 'gpp|GPC_000001.1|', 'nat|NAT_000001.1|', 'bbs|1234', 'bbm|5678', 'gim|91011',
    'NC_000913.3', 'AB000003.1', 'XYZ_no_version', 'gi|222|gb|AB000004.1|', 'gi|333|emb|X00005.1|NM5|',
]
with open(sys.argv[1], 'w') as f:
    for i, x in enumerate(ids):
        f.write('>%s title for %d\n%s\n' % (x, i, seq(80 + i)))
    f.write('>ref|NM_200001.1|\n' + seq(90) + '\n')
    # records with a gi-only id last: stock makeblastdb 2.17.0 aborts when one
    # is followed by another record ("Input id list not in ascending oid
    # order", CWriteDB_LMDB::x_CreateOidToSeqidsLookupFile)
    f.write('>gb|AB100001.1| first title\x01ref|NM_100001.1| second title\x01gi|444 third\n' + seq(120) + '\n')
    f.write('>gi|123456 title gi only\n' + seq(95) + '\n')
PY
mk -in "$D/ids.fa" -out "$D/ids_ps" -title ids_ps -parse_seqids || echo "makeblastdb refused ids.fa" >&2
# gnl ids, and Ctrl-A deflines that start with an id and no title
printf '>gnl|MYDB|42 numeric tag\nACGTACGTACGTAGCTAGCTAGCATCG\n>gnl|MYDB|7 another\nTTGACCAGTAGCATGCATGCAGT\n>lcl|99 numeric local\nGGGATTACAGATTACA\n>gnl|MYDB|tag_one string tag\nACGATCGATCGATTTT\n>gnl|X|a\001gnl|X|b\001lcl|c no title variety\nACGTTGCAACGTTGCAAC\n' > "$D/ids2.fa"
mk -in "$D/ids2.fa" -out "$D/ids2_ps" -title ids2_ps -parse_seqids
ls "$D" | sed -n 's/\.nin$//p; s/\.nal$/ (alias)/p'
