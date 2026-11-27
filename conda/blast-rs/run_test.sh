#!/bin/bash
# a tiny database and a self-search through the CLI and the Python module
set -euxo pipefail
seq=GATTCAGTCCGTAGCTTACGGACTAGCTTAGGCATCGATCGGTACCTAGTTCAGGACTTACGCTAGCATGCCTAGGTTCAAGCTGACTAGTCGATCGTAGCTAGGTCAACTGGTACGATCCGATGCATTGACGTAGCCATGATCGGTTACAGCTAGTCCAGATGCTAGCTTGACCGATCAGTACGGATCTAGCATGCAAGTCGTA
printf '>s1\n%s\n' "$seq" > db.fa
makeblastdb-rs -in db.fa -dbtype nucl -out db
blastn-rs -query db.fa -db db -outfmt 6 > hits.tsv
grep -q '^s1	s1	100.000' hits.tsv
python -c "
import blast_rs
df = blast_rs.search('db.fa', 'db', out=None)
assert df.height >= 1, df
"
