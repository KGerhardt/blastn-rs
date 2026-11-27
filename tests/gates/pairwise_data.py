#!/usr/bin/env python3
"""Fixtures for tests/gates/pairwise.sh. Builds a small subject set from the
A. thaliana organelle genomes, edited deterministically (substitutions,
indels, ambiguity codes, low-complexity inserts, reverse complements), with
deflines that exercise the pairwise report's wrapping and id rules, plus
query files.

    python3 -I tests/gates/pairwise_data.py <out-dir>

Writes <out-dir>/subj.fa (deflines without parse-able ids),
<out-dir>/subj_ids.fa (the same sequences with typed ids, for a
-parse_seqids database), q.fa (search queries), qshort.fa (blastn-short
queries), qdc.fa (diverged queries for dc-megablast) and qlong.fa (long
queries the search splits). Needs the athal database (BLASTDB_ATHAL) and
stock blastdbcmd (BLAST_BIN).
"""
import importlib.util
import os
import random
import subprocess
import sys

_s = importlib.util.spec_from_file_location(
    "gatelib", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gatelib.py"))
gl = importlib.util.module_from_spec(_s); _s.loader.exec_module(gl)
T = gl.testdata()
BIN = os.environ.get('BLAST_BIN', f'{T}/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin')
ATHAL = os.environ.get('BLASTDB_ATHAL', f'{T}/datasets/small/db/athal/athal')

COMP = str.maketrans('ACGTRYKMSWBDHVN', 'TGCAYRMKSWVHDBN')


def rc(s):
    return s.translate(COMP)[::-1]


def organelles():
    out = subprocess.run([f'{BIN}/blastdbcmd', '-db', ATHAL, '-entry', 'all', '-outfmt', '%a\t%t\t%s'],
                         check=True, capture_output=True, text=True).stdout
    seqs = {}
    for line in out.splitlines():
        _, title, seq = line.split('\t')
        if 'chloroplast' in title:
            seqs['cp'] = (title, seq)
        elif 'mitochondrion' in title:
            seqs['mt'] = (title, seq)
    return seqs


def mutate(rng, s, sub=0.0, indels=0, amb=0):
    s = list(s)
    for i in range(len(s)):
        if rng.random() < sub:
            s[i] = rng.choice([c for c in 'ACGT' if c != s[i]])
    for _ in range(indels):
        p = rng.randrange(10, len(s) - 10)
        if rng.random() < 0.5:
            del s[p:p + rng.randint(1, 4)]
        else:
            s[p:p] = [rng.choice('ACGT') for _ in range(rng.randint(1, 5))]
    for _ in range(amb):
        p = rng.randrange(len(s))
        s[p] = rng.choice('RYKMSWBDHVN')
    return ''.join(s)


def fasta(path, recs):
    with open(path, 'w') as f:
        for d, s in recs:
            f.write(f'>{d}\n')
            for i in range(0, len(s), 70):
                f.write(s[i:i + 70] + '\n')


def main():
    out = sys.argv[1]
    os.makedirs(out, exist_ok=True)
    rng = random.Random(20261121)
    o = organelles()
    cp_t, cp = o['cp']
    mt_t, mt = o['mt']
    lc = cp[20000:20150] + 'AT' * 30 + 'A' * 25 + cp[20150:20500]
    long_title = ' '.join(['Synthetic chloroplast segment with a deliberately long definition line'] * 3)
    nospace = 'longdef2_' + 'x' * 120
    huge_title = ' '.join(f'word{i}' for i in range(1000))
    subj = [
        # (plain defline, typed-id defline, sequence)
        (cp_t, f'ref|NC_000932.1| {cp_t.split(" ", 1)[1]}', cp),
        (mt_t, f'NC_037304.1 {mt_t.split(" ", 1)[1]}', mt),
        (f'longdef1 {long_title}', f'gi|12345|gb|AB000123.1| {long_title}', mutate(rng, cp[10000:30000], 0.04, 12)),
        (f'{nospace} tail words here', f'lcl|long_local_id {nospace} tail words here',
         mutate(rng, mt[100000:112000], 0.01, 0, 40)[:5000] + 'N' * 30 + mt[105030:112000]),
        ('x', 'gnl|mydb|x', mutate(rng, rc(cp[50000:60000]), 0.02, 6)),
        ('lowc low complexity insert', 'emb|CAA12345.1| low complexity insert', lc),
        (f'huge {huge_title}', f'gi|777|emb|CAA99999.2| {huge_title}', mutate(rng, mt[300000:303000], 0.08, 4)),
        ('notitle', 'ref|XX_000001.1|', cp[60000:61000]),
        ('indel subject with a 70-base insertion', 'gb|ZZ000002.1| indel subject',
         cp[80000:80300] + ''.join(rng.choice('ACGT') for _ in range(70)) + cp[80300:80700]),
        ('odd  spacing , , title &amp; entity;. .', 'gb|ZZ123456.1| odd  spacing , , title &amp; entity;. .',
         cp[62000:63000]),
    ]
    fasta(f'{out}/subj.fa', [(a, s) for a, _, s in subj])
    fasta(f'{out}/subj_ids.fa', [(b, s) for _, b, s in subj])

    rnd = ''.join(rng.choice('ACGT') for _ in range(300))
    q = [
        ('q1 chloroplast inverted repeat', cp[90000:90400]),
        ('q2 mito reverse complement, edited', mutate(rng, rc(mt[200000:200500]), 0.03, 2)),
        ('q3 chloroplast, two subjects', cp[15000:15800]),
        ('q4 random, no hits', rnd),
        ('q5 ambiguity codes', mutate(rng, mt[50000:50300], 0.0, 0, 12)),
        ('q6 low complexity', mutate(rng, lc[100:400], 0.01, 0)),
        ('q7 ' + ' '.join(['a query definition line long enough to wrap in the Query= line'] * 2),
         cp[5000:5050].lower() + cp[5050:5400]),
        ('q8', mt[104800:105300]),
        ('', cp[40000:40250]),
        ('q10 lowercase inside', cp[70000:70100] + cp[70100:70160].lower() + cp[70160:70300]),
        ('q11 many hits mito', mt[1000:1600]),
        ('q12 huge-titled subject', mutate(rng, mt[300500:301500], 0.02, 1)),
        ('q13 minus strand x', rc(cp[52000:52600])),
        ('q14 untitled and odd titles', cp[60500:61000] + cp[62000:62400]),
    ]
    fasta(f'{out}/q.fa', q)
    fasta(f'{out}/qshort.fa', [
        ('s1 short exact', cp[1000:1028]),
        ('s2 short minus', rc(mt[5000:5024])),
        ('s3 short no hits', ''.join(rng.choice('ACGT') for _ in range(22))),
        ('s4 short one mismatch', mutate(rng, cp[3000:3030], 0.04)),
    ])
    # Long queries that the search splits into chunks, with many HSPs per
    # subject.
    fasta(f'{out}/qlong.fa', [
        ('L1 chloroplast 30 kb, edited', mutate(rng, cp[100000:130000], 0.01, 20)),
        ('L2 mito 25 kb minus', mutate(rng, rc(mt[20000:45000]), 0.005, 10)),
    ])
    # Long gaps that fill whole alignment lines in one row.
    fasta(f'{out}/qgap.fa', [
        ('g1 subject insertion', cp[80000:80700]),
        ('g2 query insertion', cp[81000:81300] + ''.join(rng.choice('ACGT') for _ in range(130)) + cp[81300:81600]),
        ('g3 minus', rc(cp[81000:81200] + ''.join(rng.choice('ACGT') for _ in range(64)) + cp[81200:81500])),
    ])
    fasta(f'{out}/qdc.fa', [
        ('d1 diverged chloroplast', mutate(rng, cp[30000:31000], 0.15, 6)),
        ('d2 diverged mito minus', mutate(rng, rc(mt[150000:150800]), 0.12, 4)),
        ('d3 random', ''.join(rng.choice('ACGT') for _ in range(400))),
    ])


if __name__ == '__main__':
    main()
