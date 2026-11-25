#!/usr/bin/env python3
"""Nested random samples of a FASTA/FASTQ by record index, in one pyfastx pass.

    sample_counted.py IN OUT_PREFIX --k 10000000,30000000,100000000 --seed S [--n N]

Writes OUT_PREFIX.<k>.fa (10M, 30M, ...): k records each, ids only (the
header's first word), one sequence line, in file order. The samples are
nested: a seeded partial Fisher-Yates shuffle of 0..n-1 (Python's
random.Random(seed)) ranks records; the first k ranked records make sample k.

Selection is by position, so it depends on the file's record order: use it
on a pinned source (md5) only. derive.py sample (by id hash) is the
order-independent general sampler; this one does the 10^8 scale in one
pass of C parsing instead of two Python ones (user, 2026-11-22).
Memory: n bytes (each record's sample tier) + 4 n bytes (the permutation).

n: --n, or counted with a first pyfastx pass.
"""
import argparse
import array
import os
import random
import sys

import pyfastx


def label(k):
    for div, suf in ((1000000, 'M'), (1000, 'k')):
        if k >= div and k % div == 0:
            return f'{k // div}{suf}'
    return str(k)


def reader(path):
    fq = path.endswith(('.fq', '.fastq', '.fq.gz', '.fastq.gz'))
    if fq:
        return ((r[0], r[1]) for r in pyfastx.Fastq(path, build_index=False))
    return pyfastx.Fasta(path, build_index=False)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument('inp')
    ap.add_argument('out_prefix')
    ap.add_argument('--k', required=True)
    ap.add_argument('--seed', type=int, required=True)
    ap.add_argument('--n', type=int, help='record count (skips the counting pass)')
    a = ap.parse_args()
    ks = sorted({int(k) for k in a.k.split(',')})
    if len(ks) > 254:
        sys.exit('at most 254 sizes')

    n = a.n
    if n is None:
        n = sum(1 for _ in reader(a.inp))
        print(f'sample_counted: {n} records', file=sys.stderr)
    kmax = min(ks[-1], n)

    # tier[i] = index into ks of the smallest sample holding record i; 255 = none
    NONE = 255
    tier = bytearray(b'\xff') * n
    perm = array.array('I', range(n)) if n < 2**32 else array.array('Q', range(n))
    rng = random.Random(a.seed)
    t, bound = 0, ks[0]
    for j in range(kmax):
        r = j + rng.randrange(n - j)
        perm[j], perm[r] = perm[r], perm[j]
        while j >= bound:
            t += 1
            bound = ks[t]
        tier[perm[j]] = t
    del perm

    outs, tmps = [], []
    for k in ks:
        if k > n:
            print(f'sample_counted: k={k} > {n} records; writing all {n}', file=sys.stderr)
        p = f'{a.out_prefix}.{label(k)}.fa'
        tmps.append((p + '.tmp', p))
        outs.append(open(p + '.tmp', 'w', buffering=1 << 22))

    seen = 0
    for i, (name, seq) in enumerate(reader(a.inp)):
        seen += 1
        if i >= n:
            sys.exit(f'{a.inp}: more than --n {n} records')
        t = tier[i]
        if t == NONE:
            continue
        rec = f'>{name}\n{seq}\n'
        for o in outs[t:]:
            o.write(rec)
    if seen != n:
        sys.exit(f'{a.inp}: {seen} records, expected {n}')
    for o in outs:
        o.close()
    for tmp, p in tmps:
        os.replace(tmp, p)
    print(f'sample_counted: {n} records -> k={",".join(map(str, ks))}', file=sys.stderr)


if __name__ == '__main__':
    main()
