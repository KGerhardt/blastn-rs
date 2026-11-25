#!/usr/bin/env python3
"""Deterministic derivations for the benchmark datasets (stdlib only).

Every operation depends only on the input bytes and the arguments: no
wall-clock, no Python `random`, no dict-order or locale effects. Selection
uses keyed BLAKE2b hashes, so results are identical across machines and
Python versions (>= 3.6).

Subcommands
  fasta      FASTA/FASTQ (.gz ok) -> FASTA; id-only headers, U->T, regex filter
  sample     bottom-k sample by hash(seed, id); several k in one pass pair;
             smaller k is a subset of larger k (nested tiers); file order kept
  probes     n short windows (min..max bp) drawn from a genome, either strand
  slices     first B bases of a genome cut into fixed-size records (RM-style)
  partition  P contiguous parts balanced by bases (the disk-partition way)
  stats      records and bases of a FASTA, as "records<TAB>bases"

Run as `python3 -I derive.py ...`.
"""
import argparse
import bisect
import gzip
import heapq
import hashlib
import os
import re
import shutil
import subprocess
import sys

COMP = bytes.maketrans(b'ACGTNacgtnRYKMSWBDHVrykmswbdhv', b'TGCANtgcanYRMKSWVHDByrmkswvhdb')


def open_in(path):
    """Binary reader; gzip through pigz/gzip when available (same bytes, faster)."""
    if path.endswith('.gz'):
        tool = shutil.which('pigz') or shutil.which('gzip')
        if tool:
            p = subprocess.Popen([tool, '-dc', path], stdout=subprocess.PIPE, bufsize=1 << 20)
            return p.stdout
        return gzip.open(path, 'rb')
    return open(path, 'rb', buffering=1 << 20)


def records(path):
    """Yield (header_without_marker, sequence_bytes) from FASTA or FASTQ."""
    f = open_in(path)
    first = f.readline()
    while first and not first.strip():
        first = f.readline()
    if not first:
        return
    if first.startswith(b'@'):            # FASTQ, 4-line records (SRA/ENA style)
        line = first
        while line:
            head = line.rstrip(b'\r\n')[1:]
            seq = f.readline().rstrip(b'\r\n')
            plus = f.readline()
            qual = f.readline()
            if not plus.startswith(b'+') or not qual:
                sys.exit(f'{path}: malformed FASTQ near {head[:60]!r}: fix your input')
            yield head, seq
            line = f.readline()
            while line and not line.strip():
                line = f.readline()
    elif first.startswith(b'>'):
        head = first.rstrip(b'\r\n')[1:]
        parts = []
        for line in f:
            if line.startswith(b'>'):
                yield head, b''.join(parts)
                head = line.rstrip(b'\r\n')[1:]
                parts = []
            else:
                parts.append(line.strip())
        yield head, b''.join(parts)
    else:
        sys.exit(f'{path}: neither FASTA nor FASTQ: fix your input')


def rid(head):
    return head.split(None, 1)[0] if head else b''


class Out:
    """Atomic writer: out.tmp -> out on success."""

    def __init__(self, path):
        self.path = path
        self.tmp = path + '.tmp'
        self.f = open(self.tmp, 'wb', buffering=1 << 20)

    def rec(self, head, seq, wrap):
        w = self.f.write
        w(b'>' + head + b'\n')
        if wrap and len(seq) > wrap:
            for i in range(0, len(seq), wrap):
                w(seq[i:i + wrap] + b'\n')
        else:
            w(seq + b'\n')

    def close(self):
        self.f.close()
        os.replace(self.tmp, self.path)


def hkey(seed, ident):
    return hashlib.blake2b(ident, digest_size=8, key=str(seed).encode()).digest()


def cmd_fasta(a):
    rx = re.compile(a.header_regex.encode()) if a.header_regex else None
    o = Out(a.out)
    n = 0
    for head, seq in records(a.inp):
        if rx and not rx.search(head):
            continue
        if len(seq) < a.min_len:
            continue
        if a.rna2dna:
            seq = seq.replace(b'U', b'T').replace(b'u', b't')
        o.rec(rid(head) if a.id_only else head, seq, a.wrap)
        n += 1
    o.close()
    print(f'fasta: {n} records -> {a.out}', file=sys.stderr)


def cmd_sample(a):
    """k records chosen by hash of their id, nested across ks (the k smallest
    (hash, index) pairs; hash = the id's keyed BLAKE2b, compared big-endian),
    written in file order. Memory: 8 bytes per input record (one array of
    hashes), so a 10^8-record sample fits on a login node; the selection is
    exact (a 2^16-bucket count, then a sort of the boundary bucket)."""
    import array
    ks = sorted({int(k) for k in a.k.split(',')})
    # pass 1: every record's hash, in file order
    hs = array.array('Q')
    for head, _ in records(a.inp):
        hs.append(int.from_bytes(hkey(a.seed, rid(head)), 'big'))
    seen = len(hs)
    # the cut for each k: the k-th smallest (hash, index), or None (all records)
    counts = [0] * 65536
    for h in hs:
        counts[h >> 48] += 1
    need = {}                                   # bucket -> ranks within it
    for k in ks:
        if k >= seen:
            continue
        acc = 0
        for b, c in enumerate(counts):
            if acc + c >= k:
                need.setdefault(b, []).append((k, k - acc))
                break
            acc += c
    cand = {b: [] for b in need}
    if need:
        for i, h in enumerate(hs):
            b = h >> 48
            if b in cand:
                cand[b].append((h, i))
    cut = {}
    for b, wants in need.items():
        cand[b].sort()
        for k, r in wants:
            cut[k] = cand[b][r - 1]
    del cand, counts
    outs = []
    for k in ks:
        if k > seen:
            print(f'sample: k={k} > {seen} records; writing all {seen}', file=sys.stderr)
        outs.append((cut.get(k), Out(a.out_prefix + f'.{label(k)}.fa')))
    # pass 2: emit in file order
    for i, (head, seq) in enumerate(records(a.inp)):
        key = (hs[i], i)
        h = None
        for c, o in outs:
            if c is None or key <= c:
                if h is None:
                    h = rid(head) if a.id_only else head
                o.rec(h, seq, 0)
    for _, o in outs:
        o.close()
    print(f'sample: {seen} records -> k={",".join(map(str, ks))}', file=sys.stderr)


def label(k):
    for div, suf in ((1000000, 'M'), (1000, 'k')):
        if k >= div and k % div == 0:
            return f'{k // div}{suf}'
    return str(k)


class Stream:
    """Counter-mode BLAKE2b stream of 64-bit integers."""

    def __init__(self, seed, tag):
        self.key = f'{seed}:{tag}'.encode()[:64]
        self.i = 0

    def next(self):
        d = hashlib.blake2b(self.i.to_bytes(8, 'little'), digest_size=8, key=self.key).digest()
        self.i += 1
        return int.from_bytes(d, 'little')

    def below(self, n):                         # unbiased by rejection
        lim = (1 << 64) - ((1 << 64) % n)
        while True:
            x = self.next()
            if x < lim:
                return x % n


def cmd_probes(a):
    # pass 1: record names and lengths only (a 2 Gb genome must fit in 2 GB RAM)
    names, starts, tot = [], [], 0
    for head, seq in records(a.inp):
        names.append(rid(head).decode())
        starts.append(tot)
        tot += len(seq)
    st = Stream(a.seed, 'probes')
    acgt = re.compile(b'^[ACGT]+$')
    got = []                                   # accepted probes, in stream order
    while len(got) < a.n:
        # draw candidates in stream order; extract them in one genome pass
        want = (a.n - len(got)) * 5 // 4 + 1000
        cands = []
        for c in range(want):
            ln = a.min + st.below(a.max - a.min + 1)
            pos = st.below(tot)
            strand = st.below(2)
            j = bisect.bisect_right(starts, pos) - 1
            cands.append((j, pos - starts[j], ln, strand))
        byrec = {}
        for c, (j, off, ln, _) in enumerate(cands):
            byrec.setdefault(j, []).append(c)
        win = [None] * len(cands)
        for j, (_, seq) in enumerate(records(a.inp)):
            for c in byrec.get(j, ()):
                _, off, ln, _ = cands[c]
                win[c] = seq[off:off + ln].upper()
        for c, (j, off, ln, strand) in enumerate(cands):
            w = win[c]
            if len(got) == a.n:
                break
            if len(w) < ln or not acgt.match(w):
                continue
            if strand:
                w = w.translate(COMP)[::-1]
            got.append((j, off, ln, strand, w))
    o = Out(a.out)
    for n, (j, off, ln, strand, w) in enumerate(got, 1):
        o.rec(f'probe{n:07d} {names[j]}:{off + 1}-{off + ln}{"-" if strand else "+"}'.encode(), w, 0)
    o.close()
    print(f'probes: {len(got)} probes of {a.min}-{a.max} bp from {tot} bp', file=sys.stderr)


def cmd_slices(a):
    o = Out(a.out)
    left, n = a.bases, 0
    for head, seq in records(a.inp):
        if left <= 0:
            break
        name = rid(head).decode()
        if len(seq) < a.min_record:
            continue
        limit = min(len(seq), left)
        for off in range(0, limit, a.size):
            w = seq[off:min(off + a.size, limit)]
            if not w:
                break
            o.rec(f'{name}:{off + 1}-{off + len(w)}'.encode(), w, 60)
            n += 1
        left -= min(len(seq), left)
    o.close()
    print(f'slices: {n} records, {a.bases - max(left, 0)} bp', file=sys.stderr)


def cmd_partition(a):
    # pass 1: lengths; pass 2: every P at once. Part of a record = the part
    # holding its midpoint in the cumulative-bases axis (contiguous, balanced).
    lens = [len(s) for _, s in records(a.inp)]
    tot = sum(lens) or 1
    ps = [int(x) for x in a.parts.split(',')]
    ps = [p for p in ps if not os.path.isdir(os.path.join(a.outdir, f'P{p}'))]
    if not ps:
        return
    outs = {}
    for p in ps:
        tmpd = os.path.join(a.outdir, f'P{p}.tmp')
        shutil.rmtree(tmpd, ignore_errors=True)
        os.makedirs(tmpd)
        outs[p] = [open(os.path.join(tmpd, f'part{i:03d}.fa'), 'wb', buffering=1 << 16) for i in range(p)]
    cum = 0
    for (head, seq), ln in zip(records(a.inp), lens):
        mid2 = 2 * cum + ln
        rec = b'>' + head + b'\n' + seq + b'\n'
        for p in ps:
            outs[p][min(p - 1, (mid2 * p) // (2 * tot))].write(rec)
        cum += ln
    for p in ps:
        for f in outs[p]:
            f.close()
        os.replace(os.path.join(a.outdir, f'P{p}.tmp'), os.path.join(a.outdir, f'P{p}'))
    print(f'partition: {len(lens)} records -> P={",".join(map(str, ps))}', file=sys.stderr)


def cmd_stats(a):
    n = b = 0
    for _, s in records(a.inp):
        n += 1
        b += len(s)
    print(f'{n}\t{b}')


def main():
    ap = argparse.ArgumentParser(description=__doc__, formatter_class=argparse.RawDescriptionHelpFormatter)
    sp = ap.add_subparsers(dest='cmd', required=True)
    p = sp.add_parser('fasta')
    p.add_argument('inp'); p.add_argument('out')
    p.add_argument('--id-only', action='store_true')
    p.add_argument('--rna2dna', action='store_true')
    p.add_argument('--header-regex')
    p.add_argument('--min-len', type=int, default=0)
    p.add_argument('--wrap', type=int, default=0)
    p.set_defaults(fn=cmd_fasta)
    p = sp.add_parser('sample')
    p.add_argument('inp'); p.add_argument('out_prefix')
    p.add_argument('--k', required=True, help='comma list of sample sizes')
    p.add_argument('--seed', type=int, required=True)
    p.add_argument('--id-only', action='store_true')
    p.set_defaults(fn=cmd_sample)
    p = sp.add_parser('probes')
    p.add_argument('inp'); p.add_argument('out')
    p.add_argument('--n', type=int, required=True)
    p.add_argument('--min', type=int, default=25)
    p.add_argument('--max', type=int, default=40)
    p.add_argument('--seed', type=int, required=True)
    p.set_defaults(fn=cmd_probes)
    p = sp.add_parser('slices')
    p.add_argument('inp'); p.add_argument('out')
    p.add_argument('--bases', type=int, required=True)
    p.add_argument('--size', type=int, default=60000)
    p.add_argument('--min-record', type=int, default=0)
    p.set_defaults(fn=cmd_slices)
    p = sp.add_parser('partition')
    p.add_argument('inp'); p.add_argument('outdir')
    p.add_argument('--parts', required=True)
    p.set_defaults(fn=cmd_partition)
    p = sp.add_parser('stats')
    p.add_argument('inp')
    p.set_defaults(fn=cmd_stats)
    a = ap.parse_args()
    a.fn(a)


if __name__ == '__main__':
    main()
