#!/usr/bin/env python3
"""Masker evaluation against RepeatMasker's annotation (stdlib only).

Truth set: the RepeatMasker .out of the same genome, rows whose class is
Simple_repeat, Low_complexity or Satellite* (TRF and RM's low-complexity
search). TE annotation: every other row, keyed by repeat name.

  masker_eval.py lengths GENOME.fa OUT.tsv
      sequence lengths (name<TAB>length), once

  masker_eval.py m1 --lengths L --rm-out RM.out NAME=MASKS.bed[:TIMEFILE] ...
      M1 coverage: per masker, masked bases, overlap with the truth set,
      recall and precision in bases, recall by truth class and for long
      (>= 1 kb) vs short truth intervals; wall and max RSS from a
      /usr/bin/time -v file. BED: name, 0-based start, end (half-open).

  masker_eval.py m2 --rm-out RM.out [--min-frac 0.5] NAME=HITS.tsv[:TIMEFILE] ...
      M2 search quality: hits (outfmt 6 std) of TE queries vs the genome.
      artefact = subject span >= min-frac inside the truth set; family = subject
      span >= min-frac inside RM annotation of the query's own family (query id
      before '#'). The first NAME is the baseline (stock -dust yes): the table
      shows each masker's change in artefact and family hits against it.
      Query-side truth does not exist for consensus queries; artefacts are
      judged on the subject side only.
"""
import bisect
import re
import sys

TRUTH_CLASSES = ('Simple_repeat', 'Low_complexity', 'Satellite')


def truth_class(cls):
    for c in TRUTH_CLASSES:
        if cls == c or cls.startswith(c + '/') or (c == 'Satellite' and cls.startswith('Satellite')):
            return c
    return None


def merge(iv):
    iv.sort()
    out = []
    for a, b in iv:
        if out and a <= out[-1][1]:
            if b > out[-1][1]:
                out[-1][1] = b
        else:
            out.append([a, b])
    return out


def total(m):
    return sum(b - a for a, b in m)


def inter(x, y):
    """Overlap length of two merged sorted interval lists."""
    i = j = s = 0
    while i < len(x) and j < len(y):
        a, b = max(x[i][0], y[j][0]), min(x[i][1], y[j][1])
        if a < b:
            s += b - a
        if x[i][1] < y[j][1]:
            i += 1
        else:
            j += 1
    return s


class Cover:
    """Merged intervals with fast overlap queries."""

    def __init__(self, m):
        self.m = m
        self.starts = [a for a, _ in m]

    def overlap(self, a, b):
        k = max(0, bisect.bisect_right(self.starts, a) - 1)
        s = 0
        while k < len(self.m) and self.m[k][0] < b:
            x, y = max(a, self.m[k][0]), min(b, self.m[k][1])
            if x < y:
                s += y - x
            k += 1
        return s


def rm_rows(path):
    with open(path) as f:
        for line in f:
            t = line.split()
            if len(t) < 11 or not t[0].isdigit():
                continue
            # score div del ins seq begin end (left) strand repname class ...
            yield t[4], int(t[5]) - 1, int(t[6]), t[9], t[10]


def read_lengths(path):
    d = {}
    with open(path) as f:
        for line in f:
            n, l = line.split()[:2]
            d[n] = int(l)
    return d


def read_bed(path, lengths):
    per = {}
    with open(path) as f:
        for line in f:
            t = line.split('\t')
            if len(t) < 3 or t[0] not in lengths:
                continue
            per.setdefault(t[0], []).append([int(t[1]), int(t[2])])
    return {k: merge(v) for k, v in per.items()}


def timefile(path):
    w = rss = '-'
    try:
        for line in open(path):
            if 'Elapsed (wall clock)' in line:
                v = line.rsplit(': ', 1)[1].strip().split(':')
                w = f'{sum(float(x) * 60 ** i for i, x in enumerate(reversed(v))):.1f}'
            elif 'Maximum resident' in line:
                rss = f"{int(line.rsplit(': ', 1)[1]) / 1024:.0f}"
    except OSError:
        pass
    return w, rss


def spec(s):
    name, _, rest = s.partition('=')
    path, _, tf = rest.partition(':')
    return name, path, tf


def m1(args):
    lengths = rmout = None
    specs = []
    i = 0
    while i < len(args):
        if args[i] == '--lengths':
            lengths = read_lengths(args[i + 1]); i += 2
        elif args[i] == '--rm-out':
            rmout = args[i + 1]; i += 2
        else:
            specs.append(spec(args[i])); i += 1
    truth, bycls = {}, {c: {} for c in TRUTH_CLASSES}
    for seq, a, b, _rep, cls in rm_rows(rmout):
        c = truth_class(cls)
        if c is None or seq not in lengths:
            continue
        b = min(b, lengths[seq])
        if a >= b:
            continue
        truth.setdefault(seq, []).append([a, b])
        bycls[c].setdefault(seq, []).append([a, b])
    truth = {k: merge(v) for k, v in truth.items()}
    bycls = {c: {k: merge(v) for k, v in d.items()} for c, d in bycls.items()}
    long_t = {k: [x for x in v if x[1] - x[0] >= 1000] for k, v in truth.items()}
    short_t = {k: [x for x in v if x[1] - x[0] < 1000] for k, v in truth.items()}
    gsize = sum(lengths.values())
    tb = sum(total(v) for v in truth.values())
    print(f'# genome {gsize} bp in {len(lengths)} sequences; truth set {tb} bp '
          f'({100 * tb / gsize:.2f}%): ' + ', '.join(f'{c} {sum(total(v) for v in d.values())} bp' for c, d in bycls.items()))
    print('\t'.join(['masker', 'masked_bp', 'masked_pct', 'overlap_bp', 'recall', 'precision', 'recall_long1k',
                     'recall_short', 'recall_Simple', 'recall_LowCx', 'recall_Satellite', 'wall_s', 'maxrss_mb']))
    for name, path, tf in specs:
        try:
            mk = read_bed(path, lengths)
        except OSError:
            print(f'{name}\t(missing {path})')
            continue
        mb = sum(total(v) for v in mk.values())
        ov = sum(inter(mk.get(k, []), v) for k, v in truth.items())

        def rec(d):
            t = sum(total(v) for v in d.values())
            return f'{sum(inter(mk.get(k, []), v) for k, v in d.items()) / t:.4f}' if t else '-'
        w, rss = timefile(tf) if tf else ('-', '-')
        print('\t'.join([name, str(mb), f'{100 * mb / gsize:.3f}', str(ov), f'{ov / tb:.4f}' if tb else '-',
                         f'{ov / mb:.4f}' if mb else '-', rec(long_t), rec(short_t),
                         rec(bycls['Simple_repeat']), rec(bycls['Low_complexity']), rec(bycls['Satellite']), w, rss]))


def m2(args):
    rmout, minf, specs = None, 0.5, []
    i = 0
    while i < len(args):
        if args[i] == '--rm-out':
            rmout = args[i + 1]; i += 2
        elif args[i] == '--min-frac':
            minf = float(args[i + 1]); i += 2
        else:
            specs.append(spec(args[i])); i += 1
    fams = set()
    for _, path, _ in specs:
        try:
            with open(path) as f:
                for line in f:
                    fams.add(line.split('\t', 1)[0].split('#', 1)[0])
        except OSError:
            pass
    truth, te = {}, {}
    for seq, a, b, rep, cls in rm_rows(rmout):
        if truth_class(cls):
            truth.setdefault(seq, []).append([a, b])
        elif rep in fams:
            te.setdefault((rep, seq), []).append([a, b])
    truth = {k: Cover(merge(v)) for k, v in truth.items()}
    te = {k: Cover(merge(v)) for k, v in te.items()}
    print(f'# truth set on {len(truth)} sequences; TE annotation for {len(fams)} query families; '
          f'judged on >= {minf:.0%} of the subject span')
    print('\t'.join(['masker', 'hits', 'queries_with_hits', 'artefact_hits', 'family_hits', 'families_found',
                     'other_hits', 'd_artefact_vs_base', 'd_family_vs_base', 'wall_s', 'maxrss_mb']))
    base = None
    for name, path, tf in specs:
        n = art = fam = 0
        qs, fq = set(), set()
        try:
            f = open(path)
        except OSError:
            print(f'{name}\t(missing {path})')
            continue
        with f:
            for line in f:
                t = line.split('\t')
                if len(t) < 12:
                    continue
                q, s = t[0], t[1]
                a, b = sorted((int(t[8]), int(t[9])))
                a -= 1
                span = b - a
                n += 1
                qs.add(q)
                c = truth.get(s)
                if c and c.overlap(a, b) >= minf * span:
                    art += 1
                fm = q.split('#', 1)[0]
                c = te.get((fm, s))
                if c and c.overlap(a, b) >= minf * span:
                    fam += 1
                    fq.add(fm)
        if base is None:
            base = (art, fam)
        w, rss = timefile(tf) if tf else ('-', '-')
        print('\t'.join(map(str, [name, n, len(qs), art, fam, len(fq), n - art - fam, art - base[0], fam - base[1],
                                  w, rss])))


def lengths_cmd(fa, out):
    with open(fa, 'rb') as f, open(out, 'w') as o:
        name, n = None, 0
        for line in f:
            if line.startswith(b'>'):
                if name is not None:
                    o.write(f'{name}\t{n}\n')
                name, n = line[1:].split()[0].decode(), 0
            else:
                n += len(line.rstrip())
        if name is not None:
            o.write(f'{name}\t{n}\n')


if __name__ == '__main__':
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    {'m1': lambda: m1(sys.argv[2:]), 'm2': lambda: m2(sys.argv[2:]),
     'lengths': lambda: lengths_cmd(*sys.argv[2:4])}.get(sys.argv[1], lambda: sys.exit(__doc__))()
