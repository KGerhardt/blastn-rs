#!/usr/bin/env python3
"""Compare blast-rs's blastn front end with BLAST's, case by case (M0.6 gate).

    python3 -I frontend_cmp.py <matrix.tsv> <blast dir> <ours dir> [<stock dir>]

<blast dir>: a DIGEST=1 run of the instrumented blastn (blastn.digest): its
<id>.rc and the last O line of <id>.dg. <stock dir>, if given, supplies the
exit code instead (stock BLAST; RMBlast differs on empty FASTA records).
<ours dir>: a DIGEST=1 run of blast-rs's blastn: its V and O lines.

BLAST's verdict, from its exit code and whether it dumped options:
  1 without O: arg / input   1 with O: options   3 without O: input-engine
  3 with O: engine           255: other          0 or a crash with O: accept
Each case is one of: match; departure (blast-rs refuses on purpose:
no-statistics); not-ported (outside blast-rs's scope); MISMATCH (verdict
or options differ). Exit status 1 on any MISMATCH.
"""
import os
import re
import sys

matrix, bdir, odir = sys.argv[1:4]
sdir = sys.argv[4] if len(sys.argv) > 4 else None
# cases blast-rs handles differently on purpose (docs/blastn_plan.md,
# "Deliberate departures"), as a regex on the case line
departure_re = re.compile(os.environ['DEPARTURES']) if os.environ.get('DEPARTURES') else None


def last_o(path):
    o = None
    if os.path.exists(path):
        for line in open(path, errors='replace'):
            if line.startswith('O\t'):
                o = line.rstrip('\n')
    return o


def fields(o):
    return dict(f.split('=', 1) for f in o.split('\t')[1:])


counts = {}
bad = []
for line in open(matrix):
    if line.startswith('#') or not line.strip():
        continue
    cid = line.split('\t')[0]
    rc_path = os.path.join(sdir or bdir, cid + '.rc')
    if not os.path.exists(rc_path):
        continue
    rc = int(open(rc_path).read().split()[0])
    bo = last_o(os.path.join(bdir, cid + '.dg'))
    if rc == 1:
        bv = 'options' if bo else 'arg/input'
    elif rc == 3:
        bv = 'engine' if bo else 'input-engine'
    elif rc == 255:
        bv = 'other'
    else:
        bv = 'accept'
    oo, ov, omsg = None, None, ''
    p = os.path.join(odir, cid + '.dg')
    if os.path.exists(p):
        for l in open(p):
            if l.startswith('O\t'):
                oo = l.rstrip('\n')
            elif l.startswith('V\t'):
                _, ov, omsg = (l.rstrip('\n').split('\t', 2) + [''])[:3]
    ovn = {'arg': 'arg/input', 'input': 'arg/input'}.get(ov, ov)
    why = []
    # a listed departure resolves options differently, so its O line is
    # not compared; a no-statistics refusal resolves them as BLAST does
    listed = bool(departure_re and departure_re.search(line))
    if ov == 'not-ported':
        kind = 'not-ported'
    elif ov == 'no-statistics' or listed:
        kind = 'departure'
    elif ovn != bv:
        kind = 'MISMATCH'
        why.append(f'verdict blast={bv} ours={ov} ({omsg[:100]})')
    else:
        kind = 'match'
    if not listed and (kind != 'not-ported' or oo):
        if (bo is None) != (oo is None):
            kind = 'MISMATCH'
            why.append(f'O line: blast={"yes" if bo else "no"} ours={"yes" if oo else "no"}')
        elif bo and bo != oo:
            fb, fo = fields(bo), fields(oo)
            diffs = [f'{k}: {fb.get(k)} vs {fo.get(k)}' for k in fb if fb.get(k) != fo.get(k)]
            diffs += [f'{k}: only ours' for k in fo if k not in fb]
            kind = 'MISMATCH'
            why.append('options differ: ' + '; '.join(diffs[:6]))
    counts[kind] = counts.get(kind, 0) + 1
    if kind == 'MISMATCH':
        bad.append(f'{cid}\t' + ' | '.join(why) + '\t' + line.rstrip('\n').split('\t', 1)[1])
    elif kind in ('departure', 'not-ported'):
        print(f'{kind}\t{cid}\t{omsg[:110]}')
for b in bad:
    print('MISMATCH\t' + b)
print('summary: ' + ', '.join(f'{v} {k}' for k, v in sorted(counts.items())))
sys.exit(1 if bad else 0)
