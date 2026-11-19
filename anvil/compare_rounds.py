#!/usr/bin/env python3
"""Compare blast-rs rounds on Anvil: time and RAM per workload, two rounds
side by side, with stock as the reference.

    python3 compare_rounds.py snapshot TAG      results/runs.tsv -> results/rounds/runs.TAG.tsv
                                                (plus the blast-rs commit of the build)
    python3 compare_rounds.py list              the snapshots
    python3 compare_rounds.py compare A B [--ways bt,bw,bp,bwp] [--md]
                                                A, B: snapshot tags, or "current"

Snapshot before submitting a new round (the old rows), and again when it has
finished. Each snapshot keeps the latest row per (workload, way, N), as
table.sh does. RAM: peak PSS summed over processes for the partition ways
(sp, bp, bwp), max RSS for the threads ways (st, bt, bw), as table.sh.
Stock is taken from B (stock does not change between rounds; it is never
resubmitted once finished).

Columns per row: stock wall/RAM, A wall/RAM, B wall/RAM, B/A for wall and
RAM (< 1 = B better), and B's speed-up over stock (stock wall / B wall).
"""
import os
import shutil
import sys

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.environ.get('BT_ROOT', HERE)
RES = os.environ.get('BT_RES', os.path.join(ROOT, 'results'))
SNAP = os.path.join(RES, 'rounds')
STOCK_OF = {'bt': 'st', 'bw': 'st', 'bl': 'st', 'bq': 'st', 'bp': 'sp', 'bwp': 'sp'}
PART = {'sp', 'bp', 'bwp'}


def path_of(tag):
    return os.path.join(RES, 'runs.tsv') if tag == 'current' else os.path.join(SNAP, f'runs.{tag}.tsv')


def load(tag):
    p = path_of(tag)
    if not os.path.exists(p):
        sys.exit(f'no such round: {tag} ({p})')
    lines = open(p).read().splitlines()
    h = lines[0].split('\t')
    by = {}
    for line in lines[1:]:
        f = line.split('\t')
        if len(f) != len(h) or f[0] == 'wid':
            continue
        r = dict(zip(h, f))
        try:
            k = (r['wid'], r['way'], int(r['n']))
        except ValueError:
            continue
        if k not in by or r['date'] >= by[k]['date']:
            by[k] = r
    return by


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def oom(r):  # as table.sh
    return r is not None and ('oom' in (r.get('extra') or '').lower() or r.get('exit') in ('137', '-9'))


def ok(r):
    return r is not None and r.get('exit') == '0'


def wall(r):
    return num(r['wall_s']) if ok(r) else None


def ram_kb(r, way):
    if not ok(r) and not oom(r):
        return None
    kb = num(r.get('peak_pss_kb')) if way in PART else None
    return kb or num(r.get('maxrss_kb'))


def fmt_wall(r):
    if r is None:
        return '-'
    if oom(r):
        return 'OOM'
    w = wall(r)
    return f'{w / 60:.2f}m' if w is not None else f"exit{r.get('exit')}"


def fmt_ram(kb):
    if kb is None:
        return '-'
    return f'{kb / 1024:.0f}M' if kb < 1048576 else f'{kb / 1048576:.1f}G'


def ratio(b, a):
    return f'{b / a:.2f}' if a and b else '-'


def compare(ta, tb, ways, md):
    a, b = load(ta), load(tb)
    head = ['wid', 'way', 'N', 'stock', 'RAM', ta, 'RAM', tb, 'RAM', 'wall B/A', 'RAM B/A', 'B vs stock']
    rows = []
    for k in sorted(set(a) | set(b)):
        wid, way, n = k
        if way not in ways or wid.endswith('i'):
            continue
        ra, rb = a.get(k), b.get(k)
        if rb is None:
            continue
        st = b.get((wid, STOCK_OF[way], n)) or a.get((wid, STOCK_OF[way], n))
        sw, aw, bw_ = (wall(x) if x else None for x in (st, ra, rb))
        sr, ar, br = (ram_kb(x, w) if x else None for x, w in ((st, STOCK_OF[way]), (ra, way), (rb, way)))
        rows.append([wid, way, str(n), fmt_wall(st), fmt_ram(sr), fmt_wall(ra), fmt_ram(ar), fmt_wall(rb), fmt_ram(br),
                     ratio(bw_, aw), ratio(br, ar), f'{sw / bw_:.2f}x' if sw and bw_ else '-'])
    if not rows:
        print('no rows to compare')
        return
    if md:
        print('| ' + ' | '.join(head) + ' |')
        print('|' + '---|' * len(head))
        for r in rows:
            print('| ' + ' | '.join(r) + ' |')
    else:
        w = [max(len(x[i]) for x in rows + [head]) for i in range(len(head))]
        print('  '.join(h.rjust(w[i]) for i, h in enumerate(head)))
        last = None
        for r in rows:
            if last and (r[0], r[1]) != last:
                print()
            last = (r[0], r[1])
            print('  '.join(x.rjust(w[i]) for i, x in enumerate(r)))
    # one summary line per way: geometric mean of B/A over rows with both
    import math
    for way in ways:
        ws = [num(r[9]) for r in rows if r[1] == way and num(r[9])]
        rs = [num(r[10]) for r in rows if r[1] == way and num(r[10])]
        if ws or rs:
            g = lambda v: math.exp(sum(map(math.log, v)) / len(v)) if v else float('nan')
            print(f'{way}: geometric mean B/A wall {g(ws):.3f} ({len(ws)} rows), RAM {g(rs):.3f} ({len(rs)} rows)')


def main():
    args = sys.argv[1:]
    if not args:
        sys.exit(__doc__)
    cmd = args[0]
    if cmd == 'snapshot':
        tag = args[1]
        os.makedirs(SNAP, exist_ok=True)
        dst = path_of(tag)
        if os.path.exists(dst):
            sys.exit(f'{dst} exists; pick another tag')
        shutil.copy(os.path.join(RES, 'runs.tsv'), dst)
        commit = '?'
        for c in (os.path.join(ROOT, 'blast-rs', 'BLAST_RS_COMMIT'),):
            if os.path.exists(c):
                commit = open(c).read().strip()
        open(os.path.join(SNAP, f'{tag}.commit'), 'w').write(commit + '\n')
        print(f'{dst} ({len(load(tag))} latest rows; blast-rs {commit[:60]})')
    elif cmd == 'list':
        for f in sorted(os.listdir(SNAP)) if os.path.isdir(SNAP) else []:
            if f.endswith('.tsv'):
                tag = f[5:-4]
                c = os.path.join(SNAP, f'{tag}.commit')
                print(f"{tag:20s} {open(c).read().strip()[:70] if os.path.exists(c) else ''}")
    elif cmd == 'compare':
        ta, tb = args[1], args[2]
        ways = ['bt', 'bw', 'bp', 'bwp']
        if '--ways' in args:
            ways = args[args.index('--ways') + 1].split(',')
        compare(ta, tb, ways, '--md' in args)
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
