#!/bin/bash
# A short table of the finished comparisons in results/runs.tsv, by workload.
# One row per triplet, i.e. per workload and N:
#   threads     stock st N, blast-rs bt N, warts bw N
#   partitions  stock sp N, blast-rs bp N, warts bwp N
#   id slices   stock st 1, warts bw 1, warts bw 16
# A triplet is listed once all three runs have a row (an OOM or failed run
# counts as a result and shows as OOM / exitN).
# Columns: wall time (minutes) and RAM per run (threads: max RSS; partitions: peak
# summed PSS), then warts vs stock identity, from the md5s in the rows:
#   same   byte-identical    DIFF   differs    -   no finished reference
# The warts reference is stock partitions sp at the same N (stock threads'
# output depends on the thread count); id slices compare against stock T=1.
#
#   bash table.sh          every complete triplet
#   bash table.sh 10       only the 10 most recent
#   bash table.sh --lines  also count differing lines for DIFF (sorts outputs; slow on big files)
#   (BT_LOCAL=1 for the dry run's root)
set -euo pipefail
BT_HOME=${BT_HOME:-$(cd "$(dirname "${BASH_SOURCE[0]}")" && pwd)}
source "$BT_HOME/bt_env.sh"
bt_need "$BT_RES/runs.tsv" || exit 1
LIMIT=0; LINES=0
for a in "$@"; do
  case $a in
    --lines) LINES=1 ;;
    ''|*[!0-9]*) echo "usage: bash table.sh [N] [--lines]" >&2; exit 2 ;;
    *) LIMIT=$a ;;
  esac
done
"$BT_PY" - "$BT_RES/runs.tsv" "$LIMIT" "$LINES" << 'EOF'
import os, subprocess, sys
path, limit, count = sys.argv[1], int(sys.argv[2]), sys.argv[3] == '1'
rows = []
with open(path) as f:
    hdr = f.readline().rstrip('\n').split('\t')
    for line in f:
        t = line.rstrip('\n').split('\t')
        if len(t) == len(hdr):
            rows.append(dict(zip(hdr, t)))
by = {}
for r in rows:  # the latest row per (wid, way, n) wins (resubmits)
    by[(r['wid'], r['way'], int(r['n']))] = r


def num(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def ok(r):
    return r is not None and r['exit'] == '0'


def oom(r):
    return 'oom' in (r.get('extra') or '').lower() or r['exit'] in ('137', '-9')


def wall(r):
    if ok(r):
        w = num(r['wall_s'])
        if w is None:
            return '-'
        return f'{w / 60:.2f}m'
    return 'OOM' if oom(r) else f"exit{r['exit']}"


def ram(r, part):
    kb = num(r['peak_pss_kb']) if part else None
    kb = kb or num(r['maxrss_kb'])
    return (f'{kb / 1024:.0f}M' if kb < 1048576 else f'{kb / 1048576:.1f}G') if kb else '-'


def ident(w, ref):
    if not (ok(w) and ok(ref)):
        return '-'
    if w['md5'] == ref['md5'] and w['md5'] not in ('-', ''):
        return 'same'
    if not count:
        return 'DIFF'
    a, b = (os.path.join(x['outdir'], 'out.tsv') for x in (w, ref))
    if not (os.path.exists(a) and os.path.exists(b)):
        return 'DIFF'
    tmp = os.environ.get('TMPDIR', '/tmp')
    cmd = f"comm -3 <(sort -S 1G -T '{tmp}' '{a}') <(sort -S 1G -T '{tmp}' '{b}') | wc -l"
    out = subprocess.run(['bash', '-c', cmd], capture_output=True, text=True,
                         env=dict(os.environ, LC_ALL='C')).stdout.strip()
    return f'DIFF {out}'


trip = []  # (date, wid, kind, n, [(label, row)], [identity ...])
for wid in sorted({k[0] for k in by}):
    ns = sorted({k[2] for k in by if k[0] == wid})
    # id slices: stock T=1 and warts only
    if (wid, 'st', 1) in by and not any(k[0] == wid and k[1] in ('bt', 'bp', 'sp') for k in by):
        st = by[(wid, 'st', 1)]
        bws = sorted(n for n in ns if (wid, 'bw', n) in by)
        if len(bws) >= 2:
            a, b = by[(wid, 'bw', bws[0])], by[(wid, 'bw', bws[-1])]
            trip.append((max(x['date'] for x in (st, a, b)), wid, 'id', bws[-1],
                         [(f'st1', st, False), (f"bw{bws[0]}", a, False), (f"bw{bws[-1]}", b, False)],
                         [ident(a, st), ident(b, st)]))
        continue
    for n in ns:
        sp = by.get((wid, 'sp', n))
        for kind, ways, part in (('thr', ('st', 'bt', 'bw'), False), ('part', ('sp', 'bp', 'bwp'), True)):
            rs = [by.get((wid, w, n)) for w in ways]
            if any(r is None for r in rs):
                continue
            ref = sp
            if kind == 'thr' and not ok(ref):  # bw's fallback reference: bwp at that N
                ref = None
            trip.append((max(r['date'] for r in rs), wid, kind, n,
                         [(f'{w}{n}', r, part) for w, r in zip(ways, rs)], [ident(rs[2], ref)]))

trip.sort(key=lambda t: t[0], reverse=True)
if limit:  # the most recent, then listed by workload
    trip = trip[:limit]
trip.sort(key=lambda t: (t[1], {'thr': 0, 'part': 1, 'id': 2}[t[2]], t[3]))
if not trip:
    print('no complete triplets yet')
    sys.exit(0)
print(f"{'workload':9} {'kind':4} {'N':>3} | {'stock':>15} | {'blast-rs':>15} | {'warts':>15} | {'warts=stock':11} finished")
print(f"{'':9} {'':4} {'':>3} | {'wall    RAM':>15} | {'wall    RAM':>15} | {'wall    RAM':>15} |")
for date, wid, kind, n, mem, ids in trip:
    cells = ' | '.join(f'{wall(r):>7} {ram(r, part):>7}' for _, r, part in mem)
    print(f"{wid:9} {kind:4} {n:>3} | {cells} | {' / '.join(ids):11} {date[:16].replace('T', ' ')}")
print()
print("thr: st/bt/bw at N threads; part: sp/bp/bwp at N partitions (RAM = peak summed PSS);")
print("id: st T=1 / bw T=1 / bw T=16 (blast-rs column = warts at T=1; identity of both vs st T=1).")
print("warts=stock: warts vs stock partitions sp at the same N ('-' = no finished sp).")
EOF
