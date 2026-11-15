#!/usr/bin/env python3
"""Helpers for the blast-rs Anvil tests (python3 stdlib only).

  bt.py pss PID OUT          sample the summed PSS/RSS of PID's process tree every
                             0.5 s until PID exits (or SIGTERM); OUT gets
                             "peak_pss_kb peak_rss_sum_kb samples"
  bt.py timev FILE...        parse /usr/bin/time -v files (one per process):
                             user_s sys_s maxrss_max_kb maxrss_sum_kb worst_exit
  bt.py diag FILE...         parse BLAST_RS_TIMING stderr (blast-rs runs): the
                             partition diagnostics as key=value
  bt.py row KEY=VALUE...     one runs.tsv row in COLUMNS order (missing = '-')
  bt.py header               the runs.tsv header
  bt.py report ROOT          recompute every diff column of ROOT/results/runs.tsv
                             from the outputs and print the comparison tables
                             (identity, wart effects, efficiency, speed-up,
                             memory, partition diagnostics); writes
                             results/runs_final.tsv and results/report.txt
"""
import hashlib
import os
import re
import signal
import subprocess
import sys
import time

COLUMNS = [
    'wid', 'case', 'task', 'prog', 'way', 'n', 'mode', 'cpus',
    'wall_s', 'user_s', 'sys_s', 'maxrss_kb', 'rss_sum_kb', 'peak_pss_kb', 'exit',
    'lines', 'md5', 'diff_stock_ref', 'diff_brs_ref',
    'G', 'parts', 'split', 'part_med_s', 'part_max_s', 'part_sum_s', 'in_flight',
    'commit_wait_s', 'vmhwm_kb', 'units_s', 'lookup_s', 'traceback_s',
    'extra', 'host', 'jobid', 'date', 'outdir',
]


# ---------------------------------------------------------------- pss sampler
def _children_map():
    kids = {}
    for d in os.listdir('/proc'):
        if not d.isdigit():
            continue
        try:
            with open(f'/proc/{d}/stat') as f:
                s = f.read()
            ppid = int(s[s.rindex(')') + 2:].split()[1])
        except (OSError, ValueError, IndexError):
            continue
        kids.setdefault(ppid, []).append(int(d))
    return kids


def _tree(root, kids):
    out, todo = [], [root]
    while todo:
        p = todo.pop()
        out.append(p)
        todo.extend(kids.get(p, []))
    return out


def _rollup(pid):
    pss = rss = 0
    try:
        with open(f'/proc/{pid}/smaps_rollup') as f:
            for line in f:
                if line.startswith('Pss:'):
                    pss = int(line.split()[1])
                elif line.startswith('Rss:'):
                    rss = int(line.split()[1])
    except OSError:
        pass
    return pss, rss


def cmd_pss(pid, out):
    pid, me = int(pid), os.getpid()
    peak_pss = peak_rss = n = 0
    stop = []
    signal.signal(signal.SIGTERM, lambda *_: stop.append(1))

    def write():
        tmp = out + '.tmp'
        with open(tmp, 'w') as f:
            f.write(f'{peak_pss} {peak_rss} {n}\n')
        os.replace(tmp, out)

    while not stop and os.path.exists(f'/proc/{pid}'):
        procs = [p for p in _tree(pid, _children_map()) if p != me and p != pid]
        tp = tr = 0
        for p in procs:
            a, b = _rollup(p)
            tp += a
            tr += b
        peak_pss, peak_rss, n = max(peak_pss, tp), max(peak_rss, tr), n + 1
        if n % 20 == 0:
            write()
        time.sleep(0.5)
    write()


# ---------------------------------------------------------------- parsers
def parse_timev(path):
    d = {}
    try:
        with open(path) as f:
            for line in f:
                k, _, v = line.strip().rpartition(': ')
                d[k] = v
    except OSError:
        return None
    ex = d.get('Exit status', '')
    if not ex:
        m = re.search(r'Command (?:exited with non-zero status|terminated by signal) (\d+)', open(path).read())
        ex = m.group(1) if m else '?'
    return {
        'user': float(d.get('User time (seconds)', 'nan')),
        'sys': float(d.get('System time (seconds)', 'nan')),
        'maxrss': int(d.get('Maximum resident set size (kbytes)', '0') or 0),
        'exit': ex,
    }


def cmd_timev(*paths):
    rs = [r for r in (parse_timev(p) for p in paths) if r]
    if not rs:
        print('- - - - ?')
        return
    worst = '0'
    for r in rs:
        if r['exit'] != '0':
            worst = r['exit']
    print(f"{sum(r['user'] for r in rs):.2f} {sum(r['sys'] for r in rs):.2f} "
          f"{max(r['maxrss'] for r in rs)} {sum(r['maxrss'] for r in rs)} {worst}")


def parse_diag(paths):
    """BLAST_RS_TIMING lines -> dict; several files (disk parts): G/parts summed,
    times max/summed, peaks max."""
    out = {}
    agg = {'G': [], 'parts': [], 'split': [], 'part_med_s': [], 'part_max_s': [], 'part_sum_s': [],
           'in_flight': [], 'commit_wait_s': [], 'vmhwm_kb': [], 'units_s': [], 'lookup_s': [], 'traceback_s': []}
    for p in paths:
        try:
            text = open(p, errors='replace').read()
        except OSError:
            continue
        for line in text.splitlines():
            if line.startswith('timing parts G '):
                t = line.split()
                kv = dict(zip(t[2::2], t[3::2]))
                agg['G'].append(int(kv['G']))
                agg['parts'].append(int(kv['parts']))
                agg['split'].append(int(kv['split']))
            elif line.startswith('timing parts done '):
                t = line.split()
                kv = dict(zip(t[5::2], t[6::2]))
                agg['part_med_s'].append(float(kv['median']))
                agg['part_max_s'].append(float(kv['max']))
                agg['part_sum_s'].append(float(kv['sum']))
                agg['in_flight'].append(int(kv['in_flight_peak']))
            elif line.startswith('timing commit wait'):
                agg['commit_wait_s'].append(float(line.split()[3]))
            elif line.startswith('timing peak rss'):
                agg['vmhwm_kb'].append(int(float(line.split()[3]) * 1024))
            else:
                m = re.match(r'timing (units|lookup|traceback)\s+([\d.]+) s', line)
                if m:
                    agg[m.group(1) + '_s'].append(float(m.group(2)))
    summed = {'G', 'parts', 'split', 'part_sum_s', 'commit_wait_s', 'units_s', 'lookup_s', 'traceback_s'}
    for k, v in agg.items():
        if not v:
            continue
        x = sum(v) if k in summed else max(v)
        out[k] = f'{x:.3f}' if isinstance(x, float) else str(x)
    return out


def cmd_diag(*paths):
    print(' '.join(f'{k}={v}' for k, v in parse_diag(paths).items()))


def cmd_row(*kvs):
    d = dict(kv.split('=', 1) for kv in kvs)
    print('\t'.join(d.get(c, '-') or '-' for c in COLUMNS))


# ---------------------------------------------------------------- report
def md5(path):
    h = hashlib.md5()
    with open(path, 'rb') as f:
        for b in iter(lambda: f.read(1 << 22), b''):
            h.update(b)
    return h.hexdigest()


def diff_lines(a, b):
    """Lines in a or b but not both (multiset), via sort/comm (files of any size)."""
    if not (os.path.exists(a) and os.path.exists(b)):
        return None
    env = dict(os.environ, LC_ALL='C')
    tmp = os.environ.get('TMPDIR', '/tmp')
    cmd = (f"comm -3 <(sort -S 1G -T '{tmp}' '{a}') <(sort -S 1G -T '{tmp}' '{b}') | wc -l")
    r = subprocess.run(['bash', '-c', cmd], capture_output=True, text=True, env=env)
    return int(r.stdout.strip() or 0)


def diff_queries(a, b):
    """Distinct query ids among the differing lines (wart effects)."""
    env = dict(os.environ, LC_ALL='C')
    tmp = os.environ.get('TMPDIR', '/tmp')
    cmd = (f"comm -3 <(sort -S 1G -T '{tmp}' '{a}') <(sort -S 1G -T '{tmp}' '{b}') "
           f"| sed 's/^\\t//' | cut -f1 | sort -u | wc -l")
    r = subprocess.run(['bash', '-c', cmd], capture_output=True, text=True, env=env)
    return int(r.stdout.strip() or 0)


def fnum(x):
    try:
        return float(x)
    except (TypeError, ValueError):
        return None


def cmd_report(root):
    res = os.path.join(root, 'results')
    rows = []
    with open(os.path.join(res, 'runs.tsv')) as f:
        hdr = f.readline().rstrip('\n').split('\t')
        for line in f:
            t = line.rstrip('\n').split('\t')
            if len(t) == len(hdr):
                rows.append(dict(zip(hdr, t)))
    # the latest row per (wid, way, n) wins (resubmits)
    latest = {}
    for r in rows:
        latest[(r['wid'], r['way'], r['n'])] = r
    rows = sorted(latest.values(), key=lambda r: (r['wid'], 'st sp bt bl bp bw bwp bq'.split().index(r['way'])
                                                  if r['way'] in 'st sp bt bl bp bw bwp bq'.split() else 9, int(r['n'])))
    by = {(r['wid'], r['way'], int(r['n'])): r for r in rows}
    wids = sorted({r['wid'] for r in rows})
    out_lines = []

    def p(s=''):
        out_lines.append(s)
        print(s)

    def outp(r):
        return os.path.join(r['outdir'], 'out.tsv')

    def ref_of(wid, way):
        """The reference run of a way: its smallest N that ran OK."""
        cands = sorted((n, r) for (w, wy, n), r in by.items() if w == wid and wy == way and r['exit'] == '0')
        return cands[0][1] if cands else None

    def is_id(wid):
        """An identity slice: stock at T=1, blast-rs -warts-and-all only."""
        return (wid, 'st', 1) in by and not any(k[0] == wid and k[1] in ('bt', 'bp', 'sp') for k in by)

    cache = {}

    def dl(a, b):
        if a is None or b is None or a['exit'] != '0' or b['exit'] != '0':
            return '-'
        if a['md5'] == b['md5'] and a['md5'] not in ('-', ''):
            return '0'
        k = (outp(a), outp(b))
        if k not in cache:
            d = diff_lines(*k)
            cache[k] = '-' if d is None else str(d)
        return cache[k]

    def warts_ref(r):
        n = int(r['n'])
        ok = lambda x: x if x and x['exit'] == '0' else None
        sp = ok(by.get((r['wid'], 'sp', n)))
        return sp or (ok(by.get((r['wid'], 'bwp', n))) if r['way'] == 'bw' else None)

    def warts_ref_name(r):
        x = warts_ref(r)
        return f"{x['way']}{x['n']}" if x else f"sp{r['n']}"

    for r in rows:
        r['diff_stock_ref'] = dl(ref_of(r['wid'], 'st'), r)
        if r['prog'] != 'blast-rs':
            r['diff_brs_ref'] = '-'
        elif is_id(r['wid']):
            r['diff_brs_ref'] = r['diff_stock_ref']
        elif r['way'] in ('bw', 'bwp'):
            # -warts-and-all is stock on P = T partitions: its reference is
            # sp at that P (bw: else bwp at that P, the same output)
            r['diff_brs_ref'] = dl(warts_ref(r), r)
        else:
            r['diff_brs_ref'] = dl(ref_of(r['wid'], 'bt'), r)
    with open(os.path.join(res, 'runs_final.tsv'), 'w') as f:
        f.write('\t'.join(COLUMNS) + '\n')
        for r in rows:
            f.write('\t'.join(r.get(c, '-') for c in COLUMNS) + '\n')

    def refn(wid, way):
        r = ref_of(wid, way)
        return r['n'] if r else '?'

    gates_bad, unchecked = [], []
    p('== Identity (differing lines, multiset) ==')
    p('Identity slices (id): stock T=1 is the reference; GATE: blast-rs -warts-and-all (bw) at T=1 and T=16 == stock T=1.')
    p('Full size: references = stock and blast-rs (same mode) at the smallest T (T0 = 16). GATES (self-consistency):')
    p('  bt and bl (-part-rule load) at every T and bp at every P == bt T0; bq viewed as text == bt same T;')
    p('  -warts-and-all is stock on P = T partitions, so its output depends on P: bw at T and bwp at P ==')
    p('  stock disk partitions sp at the same P (bw: else bwp at that P); no such reference: unchecked.')
    p('  Every run vs stock T0 is informational (stock output depends on its thread count).')
    p(f"{'workload':10} {'way':3} {'n':>4} {'mode':7} {'exit':>4} {'lines':>11} {'vs stock ref':>12} {'vs brs ref':>10}  gate")
    for r in rows:
        gate = ''
        wid = r['wid']
        if r['exit'] != '0':
            gate = 'FAILED RUN'
            gates_bad.append(f"{wid} {r['way']}{r['n']} exit {r['exit']}")
        elif is_id(wid):
            if r['way'] == 'bw':
                gate = 'PASS (== stock T=1)' if r['diff_stock_ref'] == '0' else 'FAIL'
                if gate == 'FAIL':
                    gates_bad.append(f"{wid} bw{r['n']}: {r['diff_stock_ref']} lines vs stock T=1")
            else:
                gate = 'reference'
        elif r['way'] in ('bt', 'bp', 'bl'):
            d = r['diff_brs_ref']
            gate = 'PASS' if d == '0' else ('FAIL' if d != '-' else '?')
            if gate == 'FAIL':
                gates_bad.append(f"{wid} {r['way']}{r['n']}: {d} lines vs bt{refn(wid, 'bt')}")
        elif r['way'] in ('bw', 'bwp'):
            d, ref = r['diff_brs_ref'], warts_ref_name(r)
            gate = f'PASS (== {ref})' if d == '0' else (f'FAIL (vs {ref})' if d != '-' else f'unchecked (no {ref})')
            if d not in ('0', '-'):
                gates_bad.append(f"{wid} {r['way']}{r['n']}: {d} lines vs {ref}")
            elif d == '-':
                unchecked.append(f"{wid} {r['way']}{r['n']}: no finished {ref}")
        elif r['way'] == 'bq':
            ref = by.get((wid, 'bt', int(r['n'])))
            d = dl(ref, r)
            gate = 'PASS' if d == '0' else f'FAIL ({d})'
            if d != '0':
                gates_bad.append(f"{wid} bq{r['n']}: {d} lines vs bt{r['n']}")
        elif r['way'] in ('st', 'sp'):
            gate = 'reference' if r is ref_of(wid, 'st') else 'info'
        p(f"{wid:10} {r['way']:3} {r['n']:>4} {r['mode']:7} {r['exit']:>4} {r['lines']:>11} "
          f"{r['diff_stock_ref']:>12} {r['diff_brs_ref']:>10}  {gate}")
    p('')
    p('GATES: ' + ('ALL PASS' if not gates_bad else f'{len(gates_bad)} FAILED'))
    for g in gates_bad:
        p('  ' + g)
    if unchecked:
        p(f'UNCHECKED (no reference run finished): {len(unchecked)}')
        for g in unchecked:
            p('  ' + g)

    p('')
    p('== Wart effects: blast-rs default (each query as if alone) vs -warts-and-all, same T ==')
    p(f"{'workload':10} {'T':>4} {'diff lines':>10} {'queries':>8}   (listed in docs/decisions.md's register; not failures)")
    for wid in wids:
        for n in sorted({k[2] for k in by if k[0] == wid and k[1] == 'bw'}):
            a, b = by.get((wid, 'bt', n)), by.get((wid, 'bw', n))
            if a and b and a['exit'] == '0' and b['exit'] == '0':
                d = dl(a, b)
                q = '0' if d == '0' else str(diff_queries(outp(a), outp(b)))
                p(f'{wid:10} {n:>4} {d:>10} {q:>8}')

    p('')
    p('== Wall time, efficiency E(T) = T0*wall(T0) / (T*wall(T)), CPU-s ==')
    p(f"{'workload':10} {'way':3} {'n':>4} {'wall s':>10} {'cpu s':>10} {'E':>6} {'speed-up vs stock same n':>26}")
    for wid in wids:
        for way in ('st', 'bt', 'bl', 'bw', 'sp', 'bp', 'bwp', 'bq'):
            ns = sorted(k[2] for k in by if k[0] == wid and k[1] == way and by[k]['exit'] == '0')
            if not ns:
                continue
            n0 = ns[0]
            w0 = fnum(by[(wid, way, n0)]['wall_s'])
            for n in ns:
                r = by[(wid, way, n)]
                w = fnum(r['wall_s'])
                cpu = (fnum(r['user_s']) or 0) + (fnum(r['sys_s']) or 0)
                e = (n0 * w0) / (n * w) if (w and w0) else None
                sway = {'bt': 'st', 'bl': 'st', 'bw': 'st', 'bp': 'sp', 'bwp': 'sp', 'bq': 'st'}.get(way)
                su = ''
                if sway:
                    s = by.get((wid, sway, n))
                    if s and s['exit'] == '0' and w:
                        su = f"{fnum(s['wall_s']) / w:.2f}x"
                p(f"{wid:10} {way:3} {n:>4} {w:>10.1f} {cpu:>10.0f} {('%.2f' % e) if e else '-':>6} {su:>26}")
    p('')
    p('== Equal cores: blast-rs threads (bt, bw) vs stock disk partitions (sp) and blast-rs disk partitions (bp, bwp) ==')
    p(f"{'workload':10} {'cores':>5} {'bt wall':>9} {'bw wall':>9} {'sp wall':>9} {'bp wall':>9} {'bwp wall':>9} {'st wall':>9} {'sp/bt':>7} {'st/bt':>7} {'bwp/bw':>7}")
    for wid in wids:
        for n in sorted({k[2] for k in by if k[0] == wid and k[1] in ('sp', 'bp', 'bwp')}):
            g = {w: by.get((wid, w, n)) for w in ('bt', 'bw', 'sp', 'bp', 'bwp', 'st')}
            ws = {w: (fnum(r['wall_s']) if r and r['exit'] == '0' else None) for w, r in g.items()}
            fmt = lambda x: f'{x:9.1f}' if x else f"{'-':>9}"
            rat = lambda a, b: f'{a / b:7.2f}' if a and b else f"{'-':>7}"
            p(f"{wid:10} {n:>5} {fmt(ws['bt'])} {fmt(ws['bw'])} {fmt(ws['sp'])} {fmt(ws['bp'])} {fmt(ws['bwp'])} "
              f"{fmt(ws['st'])} {rat(ws['sp'], ws['bt'])} {rat(ws['st'], ws['bt'])} {rat(ws['bwp'], ws['bw'])}")

    p('')
    p('== Part rule trial: -part-rule load (bl) vs the axis rule (bt), same T ==')
    p(f"{'workload':10} {'T':>4} {'bt wall':>9} {'bl wall':>9} {'bt/bl':>7} {'bt parts':>8} {'bl parts':>8} {'bt MB':>8} {'bl MB':>8}")
    for wid in wids:
        for n in sorted({k[2] for k in by if k[0] == wid and k[1] == 'bl'}):
            a, b = by.get((wid, 'bt', n)), by.get((wid, 'bl', n))
            ok = lambda x: x if x and x['exit'] == '0' else None
            wa, wb = (fnum(ok(a)['wall_s']) if ok(a) else None), (fnum(ok(b)['wall_s']) if ok(b) else None)
            fmt = lambda x: f'{x:9.1f}' if x else f"{'-':>9}"
            mb = lambda x: f"{(fnum(x['maxrss_kb']) or 0) / 1024:8.0f}" if x else f"{'-':>8}"
            p(f"{wid:10} {n:>4} {fmt(wa)} {fmt(wb)} {(f'{wa / wb:7.2f}' if wa and wb else f'{chr(45):>7}')} "
              f"{(a or {}).get('parts', '-'):>8} {(b or {}).get('parts', '-'):>8} {mb(a)} {mb(b)}")

    p('')
    p('== Memory (2 GB per core budget): threads: max RSS / T; partitions: peak summed PSS / P ==')
    p(f"{'workload':10} {'way':3} {'n':>4} {'maxRSS MB':>10} {'peakPSS MB':>11} {'per core MB':>12}  flag")
    for r in rows:
        n = int(r['n'])
        rss, pss = fnum(r['maxrss_kb']), fnum(r['peak_pss_kb'])
        use = pss if r['way'] in ('sp', 'bp', 'bwp') and pss else rss
        per = use / n / 1024 if use else None
        flag = 'OVER 2 GB/core' if per and per > 2048 else ''
        p(f"{r['wid']:10} {r['way']:3} {n:>4} {(rss or 0) / 1024:>10.0f} {(pss or 0) / 1024:>11.0f} "
          f"{(per or 0):>12.0f}  {flag}")

    p('')
    p('== blast-rs partition diagnostics (BLAST_RS_TIMING; default mode, threads) ==')
    p('G = part target from the axis rule, parts = parts run (incl. split queries), med/max = per-part wall,')
    p('in_flight = peak parts searched at once (each its own lookup table), wait = caller parked on a helper.')
    p(f"{'workload':10} {'way':3} {'n':>4} {'G':>4} {'parts':>6} {'split':>5} {'med s':>8} {'max s':>8} "
      f"{'max/med':>7} {'inflt':>5} {'wait s':>8} {'units s':>9} {'VmHWM MB':>9}")
    for r in rows:
        if r['prog'] != 'blast-rs' or r['G'] in ('-', ''):
            continue
        med, mx = fnum(r['part_med_s']), fnum(r['part_max_s'])
        p(f"{r['wid']:10} {r['way']:3} {r['n']:>4} {r['G']:>4} {r['parts']:>6} {r['split']:>5} {r['part_med_s']:>8} "
          f"{r['part_max_s']:>8} {(mx / med if med else 0):>7.1f} {r['in_flight']:>5} {r['commit_wait_s']:>8} "
          f"{r['units_s']:>9} {(fnum(r['vmhwm_kb']) or 0) / 1024:>9.0f}")
    extra = [r for r in rows if r['extra'] not in ('-', '')]
    if extra:
        p('')
        p('== Extras (database output, notes) ==')
        for r in extra:
            p(f"{r['wid']:10} {r['way']:3} {r['n']:>4} {r['extra']}")
    with open(os.path.join(res, 'report.txt'), 'w') as f:
        f.write('\n'.join(out_lines) + '\n')
    return 1 if gates_bad else 0


def main():
    if len(sys.argv) < 2:
        sys.exit(__doc__)
    c, a = sys.argv[1], sys.argv[2:]
    if c == 'pss':
        cmd_pss(*a)
    elif c == 'timev':
        cmd_timev(*a)
    elif c == 'diag':
        cmd_diag(*a)
    elif c == 'row':
        cmd_row(*a)
    elif c == 'header':
        print('\t'.join(COLUMNS))
    elif c == 'report':
        sys.exit(cmd_report(a[0]))
    else:
        sys.exit(__doc__)


if __name__ == '__main__':
    main()
