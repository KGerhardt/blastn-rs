#!/usr/bin/env python3
"""Compares blast-rs's scoring matrix and Karlin-Altschul statistics with
BLAST's, bit for bit.

    python3 -I tests/gates/ka.py [--quick]

The reference is a small C harness linked against BLAST's libblast that
calls BlastSetup_ScoreBlkInit and Blast_GetNuclAlphaBeta and prints the
matrix, the ideal, ungapped and gapped blocks per strand, and alpha and
beta with %.17g. blast-rs's `kacheck` prints the same. Every line must
match, except alphabeta lines for pairs BLAST cannot look up, where the
harness prints uninitialised memory and kacheck prints "unsupported".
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
KA = os.environ.get('KA', f'{T}/build/ka_harness/ka')
KACHECK = os.environ.get('KACHECK', f'{T}/build/blast_rs-target/release/kacheck')
SCRATCH = os.environ.get('SCRATCH', f'{T}/scratch/ka_gate')
quick = '--quick' in sys.argv
sys.path.insert(0, os.path.join(os.path.dirname(os.path.abspath(__file__)), '..', '..', 'tools'))

# (reward, penalty) -> table rows (open, extend), from tools/gen_nucl_ka.py's source
TABLE_ROWS = {
    (1, 5): [(0, 0), (3, 3)], (1, 4): [(0, 0), (1, 2), (0, 2), (2, 1), (1, 1)],
    (2, 7): [(0, 0), (2, 4), (0, 4), (4, 2), (2, 2)],
    (1, 3): [(0, 0), (2, 2), (1, 2), (0, 2), (2, 1), (1, 1)],
    (2, 5): [(0, 0), (2, 4), (0, 4), (4, 2), (2, 2)],
    (1, 2): [(0, 0), (2, 2), (1, 2), (0, 2), (3, 1), (2, 1), (1, 1)],
    (2, 3): [(0, 0), (4, 4), (2, 4), (0, 4), (3, 3), (6, 2), (5, 2), (4, 2), (2, 2)],
    (3, 4): [(6, 3), (5, 3), (4, 3), (6, 2), (5, 2), (4, 2)],
    (4, 5): [(0, 0), (6, 5), (5, 5), (4, 5), (3, 5)],
    (1, 1): [(3, 2), (2, 2), (1, 2), (0, 2), (4, 1), (3, 1), (2, 1)],
    (3, 2): [(5, 5)], (5, 4): [(10, 6), (8, 6)],
}
MAXGAP = {(1, 5): (3, 3), (1, 4): (2, 2), (2, 7): (4, 4), (1, 3): (2, 2), (2, 5): (4, 4), (1, 2): (2, 2),
          (2, 3): (6, 4), (3, 4): (6, 3), (1, 1): (4, 2), (3, 2): (5, 5), (4, 5): (12, 8), (5, 4): (25, 10)}


# (db length, number of sequences, extra environment)
DBS = [(1_000_000, 1, {}), (1_649_333, 40, {}), (21_628_445, 44, {}), (2_162_893_666, 84, {}),
       (1_000_000, 1, {'DBSIZE': '5000000000'}), (1_000_000, 1, {'SEARCHSP': '1000000000'}),
       (1_000_000, 1, {'DBSIZE': '1000000000000000'}), (50, 3, {}), (10, 10, {})]


def gcd(a, b):
    while b:
        a, b = b, a % b
    return a


def settings():
    """(reward, penalty, gap_open, gap_extend, gapped)"""
    out = []
    pairs = list(TABLE_ROWS) + [(2, 4), (3, 3), (4, 6), (4, 8), (10, 15)]
    for r, p in pairs:
        d = gcd(r, p)
        rows = TABLE_ROWS[(r // d, p // d)]
        gm = MAXGAP[(r // d, p // d)]
        gaps = [(o * d, e * d) for o, e in rows]
        gaps += [(gm[0] * d, gm[1] * d), (gm[0] * d + 1, gm[1] * d + 3)]   # infinite domain
        # Gap costs BLAST rejects are skipped. Setup stops before statistics,
        # blast-rs rejects them up front too, and the harness crashes on them.
        if quick:
            gaps = gaps[:2] + gaps[-2:]
        for go, ge in gaps:
            out.append((r, -p, go, ge, 1))
        out.append((r, -p, 5, 2, 0))   # ungapped
    for r, p in [(3, 5), (7, 11), (2, 9)]:   # unsupported pairs: only ungapped searches accept them
        out.append((r, -p, 5, 2, 0))
    return out


def sequences(rng):
    seqs = {}
    seqs['one'] = 'A'
    seqs['two'] = 'AC'
    seqs['three'] = 'ACG'
    seqs['all_n'] = 'N' * 50
    seqs['poly_a'] = 'A' * 200
    seqs['dinuc'] = 'AT' * 150
    seqs['iupac_only'] = ''.join(rng.choice('RYSWKMBDHV') for _ in range(300))
    seqs['ssww'] = 'SSSWWW' * 20
    for n in ([10, 50, 200, 1000, 5000, 30000] if not quick else [50, 1000]):
        for bias in ['uniform', 'gc', 'at']:
            w = {'uniform': [1, 1, 1, 1], 'gc': [1, 4, 4, 1], 'at': [5, 1, 1, 5]}[bias]
            for amb in [0.0, 0.01, 0.2]:
                s = ''.join(rng.choices('ACGT', weights=w, k=n))
                if amb:
                    s = ''.join(rng.choice('RYSWKMBDHVN') if rng.random() < amb else c for c in s)
                seqs[f'r{n}_{bias}_{amb}'] = s
    seqs['n_runs'] = ''.join(rng.choice('ACGT') if (i // 40) % 3 else 'N' for i in range(3000))
    return seqs


def run(cmd, extra_env=None):
    r = subprocess.run(cmd, capture_output=True, text=True, env=dict(os.environ, MATRIX='1', **(extra_env or {})))
    return [l for l in r.stdout.splitlines() if not l.startswith('msg')]


def check_exact_mode(paths):
    """Default mode: same as BLAST where BLAST does not overflow, the exact
    product where it does."""
    bad = 0
    path = paths.get('r30000_uniform_0.0')
    if path is None:   # --quick has no 30 kb sequence in its grid
        path = os.path.join(SCRATCH, 'exact_30000.fa')
        with open(path, 'w') as f:
            f.write('>exact_30000\n' + ''.join(random.Random(30000).choices('ACGT', k=30000)) + '\n')
    for env in [{}, {'DBSIZE': '5000000000'}, {'DBSIZE': '1000000000000000'}]:
        args = ['1', '-2', '0', '0', '1', path, '2162893666', '84']
        blast = [l for l in run([KA] + args, env) if l.startswith('efflen')]
        ours = [l for l in run([KACHECK] + args, env) if l.startswith('efflen')]
        for x, y in zip(blast, ours):
            _, c, _, adj, _, sp_b = x.split()
            sp_o = int(y.split()[-1])
            if int(sp_b) >= 0:
                ok = x == y
            else:   # overflowed in BLAST: ours must be the exact, positive product
                dbl = int(env.get('DBSIZE', '2162893666'))
                ok = sp_o == (dbl - 84 * int(adj)) * (30000 - int(adj)) and sp_o > 0
            if not ok:
                bad += 1
                print(f'DIFFER (exact mode) {env}: blast {x} / ours {y}')
    print('exact-mode search spaces:', 'ok' if not bad else f'{bad} wrong')
    return bad


def main():
    os.makedirs(SCRATCH, exist_ok=True)
    rng = random.Random(17)
    seqs = sequences(rng)
    paths = {}
    for name, s in seqs.items():
        p = os.path.join(SCRATCH, name + '.fa')
        with open(p, 'w') as f:
            f.write('>' + name + '\n' + s + '\n')
        paths[name] = p
    bad = total = 0
    for r, p, go, ge, gapped in settings():
        supported = (r // gcd(r, -p), -p // gcd(r, -p)) in TABLE_ROWS
        for name, path in paths.items():
            # Effective lengths: database totals, -dbsize, -searchsp, overflow.
            db = DBS[total % len(DBS)]
            args = [str(r), str(p), str(go), str(ge), str(gapped), path, str(db[0]), str(db[1])]
            # Compare against BLAST in warts-and-all mode; the default exact
            # search space is checked in check_exact_mode().
            a, b = run([KA] + args, db[2]), run([KACHECK] + args, {**db[2], 'WARTS': '1'})
            if not supported:
                a = [l for l in a if not l.startswith('alphabeta')]
                b = [l for l in b if not l.startswith('alphabeta')]
            total += 1
            if a != b:
                bad += 1
                if bad <= 10:
                    print(f'DIFFER  {r}/{p} gap {go}/{ge} gapped={gapped} {name}')
                    for x, y in [(x, y) for x, y in zip(a, b) if x != y][:3]:
                        print(f'   blast: {x}\n   ours:  {y}')
                    if len(a) != len(b):
                        print(f'   {len(a)} vs {len(b)} lines')
    print(f'{total - bad}/{total} identical (warts-and-all mode)')
    bad += check_exact_mode(paths)
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
