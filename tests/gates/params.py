#!/usr/bin/env python3
"""Compares a batch's derived search parameters (cutoffs, X-drops,
hit-saving cutoffs, effective lengths) with BLAST's, for blastn.

    python3 -I tests/gates/params.py [--filter REGEX]

The reference is instrumented blastn run on a query and a -subject it hits,
so every stage runs. The first batch's digest lines are compared:
  P   per context: ungapped cutoff, X-drop      (BlastInitialWordParameters)
  E   per context: search space, adjustment, valid, hit cutoff, gapped block
  EP  gap_x_dropoff_final, round_down           (traceback)
  G   gap_x_dropoff, hit cutoffs min/max        (gapped stage)
  R   per reported HSP: strand, raw score, e-value, bit score (the
      tabular output); blast-rs recomputes the last two from the score
      with its own parameters and formatting
normalised to `paramcheck`'s form. A case passes when every line BLAST
prints matches blast-rs's; lines BLAST does not print, such as G/EP for an
ungapped search, are skipped. Options in OURS_ONLY go to blast-rs alone.
"""
import importlib.util
import os
import random
import re
import subprocess
import sys

_s = importlib.util.spec_from_file_location(
    "gatelib", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gatelib.py"))
gl = importlib.util.module_from_spec(_s); _s.loader.exec_module(gl)
T = gl.testdata()
DIGEST = f'{T}/tools/rmblast-src/blastn.digest'
PARAMCHECK = os.environ.get('PARAMCHECK', f'{T}/build/blast_rs-target/release/paramcheck')
SCRATCH = os.environ.get('SCRATCH', f'{T}/scratch/params_gate')
OURS_ONLY = {'-warts-and-all'}
filt = re.compile(sys.argv[sys.argv.index('--filter') + 1]) if '--filter' in sys.argv else None
rng = random.Random(5)


def seq(n, weights=(1, 1, 1, 1)):
    return ''.join(rng.choices('ACGT', weights=weights, k=n))


def mutate(s, rate):
    return ''.join(rng.choice('ACGT') if rng.random() < rate else c for c in s)


def fasta(name, recs):
    p = os.path.join(SCRATCH, name + '.fa')
    with open(p, 'w') as f:
        for i, s in enumerate(recs):
            f.write(f'>{name}{i}\n')
            for j in range(0, len(s), 70):
                f.write(s[j:j + 70] + '\n')
    return p


def fixtures():
    os.makedirs(SCRATCH, exist_ok=True)
    q = {
        'uni': seq(400),
        'at': seq(400, (5, 1, 1, 5)),
        'gc': seq(600, (1, 4, 4, 1)),
        'nrun': seq(150) + 'N' * 60 + seq(150),
        'short': seq(28),
        'long': seq(3000),
    }
    paths = {}
    # Many partial copies, 5-35% diverged, on both strands, giving weak to
    # strong HSPs.
    noisy = seq(1200)
    rc = lambda x: x[::-1].translate(str.maketrans('ACGT', 'TGCA'))
    parts = []
    for i in range(60):
        a = rng.randrange(0, 1100)
        piece = mutate(noisy[a:a + rng.randrange(20, 250)], rng.choice([0.05, 0.1, 0.2, 0.3, 0.35]))
        parts.append(seq(rng.randrange(20, 200)) + (rc(piece) if i % 2 else piece))
    paths['noisy'] = (fasta('q_noisy', [noisy]), fasta('s_noisy', [''.join(parts[:30]), ''.join(parts[30:])]))
    big = seq(120_000)   # a bit score above 99999 needs a ~100 kb alignment
    paths['big'] = (fasta('q_big', [big]), fasta('s_big', [seq(500) + big + seq(500)]))
    for k, s in q.items():
        # Subjects: the lightly mutated query in random flanks, plus filler.
        subj = [seq(300) + mutate(s, 0.03) + seq(500), seq(2000), seq(120) + s[: max(20, len(s) // 2)] + seq(90)]
        paths[k] = (fasta('q_' + k, [s]), fasta('s_' + k, subj))
    return paths


# (label, query fixture, options)
CASES = [
    ('mb_default', 'uni', ['-task', 'megablast']),
    ('blastn_default', 'uni', ['-task', 'blastn']),
    ('short_default', 'short', ['-task', 'blastn-short']),
    ('dcmb_default', 'uni', ['-task', 'dc-megablast']),
    ('mb_at', 'at', ['-task', 'megablast']),
    ('blastn_gc', 'gc', ['-task', 'blastn']),
    ('blastn_nrun', 'nrun', ['-task', 'blastn']),
    ('blastn_long', 'long', ['-task', 'blastn']),
    ('rp_1_2', 'uni', ['-task', 'blastn', '-reward', '1', '-penalty', '-2']),
    ('rp_2_3_5_2', 'uni', ['-task', 'blastn', '-reward', '2', '-penalty', '-3', '-gapopen', '5', '-gapextend', '2']),
    ('rp_4_5', 'gc', ['-task', 'blastn', '-reward', '4', '-penalty', '-5', '-gapopen', '12', '-gapextend', '8']),
    ('rp_1_1', 'at', ['-task', 'blastn', '-reward', '1', '-penalty', '-1', '-gapopen', '3', '-gapextend', '2']),
    ('rp_1_4', 'uni', ['-task', 'megablast', '-reward', '1', '-penalty', '-4', '-gapopen', '1', '-gapextend', '2']),
    ('rp_2_4_gcd', 'uni', ['-task', 'blastn', '-reward', '2', '-penalty', '-4', '-gapopen', '4', '-gapextend', '4']),
    ('linear_1_2', 'uni', ['-task', 'megablast', '-reward', '1', '-penalty', '-2', '-gapopen', '0', '-gapextend', '0']),
    ('infinite_1_2', 'at', ['-task', 'blastn', '-reward', '1', '-penalty', '-2', '-gapopen', '3', '-gapextend', '3']),
    ('infinite_short', 'short', ['-task', 'blastn-short', '-gapopen', '9', '-gapextend', '9']),
    ('evalue_low', 'uni', ['-task', 'blastn', '-evalue', '1e-10']),
    ('evalue_high', 'uni', ['-task', 'blastn', '-evalue', '1000']),
    ('mb_evalue_high', 'uni', ['-task', 'megablast', '-evalue', '1000']),
    ('ungapped', 'uni', ['-task', 'blastn', '-ungapped']),
    ('ungapped_e', 'uni', ['-task', 'blastn', '-ungapped', '-evalue', '1e-10']),
    ('mb_ungapped', 'at', ['-task', 'megablast', '-ungapped']),
    ('minraw_5', 'uni', ['-task', 'blastn', '-min_raw_gapped_score', '5']),
    ('minraw_50', 'uni', ['-task', 'blastn', '-min_raw_gapped_score', '50']),
    ('mb_minraw_30', 'uni', ['-task', 'megablast', '-min_raw_gapped_score', '30']),
    ('xdrop_ungap_0', 'uni', ['-task', 'blastn', '-xdrop_ungap', '0']),
    ('xdrop_ungap_frac', 'uni', ['-task', 'blastn', '-xdrop_ungap', '10.5']),
    ('xdrop_gap', 'uni', ['-task', 'blastn', '-xdrop_gap', '50', '-xdrop_gap_final', '200']),
    ('xdrop_final_low', 'uni', ['-task', 'blastn', '-xdrop_gap', '40', '-xdrop_gap_final', '5']),
    ('dbsize', 'uni', ['-task', 'blastn', '-dbsize', '1000000000']),
    ('mb_dbsize', 'long', ['-task', 'megablast', '-dbsize', '3000000000']),
    ('searchsp', 'uni', ['-task', 'blastn', '-searchsp', '1000000000000']),
    ('overflow_warts', 'long', ['-task', 'megablast', '-dbsize', '1000000000000000', '-warts-and-all']),
    ('strand_plus', 'uni', ['-task', 'blastn', '-strand', 'plus']),
    ('strand_minus', 'gc', ['-task', 'megablast', '-strand', 'minus']),
    # E-values and bit scores over many HSPs, covering formatting bands and
    # round_down.
    ('noisy_blastn', 'noisy', ['-task', 'blastn', '-evalue', '1000']),
    ('noisy_short', 'noisy', ['-task', 'blastn-short', '-evalue', '1000']),
    ('noisy_mb', 'noisy', ['-task', 'megablast', '-evalue', '1000']),
    ('noisy_dcmb', 'noisy', ['-task', 'dc-megablast', '-evalue', '1000']),
    ('noisy_1_1', 'noisy', ['-task', 'blastn', '-reward', '1', '-penalty', '-1', '-gapopen', '3', '-gapextend', '2',
                            '-evalue', '1000']),
    ('noisy_4_5', 'noisy', ['-task', 'blastn', '-reward', '4', '-penalty', '-5', '-gapopen', '12', '-gapextend', '8',
                            '-evalue', '1000']),
    ('noisy_ungapped', 'noisy', ['-task', 'blastn', '-ungapped', '-evalue', '1000']),
    ('noisy_tiny_e', 'noisy', ['-task', 'blastn', '-dbsize', '1000', '-evalue', '1000']),
    ('noisy_huge_db', 'noisy', ['-task', 'megablast', '-dbsize', '100000000000000', '-evalue', '1e10']),
    ('noisy_lowbits', 'noisy', ['-task', 'blastn-short', '-reward', '1', '-penalty', '-1', '-gapopen', '3',
                                '-gapextend', '2', '-word_size', '4', '-evalue', '1e9']),
    ('big_mb', 'big', ['-task', 'megablast']),
    ('noisy_minus', 'noisy', ['-task', 'blastn', '-strand', 'minus', '-evalue', '1000']),
]


def blast(q, s, opts):
    dg = os.path.join(SCRATCH, 'gate.dg')
    open(dg, 'w').close()
    env = dict(os.environ, RMB_DIGEST=dg)
    r = subprocess.run([DIGEST, '-query', q, '-subject', s, '-outfmt', '6 sstrand score evalue bitscore', '-dust', 'no']
                       + [o for o in opts if o not in OURS_ONLY], env=env, capture_output=True)
    if r.returncode != 0:
        return None, r.stderr.decode(errors='replace').strip().splitlines()[-1:]
    rows = [l.split('\t') for l in r.stdout.decode().splitlines() if l]
    with open(os.path.join(SCRATCH, 'scores.tsv'), 'w') as f:
        for x in rows:
            f.write(f'{x[0]}\t{x[1]}\n')
    out, seen, first_batch, in_ep = ['R\t' + '\t'.join(x) for x in rows], set(), None, False
    for line in open(dg):
        f = line.rstrip('\n').split('\t')
        if f[0] == 'P':
            first_batch = f[1] if first_batch is None else first_batch
            if f[1] == first_batch:
                out.append('\t'.join(['P', f[2], f[3], f[4], f[6]]))
        if f[0] == 'E' and in_ep:   # the first EP's E lines
            out.append('\t'.join(['E', f[1]] + f[3:]))
            continue
        in_ep = False
        if f[0] == 'EP' and 'EP' not in seen:
            out.append('\t'.join(['EP', f[1], f[4]]))
            seen.add('EP')
            in_ep = True
        elif f[0] == 'G' and 'G' not in seen:
            out.append('\t'.join(['G', f[8], f[13], f[14]]))
            seen.add('G')
    return out, None


def ours(q, s, opts):
    r = subprocess.run([PARAMCHECK, '-query', q, '-subject', s, '-outfmt', '6', '-dust', 'no'] + opts,
                       capture_output=True, env=dict(os.environ, SCORES=os.path.join(SCRATCH, 'scores.tsv')))
    if r.returncode != 0:
        return None, r.stderr.decode(errors='replace').strip().splitlines()[-1:]
    return r.stdout.decode().splitlines(), None


def main():
    paths = fixtures()
    bad = 0
    for label, qname, opts in CASES:
        if filt and not filt.search(label):
            continue
        q, s = paths[qname]
        b, berr = blast(q, s, opts)
        o, oerr = ours(q, s, opts)
        if b is None or o is None:
            if b is None and o is None:
                print(f'ok      {label:18} both refuse')
                continue
            bad += 1
            print(f'DIFFER  {label:18} blast: {berr or "ok"}  ours: {oerr or "ok"}')
            continue
        kinds = {l.split('\t')[0] for l in b}
        mine = [l for l in o if l.split('\t')[0] in kinds]
        if 'P' not in kinds:
            bad += 1
            print(f'NOHITS  {label:18} BLAST printed no P line (fixture too weak)')
        elif sorted(b) == sorted(mine):
            print(f'ok      {label:18} {len(b)} lines ({"/".join(sorted(kinds))})')
        else:
            bad += 1
            print(f'DIFFER  {label:18}')
            for x in sorted(set(b) - set(mine))[:4]:
                print(f'          blast: {x}')
            for x in sorted(set(mine) - set(b))[:4]:
                print(f'          ours:  {x}')
    print(f'{bad} case(s) differ')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
