#!/usr/bin/env python3
"""M1 step 3 gate: blast-rs's -subject database against BLAST's.

    python3 -I tests/blastn/subject_gate.py [--filter REGEX]

For each case (a subject FASTA and options), the instrumented blastn
(blastn.digest, with RMB_SUBJECT_NA=1) writes the D line of totals and one
S line per subject (instrument_dbtotals.py, instrument_subjects.py: length,
hashes of the packed 2-bit and the true-code sequences, scan ranges);
blast-rs's `dbcheck --subject` prints the same. A case passes when the
lines agree, or when both refuse the input.

Empty records are not covered here: the instrumented build is RMBlast,
which stops on them, while stock BLAST skips them with a warning (blast-rs
follows stock; docs/subject_mode.md).
"""
import os
import random
import re
import subprocess
import sys

HOME = os.path.expanduser('~')
C = os.environ.get('CORPUS', f'{HOME}/rmfast-work/blastn-corpus')
DIGEST = f'{HOME}/rmfast-work/tools/rmblast-src/blastn.digest'
DBCHECK = os.environ.get('DBCHECK', f'{HOME}/rmfast-work/build/blast_rs-target/release/dbcheck')
SCRATCH = os.environ.get('SCRATCH', '/tmp/claude-1000/subject_gate')
filt = re.compile(sys.argv[sys.argv.index('--filter') + 1]) if '--filter' in sys.argv else None
rng = random.Random(3)


def seq(n, alphabet='ACGT'):
    return ''.join(rng.choice(alphabet) for _ in range(n))


FASTA = {
    'iupac': '>a first\nACGTNNNNRYKMacgtacgtACGTACGT\n>b\nTTTTGGGGCCCCAAAA\n',
    'lengths': ''.join(f'>l{n}\n{seq(n, "ACGTN")}\n' for n in range(11, 23)),
    'amb_all': '>x\n' + 'ACGT' * 5 + 'RYSWKMBDHVN' * 6 + 'ACGT' * 5 + '\n',
    'n_only': '>n\n' + 'N' * 64 + '\n>m\nACGTACGTACGTACGT\n',
    'lower': '>a\nACGTACGTacgtACGTACGTggggACGTACGTAC\n>b\nacgtACGTACGTACGTACGTACGTACGTAC\n'
             '>c\nACGTACGTACGTACGTACGTACGTACgtac\n>d\nACGTacgt\nacgtACGTACGTACGTACGTACGTAC\n'
             '>e\nAcGtAcGtAcGtACGTACGTACGTAC\n>f\nnnnnACGTACGTACGTACGTACGTACGT\n',
    'residues': '>r\nACGTUuACGT-ACGT--ACGT\nACGT1234ACGTXxACGT*ACGT.ACGT\nAC GT\tAC;comment here\n;whole comment\n'
                '#hash comment\n!bang\nACGTACGTEFIJLOPQZ\n',
    'crlf': '>w one\r\nACGTACGTAC\r\nGTACgtacGT\r\n>v\r\nTTTTACGTACGTAAAA\r\n',
    'gaps': '>g\n' + seq(50) + '\n>?20\n' + seq(50) + '\n>h\n' + seq(50) + '\n>?unk100\n' + seq(50) + '\n',
    'plaus_bad': '>p\n1234567890\nACGTACGTACGT\n',
    'plaus_dash': '>p\n-----\nACGTACGT\n',
    'plaus_dots': '>p\nAC..\nACGTACGTACGT\n',
    'plaus_ok': '>p\nA.\nACGTACGTACGTACGTACGT\n>q\nAAAAAAAA.\nACGTACGTACGTACGT\n',
    'many': None,     # reads_short.fa
    'long': None,     # a 6.26 Mb genome
}


# (label, fasta name, extra blastn options)
CASES = [
    ('iupac', 'iupac', []),
    ('iupac_lcase', 'iupac', ['-lcase_masking']),
    ('lengths', 'lengths', []),
    ('amb_all', 'amb_all', []),
    ('n_only', 'n_only', []),
    ('lower', 'lower', ['-lcase_masking']),
    ('lower_nomask', 'lower', []),
    ('residues', 'residues', ['-lcase_masking']),
    ('crlf', 'crlf', ['-lcase_masking']),
    ('gaps', 'gaps', []),
    ('plaus_bad', 'plaus_bad', []),
    ('plaus_dash', 'plaus_dash', []),
    ('plaus_dots', 'plaus_dots', []),
    ('plaus_ok', 'plaus_ok', []),
    ('loc_mid', 'lower', ['-subject_loc', '5-20', '-lcase_masking']),
    ('loc_clip', 'lower', ['-subject_loc', '3-1000']),
    ('loc_through_run', 'lower', ['-subject_loc', '10-26', '-lcase_masking']),
    ('loc_beyond', 'n_only', ['-subject_loc', '20-30']),
    ('many', 'many', []),
    ('many_loc', 'many', ['-subject_loc', '10-120']),
    ('long', 'long', []),
]


def files():
    os.makedirs(SCRATCH, exist_ok=True)
    paths = {}
    for name, text in FASTA.items():
        p = os.path.join(SCRATCH, name + '.fa')
        if text is not None:
            with open(p, 'w', newline='') as f:
                f.write(text)
        paths[name] = p
    paths['many'] = f'{C}/q/reads_short.fa'
    paths['long'] = f'{C}/q/paeru_6M.fa'
    with open(os.path.join(SCRATCH, 'q.fa'), 'w') as f:
        f.write('>q\nACGTACGTTGCATGCAAGCTTGCAACGGT\n')
    return paths


def blast(path, opts):
    dg = os.path.join(SCRATCH, 'gate.dg')
    open(dg, 'w').close()
    env = dict(os.environ, RMB_DIGEST=dg, RMB_SUBJECT_NA='1')
    r = subprocess.run([DIGEST, '-task', 'blastn', '-query', os.path.join(SCRATCH, 'q.fa'), '-subject', path,
                        '-outfmt', '6'] + opts, env=env, capture_output=True)
    if r.returncode != 0:
        return None, r.stderr.decode(errors='replace').strip().splitlines()[-1:]
    lines = [l.rstrip('\n') for l in open(dg) if l.startswith(('D\t', 'S\t'))]
    seen, out = set(), []
    for l in lines:   # the first query batch's lines
        if l not in seen:
            seen.add(l)
            out.append(l)
    return out, None


def ours(path, opts):
    args = [DBCHECK, '--subject', path]
    if '-subject_loc' in opts:
        args += ['--loc', opts[opts.index('-subject_loc') + 1]]
    if '-lcase_masking' in opts:
        args.append('--lcase')
    r = subprocess.run(args, capture_output=True)
    if r.returncode != 0:
        return None, r.stderr.decode(errors='replace').strip().splitlines()[-1:]
    return r.stdout.decode(errors='replace').splitlines(), None


def main():
    paths = files()
    bad = 0
    for label, name, opts in CASES:
        if filt and not filt.search(label):
            continue
        b, berr = blast(paths[name], opts)
        o, oerr = ours(paths[name], opts)
        if b is None and o is None:
            print(f'ok      {label:18} both refuse  (blast: {berr[0][:80] if berr else ""})')
        elif b is None or o is None:
            bad += 1
            print(f'DIFFER  {label:18} blast {"refuses: " + berr[0][:90] if b is None else "accepts"}; '
                  f'ours {"refuses: " + oerr[0][:90] if o is None else "accepts"}')
        elif b == o:
            print(f'ok      {label:18} {len(b)} lines')
        else:
            bad += 1
            print(f'DIFFER  {label:18}')
            for x, y in [(x, y) for x, y in zip(b, o) if x != y][:4]:
                print(f'          blast: {x[:150]}\n          ours:  {y[:150]}')
            if len(b) != len(o):
                print(f'          {len(b)} vs {len(o)} lines')
    print(f'{bad} case(s) differ')
    sys.exit(1 if bad else 0)


if __name__ == '__main__':
    main()
