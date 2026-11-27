#!/usr/bin/env python3
"""Write the rmblastn option-handling cases (rmblastn_cases.tsv) to stdout.

    python3 -I tests/gates/cases/gen_rmblastn_cases.py > tests/gates/cases/rmblastn_cases.tsv

Same format as frontend.tsv: id and full argument list, spaces in a value
as \\x20, {C} for the corpus directory, {T} for $BLASTN_RS_TESTDATA. The
cases are every distinct argument set RepeatMasker passed to rmblastn in
locally captured runs, with the query replaced by a small FASTA and calls
whose -db is gone skipped, plus hand-written cases for rmblastn's own
options and defaults.
Run with BLASTMAT set to RepeatMasker's matrix directory.
"""
import glob
import os
import sys

T = os.environ.get('BLASTN_RS_TESTDATA') or sys.exit('set BLASTN_RS_TESTDATA (see tests/oracle/README.md)')
seen, cases, skipped = set(), [], 0


def enc(a):
    if a.startswith(T + '/'):
        a = '{T}' + a[len(T):]
    return a.replace(' ', '\\x20')


for meta in sorted(glob.glob(f'{T}/runs/*/oracle/engine/rmblastn/*.meta')):
    args = [l.rstrip('\n').split('\t', 1)[1] for l in open(meta) if l.startswith('arg\t')]
    out, i = [], 0
    while i < len(args):
        if args[i] == '-query':
            out += ['-query', '{C}/q/short.fa']
            i += 2
            continue
        out.append(args[i])
        i += 1
    db = out[out.index('-db') + 1] if '-db' in out else None
    if db and not glob.glob(db + '.n*'):
        skipped += 1
        continue
    key = ' '.join(enc(a) for a in out)
    if key not in seen:
        seen.add(key)
        cases.append(key)
print(f'{len(cases)} distinct RepeatMasker argument sets, {skipped} calls skipped (database gone)', file=sys.stderr)

# Hand-written cases for rmblastn's own options and defaults.
LIB = f'{T}/src/RepeatMasker/Libraries/CONS-Dfam_4.0/general/is.lib'
COLS = ('6 score perc_sub perc_query_gap perc_db_gap qseqid qstart qend qlen sstrand sseqid sstart send slen '
        'kdiv cpg_kdiv transi transv cpg_sites qseq sseq')
RM = ['-db', LIB, '-query', '{C}/q/short.fa', '-outfmt', COLS, '-matrix', '25p41g.matrix', '-gapopen', '25',
      '-gapextend', '5', '-word_size', '14', '-min_raw_gapped_score', '27', '-dust', 'no']


def add(*a):
    cases.append(' '.join(enc(x) for x in a))


add(*RM)
add(*RM, '-complexity_adjust')
for ml in ['101', '50', '0', '-1', '-5', '102']:
    add(*RM, '-mask_level', ml)
add(*RM, '-mask_level_algo', 'per_subject')
add(*RM, '-mask_level_algo', 'bogus')
add(*RM, '-matrix_lambda', '0.2', '-matrix_k', '0.1', '-matrix_alpha', '1.5')
add(*RM, '-matrix_lambda', '0.2', '-matrix_k', '0.1', '-matrix_alpha', '1.5', '-matrix_beta', '-2')
add(*RM, '-matrix_lambda', '0.2', '-matrix_k', '0.1')            # incomplete: ignored
add(*RM, '-sum_stats', 'true')
add(*RM, '-off_diagonal_range', '5')                              # not an rmblastn option
add(*RM, '-xdrop_ungap', '20')                                    # with -min_raw_gapped_score
add(*[x for x in RM if x not in ('-min_raw_gapped_score', '27')], '-xdrop_ungap', '20')
add(*[x for x in RM if x not in ('-gapopen', '25', '-gapextend', '5')])   # gap costs from the matrix: 0/0
add('-db', LIB, '-query', '{C}/q/short.fa', '-outfmt', '6')       # no -matrix: 0/0 scores
add('-db', LIB, '-query', '{C}/q/short.fa', '-outfmt', '6', '-task', 'blastn')
add('-db', LIB, '-query', '{C}/q/short.fa', '-outfmt', '6', '-task', 'blastn', '-gapopen', '5', '-gapextend', '2')
add('-db', LIB, '-query', '{C}/q/short.fa', '-outfmt', '6', '-task', 'megablast')
add('-db', LIB, '-query', '{C}/q/short.fa', '-outfmt', '6', '-task', 'vecscreen')
add(*RM, '-task', 'rmblastn')
add(*RM, '-outfmt', '17')
add(*RM, '-matrix', 'BLOSUM62')
add(*RM, '-num_alignments', '0')
add(*RM, '-max_target_seqs', '5')

print('#id\targs')
for i, c in enumerate(cases):
    print(f'r{i:04d}\t{c}')
