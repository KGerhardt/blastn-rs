#!/usr/bin/env python3
"""Write the blastn front-end matrix (frontend.tsv) to stdout.

    python3 -I tests/gates/cases/gen_frontend.py > tests/gates/cases/frontend.tsv

One case per line: id, then the complete argument list, space separated
(a value containing spaces is written with \\x20 in place of each space;
{C} stands for the corpus directory). Unlike matrix.tsv, nothing is added
by the runner, so missing and repeated options can be tested. Queries are
tiny: BLAST runs its search on every case it accepts.
"""

cases = []


def add(*args):
    cases.append(' '.join(a.replace(' ', '\\x20') if ' ' in a else a for a in args))


Q = ['-query', '{C}/q/short.fa']
DB = ['-db', '{C}/db/viral']
O6 = ['-outfmt', '6']
BASE = Q + DB + O6


def base(*args):
    add(*(BASE + list(args)))


# --- value parsing --------------------------------------------------------
for v in ['=10', '=1e-3']:
    add(*(Q + DB + O6), '-evalue' + v)
for v in ['+5', '.5', '1E2', '1e400', 'inf', 'nan', '5x', ' 5', '5.', '-0', '1e-400', '0x10', '0x1p3', '0x.8',
          '0X1A', '0x1.8p1', '-0x10', '0x', '1e', '1e+', '0x10p', '1e5x', '+.5e-2']:
    base('-evalue', v)
for v in ['0x10', '011', '+11', '11.0', ' 11', '2147483648', '-2147483649', '0X0c', '12 ']:
    base('-task', 'blastn', '-word_size', v)
for v in ['yes', 'T', '1', 'False', 'n', 'on', 'off', 'maybe', '']:
    base('-soft_masking', v)
base('-penalty', '-3', '-reward', '2', '-task', 'blastn')
base('-evalue', '1', '-evalue', '2')            # repeated
base('-bogus_option', '1')                      # unknown
base('positional')
base('-ungapped', 'true')                       # flag with a value
base('-ungapped=1')
base('-evalue')                                 # missing value
base('-task=blastn')
# --- constraints -------------------------------------------------------------
for a in [['-word_size', '3'], ['-perc_identity', '-1'], ['-perc_identity', '100'], ['-perc_identity', '100.5'],
          ['-qcov_hsp_perc', '101'], ['-max_hsps', '0'], ['-culling_limit', '-1'], ['-culling_limit', '0'],
          ['-best_hit_overhang', '0'], ['-best_hit_overhang', '0.5'], ['-best_hit_overhang', '0.49'],
          ['-best_hit_score_edge', '0.3'], ['-max_target_seqs', '0'], ['-template_type', 'coding', '-template_length', '17'],
          ['-template_type', 'bogus', '-template_length', '18'], ['-strand', 'Plus'], ['-task', 'MEGABLAST'],
          ['-task', 'vecscreen'], ['-line_length', '0'], ['-sorthits', '5'], ['-sorthsps', '-1'],
          ['-num_threads', '0'], ['-mt_mode', '3', '-num_threads', '2'], ['-searchsp', '-1'], ['-dbsize', '-5'],
          ['-penalty', '1'], ['-reward', '-1'], ['-window_size', '-1'], ['-off_diagonal_range', '-1'],
          ['-num_descriptions', '-1'], ['-num_alignments', '-1']]:
    base(*a)
add(*(Q + DB + O6), '-out', '/tmp/' + 'x' * 300)
# --- dependencies ---------------------------------------------------------------
add(*(Q + DB + O6), '-subject', '{C}/q/sars1.fa')
add(*(Q + O6), '-subject_loc', '1-100')
base('-template_type', 'coding')
base('-template_length', '18')
base('-mt_mode', '1')
base('-mt_mode', '1', '-num_threads', '2')
base('-culling_limit', '1', '-best_hit_overhang', '0.1')
base('-culling_limit', '1', '-best_hit_score_edge', '0.1')
base('-max_target_seqs', '5', '-num_alignments', '3')
base('-max_target_seqs', '5', '-num_descriptions', '3')
base('-num_descriptions', '3', '-num_alignments', '4')
base('-entrez_query', 'x')
# --- argument-group errors (before options are validated) ------------------------
add(*(Q + O6))                                  # neither -db nor -subject
for d in ['yes', 'no', 'YES', 'No', '20 64', '20  64 1', ' 20 64 1', 'a b c', '0x10 64 1', '-5 64 1', '+1 02 3',
          '10 32 2', '20 64 1 ', '1e2 64 1', '2147483648 64 1']:
    base('-dust', d)
for loc in ['5-1', '0-10', '10', '1-1', 'a-5', '1--5', '1-100000', ' 1-10', '1-10 ', '+1-10', '1-0x10',
            '2147483648-2147483649', '-5', '5-']:
    base('-query_loc', loc)
for loc in ['5-1', '1-500', 'x']:
    add(*(Q + O6), '-subject', '{C}/q/sars1.fa', '-subject_loc', loc)
for f in ['x', '-1', '22', '21', '19', '20', '6 delim=, qseqid', '6 delim qseqid', ' 6', '6  qseqid',
          '6 qseqid bogus', '0', '5', '10', '17', '7 std', '6 delim=: qseqid sseqid', '6 delim=', '18', '+6',
          '06', '6.0', '10 qseqid', '20 qseqid']:
    add(*(Q + DB), '-outfmt', f)
# hit list size and formatting interplay
for a in [['-num_alignments', '0'], ['-num_alignments', '7'], ['-num_descriptions', '9'], ['-max_target_seqs', '3'],
          ['-max_target_seqs', '600'], ['-line_length', '80'], ['-sorthits', '1'], ['-sorthsps', '2']]:
    base(*a)
    add(*(Q + DB), '-outfmt', '0', *a)
add(*(Q + DB), '-outfmt', '0', '-num_descriptions', '9', '-num_alignments', '3')
add(*(Q + DB), '-outfmt', '0', '-num_descriptions', '0', '-num_alignments', '0')
add(*(Q + DB), '-outfmt', '0', '-num_descriptions', '700')
# --- validation (after the options dump) ---------------------------------------
for t in ['megablast', 'blastn', 'dc-megablast', 'blastn-short']:
    base('-task', t)
    base('-task', t, '-penalty', '0', '-reward', '1')
    base('-task', t, '-penalty', '0', '-reward', '0')
    base('-task', t, '-gapopen', '5', '-gapextend', '0')
    base('-task', t, '-gapopen', '5', '-gapextend', '0', '-ungapped')
    base('-task', t, '-gapopen', '0', '-gapextend', '0')
    base('-task', t, '-gapopen', '0', '-gapextend', '0', '-no_greedy')
    base('-task', t, '-word_size', '101')
    base('-task', t, '-word_size', '100')
    base('-task', t, '-word_size', '13', '-template_type', 'coding', '-template_length', '18')
    base('-task', t, '-word_size', '12', '-template_type', 'optimal', '-template_length', '21')
    base('-task', t, '-off_diagonal_range', '10')
    base('-task', t, '-off_diagonal_range', '10', '-window_size', '0')
    base('-task', t, '-window_size', '20', '-off_diagonal_range', '5')
    base('-task', t, '-evalue', '0')
    base('-task', t, '-evalue', '0', '-min_raw_gapped_score', '30')
    base('-task', t, '-evalue', '-1', '-min_raw_gapped_score', '-5')
    base('-task', t, '-no_greedy')
    base('-task', t, '-ungapped')
    base('-task', t, '-xdrop_ungap', '0', '-xdrop_gap', '-1', '-xdrop_gap_final', '1e300')
    base('-task', t, '-dust', '0 0 0', '-soft_masking', 'false', '-lcase_masking')
    base('-task', t, '-culling_limit', '3', '-subject_besthit')
    base('-task', t, '-best_hit_score_edge', '0.2')
    base('-task', t, '-best_hit_overhang', '0.2', '-best_hit_score_edge', '0.3')
    base('-task', t, '-searchsp', '1000', '-dbsize', '5')
    base('-task', t, '-perc_identity', '50.5', '-qcov_hsp_perc', '12.25', '-max_hsps', '2')
    base('-task', t, '-strand', 'minus', '-query_loc', '2-20', '-parse_deflines')
# --- scoring statistics (engine verdict at search start) --------------------------
for r, p in [(1, -2), (2, -3), (3, -4), (4, -6), (6, -9), (2, -4), (3, -6), (4, -5), (5, -4), (1, -6), (2, -1)]:
    for g in [None, (0, 0), (5, 2), (2, 2), (10, 10), (4, 4), (12, 8), (3, 3)]:
        a = ['-task', 'blastn', '-reward', str(r), '-penalty', str(p)]
        if g:
            a += ['-gapopen', str(g[0]), '-gapextend', str(g[1])]
        base(*a)
for r, p in [(1, -5), (3, -4), (3, -2), (5, -4)]:
    base('-task', 'megablast', '-reward', str(r), '-penalty', str(p))
base('-task', 'blastn', '-reward', '2', '-penalty', '-1', '-ungapped')
# --- blast-rs departures: no valid statistics --------------------------------
for r, p in [(3, -1), (6, -2), (5, -1), (0, -1), (0, -3)]:
    base('-task', 'blastn', '-reward', str(r), '-penalty', str(p))
    base('-task', 'blastn', '-reward', str(r), '-penalty', str(p), '-ungapped')
# --- outside blast-rs's scope ------------------------------------------------------
for a in [['-remote'], ['-gilist', 'x'], ['-use_index', 'true'], ['-use_index', 'false'], ['-html'], ['-show_gis'],
          ['-task', 'rmblastn'], ['-window_masker_taxid', '9606'], ['-index_name', 'x'],
          ['-export_search_strategy', '/dev/null']]:
    base(*a)
add(*(Q + DB), '-outfmt', '5')
# --- threads and miscellany ----------------------------------------------------------
add(*(Q + O6), '-subject', '{C}/q/sars1.fa', '-num_threads', '2')
add(*(Q + O6), '-subject', '{C}/q/sars1.fa', '-num_threads', '2', '-mt_mode', '1')
base('-num_threads', '4096')
base('-num_threads', '2', '-mt_mode', '2')
add('-db', '{C}/db/viral', '-outfmt', '6', '-query', '{C}/q/does_not_exist.fa')
add(*(Q + DB), '-outfmt', '6', '-dbsize', '0x10', '-searchsp', '+7')

print('#id\targs')
for i, c in enumerate(cases):
    print(f'f{i:04d}\t{c}')
