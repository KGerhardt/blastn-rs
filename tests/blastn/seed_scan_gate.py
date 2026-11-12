#!/usr/bin/env python3
"""Seeding gate (track A, docs/research/seed_scan_findings.md): BLAST's seeds for
blastn command lines, from blast-rs's port of BLAST's own scan
(`seedscan`, src/scan.rs), against the instrumented blastn's RMB_DIGEST.

    python3 -I tests/blastn/seed_scan_gate.py [--filter REGEX] [--list]

For each case, blastn.digest (-num_threads 1, BATCH_SIZE large so the query
file is one batch) writes one line per word-finder call with seeds:
`batch qlen oid seeds seed_hash ...`; seedscan prints the same first five
columns. A case passes when the line lists are identical. The cases cover
every row of docs/spec/seed_order.md's "Reachable combinations" table (each
table kind, width, stride, scanner and extender), plus ambiguous query
bases, multi-query batches, the SmallNa overflow fallback, short subjects,
-subject, and subjects over 5 Mb (two chunks) from a database and from
-subject. The coverage of (table, lut, step, scanner, extender) is printed
at the end, and checked against EXPECTED.

Environment: CORPUS (blastn corpus), SEEDSCAN (binary), SCRATCH (work dir).
"""
import os
import random
import re
import subprocess
import sys
import time

HOME = os.path.expanduser('~')
C = os.environ.get('CORPUS', f'{HOME}/rmfast-work/blastn-corpus')
DIGEST = f'{HOME}/rmfast-work/tools/rmblast-src/blastn.digest'
RMB_DIGEST_BIN = f'{HOME}/rmfast-work/tools/rmblast-src/rmblastn.digest'
MATDIR = f'{HOME}/rmfast-work/src/RepeatMasker/Matrices/ncbi/nt'
SEEDSCAN = os.environ.get('SEEDSCAN', f'{HOME}/rmfast-work/build/blast_rs-target/release/seedscan')
SCRATCH = os.environ.get('SCRATCH', f'{HOME}/rmfast-work/seed_scan_gate')
filt = re.compile(sys.argv[sys.argv.index('--filter') + 1]) if '--filter' in sys.argv else None


def genome(path):
    return ''.join(l.strip() for l in open(path) if not l.startswith('>'))


def write_fasta(path, recs):
    with open(path, 'w') as f:
        for name, s in recs:
            f.write(f'>{name}\n')
            for i in range(0, len(s), 80):
                f.write(s[i:i + 80] + '\n')


_cache = {}


def src(name):
    if name not in _cache:
        _cache[name] = genome({'ecoli': f'{C}/q/ecoli.fa', 'paeru': f'{C}/q/paeru_6M.fa',
                               'sars2': f'{C}/q/sars2.fa', 'sars1': f'{C}/q/sars1.fa',
                               'gator': f'{C}/q/gator_200k.fa', 'chr21': f'{C}/q/chr21_1p2M.fa'}[name])
    return _cache[name]


def fixture(name):
    """A query or subject FASTA, written once. Names:
    <src><len>[@<start>]  one slice (src: e ecoli, p paeru, s sars2; g gator,
                          c chr21, both soft-masked: lower case kept)
    lcmix                 queries masked whole, at the start, at the end
    lcsubj                gator slices with their lower case (subjects)
    lcbig                 paeru with lower-case runs across the chunk ends
    iupac<len>            an E. coli slice with ambiguity codes sprinkled in
    tiny<n>               n one-base queries after a 3 kb E. coli slice
    rep                   a 1 kb random unit repeated 16 times
    rep_subj              the unit, mutated copies and random flanks
    shorts                subjects of lengths 1..40 (copies of E. coli bits)
    trN                   chr21 slices with tandem repeats, N runs and IUPAC
                          codes inserted (DUST draws, restarts), some lower case
    locmix                chr21 slices of 50, 120, 2400, 3000 and 5000 bp (for
                          -query_loc: dropped, short, cut records)
    r<len>@<start>        the reverse complement of c<len>@<start>
    mixlen                the 26 short reads, then sars2 (query splitting:
                          chunks after the first start mid-batch)
    nrun                  6 kb chr21, 5 kb of N, 6 kb chr21 (a split chunk
                          with no valid context)
    inovl                 40 chr21 queries of 60-150 bp (queries inside the
                          chunk overlaps)
    typedq / typeds       sars2 slices under typed FASTA ids (gi, ref, lcl,
                          gnl, gb, emb, sp, pdb, bare RefSeq, local, empty,
                          Subject_77) for -parse_deflines
    """
    p = os.path.join(SCRATCH, name + '.fa')
    if os.path.exists(p):
        return p
    rng = random.Random(name)
    m = re.fullmatch(r'([epsgc])(\d+)(?:@(\d+))?', name)
    if m:
        g = src({'e': 'ecoli', 'p': 'paeru', 's': 'sars2', 'g': 'gator', 'c': 'chr21'}[m[1]])
        n, start = int(m[2]), int(m[3] or {'e': 1_000_000, 'p': 1_000_000, 's': 1000, 'g': 0, 'c': 0}[m[1]])
        write_fasta(p, [(name, g[start:start + n])])
    elif name.startswith('iupac'):
        n = int(name[5:])
        s = list(src('ecoli')[2_000_000:2_000_000 + n])
        for i in range(0, n, 97):
            s[i] = rng.choice('NRYKMSWBDHV')
        for i in range(500, n, 1500):  # some runs of N
            s[i:i + 12] = 'N' * 12
        write_fasta(p, [(name, ''.join(s)[:n])])
    elif name.startswith('tiny'):
        recs = [('big', src('ecoli')[3_000_000:3_003_000])]
        recs += [(f't{i}', 'ACGT'[i % 4]) for i in range(int(name[4:]))]
        write_fasta(p, recs)
    elif name == 'rep':
        unit = ''.join(rng.choice('ACGT') for _ in range(1000))
        write_fasta(p, [('rep', unit * 16)])
    elif name == 'rep_subj':
        unit = genome(fixture('rep'))[:1000]
        parts = []
        for k in range(6):
            u = list(unit)
            for i in range(0, 1000, rng.randint(9, 40)):
                u[i] = rng.choice('ACGT')
            parts.append(''.join(rng.choice('ACGT') for _ in range(300)) + ''.join(u))
        write_fasta(p, [('rs', ''.join(parts))])
    elif name == 'trN':
        c = src('chr21')
        recs = []
        for k in range(6):
            base = list(c[200_000 + k * 7000:200_000 + k * 7000 + 6000])
            for j in range(4):
                at = rng.randint(0, len(base) - 400)
                unit = ''.join(rng.choice('ACGT') for _ in range(rng.randint(1, 6)))
                base[at:at + 200] = list((unit * 200)[:200])
            for j in range(5):
                at = rng.randint(0, len(base) - 60)
                base[at:at + rng.randint(1, 50)] = 'N' * rng.randint(1, 50)
            for j in range(0, len(base), 211):
                base[j] = rng.choice('NRYKMSWN')
            sq = ''.join(base)
            if k % 2:
                a = rng.randint(0, len(sq) - 300)
                sq = sq[:a] + sq[a:a + 250].lower() + sq[a + 250:]
            recs.append((f'trN{k}', sq))
        write_fasta(p, recs)
    elif name == 'locmix':
        c = src('chr21')
        write_fasta(p, [(f'L{n}', c[300_000 + 13 * n:300_000 + 13 * n + n]) for n in (50, 120, 2400, 3000, 5000)])
    elif name == 'shorts':
        g = src('ecoli')
        write_fasta(p, [(f'l{n}', g[3_000_000 + 37 * n:3_000_000 + 37 * n + n]) for n in range(1, 41)])
    elif name == 'lcmix':
        c = src('chr21')
        write_fasta(p, [('all_lc', c[5000:5300].lower()), ('lc_start', c[9000:9040].lower() + c[9040:11000].upper()),
                        ('lc_end', c[20000:22000].upper() + c[22000:22011].lower()),
                        ('lc_ends', c[30000:30005].lower() + c[30005:33000] + c[33000:33003].lower()),
                        ('plain', c[40000:43000])])
    elif name == 'lcsubj':
        g = src('gator')
        write_fasta(p, [(f'g{k}', g[k * 40000:k * 40000 + 30000]) for k in range(5)])
    elif name == 'lcbig':
        g = list(src('paeru'))
        for a, b in [(0, 300), (2_000_000, 2_000_100), (4_999_850, 5_000_050), (4_999_950, 4_999_960),
                     (5_002_000, 5_002_007), (6_000_000, 6_264_000), (6_264_300, len(g))]:
            for i in range(a, min(b, len(g))):
                g[i] = g[i].lower()
        write_fasta(p, [('pa_lc', ''.join(g))])
    elif re.fullmatch(r'r\d+@\d+', name):
        fwd = genome(fixture('c' + name[1:]))
        comp = str.maketrans('ACGTNacgtnRYKMSWBDHVrykmswbdhv', 'TGCANtgcanYRMKSWVHDByrmkswvhdb')
        write_fasta(p, [(name, fwd.translate(comp)[::-1])])
    elif name == 'mixlen':
        recs, cur = [], None
        for line in open(f'{C}/q/reads_short.fa'):
            if line.startswith('>'):
                cur = [line[1:].split()[0], '']
                recs.append(cur)
            else:
                cur[1] += line.strip()
        write_fasta(p, [tuple(r) for r in recs] + [('sars2', src('sars2'))])
    elif name == 'nrun':
        c = src('chr21')
        write_fasta(p, [('nrun', c[600_000:606_000] + 'N' * 5000 + c[700_000:706_000])])
    elif name == 'inovl':
        c = src('chr21')
        recs, at = [], 400_000
        for k in range(40):
            n = rng.randint(60, 150)
            recs.append((f'o{k}', c[at:at + n]))
            at += n + 500
        write_fasta(p, recs)
    elif name in ('typedq', 'typeds'):
        g = src('sars2')
        q = ['NC_045512.2 bare refseq', 'ref|NC_045512.3| typed', 'gi|9|ref|NC_000009.1|xname with gi',
             'lcl|12 local num', 'lcl|abc local str', 'gnl|mydb|tag42 general', 'myq plain', '12345 numeric',
             'a|b pipe', '', 'gb|AB123456.1| genbank', 'emb|X1|NAME embl', 'sp|P12345.2|PROT_HUMAN swiss',
             'pdb|1ABC|A pdb', 'gi|77 gi only', '']
        sj = ['gi|111|ref|NC_000111.2| title one', 'lcl|loc9 local', 'gnl|db|t1 gen', '', 'Subject_77 foo',
              'plainsub x', 'NC_045599.1 bare', '']
        names = q if name == 'typedq' else sj
        write_fasta(p, [(d, g[k * 700:k * 700 + 600]) for k, d in enumerate(names)])
    elif name == 'shorts_q':
        write_fasta(p, [('q', src('ecoli')[3_000_000:3_002_000])])
    else:
        raise KeyError(name)
    return p


DB = {'viral': f'{C}/db/viral', 'bact': f'{C}/db/bact', 'chr21': f'{C}/db/chr21_sub',
      '16S': f'{C}/db16S/16S_ribosomal_RNA'}
SUBJ = {'sars1': f'{C}/q/sars1.fa', 'paeru': f'{C}/q/paeru_6M.fa', 'corona': f'{C}/q/corona_subjects.fa'}

# (label, task, word size or None, query fixture, target, extra options)
# target: a DB key, 'subj:<SUBJ key>' or 'subjfx:<fixture>'
CASES = [
    # ws 4-6: SmallNa ws/1, Direct; Na fallback past approx 32767
    ('ws4', 'blastn-short', 4, 's100', 'subj:sars1', []),
    ('ws5', 'blastn-short', 5, 's150', 'subj:sars1', []),
    ('ws6', 'blastn-short', 6, 's300', 'subj:sars1', []),
    ('ws6_nafb', 'blastn-short', 6, 's17000', 'subj:sars1', ['-ungapped']),
    ('ws4_iupac', 'blastn-short', 4, 'iupac200', 'subj:sars1', []),
    # ws 7: SmallNa 6/2 (<250) / 7/1 / Na 7/1
    ('ws7_small', 'blastn-short', None, 's100', 'subj:sars1', []),
    ('ws7_iupac', 'blastn-short', 7, 'iupac120', 'viral', []),
    ('ws7', 'blastn-short', 7, 's600', 'viral', []),
    ('ws7_nafb', 'blastn', 7, 's17000', 'subj:sars1', ['-ungapped']),
    # ws 8: SmallNa 7/2 / 8/1Mod4 / Na 8/1; the SmallNa overflow fallback
    ('ws8_small', 'blastn', 8, 's2000', 'viral', []),
    ('ws8', 'blastn', 8, 's8000', 'viral', ['-ungapped']),
    ('ws8_nafb', 'blastn', 8, 's17000', 'subj:sars1', ['-ungapped']),
    ('ws8_overflow', 'blastn', 8, 'rep', 'subjfx:rep_subj', ['-ungapped']),
    # ws 9: SmallNa 7/3 / 8/2Mod4 / MB 9/1 (_Any)
    ('ws9_7', 'blastn', 9, 's500', 'viral', []),
    ('ws9_8', 'blastn', 9, 's5000', 'viral', []),
    ('ws9_iupac', 'blastn', 9, 'iupac3000', 'bact', ['-ungapped']),
    ('ws9_mb', 'blastn', 9, 's12000', 'viral', ['-ungapped']),
    # ws 10: SmallNa 7/4 (_Any) / 8/3Mod4 / MB 9/2 / MB 10/1
    ('ws10_7', 'blastn', 10, 's500', 'viral', []),
    ('ws10_8', 'blastn', 10, 's3000', 'viral', []),
    ('ws10_mb9', 'blastn', 10, 's6000', 'viral', []),
    ('ws10_mb10', 'blastn', 10, 's12000', 'viral', ['-ungapped']),
    # ws 11 (blastn default): SmallNa 8/4 / Na 8/4 / MB 10/2 / MB 11/1Mod4
    ('ws11', 'blastn', None, 's3000', 'viral', []),
    ('ws11_iupac', 'blastn', None, 'iupac5000', 'bact', ['-ungapped']),
    ('ws11_nafb', 'blastn', None, 'tiny8000', 'bact', ['-ungapped']),
    ('ws11_mb10', 'blastn', None, 's29000@0', 'viral', []),
    ('ws11_mb11', 'blastn', None, 'e100000', 'bact', ['-ungapped']),
    # ws 12: SmallNa 8/5 / MB 9/4 / 10/3 / 11/2Mod4 / 12/1
    ('ws12_8', 'blastn', 12, 's3000', 'viral', []),
    ('ws12_mb9', 'blastn', 12, 's6000', 'viral', []),
    ('ws12_mb10', 'blastn', 12, 's20000', 'viral', []),
    ('ws12_mb11', 'blastn', 12, 'e100000', 'bact', ['-ungapped']),
    ('ws12_mb12', 'blastn', 12, 'e460000', 'bact', ['-ungapped']),
    # ws >= 13: SmallNa 8/(ws-7) / Na 8/(ws-7) / MB 11/(ws-10) / MB 12/(ws-11)
    ('ws13_8', 'blastn', 13, 'e3000', 'bact', ['-ungapped']),
    ('ws15_8', 'blastn', 15, 'e3000', 'bact', ['-ungapped']),
    ('ws16_8', 'blastn', 16, 'iupac3000', 'bact', ['-ungapped']),
    ('ws13_nafb', 'blastn', 13, 'tiny8000', 'bact', ['-ungapped']),
    ('ws15_nafb', 'blastn', 15, 'tiny8000', 'bact', ['-ungapped']),
    ('ws13_mb11', 'blastn', 13, 'e30000', 'bact', ['-ungapped']),
    ('ws14_mb11', 'blastn', 14, 'e30000', 'bact', ['-ungapped']),
    ('ws15_mb12', 'megablast', 15, 'e160000', 'bact', ['-ungapped']),
    ('ws16_mb12', 'megablast', 16, 'e160000', 'bact', ['-ungapped']),
    # megablast default ws 28: SmallNa 8/21 / MB 11/18 / MB 12/17
    ('mb28_8', 'megablast', None, 'e3000', 'bact', []),
    ('mb28_11', 'megablast', None, 'e30000', 'bact', []),
    ('mb28_12', 'megablast', None, 'e160000', 'bact', ['-ungapped']),
    ('mb28_iupac', 'megablast', None, 'iupac5000', 'bact', []),
    # subject chunking: a query across paeru's 5 Mb chunk boundary
    ('chunk_db_mb', 'megablast', None, 'p20000@4990000', 'bact', []),
    ('chunk_db_bn', 'blastn', None, 'p3000@4998500', 'bact', []),
    ('chunk_db_mb11', 'blastn', None, 'p40000@4980000', 'bact', ['-ungapped']),
    ('chunk_subj', 'megablast', None, 'p20000@4990000', 'subj:paeru', []),
    ('chunk_subj_sn', 'blastn', 12, 'p3000@4998500', 'subj:paeru', []),
    # multi-query batches, -subject with several subjects, short subjects
    ('multi_16S', 'blastn', None, '16S', 'viral', []),
    ('multi_reads', 'megablast', 16, 'reads', 'bact', ['-ungapped']),
    ('corona_subj', 'blastn', None, 's3000', 'subj:corona', []),
    ('shorts_sn8', 'blastn', None, 'shorts_q', 'subjfx:shorts', []),
    ('shorts_sn7', 'blastn-short', None, 'shorts_q', 'subjfx:shorts', []),
    ('shorts_mb', 'megablast', 12, 'e100000', 'subjfx:shorts', ['-ungapped']),
]

# phase 2: discontiguous megablast, every template (weight 11/12, length
# 16/18/21, coding / optimal / both), dc-megablast and megablast -template_*
DISC_CASES = []
for _w in (11, 12):
    for _l in (16, 18, 21):
        for _t, _tn in ((0, 'coding'), (1, 'optimal'), (2, 'coding_and_optimal')):
            DISC_CASES.append((f'dc_{_w}_{_l}_{_tn}', 'dc-megablast', _w, 's6000', 'viral',
                               ['-template_length', str(_l), '-template_type', _tn]))
DISC_CASES += [
    ('dc_default', 'dc-megablast', None, 'iupac5000', 'bact', []),
    ('dc_chunk', 'dc-megablast', None, 'p3000@4998500', 'bact', []),
    ('dc_multi', 'dc-megablast', None, '16S', 'viral', []),
    ('dc_shorts', 'dc-megablast', None, 'shorts_q', 'subjfx:shorts', []),
    ('mb_template', 'megablast', 12, 's6000', 'viral', ['-template_length', '21', '-template_type', 'optimal']),
    ('mb_template2', 'megablast', 11, 'e3000', 'bact', ['-template_length', '16', '-template_type', 'coding_and_optimal']),
]
CASES += DISC_CASES

# beyond phase 2: query lower-case masks (lookup segments), -strand, and
# -subject soft masking (scan ranges, generic scanners and extenders)
LC = ['-lcase_masking']
MASK_CASES = [
    ('lc_sn', 'blastn', None, 'c3000@100000', 'chr21', LC),
    ('lc_sn7', 'blastn-short', None, 'c400@200000', 'chr21', LC),
    ('lc_sn_fb', 'blastn', 8, 'c20000@300000', 'chr21', LC),
    ('lc_mb10', 'blastn', None, 'c30000@400000', 'chr21', LC),
    ('lc_mb11', 'blastn', None, 'c120000@500000', 'chr21', LC + ['-ungapped']),
    ('lc_mega', 'megablast', None, 'c100000@350000', 'chr21', LC),
    ('lc_mega_sn', 'megablast', None, 'c3000@950000', 'chr21', LC),
    ('lc_dc', 'dc-megablast', None, 'c30000@700000', 'chr21', LC),
    ('lc_dc2', 'dc-megablast', 12, 'c20000@800000', 'chr21',
     LC + ['-template_length', '21', '-template_type', 'coding_and_optimal']),
    ('lc_mix', 'blastn', None, 'lcmix', 'chr21', LC),
    ('lc_mix_mb', 'blastn', 12, 'lcmix', 'chr21', LC),
    ('lc_mix_dc', 'dc-megablast', None, 'lcmix', 'chr21', LC),
    ('lc_mix_mega', 'megablast', 16, 'lcmix', 'chr21', LC),
    ('lc_off', 'blastn', None, 'lcmix', 'chr21', []),
    ('strand_plus', 'blastn', None, 's3000', 'viral', ['-strand', 'plus']),
    ('strand_minus', 'blastn', None, 's3000', 'viral', ['-strand', 'minus']),
    ('strand_plus_mb', 'megablast', None, 'e30000', 'bact', ['-strand', 'plus']),
    ('strand_minus_mb', 'blastn', 12, 'e100000', 'bact', ['-strand', 'minus', '-ungapped']),
    ('strand_minus_dc', 'dc-megablast', None, 's6000', 'viral', ['-strand', 'minus']),
    ('strand_multi', 'blastn', None, '16S', 'viral', ['-strand', 'minus']),
    ('strand_multi_p', 'blastn-short', None, 'reads', 'viral', ['-strand', 'plus']),
    ('strand_lc', 'blastn', None, 'lcmix', 'chr21', LC + ['-strand', 'minus']),
    ('sm_sn', 'blastn', None, 'g3000@60000', 'subjfx:lcsubj', LC),
    ('sm_sn7', 'blastn-short', None, 'g300@85000', 'subjfx:lcsubj', LC),
    ('sm_sn_nolc', 'blastn', None, 'g3000@60000', 'subjfx:lcsubj', []),
    ('sm_mb10', 'blastn', None, 'g30000@41000', 'subjfx:lcsubj', LC),
    ('sm_mb12', 'blastn', 15, 'g160000@0', 'subjfx:lcsubj', LC + ['-ungapped']),
    ('sm_mega', 'megablast', None, 'g30000@41000', 'subjfx:lcsubj', LC),
    ('sm_dc', 'dc-megablast', None, 'g30000@41000', 'subjfx:lcsubj', LC),
    ('sm_dc2', 'dc-megablast', 12, 'g30000@81000', 'subjfx:lcsubj',
     LC + ['-template_length', '16', '-template_type', 'coding_and_optimal']),
    ('sm_chunk', 'megablast', None, 'p20000@4990000', 'subjfx:lcbig', LC),
    ('sm_chunk_sn', 'blastn', None, 'p3000@4998500', 'subjfx:lcbig', LC),
    ('sm_chunk_dc', 'dc-megablast', None, 'p3000@4998500', 'subjfx:lcbig', LC),
]
CASES += MASK_CASES

# the query layer (src/blastn/query_layer.rs): DUST, -query_loc, hard
# masking, with -strand and lower case
D = ['-dust', 'yes']
QL_CASES = [
    ('ql_dust_sn', 'blastn', None, 'c3000@100000', 'chr21', D),
    ('ql_dust_trN', 'blastn', None, 'trN', 'chr21', D),
    ('ql_dust_trN12', 'blastn', None, 'trN', 'chr21', ['-dust', '12 32 3']),
    ('ql_dust_mega', 'megablast', None, 'trN', 'chr21', D),
    ('ql_dust_dc', 'dc-megablast', None, 'trN', 'chr21', D),
    ('ql_dust_short', 'blastn-short', None, 'trN', 'chr21', D),
    ('ql_dust_lc', 'blastn', None, 'trN', 'chr21', D + LC),
    ('ql_dust_minus', 'blastn', None, 'trN', 'chr21', D + ['-strand', 'minus']),
    ('ql_dust_plus', 'megablast', None, 'trN', 'chr21', D + ['-strand', 'plus']),
    ('ql_dust_lcmix', 'blastn', None, 'lcmix', 'chr21', D + LC),
    ('ql_loc', 'blastn', None, 'locmix', 'chr21', D + ['-query_loc', '101-2500']),
    ('ql_loc_minus', 'blastn', None, 'locmix', 'chr21', D + ['-query_loc', '37-900', '-strand', 'minus']),
    ('ql_loc_end', 'megablast', None, 'locmix', 'chr21', ['-query_loc', '50-200']),
    ('ql_loc_lc', 'blastn', None, 'trN', 'chr21', D + LC + ['-query_loc', '1001-5200']),
    ('ql_hard', 'blastn', None, 'trN', 'chr21', D + ['-soft_masking', 'false']),
    ('ql_hard_lc', 'blastn', None, 'trN', 'chr21', D + LC + ['-soft_masking', 'false']),
    ('ql_hard_minus', 'blastn', None, 'trN', 'chr21', D + LC + ['-soft_masking', 'false', '-strand', 'minus']),
    ('ql_hard_mega', 'megablast', None, 'trN', 'chr21', D + ['-soft_masking', 'false']),
    ('ql_hard_dc', 'dc-megablast', None, 'trN', 'chr21', D + LC + ['-soft_masking', 'false']),
    ('ql_hard_lcmix', 'blastn', None, 'lcmix', 'chr21', LC + ['-soft_masking', 'false', '-dust', 'no']),
    ('ql_hard_loc', 'blastn', None, 'trN', 'chr21', D + ['-soft_masking', 'false', '-query_loc', '501-4000']),
]
CASES += QL_CASES

# query splitting (src/blastn/query_layer.rs plan_chunks / build_chunk):
# chunk layout, per-chunk DUST, BLAST's chunk mask restriction (our side runs
# -warts-and-all); the 7th field is extra environment
SPLIT_CASES = [
    ('sp_basic', 'blastn', None, 'e9000', 'viral', [], {'CHUNK_SIZE': '3300'}),
    ('sp_dust', 'blastn', None, 'trN', 'chr21', D, {'CHUNK_SIZE': '5000'}),
    ('sp_dust_small', 'blastn', None, 'trN', 'chr21', D, {'CHUNK_SIZE': '1200'}),
    ('sp_dust12', 'blastn', None, 'trN', 'chr21', ['-dust', '12 32 3'], {'CHUNK_SIZE': '1500'}),
    ('sp_lc', 'blastn', None, 'trN', 'chr21', D + LC, {'CHUNK_SIZE': '3300'}),
    ('sp_lc_nodust', 'blastn', None, 'trN', 'chr21', LC, {'CHUNK_SIZE': '2000'}),
    ('sp_hard', 'blastn', None, 'trN', 'chr21', D + LC + ['-soft_masking', 'false'], {'CHUNK_SIZE': '3300'}),
    ('sp_minus', 'blastn', None, 'trN', 'chr21', D + LC + ['-strand', 'minus'], {'CHUNK_SIZE': '2500'}),
    ('sp_plus', 'blastn', None, 'trN', 'chr21', D + ['-strand', 'plus'], {'CHUNK_SIZE': '2500'}),
    ('sp_loc', 'blastn', None, 'trN', 'chr21', D + ['-query_loc', '1001-5200'], {'CHUNK_SIZE': '1500'}),
    ('sp_loc_lc', 'blastn', None, 'trN', 'chr21', D + LC + ['-query_loc', '501-5800'], {'CHUNK_SIZE': '1800'}),
    ('sp_loc_hard', 'blastn', None, 'trN', 'chr21', D + LC + ['-query_loc', '501-5800', '-soft_masking', 'false'],
     {'CHUNK_SIZE': '1800'}),
    ('sp_mega', 'megablast', None, 'trN', 'chr21', D + LC, {'CHUNK_SIZE': '3000'}),
    ('sp_dc', 'dc-megablast', None, 'trN', 'chr21', D + LC, {'CHUNK_SIZE': '3000'}),
    ('sp_ungapped', 'blastn', None, 'trN', 'chr21', D + ['-ungapped'], {'CHUNK_SIZE': '1200'}),
    ('sp_overlap', 'blastn', None, 'trN', 'chr21', D + LC, {'CHUNK_SIZE': '2000', 'OVERLAP_CHUNK_SIZE': '300'}),
    ('sp_multi', 'blastn', None, '16S', 'viral', D, {'CHUNK_SIZE': '3000'}),
]
CASES += SPLIT_CASES

# -matrix: scoring matrices belong to task rmblastn (blast-rs refuses them
# elsewhere; user decision 2026-11-10). RMBlast's rmblastn program is the
# oracle (SEEDSCAN_PROGRAM=rmblastn); word sizes cover the table kinds.
MX = ['-matrix', '25p41g.matrix', '-gapopen', '25', '-gapextend', '5']
RMB = {'PROGRAM': 'rmblastn'}
MATRIX_CASES = [
    ('mx_rmblastn', 'rmblastn', None, 's6000', 'viral', MX, RMB),
    ('mx_ws7', 'rmblastn', 7, 's300', 'viral', MX, RMB),
    ('mx_ws11', 'rmblastn', 11, 's6000', 'viral', MX, RMB),
    ('mx_ws16', 'rmblastn', 16, 'e30000', 'bact', MX, RMB),
    ('mx_ws28', 'rmblastn', 28, 'e30000', 'bact', MX, RMB),
    ('mx_lc', 'rmblastn', None, 'trN', 'chr21', MX + LC + ['-dust', 'yes'], RMB),
    ('mx_minus', 'rmblastn', 16, 'trN', 'chr21', MX + ['-strand', 'minus'], RMB),
    ('mx_hash', 'rmblastn', 12, 'e20000', 'bact', MX, RMB),
    ('mx_14p', 'rmblastn', 14, 'c30000@400000', 'chr21', ['-matrix', '14p41g.matrix', '-gapopen', '30',
                                                          '-gapextend', '6'], RMB),
]
CASES += MATRIX_CASES

# the prelim gapped stage, DP (G lines): megablast -no_greedy, subjects over
# 5 Mb (one G line per chunk)
GAP_CASES = [
    ('gp_nogreedy', 'megablast', None, 'e30000', 'bact', ['-no_greedy', '-gapopen', '2', '-gapextend', '1']),
    ('gp_nogreedy_mb', 'megablast', 16, 'trN', 'chr21', ['-no_greedy', '-gapopen', '4', '-gapextend', '2',
                                                         '-dust', 'yes']),
    ('gp_chunk_dp', 'blastn', None, 'p3000@4998500', 'subjfx:lcbig', LC),
    ('gp_dc_big', 'dc-megablast', None, 'e30000', 'bact', []),
]
GAP_CASES += [
    # greedy (megablast's prelim): non-affine default, affine, odd/even reward
    ('gr_mega', 'megablast', None, 'c100000@350000', 'chr21', []),
    ('gr_mega_ecoli', 'megablast', None, 'e100000', 'bact', []),
    ('gr_affine', 'megablast', None, 'c100000@350000', 'chr21', ['-gapopen', '2', '-gapextend', '1']),
    ('gr_affine_odd', 'megablast', None, 'e30000', 'bact', ['-gapopen', '3', '-gapextend', '1']),
    ('gr_even', 'megablast', None, 'c100000@350000', 'chr21', ['-reward', '2', '-penalty', '-3']),
    ('gr_even_affine', 'megablast', None, 'e30000', 'bact', ['-reward', '2', '-penalty', '-3', '-gapopen', '5',
                                                             '-gapextend', '2']),
    ('gr_trN', 'megablast', 16, 'trN', 'chr21', ['-dust', 'yes']),
    ('gr_minus', 'megablast', None, 'c30000@400000', 'chr21', ['-strand', 'minus']),
    ('gr_iupac', 'megablast', 16, 'iupac5000', 'bact', []),
]
CASES += GAP_CASES

# scale: NCBI's 16S database (27,618 subjects)
CASES += [
    ('db16S_bn', 'blastn', None, '16S', '16S', []),
    ('db16S_mb', 'megablast', None, '16S', '16S', []),
    ('db16S_dc', 'dc-megablast', None, '16S', '16S', []),
]

EXTRA_Q = {'16S': f'{C}/q/16S_q.fa', 'reads': f'{C}/q/reads_short.fa'}

# docs/spec/seed_order.md, "Reachable combinations" (contiguous rows):
# (table, lut, step, scanner, extender)
EXPECTED = {
    ('SmallNa', 4, 1, 'SmallNa_4_1', 'Direct'), ('SmallNa', 5, 1, 'SmallNa_5_1', 'Direct'),
    ('SmallNa', 6, 1, 'SmallNa_6_1', 'Direct'), ('Na', 6, 1, 'Na_Any', 'Direct'),
    ('SmallNa', 6, 2, 'SmallNa_6_2', 'SmallNaExtend'), ('SmallNa', 7, 1, 'SmallNa_7_1', 'Direct'),
    ('Na', 7, 1, 'Na_Any', 'Direct'),
    ('SmallNa', 7, 2, 'SmallNa_7_2', 'SmallNaExtend'), ('SmallNa', 8, 1, 'SmallNa_8_1Mod4', 'Direct'),
    ('Na', 8, 1, 'Na_Any', 'Direct'),
    ('SmallNa', 7, 3, 'SmallNa_7_3', 'SmallNaExtend'), ('SmallNa', 8, 2, 'SmallNa_8_2Mod4', 'SmallNaExtend'),
    ('Mb', 9, 1, 'MB_Any', 'Direct'),
    ('SmallNa', 7, 4, 'SmallNa_Any', 'SmallNaExtend'), ('SmallNa', 8, 3, 'SmallNa_8_3Mod4', 'SmallNaExtend'),
    ('Mb', 9, 2, 'MB_9_2', 'NaExtend'), ('Mb', 10, 1, 'MB_10_1', 'Direct'),
    ('SmallNa', 8, 4, 'SmallNa_8_4', 'SmallNaExtendAlignedOneByte'), ('Na', 8, 4, 'Na_8_4', 'NaExtendAligned'),
    ('Mb', 10, 2, 'MB_10_2', 'NaExtend'), ('Mb', 11, 1, 'MB_11_1Mod4', 'Direct'),
    ('SmallNa', 8, 5, 'SmallNa_8_1Mod4', 'SmallNaExtend'), ('Mb', 9, 4, 'MB_Any', 'NaExtend'),
    ('Mb', 10, 3, 'MB_10_3', 'NaExtend'), ('Mb', 11, 2, 'MB_11_2Mod4', 'NaExtend'), ('Mb', 12, 1, 'MB_Any', 'Direct'),
    ('SmallNa', 8, 6, 'SmallNa_8_2Mod4', 'SmallNaExtend'), ('SmallNa', 8, 8, 'SmallNa_Any', 'SmallNaExtend'),
    ('SmallNa', 8, 9, 'SmallNa_8_1Mod4', 'SmallNaExtend'),
    ('Na', 8, 6, 'Na_Any', 'NaExtend'), ('Na', 8, 8, 'Na_Any', 'NaExtendAligned'),
    ('Mb', 11, 3, 'MB_11_3Mod4', 'NaExtend'), ('Mb', 11, 4, 'MB_Any', 'NaExtend'),
    ('Mb', 12, 4, 'MB_Any', 'NaExtendAligned'), ('Mb', 12, 5, 'MB_Any', 'NaExtend'),
    ('SmallNa', 8, 21, 'SmallNa_8_1Mod4', 'SmallNaExtend'), ('Mb', 11, 18, 'MB_11_2Mod4', 'NaExtend'),
    ('Mb', 12, 17, 'MB_Any', 'NaExtend'),
    # discontiguous
    ('Mb', 11, 1, 'MB_Disc_11_18_1', 'Direct'), ('Mb', 11, 1, 'MB_Disc_11_21_1', 'Direct'),
    ('Mb', 11, 1, 'MB_Disc_1', 'Direct'), ('Mb', 12, 1, 'MB_Disc_1', 'Direct'),
    ('Mb', 11, 1, 'MB_Disc_TwoTemplates_1', 'Direct'), ('Mb', 12, 1, 'MB_Disc_TwoTemplates_1', 'Direct'),
}


def command(task, ws, qfx, target, extra):
    q = EXTRA_Q.get(qfx) or fixture(qfx)
    a = ['-task', task, '-query', q] + ([] if '-dust' in extra else ['-dust', 'no']) + ['-outfmt', '6']
    if ws is not None:
        a += ['-word_size', str(ws)]
    if target.startswith('subj:'):
        a += ['-subject', SUBJ[target[5:]]]
    elif target.startswith('subjfx:'):
        a += ['-subject', fixture(target[7:])]
    else:
        a += ['-db', DB[target]]
    return a + extra


def blast(args, extra_env=None):
    dg = os.path.join(SCRATCH, 'gate.dg')
    open(dg, 'w').close()
    extra_env = dict(extra_env or {})
    prog = DIGEST
    if extra_env.pop('PROGRAM', None) == 'rmblastn':
        prog = RMB_DIGEST_BIN
        extra_env['BLASTMAT'] = MATDIR
    env = dict(os.environ, RMB_DIGEST=dg, BATCH_SIZE='100000000', **extra_env)
    t = time.time()
    r = subprocess.run(['nice', prog] + args + ['-num_threads', '1', '-out', '/dev/null'], env=env,
                       capture_output=True, text=True)
    el = time.time() - t
    if r.returncode != 0:
        return None, f'blastn exit {r.returncode}: {r.stderr.strip()[:300]}', el
    lines = [l.split('\t')[:8] for l in open(dg).read().splitlines() if l and not l[0].isalpha()]
    # the prelim gapped stage (G lines), DP and greedy
    lines += [l.split('\t') for l in open(dg).read().splitlines() if l.startswith('G\t')]
    batches = {int(l.split('\t')[1]) for l in open(dg).read().splitlines() if l.startswith('P\t')}
    return lines, batches, el


def ours(args, extra_env=None):
    t = time.time()
    extra_env = dict(extra_env or {})
    rmb = extra_env.pop('PROGRAM', None) == 'rmblastn'
    if rmb:
        extra_env.update(SEEDSCAN_PROGRAM='rmblastn', BLASTMAT=MATDIR)
    # -warts-and-all: BLAST's own DUST merge and chunk mask restriction
    # (blast-rs corrects them by default)
    r = subprocess.run([SEEDSCAN] + args + ['-warts-and-all'], capture_output=True, text=True,
                       env=dict(os.environ, BATCH_SIZE='100000000', **(extra_env or {})))
    el = time.time() - t
    if r.returncode != 0:
        return None, None, r.stderr.strip(), el
    info, lines = None, []
    for l in r.stdout.splitlines():
        if l.startswith('I\t'):
            info = dict(kv.split('=', 1) for kv in l.split('\t')[1:])
        elif not l.startswith('G\t'):
            lines.append(l.split('\t'))
    lines += [l.split('\t') for l in r.stdout.splitlines() if l.startswith('G\t')]
    return lines, info, r.stderr.strip(), el


def main():
    os.makedirs(SCRATCH, exist_ok=True)
    if '--list' in sys.argv:
        for c in CASES:
            print(c[0], ' '.join(command(*c[1:6])), c[6] if len(c) > 6 else '')
        return
    fails, seen = 0, set()
    print(f"{'case':16} {'table':8} {'lut':>3} {'step':>4} {'scanner':18} {'extender':28} {'calls':>5} "
          f"{'seeds':>10}  {'blast s':>7} {'scan s':>7}  verdict")
    for case in CASES:
        label, task, ws, qfx, target, extra = case[:6]
        env = case[6] if len(case) > 6 else None
        if filt and not filt.search(label):
            continue
        args = command(task, ws, qfx, target, extra)
        theirs, batches, t_blast = blast(args, env)
        mine, info, err, t_ours = ours(args, env)
        if theirs is None or mine is None:
            print(f'{label:16} ERROR {batches if theirs is None else err}')
            fails += 1
            continue
        key = (info['table'], int(info['lut']), int(info['step']), info['scanner'], info['extender'])
        seen.add(key)
        m = re.search(r'build ([\d.]+)(\S+) scan ([\d.]+)(\S+) seeds (\d+)', err)
        unit = {'s': 1, 'ms': 1e-3, 'µs': 1e-6, 'ns': 1e-9}
        t_seed = float(m[1]) * unit[m[2]] + float(m[3]) * unit[m[4]] if m else float('nan')
        ok = theirs == mine
        if not ok:
            fails += 1
        nseeds = sum(int(l[3]) for l in theirs if l[0] != 'G')
        ngapped = sum(1 for l in theirs if l[0] == 'G')
        print(f'{label:16} {key[0]:8} {key[1]:>3} {key[2]:>4} {key[3]:18} {key[4]:28} {len(theirs) - ngapped:>5} {nseeds:>10} G{ngapped:<4} '
              f'{t_blast:7.2f} {t_seed:7.3f}  {"ok" if ok else "MISMATCH"}'
              + ('' if len(batches) <= 1 else f'  (query batches in digest: {sorted(batches)})'))
        if not ok:
            for i, (a, b) in enumerate(zip(theirs, mine)):
                if a != b:
                    print(f'    first difference at line {i}: blast {a} ours {b}')
                    break
            else:
                print(f'    line counts differ: blast {len(theirs)} ours {len(mine)}')
    if not filt:
        missing = EXPECTED - seen
        extra = seen - EXPECTED
        print(f'coverage: {len(seen & EXPECTED)}/{len(EXPECTED)} expected combinations')
        for k in sorted(missing):
            print('  not covered:', k)
        for k in sorted(extra):
            print('  also seen:', k)
        fails += len(missing)
    print('PASS' if fails == 0 else f'FAIL ({fails})')
    sys.exit(1 if fails else 0)


if __name__ == '__main__':
    main()
