#!/usr/bin/env python3
"""Build the test inputs for contrib/edta/test_edta_blastrs.sh from rice MSU7.

    make_inputs.py GENOME.fa STD.out.gz LIB.fa OUTDIR [--scale S]

GENOME.fa   rice MSU7 (RICE_GENOME_MSU7.fa, 14 records)
STD.out.gz  the rice standard RepeatMasker annotation of MSU7 that ships with EDTA
            (EDTA/database/Rice_MSU7.fasta.std7.0.1.out.gz)
LIB.fa      the rice standard TE library (rice7.0.1.liban, 2,627 records)

Everything is drawn with a fixed seed, so the inputs are the same on every run.
Written to OUTDIR:

  tir.ext30.fa   TIR-like candidates for flanking_filter.pl (-maxct 20), as EDTA's
                 get_ext_seq.pl names them: ">Chr:from..to", the sequence being
                 from-30..to+30. Loci are near-full-length (repeat begin <= 10 and
                 (left) <= 10) RepeatMasker hits of DNA TIR and MITE families,
                 80-3000 bp, plus a share of random genome loci of the same lengths
                 (most of which fail the filter).
  hel.ext30.fa   Helitron-like candidates for flanking_filter.pl (-maxct 5), the
                 same way from DNAnona/Helitron and DNAauto/Helitron hits, 200-6000 bp.
  LTR.fa, TIR.fa TE_purifier.pl's TE1 and TE2, as EDTA_processK.pl's first call
                 (LTR vs TIR): library entries of the class plus genome copies of
                 the class (redundant, like EDTA's raw libraries); 150 of LTR.fa's
                 genome copies carry an inserted TIR.fa genome copy (contamination).
  nested.fa      cleanup_nested.pl input: library entries of every class plus
                 genome copies, so nested and redundant entries exist.
  ltr_lib.fa     ltrbound_denovo.py input: the library's #LTR/ entries (separate
                 _LTR and _INT parts) plus up to 500 intact genome LTR elements
                 (LTR-INT-LTR fragments sharing one RepeatMasker ID), "...#LTR/<sf>".
"""
import gzip, random, sys

genome_fa, std_out, lib_fa, outdir = sys.argv[1:5]
scale = float(sys.argv[sys.argv.index('--scale') + 1]) if '--scale' in sys.argv else 1.0
rng = random.Random(20261212)


def read_fa(path):
    name, buf = None, []
    with open(path) as fh:
        for line in fh:
            if line.startswith('>'):
                if name is not None:
                    yield name, ''.join(buf)
                name, buf = line[1:].rstrip('\n'), []
            else:
                buf.append(line.strip())
    if name is not None:
        yield name, ''.join(buf)


G = {n.split()[0]: s for n, s in read_fa(genome_fa)}
LIB = list(read_fa(lib_fa))

TIR_CLASSES = {'MITE/Tourist', 'MITE/Stow', 'DNAnona/MULE', 'DNAnona/hAT', 'DNAnona/CACTA',
               'DNAnona/MULEtir', 'DNAnona/Tourist', 'DNAnona/PILE', 'DNAnona/POLE',
               'DNAnona/MLE', 'DNAnona/CACTG', 'DNAauto/MULE', 'DNAauto/CACTG',
               'DNAauto/CACTA', 'DNAauto/hAT', 'DNAauto/PILE', 'DNAauto/POLE', 'DNAauto/MLE'}
HEL_CLASSES = {'DNAnona/Helitron', 'DNAauto/Helitron'}

rows = []  # (chr, begin, end, cls, full)
elements = {}  # RepeatMasker ID => [(chr, begin, end, strand, repeat, cls)]: the fragments of one element
with gzip.open(std_out, 'rt') as fh:
    for i, line in enumerate(fh):
        f = line.split()
        if i < 3 or len(f) < 14:
            continue
        chrom, b, e, strand, cls = f[4], int(f[5]), int(f[6]), f[8], f[10]
        if strand == '+':
            rb, left = int(f[11]), int(f[13].strip('()'))
        else:
            left, rb = int(f[11].strip('()')), int(f[13])
        rows.append((chrom, b, e, cls, rb <= 10 and left <= 10))
        if cls.startswith('LTR/'):
            elements.setdefault(f[-1] if f[-1] != '*' else f[-2], []).append((chrom, b, e, strand, f[9], cls))


def pick(classes, lo, hi, n, full=True):
    c = [r for r in rows if r[3] in classes and lo <= r[2] - r[1] + 1 <= hi and (r[4] or not full)]
    c = sorted(set(c))
    rng.shuffle(c)
    return c[:n]


def ext_record(chrom, b, e, ext=30):
    s = G[chrom]
    fb, te = b - ext, e + ext
    if fb < 1 or te > len(s):
        return None
    return f">{chrom}:{b}..{e}\n{s[fb - 1:te]}\n"


def random_loci(lengths):
    names = [n for n in G if n not in ('ChrUn', 'ChrSy')]
    out = []
    for L in lengths:
        c = rng.choice(names)
        b = rng.randint(100, len(G[c]) - L - 100)
        out.append((c, b, b + L - 1))
    return out


def write_ext(path, loci):
    seen, n = set(), 0
    with open(path, 'w') as fh:
        for c, b, e in loci:
            if (c, b, e) in seen:
                continue
            r = ext_record(c, b, e)
            if r:
                fh.write(r); seen.add((c, b, e)); n += 1
    return n


S = lambda n: max(1, int(n * scale))
tir = [(r[0], r[1], r[2]) for r in pick(TIR_CLASSES, 80, 3000, S(800))]
tir += random_loci([e - b + 1 for _, b, e in tir[:S(200)]])
hel = [(r[0], r[1], r[2]) for r in pick(HEL_CLASSES, 200, 6000, S(400), full=False)]
hel += random_loci([e - b + 1 for _, b, e in hel[:S(100)]])
counts = {'tir.ext30.fa': write_ext(f"{outdir}/tir.ext30.fa", tir),
          'hel.ext30.fa': write_ext(f"{outdir}/hel.ext30.fa", hel)}


def lib_entries(pred, n):
    e = [(nm.split()[0], s) for nm, s in LIB if pred(nm.split()[0].split('#', 1)[1])]
    rng.shuffle(e)
    return e[:n]


def genome_copies(classes, lo, hi, n, full=False):
    out = []
    for c, b, e, cls, _ in pick(classes, lo, hi, n, full=full):
        out.append((f"{c}_{b}_{e}#{cls}", G[c][b - 1:e]))
    return out


def write_fa(path, recs):
    with open(path, 'w') as fh:
        for n, s in recs:
            fh.write(f">{n}\n")
            for i in range(0, len(s), 60):
                fh.write(s[i:i + 60] + "\n")
    return len(recs)


LTR_CLASSES = {'LTR/Gypsy', 'LTR/Copia', 'LTR/TRIM', 'LTR/unknown'}
# TE1 of TE_purifier: EDTA's raw LTR library carries other TEs nested in LTR elements. Here 150 of
# the 250 genome LTR copies get a TIR-family genome copy (one of the 250 that go into TIR.fa) inserted
# at a random point, so TE_purifier.pl has regions to judge.
tir_copies = genome_copies(TIR_CLASSES, 100, 6000, S(250))
ltr_copies = genome_copies(LTR_CLASSES, 300, 12000, S(250))
for i in range(S(150)):
    n, s = ltr_copies[i]
    tn, ts = rng.choice(tir_copies)
    at = rng.randint(0, len(s))
    ltr_copies[i] = (n, s[:at] + ts + s[at:])
counts['LTR.fa'] = write_fa(f"{outdir}/LTR.fa", lib_entries(lambda c: c.startswith('LTR/'), S(250)) + ltr_copies)
counts['TIR.fa'] = write_fa(f"{outdir}/TIR.fa",
    lib_entries(lambda c: c.startswith('DNA') and 'Helitron' not in c or c.startswith('MITE'), S(250))
    + tir_copies)
counts['nested.fa'] = write_fa(f"{outdir}/nested.fa",
    lib_entries(lambda c: True, S(400)) + genome_copies(LTR_CLASSES | TIR_CLASSES | HEL_CLASSES, 200, 12000, S(400)))
# Intact LTR elements: RepeatMasker IDs whose fragments, on one chromosome and strand, start and end
# with a <family>_LTR hit and hold a <family>_INT hit; the element is the span, 1-16 kb.
intact = []
for frs in elements.values():
    frs.sort(key=lambda x: x[1])
    c, st = frs[0][0], frs[0][3]
    if any(x[0] != c or x[3] != st for x in frs) or len(frs) < 3:
        continue
    if not (frs[0][4].endswith('_LTR') and frs[-1][4].endswith('_LTR') and any(x[4].endswith('_INT') for x in frs)):
        continue
    b, e = frs[0][1], frs[-1][2]
    if 1000 <= e - b + 1 <= 16000:
        intact.append((f"{c}_{b}_{e}#{frs[0][5]}", G[c][b - 1:e]))
intact.sort(); rng.shuffle(intact)
counts['ltr_lib.fa'] = write_fa(f"{outdir}/ltr_lib.fa",
    lib_entries(lambda c: c.startswith('LTR/'), 10**6) + intact[:S(500)])
for k, v in counts.items():
    print(f"{k}\t{v} records")
