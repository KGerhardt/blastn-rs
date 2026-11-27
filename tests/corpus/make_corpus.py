#!/usr/bin/env python3
"""Build the query and database FASTA files of the blastn conformance corpus.

    python3 -I tests/corpus/make_corpus.py <corpus dir>

Reads downloads in <corpus>/dl (bacterial genomes, viral.fa, 16S_seqs.fa)
and local RepeatMasker test files, and writes queries to <corpus>/q and
database FASTA files to <corpus>/dbfa. All randomness is seeded, so reruns
give the same bytes.
"""
import os
import random
import sys

IUPAC = "RYSWKMBDHVN"


def read_fasta(path):
    recs, title, seq = [], None, []
    with open(path) as f:
        for line in f:
            line = line.rstrip("\n")
            if line.startswith(">"):
                if title is not None:
                    recs.append((title, "".join(seq)))
                title, seq = line[1:], []
            else:
                seq.append(line.strip())
    if title is not None:
        recs.append((title, "".join(seq)))
    return recs


def write_fasta(path, recs, width=60):
    with open(path, "w") as f:
        for t, s in recs:
            f.write(">" + t + "\n")
            for i in range(0, len(s), width):
                f.write(s[i:i + width] + "\n")


def revcomp(s):
    return s.translate(str.maketrans("ACGTacgtNn", "TGCAtgcaNn"))[::-1]


def mutate(rng, s, sub=0.0, ins=0.0, dele=0.0):
    out = []
    for c in s:
        r = rng.random()
        if r < dele:
            continue
        if r < dele + sub:
            out.append(rng.choice([b for b in "ACGT" if b != c.upper()]))
        else:
            out.append(c)
        if rng.random() < ins:
            out.append(rng.choice("ACGT"))
    return "".join(out)


def sample(rng, genomes, length):
    t, g = rng.choice(genomes)
    p = rng.randrange(0, len(g) - length)
    s = g[p:p + length]
    strand = "+"
    if rng.random() < 0.5:
        s, strand = revcomp(s), "-"
    return t.split()[0], p, strand, s.upper()


def main():
    corpus = sys.argv[1]
    dl = os.path.join(corpus, "dl")
    q = os.path.join(corpus, "q")
    dbfa = os.path.join(corpus, "dbfa")
    os.makedirs(q, exist_ok=True)
    os.makedirs(dbfa, exist_ok=True)
    rm = os.environ.get("BLASTN_RS_TESTDATA") or sys.exit("set BLASTN_RS_TESTDATA (see tests/oracle/README.md)")

    bact_ids = ["NC_000913.3", "NC_003197.2", "NC_000964.3", "NC_002516.2"]
    bact = [read_fasta(os.path.join(dl, a + ".fa"))[0] for a in bact_ids]
    viral = read_fasta(os.path.join(dl, "viral.fa"))
    s16 = read_fasta(os.path.join(dl, "16S_seqs.fa"))

    # Database FASTA files, built into databases by build_dbs.sh.
    write_fasta(os.path.join(dbfa, "viral.fa"), viral)
    write_fasta(os.path.join(dbfa, "bact.fa"), bact)   # E. coli, Salmonella, B. subtilis, P. aeruginosa
    write_fasta(os.path.join(dbfa, "bact3.fa"), bact[:3])

    # Short reads: 150 bp, 0-6% substitutions, some N / IUPAC. A scoring
    # difference shows on every alignment, so a few reads are enough.
    rng = random.Random(1)
    reads = []
    for i in range(26):
        src = bact[:2] if i % 2 == 0 else viral
        acc, p, st, s = sample(rng, src, 150)
        s = mutate(rng, s, sub=rng.choice([0.0, 0.01, 0.03, 0.06]))
        s = list(s)
        if i % 10 == 0:
            for _ in range(rng.randrange(1, 4)):
                s[rng.randrange(len(s))] = "N"
        if i % 25 == 0:
            s[rng.randrange(len(s))] = rng.choice(IUPAC)
        reads.append((f"read{i}_{acc}_{p}{st}", "".join(s)))
    write_fasta(os.path.join(q, "reads_short.fa"), reads)

    # Long reads: 10-50 kb, ~10% errors, mostly indels.
    rng = random.Random(2)
    longr = []
    for i in range(2):
        acc, p, st, s = sample(rng, bact[:3], rng.randrange(10000, 50001))
        longr.append((f"long{i}_{acc}_{p}{st}", mutate(rng, s, sub=0.03, ins=0.035, dele=0.035)))
    write_fasta(os.path.join(q, "reads_long.fa"), longr)

    # Sub-30 bp queries from viral genomes: exact, 1 mismatch, both strands.
    rng = random.Random(3)
    short = []
    for i in range(9):
        acc, p, st, s = sample(rng, viral, rng.randrange(12, 30))
        if i % 3 == 1:
            s = mutate(rng, s, sub=0.05)
        short.append((f"short{i}_{acc}_{p}{st}", s))
    write_fasta(os.path.join(q, "short.fa"), short)

    # 16S queries: 4 type-strain sequences, mutated 0-10%, some trimmed.
    rng = random.Random(4)
    picks = rng.sample(s16, 4)
    q16 = []
    for i, (t, s) in enumerate(picks):
        s = s.upper()
        if i % 3 == 0:
            a = rng.randrange(0, 200)
            s = s[a:a + rng.randrange(400, 1000)]
        q16.append((f"q16S_{i}", mutate(rng, s, sub=rng.choice([0.0, 0.02, 0.05, 0.1]), ins=0.005, dele=0.005)))
    write_fasta(os.path.join(q, "16S_q.fa"), q16)

    # Viral queries: two whole genomes (SARS-CoV-2, HIV-1).
    want = {"NC_045512.2", "NC_001802.1"}
    write_fasta(os.path.join(q, "viral_q.fa"), [r for r in viral if r[0].split()[0] in want])
    # Single-sequence queries and subjects for -query_loc and -subject.
    write_fasta(os.path.join(q, "sars2.fa"), [r for r in viral if r[0].startswith("NC_045512")])
    write_fasta(os.path.join(q, "sars1.fa"), [r for r in viral if r[0].startswith("NC_004718")])
    write_fasta(os.path.join(q, "corona_subjects.fa"),
                [r for r in viral if r[0].split()[0] in {"NC_004718.3", "NC_019843.3", "NC_038294.1", "NC_006213.1"}])

    # One long query per split threshold.
    chr21 = read_fasta(os.path.join(rm, "corpus/A_chr21_2M.fa"))[0]
    write_fasta(os.path.join(q, "chr21_1p2M.fa"), [("chr21_slice_1p2M", chr21[1][:1_200_000])])
    write_fasta(os.path.join(dbfa, "chr21_sub.fa"),
                [("chr21_sub_a", chr21[1][300_000:500_000]), ("chr21_sub_b", chr21[1][900_000:1_100_000])])
    write_fasta(os.path.join(q, "paeru_6M.fa"), [bact[3]])          # 6.26 Mb > megablast's 5 Mb chunk
    write_fasta(os.path.join(q, "ecoli.fa"), [bact[0]])

    # RepeatMasker-like: an alligator scaffold piece against a TE library.
    gator = read_fasta(os.path.join(rm, "corpus/gator_slice.fa"))
    write_fasta(os.path.join(q, "gator_200k.fa"), [(gator[0][0], gator[0][1][1_000_000:1_200_000])])

    # Awkward FASTA formatting.
    rng = random.Random(5)
    base = viral[0][1][:3000].upper()
    lc = base[:500] + base[500:900].lower() + base[900:1500] + base[1500:1600].lower() + base[1600:2000]
    adv = [
        ("all_N", "N" * 400),
        ("lowercase_runs some description", lc),
        ("dup_id first copy", base[2000:2600]),
        ("dup_id second copy", mutate(rng, base[2000:2600], sub=0.02)),
        ("gb|AB000001.1|", base[100:700]),
        ("ref|NC_999999.1| refseq-like defline", viral[1][1][5000:5800].upper()),
        ("lcl|my_local_id", viral[2][1][1000:1500].upper()),
        ("gi|12345|gb|AB000002.1| gi chain", viral[3][1][200:900].upper()),
        ("iupac_rich", "".join(c if rng.random() > 0.08 else rng.choice(IUPAC) for c in viral[7][1][:800].upper())),
        ("tiny", "ACGTAC"),
        ("with_gaps_and_U", viral[8][1][:300].upper().replace("T", "U", 20)),
        ("mixed_case_repeat", ("acgtACGT" * 60)),
        ("poly_A", "A" * 300),
    ]
    with open(os.path.join(q, "adversarial.fa"), "w") as f:
        for t, s in adv:
            f.write(">" + t + "\n")
            for i in range(0, len(s), 70):
                f.write(s[i:i + 70] + "\n")
        f.write(">empty_record\n")              # empty sequence
        f.write(">after_empty\n" + base[2600:3000] + "\n")


if __name__ == "__main__":
    main()
