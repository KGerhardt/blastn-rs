#!/usr/bin/env python3
"""Write the blastn conformance option matrix (matrix.tsv) to stdout.

    python3 -I tests/gates/cases/gen_matrix.py > tests/gates/cases/matrix.tsv

One case per line, tab-separated:
    id  task  query  target  outfmt  args
- task: megablast | dc-megablast | blastn | blastn-short
- query: a path under the corpus dir (q/...)
- target: db:<path under corpus> or subject:<path under corpus>
- outfmt: 6 or 7 (the harness supplies the column list)
- args: extra blastn arguments, space separated (a value containing
  spaces is written with \\x20 in place of each space)
"""

# reward/penalty -> (gap open, gap extend) rows of blast_stat.c's
# blastn_values_* tables (BLAST 2.17.0)
TABLES = {
    (1, 5): [(0, 0), (3, 3)],
    (1, 4): [(0, 0), (1, 2), (0, 2), (2, 1), (1, 1)],
    (2, 7): [(0, 0), (2, 4), (0, 4), (4, 2), (2, 2)],
    (1, 3): [(0, 0), (2, 2), (1, 2), (0, 2), (2, 1), (1, 1)],
    (2, 5): [(0, 0), (2, 4), (0, 4), (4, 2), (2, 2)],
    (1, 2): [(0, 0), (2, 2), (1, 2), (0, 2), (3, 1), (2, 1), (1, 1)],
    (2, 3): [(0, 0), (4, 4), (2, 4), (0, 4), (3, 3), (6, 2), (5, 2), (4, 2), (2, 2)],
    (3, 4): [(6, 3), (5, 3), (4, 3), (6, 2), (5, 2), (4, 2)],
    (4, 5): [(0, 0), (6, 5), (5, 5), (4, 5), (3, 5)],
    (1, 1): [(3, 2), (2, 2), (1, 2), (0, 2), (4, 1), (3, 1), (2, 1)],
    (3, 2): [(5, 5)],
    (5, 4): [(10, 6), (8, 6)],
}

cases = []

def add(task, query, target, args="", outfmt=6, tag=""):
    cases.append([task, query, target, str(outfmt), args, tag])

def sp(v):
    return v.replace(" ", "\\x20")

T = {"mb": "megablast", "dc": "dc-megablast", "bn": "blastn", "bs": "blastn-short"}
V, VPS, B, B3, BMV = "db:db/viral", "db:db/viral_ps", "db:db/bact", "db:db/bact3", "db:db/bact_mv"
S16, CHR, EDTA = "db:db16S/16S_ribosomal_RNA", "db:db/chr21_sub", "db:db/edta"

# --- defaults per task over the corpus -----------------------------------
defaults = {
    "mb": [("q/reads_short.fa", V), ("q/reads_short.fa", B), ("q/reads_long.fa", B3), ("q/16S_q.fa", S16),
           ("q/viral_q.fa", V), ("q/viral_q.fa", VPS), ("q/ecoli.fa", BMV), ("q/paeru_6M.fa", B3),
           ("q/chr21_1p2M.fa", CHR), ("q/gator_200k.fa", EDTA), ("q/adversarial.fa", V),
           ("q/adversarial.fa", VPS), ("q/short.fa", V), ("q/reads_short.fa", BMV)],
    "dc": [("q/reads_short.fa", V), ("q/reads_long.fa", B3), ("q/16S_q.fa", S16), ("q/viral_q.fa", V),
           ("q/viral_q.fa", VPS), ("q/adversarial.fa", V), ("q/gator_200k.fa", EDTA), ("q/paeru_6M.fa", CHR),
           ("q/reads_short.fa", BMV)],
    "bn": [("q/reads_short.fa", V), ("q/reads_short.fa", B), ("q/reads_long.fa", B3), ("q/16S_q.fa", S16),
           ("q/viral_q.fa", V), ("q/viral_q.fa", VPS), ("q/adversarial.fa", V), ("q/adversarial.fa", VPS),
           ("q/chr21_1p2M.fa", CHR), ("q/gator_200k.fa", EDTA), ("q/short.fa", V), ("q/reads_short.fa", BMV)],
    "bs": [("q/short.fa", V), ("q/short.fa", VPS), ("q/adversarial.fa", V), ("q/reads_short.fa", V),
           ("q/short.fa", B3)],
}
for t, combos in defaults.items():
    for q, d in combos:
        add(T[t], q, d, tag="default")

# --- word sizes (including values BLAST rejects) ---------------------------
for w in [8, 11, 12, 16, 20, 24, 28, 32, 48, 64, 100]:
    add("megablast", "q/reads_short.fa", V, f"-word_size {w}", tag="word")
for w in [3, 4, 5, 7, 8, 11, 12, 14, 15, 16, 20, 28, 40]:
    add("blastn", "q/reads_short.fa", V, f"-word_size {w}", tag="word")
for w in [4, 5, 6, 7, 8, 11, 16]:
    add("blastn-short", "q/short.fa", V, f"-word_size {w}", tag="word")
for w in [11, 12, 13, 16]:
    add("dc-megablast", "q/reads_short.fa", V, f"-word_size {w}", tag="word")

# --- dc-megablast templates ------------------------------------------------
for tt in ["coding", "optimal", "coding_and_optimal"]:
    for tl in [16, 18, 21]:
        for w in [11, 12]:
            add("dc-megablast", "q/viral_q.fa", V, f"-template_type {tt} -template_length {tl} -word_size {w}",
                tag="template")

# --- scoring: every reward/penalty/gap row, per task -----------------------
for (r, p), rows in TABLES.items():
    for go, ge in rows:
        a = f"-reward {r} -penalty -{p} -gapopen {go} -gapextend {ge}"
        add("blastn", "q/reads_short.fa", V, a, tag="scoring")
        add("megablast", "q/reads_short.fa", V, a, tag="scoring")
    # reward/penalty alone (task's default gap costs)
    for t in ["blastn", "megablast", "dc-megablast", "blastn-short"]:
        q = "q/short.fa" if t == "blastn-short" else "q/reads_short.fa"
        add(t, q, V, f"-reward {r} -penalty -{p}", tag="scoring")
# a subset for dc-megablast and blastn-short
for a in ["-reward 1 -penalty -2 -gapopen 2 -gapextend 2", "-reward 2 -penalty -3 -gapopen 5 -gapextend 2",
          "-reward 1 -penalty -3 -gapopen 2 -gapextend 1", "-reward 4 -penalty -5 -gapopen 6 -gapextend 5"]:
    add("dc-megablast", "q/reads_short.fa", V, a, tag="scoring")
    add("blastn-short", "q/short.fa", V, a, tag="scoring")
# scaled pairs (common factor) and combinations BLAST rejects
for a in ["-reward 2 -penalty -4", "-reward 2 -penalty -4 -gapopen 4 -gapextend 4", "-reward 3 -penalty -6",
          "-reward 3 -penalty -1", "-reward 1 -penalty -6", "-reward 2 -penalty -1", "-reward 1 -penalty -2 -gapopen 7 -gapextend 3",
          "-reward 1 -penalty -2 -gapopen 0 -gapextend 1", "-reward 2 -penalty -3 -gapopen 1 -gapextend 1",
          "-reward 1 -penalty -3 -gapopen 10 -gapextend 10", "-reward 0 -penalty -1", "-reward 1 -penalty 1"]:
    add("blastn", "q/reads_short.fa", V, a, tag="scoring-edge")
    add("megablast", "q/reads_short.fa", V, a, tag="scoring-edge")

# --- e-value, hit saving, filters ------------------------------------------
for t in ["megablast", "blastn", "dc-megablast"]:
    for e in ["1e-30", "1e-5", "0.001", "1", "100", "1000"]:
        add(t, "q/viral_q.fa", V, f"-evalue {e}", tag="evalue")
    for m in [1, 5, 50]:
        add(t, "q/16S_q.fa", S16, f"-max_target_seqs {m}", tag="max_target_seqs")
    for m in [1, 3]:
        add(t, "q/viral_q.fa", V, f"-max_hsps {m}", tag="max_hsps")
    for c in [1, 2]:
        add(t, "q/16S_q.fa", S16, f"-culling_limit {c}", tag="culling")
    for s in ["plus", "minus"]:
        add(t, "q/reads_short.fa", V, f"-strand {s}", tag="strand")
    add(t, "q/reads_short.fa", V, "-ungapped", tag="ungapped")
    
    for d in ["no", "yes", "20 64 1", "10 32 2", "30 128 3"]:
        add(t, "q/gator_200k.fa", EDTA, f"-dust {sp(d)}", tag="dust")
        add(t, "q/adversarial.fa", V, f"-dust {sp(d)}", tag="dust")
    add(t, "q/adversarial.fa", V, "-lcase_masking", tag="lcase")
    add(t, "q/gator_200k.fa", EDTA, "-lcase_masking", tag="lcase")
    add(t, "q/gator_200k.fa", EDTA, "-soft_masking false", tag="soft_masking")
    add(t, "q/adversarial.fa", V, "-soft_masking false", tag="soft_masking")
    for pi in [90, 97]:
        add(t, "q/viral_q.fa", V, f"-perc_identity {pi}", tag="perc_identity")
    for qc in [50, 90]:
        add(t, "q/reads_short.fa", V, f"-qcov_hsp_perc {qc}", tag="qcov_hsp_perc")
    add(t, "q/16S_q.fa", S16, "-best_hit_overhang 0.1 -best_hit_score_edge 0.1", tag="best_hit")
    add(t, "q/16S_q.fa", S16, "-best_hit_overhang 0.25", tag="best_hit")
    add(t, "q/viral_q.fa", V, "-subject_besthit", tag="subject_besthit")
    add(t, "q/sars2.fa", V, "-query_loc 1000-20000", tag="query_loc")
    add(t, "q/sars2.fa", V, "-query_loc 21000-21500 -strand minus", tag="query_loc")
    add(t, "q/sars2.fa", "subject:q/corona_subjects.fa", "", tag="subject")
    add(t, "q/sars2.fa", "subject:q/sars1.fa", "-subject_loc 20000-25000", tag="subject")
    add(t, "q/reads_short.fa", "subject:dbfa/viral.fa", "", tag="subject")
    add(t, "q/viral_q.fa", V, "-xdrop_ungap 10 -xdrop_gap 15 -xdrop_gap_final 50", tag="xdrop")
    add(t, "q/viral_q.fa", V, "-min_raw_gapped_score 60", tag="min_raw")
    add(t, "q/viral_q.fa", V, "-searchsp 1000000000", tag="searchsp")
    add(t, "q/viral_q.fa", V, "-dbsize 5000000000", tag="dbsize")
    add(t, "q/viral_q.fa", V, "-window_size 0", tag="window")
    add(t, "q/viral_q.fa", V, "-off_diagonal_range 10", tag="window")
    add(t, "q/viral_q.fa", V, "-no_greedy", tag="greedy")
    add(t, "q/viral_q.fa", V, "-sum_stats true", tag="sum_stats")

# --- outfmt 7 on a subset -------------------------------------------------
for t, q, d in [("megablast", "q/viral_q.fa", V), ("blastn", "q/reads_short.fa", V), ("dc-megablast", "q/viral_q.fa", V),
                ("blastn-short", "q/short.fa", V), ("megablast", "q/adversarial.fa", VPS),
                ("megablast", "q/sars2.fa", "subject:q/corona_subjects.fa")]:
    add(t, q, d, outfmt=7, tag="outfmt7")

print("#id\ttask\tquery\ttarget\toutfmt\targs\ttag")
for i, (t, q, d, f, a, tag) in enumerate(cases):
    print(f"c{i:04d}\t{t}\t{q}\t{d}\t{f}\t{a}\t{tag}")
