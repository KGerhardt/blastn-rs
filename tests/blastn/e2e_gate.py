#!/usr/bin/env python3
"""e2e_gate.py: end-to-end blastn against stock BLAST 2.17.0: the same
command line through both, `-outfmt 6` output compared byte for byte.

    e2e_gate.py [--filter REGEX] [--jobs N]

Cases blast-rs refuses as not yet implemented are listed as SKIP (not a
pass). blast-rs always runs with `-warts-and-all` here, so stock BLAST stays
the oracle for every stage, including those where the default corrects a
BLAST defect (docs/decisions.md); the flag is never passed to stock. Fixtures: the blastn corpus and the seed gate's generated queries
(~/rmfast-work/seed_scan_gate; run seed_scan_gate.py once to create them).
"""
import os, re, subprocess, sys
from concurrent.futures import ThreadPoolExecutor

HOME = os.path.expanduser("~")
C = os.environ.get("CORPUS", f"{HOME}/rmfast-work/blastn-corpus")
SG = os.environ.get("SEEDGATE", f"{HOME}/rmfast-work/seed_scan_gate")
STOCK = os.environ.get("BLASTN", f"{HOME}/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/blastn")
OURS = os.environ.get("OURS", f"{HOME}/rmfast-work/build/blast_rs-target/release/blastn")
filt = re.compile(sys.argv[sys.argv.index("--filter") + 1]) if "--filter" in sys.argv else None
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4

Q = {
    "sars2": f"{C}/q/sars2.fa", "sars1": f"{C}/q/sars1.fa", "16S": f"{C}/q/16S_q.fa",
    "reads": f"{C}/q/reads_short.fa", "gator": f"{C}/q/gator_200k.fa",
    "trN": f"{SG}/trN.fa", "locmix": f"{SG}/locmix.fa", "lcmix": f"{SG}/lcmix.fa",
    "e9000": f"{SG}/e9000.fa", "iupac": f"{SG}/iupac5000.fa", "c3000": f"{SG}/c3000@100000.fa",
    "c100k": f"{SG}/c100000@350000.fa",
    "pbound": f"{SG}/p3000@4998500.fa", "pbound20k": f"{SG}/p20000@4990000.fa",
}
DB = {"viral": f"{C}/db/viral", "bact": f"{C}/db/bact", "chr21": f"{C}/db/chr21_sub",
      "16S": f"{C}/db16S/16S_ribosomal_RNA"}

TASKS = ["blastn", "blastn-short", "dc-megablast", "megablast"]


def cases():
    out = []
    for task in TASKS:
        for q, t in [("sars2", "viral"), ("sars2", "subj:sars1"), ("16S", "viral"), ("trN", "chr21"),
                     ("e9000", "bact"), ("iupac", "bact"), ("c3000", "chr21"), ("reads", "viral")]:
            out.append((f"{task}/{q}/{t}", task, q, t, []))
    extra = [
        ("dust_off", ["-dust", "no"]), ("dust12", ["-dust", "12 32 3"]), ("lcase", ["-lcase_masking"]),
        ("minus", ["-strand", "minus"]), ("plus", ["-strand", "plus"]), ("loc", ["-query_loc", "101-2500"]),
        ("evalue", ["-evalue", "1e-20"]), ("evalue_hi", ["-evalue", "100"]), ("mts1", ["-max_target_seqs", "1"]),
        ("mts3", ["-max_target_seqs", "3"]), ("ws9", ["-word_size", "9"]), ("rp", ["-reward", "1", "-penalty", "-3"]),
        ("gaps", ["-gapopen", "4", "-gapextend", "2"]), ("gaps_bad", ["-gapopen", "3", "-gapextend", "2"]),
        ("xdrop", ["-xdrop_gap_final", "50"]),
        ("nogreedy", ["-no_greedy", "-gapopen", "2", "-gapextend", "1"]),
        ("warts", ["-warts-and-all"]),
    ]
    for task in ["blastn", "dc-megablast"]:
        for lab, ex in extra:
            for q, t in [("trN", "chr21"), ("16S", "viral")]:
                out.append((f"{task}/{lab}/{q}/{t}", task, q, t, ex))
    for lab, ex in extra:
        out.append((f"megablast/{lab}/lcmix/chr21", "megablast", "lcmix", "chr21", ex))
    out.append(("blastn/16Sdb", "blastn", "16S", "16S", []))
    # greedy traceback under load
    for lab, ex in [("", []), ("affine", ["-gapopen", "2", "-gapextend", "1"]),
                    ("even", ["-reward", "2", "-penalty", "-3"]),
                    ("even_affine", ["-reward", "2", "-penalty", "-3", "-gapopen", "5", "-gapextend", "2"]),
                    ("minus", ["-strand", "minus"]), ("mts5", ["-max_target_seqs", "5"])]:
        out.append((f"megablast/16Sdb/{lab}", "megablast", "16S", "16S", ex))
        out.append((f"megablast/c100k_chr21/{lab}", "megablast", "c100k", "chr21", ex))
    out.append(("megablast/ws16/c100k_chr21", "megablast", "c100k", "chr21", ["-word_size", "16"]))
    # -perc_identity (DP: in the traceback loop and after re-evaluation;
    # greedy: after re-evaluation) and hard masking (identities on the
    # unmasked query)
    for task in TASKS:
        for lab, ex in [("pid80", ["-perc_identity", "80"]), ("pid95", ["-perc_identity", "95"]),
                        ("pid100", ["-perc_identity", "100"]),
                        ("hard", ["-soft_masking", "false"]),
                        ("hard_lc", ["-soft_masking", "false", "-lcase_masking"]),
                        ("hard_pid", ["-soft_masking", "false", "-perc_identity", "90"])]:
            for q, t in [("trN", "chr21"), ("16S", "16S"), ("lcmix", "chr21")]:
                out.append((f"{task}/{lab}/{q}/{t}", task, q, t, ex))
    # alignments across a 5 Mb subject chunk boundary (Blast_HSPListsMerge)
    for task in TASKS:
        for q in ["pbound", "pbound20k"]:
            out.append((f"{task}/{q}/bact", task, q, "bact", []))
            out.append((f"{task}/{q}/bact/minus", task, q, "bact", ["-strand", "minus"]))
    out.append(("blastn/locmix", "blastn", "locmix", "chr21", ["-query_loc", "37-900"]))
    # -ungapped (docs/ungapped_plan.md): re-evaluation with ambiguities, no
    # sum statistics, prelim qcov reap, no traceback
    u = ["-ungapped"]
    for task in TASKS:
        for q, t in [("sars2", "viral"), ("sars2", "subj:sars1"), ("16S", "viral"), ("trN", "chr21"),
                     ("e9000", "bact"), ("iupac", "bact"), ("c3000", "chr21"), ("reads", "viral"),
                     ("gator", "chr21"), ("16S", "16S")]:
            out.append((f"ug/{task}/{q}/{t}", task, q, t, u))
    uopt = [("plus", ["-strand", "plus"]), ("minus", ["-strand", "minus"]), ("e20", ["-evalue", "1e-20"]),
            ("e100", ["-evalue", "100"]), ("e1000", ["-evalue", "1000"]), ("mts1", ["-max_target_seqs", "1"]),
            ("mts3", ["-max_target_seqs", "3"]), ("mts5", ["-max_target_seqs", "5"]),
            ("pid80", ["-perc_identity", "80"]), ("pid95", ["-perc_identity", "95"]),
            ("pid100", ["-perc_identity", "100"]), ("hard", ["-soft_masking", "false"]),
            ("hard_lc", ["-soft_masking", "false", "-lcase_masking"]), ("lcase", ["-lcase_masking"]),
            ("dust_off", ["-dust", "no"]), ("loc", ["-query_loc", "101-2500"]), ("ws9", ["-word_size", "9"]),
            ("rp13", ["-reward", "1", "-penalty", "-3"]), ("rp23", ["-reward", "2", "-penalty", "-3"]),
            ("xu10", ["-xdrop_ungap", "10"]), ("xu40", ["-xdrop_ungap", "40"]), ("dbsize", ["-dbsize", "1e9"])]
    for task in ["blastn", "dc-megablast", "megablast"]:
        for lab, ex in uopt:
            for q, t in [("trN", "chr21"), ("16S", "viral"), ("lcmix", "chr21")]:
                out.append((f"ug/{task}/{lab}/{q}/{t}", task, q, t, u + ex))
    ufilt = [("mh1", ["-max_hsps", "1"]), ("mh3", ["-max_hsps", "3"]), ("qc5", ["-qcov_hsp_perc", "5"]),
             ("qc50", ["-qcov_hsp_perc", "50"]), ("qc99", ["-qcov_hsp_perc", "99"]), ("sbh", ["-subject_besthit"]),
             ("sbh_minus", ["-subject_besthit", "-strand", "minus"]), ("cull1", ["-culling_limit", "1"]),
             ("cull2", ["-culling_limit", "2"]), ("bho", ["-best_hit_overhang", "0.1"]),
             ("bhs", ["-best_hit_score_edge", "0.1"]), ("qc20_mts2", ["-qcov_hsp_perc", "20", "-max_target_seqs", "2"])]
    for task in TASKS:
        for lab, ex in ufilt:
            for q, t in [("trN", "chr21"), ("16S", "16S"), ("sars2", "subj:sars1"), ("reads", "viral")]:
                out.append((f"ug/{task}/{lab}/{q}/{t}", task, q, t, u + ex))
        for q in ["pbound", "pbound20k"]:
            for lab, ex in [("", []), ("minus", ["-strand", "minus"]), ("sbh", ["-subject_besthit"]),
                            ("cull2", ["-culling_limit", "2"])]:
                out.append((f"ug/{task}/{q}/bact/{lab}", task, q, "bact", u + ex))
    # s_FilterBlastResults: -max_hsps, -qcov_hsp_perc, -subject_besthit
    # (best-hit also runs per subject chunk in the preliminary stage)
    filt = [("mh1", ["-max_hsps", "1"]), ("mh3", ["-max_hsps", "3"]),
            ("qc5", ["-qcov_hsp_perc", "5"]), ("qc50", ["-qcov_hsp_perc", "50"]),
            ("qc99", ["-qcov_hsp_perc", "99"]), ("sbh", ["-subject_besthit"]),
            ("sbh_minus", ["-subject_besthit", "-strand", "minus"]),
            ("sbh_mh2_qc10", ["-subject_besthit", "-max_hsps", "2", "-qcov_hsp_perc", "10"]),
            ("qc20_mts2", ["-qcov_hsp_perc", "20", "-max_target_seqs", "2"])]
    for task in TASKS:
        for lab, ex in filt:
            for q, t in [("trN", "chr21"), ("16S", "16S"), ("sars2", "subj:sars1"), ("c3000", "chr21"),
                         ("reads", "viral")]:
                out.append((f"{task}/{lab}/{q}/{t}", task, q, t, ex))
        for q in ["pbound", "pbound20k"]:
            out.append((f"{task}/sbh/{q}/bact", task, q, "bact", ["-subject_besthit"]))
    # culling and best-hit: the prelim writer and the traceback pipe
    cb = [("cull1", ["-culling_limit", "1"]), ("cull2", ["-culling_limit", "2"]),
          ("cull5", ["-culling_limit", "5"]), ("cull1_mts3", ["-culling_limit", "1", "-max_target_seqs", "3"]),
          ("cull2_minus", ["-culling_limit", "2", "-strand", "minus"]),
          ("bho", ["-best_hit_overhang", "0.1"]), ("bhs", ["-best_hit_score_edge", "0.1"]),
          ("bh25_05", ["-best_hit_overhang", "0.25", "-best_hit_score_edge", "0.05"]),
          ("bhs0", ["-best_hit_overhang", "0.1", "-best_hit_score_edge", "0"]),
          ("bh_mts2", ["-best_hit_overhang", "0.1", "-max_target_seqs", "2"]),
          ("bh_plus", ["-best_hit_overhang", "0.2", "-strand", "plus"]),
          ("cull_bh", ["-culling_limit", "2", "-best_hit_overhang", "0.1"]),
          ("cull2_sbh_mh3", ["-culling_limit", "2", "-subject_besthit", "-max_hsps", "3"])]
    # (blast-rs corrects three of BLAST's culling/best-hit shortcuts by
    # default, decisions.md; BLAST's output is the -warts-and-all mode)
    w = ["-warts-and-all"]
    for task in TASKS:
        for lab, ex in cb:
            for q, t in [("trN", "chr21"), ("16S", "16S"), ("sars2", "subj:sars1"), ("c3000", "chr21"),
                         ("reads", "viral"), ("16S", "viral")]:
                out.append((f"{task}/{lab}/{q}/{t}", task, q, t, ex + w))
        for q in ["pbound", "pbound20k"]:
            out.append((f"{task}/cull2/{q}/bact", task, q, "bact", ["-culling_limit", "2"] + w))
            out.append((f"{task}/bho/{q}/bact", task, q, "bact", ["-best_hit_overhang", "0.1"] + w))
    return out


def args_of(task, q, t, extra):
    a = ["-task", task, "-query", Q[q], "-outfmt", "6"]
    a += ["-subject", Q[t[5:]]] if t.startswith("subj:") else ["-db", DB[t]]
    return a + extra


def run_case(c):
    label, task, q, t, extra = c
    a = args_of(task, q, t, extra)
    ours = subprocess.run([OURS] + a + ([] if "-warts-and-all" in a else ["-warts-and-all"]), capture_output=True)
    err = ours.stderr.decode(errors="replace")
    if ours.returncode != 0:
        if "not implemented" in err:
            return c, "SKIP", err.strip().splitlines()[-1][:120]
    sa = [x for x in a if x != "-warts-and-all"]
    stock = subprocess.run(["nice", STOCK] + sa, capture_output=True)
    if stock.returncode != 0 or ours.returncode != 0:
        if stock.returncode != 0 and ours.returncode != 0:
            return c, "PASS", "both refuse"
        if ours.returncode != 0:
            return c, "OURS-ERR", err.strip()[:200]
        return c, "STOCK-ERR", stock.stderr.decode(errors="replace").strip()[:200]
    if stock.stdout == ours.stdout:
        return c, "PASS", f"{stock.stdout.count(b'\n')} rows"
    b, o = stock.stdout.decode().splitlines(), ours.stdout.decode().splitlines()
    i = next((i for i, (x, y) in enumerate(zip(b, o)) if x != y), min(len(b), len(o)))
    return c, "FAIL", f"rows {len(b)} vs {len(o)}; first diff at {i}: blast {b[i] if i < len(b) else '-'} | ours {o[i] if i < len(o) else '-'}"


def main():
    cs = [c for c in cases() if not filt or filt.search(c[0])]
    n = {"PASS": 0, "FAIL": 0, "SKIP": 0}
    with ThreadPoolExecutor(JOBS) as ex:
        for c, st, msg in ex.map(run_case, cs):
            n[st] = n.get(st, 0) + 1
            if st != "PASS" or "-v" in sys.argv:
                print(f"{st:9} {c[0]:36} {msg}"[:400])
    print(f"{n.get('PASS', 0)} identical, {n.get('FAIL', 0)} differ, {n.get('SKIP', 0)} not yet implemented, "
          f"{len(cs) - sum(n.get(k, 0) for k in ('PASS', 'FAIL', 'SKIP'))} errors (of {len(cs)})")
    sys.exit(0 if n.get("FAIL", 0) == 0 and sum(n.values()) == n.get("PASS", 0) + n.get("SKIP", 0) else 1)


if __name__ == "__main__":
    main()
