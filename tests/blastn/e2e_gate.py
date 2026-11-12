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
    "r3000": f"{SG}/r3000@100000.fa", "mixlen": f"{SG}/mixlen.fa", "nrun": f"{SG}/nrun.fa",
    "inovl": f"{SG}/inovl.fa", "typedq": f"{SG}/typedq.fa", "typeds": f"{SG}/typeds.fa", "ecoli": f"{C}/q/ecoli.fa", "paeru": f"{C}/q/paeru_6M.fa",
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
    out += split_cases()
    out += tabular_cases()
    out += filter_cases()
    return out


def filter_lists():
    """Id lists for the filter cases (text, and binary via blastdb_aliastool),
    written once next to the seed gate's fixtures."""
    d = os.path.join(SG, "lists")
    os.makedirs(d, exist_ok=True)
    tool = os.path.join(os.path.dirname(STOCK), "blastdb_aliastool")
    files = {
        "seq3.txt": "NR_043861\nNR_169354.1\nNR_118873.1\n",
        "seq_multi.txt": "NR_118873 NR_119237\n# a comment\n>ref|NR_074522.1|\n",
        "seq_all3.txt": "NR_074334.1\nNR_118873.1\nNR_119237.1\n",
        "seq_gi.txt": "gi|343198840\n",
        "seq_mixed.txt": "gi|343198840\nNR_118873.1\nnr_115664.1\n",
        "gi3.txt": "645322035\n343198840\n645322503\n",
        "seq_bin_src.txt": "NR_118873.1\nNR_074522.1\nNR_043861\n",
        "gi_bin_src.txt": "645322035\n343198840\n",
    }
    for n, t in files.items():
        p = os.path.join(d, n)
        if not os.path.exists(p):
            open(p, "w").write(t)
    for src, out, flag in [("seq_bin_src.txt", "seq.bsl", "-seqid_file"), ("gi_bin_src.txt", "gi.bgl", "-gi_file")]:
        p = os.path.join(d, out)
        if not os.path.exists(p):
            subprocess.run([tool, f"{flag}_in", os.path.join(d, src), f"{flag}_out", p], capture_output=True)
    # alias databases carrying the lists (GILIST / SEQIDLIST keys)
    for name, flag, lst in [("sub_seq", "-seqidlist", "seq.bsl"), ("sub_gi", "-gilist", "gi.bgl"),
                            ("sub_seqtxt", "-seqidlist", "seq3.txt")]:
        if not os.path.exists(os.path.join(d, name + ".nal")):
            subprocess.run([tool, "-db", DB["16S"], "-dbtype", "nucl", flag, os.path.join(d, lst), "-out",
                            os.path.join(d, name), "-title", name], capture_output=True)
    for name in ["sub_seq", "sub_gi", "sub_seqtxt"]:
        DB[f"alias_{name}"] = os.path.join(d, name)
    DB["alias_gi_viral"] = f"{os.path.join(d, 'sub_gi')} {DB['viral']}"
    return d


def filter_cases():
    """Database id lists (docs/db_filters_plan.md): positive and negative,
    gi and seqid, text and binary, multi-defline sequences; every id/title
    column and e-values (statistics over the filtered set)."""
    out = []
    d = filter_lists()
    cols = ("6 qseqid sseqid saccver sgi sallseqid sallacc sallgi staxid staxids stitle salltitles evalue bitscore "
            "score qcovs length pident")
    lists = [("seqidlist", "seq3.txt"), ("seqidlist", "seq_multi.txt"), ("seqidlist", "seq.bsl"),
             ("seqidlist", "seq_gi.txt"), ("seqidlist", "seq_mixed.txt"), ("negative_seqidlist", "seq3.txt"),
             ("negative_seqidlist", "seq_all3.txt"), ("negative_seqidlist", "seq_gi.txt"), ("gilist", "gi3.txt"),
             ("gilist", "gi.bgl"), ("negative_gilist", "gi3.txt")]
    for task in TASKS:
        for opt, f in lists:
            for mts in ["5", "50"]:
                out.append((f"flt/{task}/{opt}/{f}/mts{mts}", task, "16S", "16S",
                            ["-outfmt", cols, f"-{opt}", os.path.join(d, f), "-max_target_seqs", mts]))
    # alias files with lists (alone, with a command-line list, beside an
    # unfiltered database; a seqidlist alias beside a database without
    # accession indexes fails in stock: a departure, not gated)
    for task in ["blastn", "megablast"]:
        for t in ["alias_sub_seq", "alias_sub_gi", "alias_sub_seqtxt", "alias_gi_viral"]:
            for q in ["16S", "sars2"]:
                out.append((f"flt/alias/{task}/{t}/{q}", task, q, t, ["-outfmt", cols]))
        out.append((f"flt/alias/{task}/sub_seq+list", task, "16S", "alias_sub_seq",
                    ["-outfmt", cols, "-seqidlist", os.path.join(d, "seq3.txt")]))
        out.append((f"flt/alias/{task}/sub_seq-neg", task, "16S", "alias_sub_seq",
                    ["-outfmt", cols, "-negative_seqidlist", os.path.join(d, "seq3.txt")]))
    for opt, f in [("seqidlist", "seq3.txt"), ("negative_gilist", "gi3.txt")]:
        out.append((f"flt/ug/{opt}/{f}", "blastn", "16S", "16S", ["-outfmt", cols, f"-{opt}", os.path.join(d, f), "-ungapped"]))
        out.append((f"flt/7/{opt}/{f}", "megablast", "16S", "16S", ["-outfmt", "7 std staxids", f"-{opt}", os.path.join(d, f)]))
    return out


ALL40 = ("qseqid qgi qacc qaccver qlen sseqid sallseqid sgi sallgi sacc saccver sallacc slen qstart qend sstart "
         "send qseq sseq evalue bitscore score length pident nident mismatch positive gapopen gaps ppos frames "
         "qframe sframe btop stitle salltitles sstrand qcovs qcovhsp qcovus")
TAX10 = "staxid ssciname scomname sblastname sskingdom staxids sscinames scomnames sblastnames sskingdoms"


def tabular_cases():
    """M7 (docs/tabular_plan.md): every column, -outfmt 7, taxonomy names
    (taxdb found through BLASTDB, or missing), delimiters, column lists."""
    out = []
    def add(label, task, q, t, extra, **env):
        out.append((f"tab/{label}", task, q, t, extra, {k: str(v) for k, v in env.items()}))
    targets = [("sars2", "viral"), ("e9000", "bact"), ("trN", "chr21"), ("16S", "16S"), ("sars2", "subj:sars1"),
               ("reads", "viral"), ("locmix", "chr21"), ("mixlen", "viral")]
    for task in TASKS:
        for q, t in targets:
            for fmt in ["6", "7"]:
                add(f"{task}/{fmt}/{q}/{t}", task, q, t, ["-outfmt", f"{fmt} {ALL40}"])
        add(f"{task}/7std/16S", task, "16S", "16S", ["-outfmt", "7"])
        add(f"{task}/minus/trN", task, "trN", "chr21", ["-outfmt", f"6 {ALL40}", "-strand", "minus"])
    for task in ["blastn", "megablast"]:
        add(f"{task}/loc/locmix", task, "locmix", "chr21", ["-outfmt", f"7 {ALL40}", "-query_loc", "101-2500"])
        add(f"{task}/ug/trN", task, "trN", "chr21", ["-outfmt", f"7 {ALL40}", "-ungapped"])
        add(f"{task}/hard/lcmix", task, "lcmix", "chr21", ["-outfmt", f"6 {ALL40}", "-soft_masking", "false",
                                                           "-lcase_masking"])
        add(f"{task}/iupac/bact", task, "iupac", "bact", ["-outfmt", f"6 {ALL40}"])
        add(f"{task}/mh3/16S", task, "16S", "16S", ["-outfmt", f"6 {ALL40}", "-max_hsps", "3"])
    cdb = os.path.dirname(DB["16S"])
    for task in ["blastn", "megablast"]:
        for lab, env in [("taxdb", {"BLASTDB": cdb}), ("notaxdb", {"BLASTDB": "/nonexistent"})]:
            for cols in [TAX10, "qseqid sseqid staxids sscinames sskingdoms", "qseqid ssciname sblastname sskingdom"]:
                add(f"{task}/tax/{lab}/{cols.split()[1]}/16S", task, "16S", "16S",
                    ["-outfmt", f"6 {cols}", "-max_target_seqs", "50"], **env)
            add(f"{task}/tax/{lab}/viral", task, "sars2", "viral", ["-outfmt", f"6 qseqid {TAX10}"], **env)
            add(f"{task}/tax/{lab}/subj", task, "sars2", "subj:sars1", ["-outfmt", f"6 qseqid {TAX10}"], **env)
    for lab, spec in [("delim_comma", "6 delim=, std"), ("delim_empty", "6 delim= std"), ("delim_dd", "6 delim=,, std"),
                      ("delim_eq", "6 delim=a=b qseqid sseqid"), ("delimX", "6 delimX=, qseqid evalue"),
                      ("delim_late", "6 qseqid delim=, sseqid"), ("tab_tok", "6 qseqid\tsseqid"),
                      ("minus_only", "6 -qseqid"), ("std_minus_std", "6 std -std"),
                      ("sub_minus", "7 sseqid -qseqid"), ("spaces", "6  qseqid   sseqid "),
                      ("dup", "6 qseqid qseqid sseqid std"), ("std_minus", "7 std -evalue qlen slen"),
                      ("unknown", "6 qseqid Sseqid foo evalue"), ("show_gis", "6 qseqid qgi sgi")]:
        extra = ["-outfmt", spec.replace("\\t", "\t")] + (["-show_gis"] if lab == "show_gis" else [])
        add(f"cols/{lab}", "blastn", "trN", "chr21", extra)
    # CSV (-outfmt 10, 20 with a header), quoted taxonomy names, clashing
    # delimiters (refused by both), batches written as they finish
    cdb2 = os.path.dirname(DB["16S"])
    for lab, spec in [("10", "10"), ("20", "20"), ("10tax", f"10 qseqid sseqid stitle {TAX10} evalue"),
                      ("20tax", f"20 qseqid {TAX10}"), ("6comma", f"6 delim=, qseqid {TAX10}"),
                      ("20pipe", "20 delim=| std qlen"), ("clash_semi", "10 delim=; qseqid staxids"),
                      ("clash_slash", "6 delim=/ qseqid frames"), ("clash_titles", "6 delim=<> salltitles")]:
        add(f"csv/{lab}/16S", "blastn", "16S", "16S", ["-outfmt", spec, "-max_target_seqs", "5"], BLASTDB=cdb2)
    add("csv/20/nohits", "blastn", "locmix", "viral", ["-outfmt", "20 std"])
    add("csv/10/multibatch", "megablast", "trN", "chr21", ["-outfmt", f"10 {ALL40}"], BATCH_SIZE=7000)
    add("tab/7/multibatch", "megablast", "trN", "chr21", ["-outfmt", f"7 {ALL40}"], BATCH_SIZE=7000)
    # -parse_deflines: typed query and subject ids (bare accessions other
    # than RefSeq are refused, so the fixtures type them)
    pd = ["-parse_deflines"]
    for task in ["blastn", "megablast"]:
        for fmt in ["6", "7"]:
            for q, t in [("typedq", "viral"), ("typedq", "subj:typeds"), ("typeds", "subj:typedq"), ("sars2", "viral"),
                         ("16S", "16S"), ("reads", "viral"), ("trN", "chr21"), ("sars2", "subj:typeds")]:
                add(f"pd/{task}/{fmt}/{q}/{t}", task, q, t, ["-outfmt", f"{fmt} {ALL40}"] + pd)
    return out


def split_cases():
    """Query splitting (docs/query_split_plan.md §3): batches over the chunk
    size, forced small with BLAST's CHUNK_SIZE / BATCH_SIZE /
    OVERLAP_CHUNK_SIZE (passed to both programs)."""
    out = []
    def add(label, task, q, t, extra, **env):
        out.append((f"split/{label}", task, q, t, extra, {k: str(v) for k, v in env.items()}))
    for cs in [3300, 5000]:
        for task in TASKS:
            add(f"{task}/e9000/bact/{cs}", task, "e9000", "bact", [], CHUNK_SIZE=cs)
    for cs in [1200, 2000, 2900]:
        for st in ["both", "plus", "minus"]:
            add(f"c3000/chr21/{cs}/{st}", "blastn", "c3000", "chr21", ["-strand", st], CHUNK_SIZE=cs)
            add(f"r3000/subj_c3000/{cs}/{st}", "blastn", "r3000", "subj:c3000", ["-strand", st], CHUNK_SIZE=cs)
            add(f"mega/r3000/subj_c3000/{cs}/{st}", "megablast", "r3000", "subj:c3000", ["-strand", st],
                CHUNK_SIZE=cs)
    for cs in [20000, 60000]:
        for task in ["megablast", "blastn"]:
            add(f"{task}/gator/subj_gator/{cs}", task, "gator", "subj:gator", [], CHUNK_SIZE=cs)
    for cs in [20000, 30000]:
        add(f"megablast/c100k/chr21/{cs}", "megablast", "c100k", "chr21", [], CHUNK_SIZE=cs)
    for cs in [5000, 8000]:
        for q in ["pbound", "pbound20k"]:
            for task in ["blastn", "megablast"]:
                add(f"{task}/{q}/bact/{cs}", task, q, "bact", [], CHUNK_SIZE=cs)
    opts = [("", []), ("dust_off", ["-dust", "no"]), ("lcase", ["-lcase_masking"]),
            ("hard", ["-soft_masking", "false"]), ("plus", ["-strand", "plus"]), ("minus", ["-strand", "minus"]),
            ("loc", ["-query_loc", "1001-5200"]), ("e20", ["-evalue", "1e-20"])]
    for cs in [5000, 2500, 1200]:
        for lab, ex in opts:
            for task in ["blastn", "dc-megablast", "megablast"]:
                add(f"{task}/trN/chr21/{cs}/{lab}", task, "trN", "chr21", ex, CHUNK_SIZE=cs, BATCH_SIZE=100000)
    for cs in [1200, 2000]:
        for m in [1, 5, 100]:
            add(f"16S/16S/{cs}/mts{m}", "blastn", "16S", "16S", ["-max_target_seqs", str(m)], CHUNK_SIZE=cs)
    for cs in [300, 450, 700]:
        add(f"reads/viral/{cs}", "blastn", "reads", "viral", [], CHUNK_SIZE=cs)
        add(f"inovl/chr21/{cs}", "blastn", "inovl", "chr21", [], CHUNK_SIZE=cs)
        add(f"mega/inovl/chr21/{cs}", "megablast", "inovl", "chr21", [], CHUNK_SIZE=cs)
    for task in ["blastn", "megablast"]:
        add(f"{task}/mixlen/viral", task, "mixlen", "viral", [], CHUNK_SIZE=5000)
        add(f"{task}/mixlen/viral/2000", task, "mixlen", "viral", [], CHUNK_SIZE=2000)
        add(f"{task}/nrun/chr21", task, "nrun", "chr21", [], CHUNK_SIZE=3000)
    for ov in [50, 300]:
        add(f"trN/chr21/ov{ov}", "blastn", "trN", "chr21", [], CHUNK_SIZE=2500, BATCH_SIZE=100000,
            OVERLAP_CHUNK_SIZE=ov)
    filt = [("cull1", ["-culling_limit", "1"]), ("cull2", ["-culling_limit", "2"]),
            ("bho", ["-best_hit_overhang", "0.1"]), ("bhs", ["-best_hit_score_edge", "0.1"]),
            ("sbh", ["-subject_besthit"]), ("mh1", ["-max_hsps", "1"]), ("qc50", ["-qcov_hsp_perc", "50"])]
    for lab, ex in filt:
        add(f"trN/chr21/{lab}", "blastn", "trN", "chr21", ex, CHUNK_SIZE=2500, BATCH_SIZE=100000)
        add(f"16S/16S/{lab}", "blastn", "16S", "16S", ex, CHUNK_SIZE=1200)
    # chunk-count boundary: T = 2(C - 100) +- 1 for the 9000 bp query
    for cs in [4599, 4600, 4601]:
        add(f"e9000/bact/n2/{cs}", "blastn", "e9000", "bact", [], CHUNK_SIZE=cs)
    for task in ["blastn", "megablast"]:
        add(f"ug/{task}/e9000/bact", task, "e9000", "bact", ["-ungapped"], CHUNK_SIZE=3300)
    if os.environ.get("SLOW"):
        for q in ["ecoli", "paeru"]:
            for task in ["blastn", "dc-megablast"]:
                add(f"slow/{task}/{q}/bact", task, q, "bact", [])
    return out


def args_of(task, q, t, extra):
    a = ["-task", task, "-query", Q[q]] + ([] if "-outfmt" in extra else ["-outfmt", "6"])
    a += ["-subject", Q[t[5:]]] if t.startswith("subj:") else ["-db", DB[t]]
    return a + extra


def run_case(c):
    label, task, q, t, extra = c[:5]
    env = {**os.environ, **(c[5] if len(c) > 5 else {})}
    a = args_of(task, q, t, extra)
    ours = subprocess.run([OURS] + a + ([] if "-warts-and-all" in a else ["-warts-and-all"]), capture_output=True,
                          env=env)
    err = ours.stderr.decode(errors="replace")
    if ours.returncode != 0:
        if "not implemented" in err:
            return c, "SKIP", err.strip().splitlines()[-1][:120]
    sa = [x for x in a if x != "-warts-and-all"]
    stock = subprocess.run(["nice", STOCK] + sa, capture_output=True, env=env)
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
