#!/usr/bin/env python3
"""e2e.py: end-to-end blastn against stock BLAST 2.17.0: the same
command line through both, `-outfmt 6` output compared byte for byte.

    e2e.py [--filter REGEX] [--jobs N] [--sample N] [--no-cache]

Stock BLAST's results are cached (CACHE, default ~/rmfast-work/blastn-e2e-cache)
under a hash of the stock binary, the command line, the case's environment
and every input it reads (files named in the arguments, each database's
directory, BLASTDB / BLASTMAT): stock reruns only when one of them changes.
--no-cache ignores and overwrites cached entries.

Cases blast-rs refuses as not yet implemented are listed as SKIP (not a
pass). blast-rs always runs with `-warts-and-all` here, so stock BLAST stays
the oracle for every stage, including those where the default corrects a
BLAST defect (docs/decisions.md); the flag is never passed to stock. Fixtures: the blastn corpus and the seed gate's generated queries
(~/rmfast-work/seed_scan_gate; run seed_scan.py once to create them).
"""
import glob, hashlib, json, os, re, subprocess, sys, time
from concurrent.futures import ThreadPoolExecutor

HOME = os.path.expanduser("~")
C = os.environ.get("CORPUS", f"{HOME}/rmfast-work/blastn-corpus")
SG = os.environ.get("SEEDGATE", f"{HOME}/rmfast-work/seed_scan_gate")
STOCK = os.environ.get("BLASTN", f"{HOME}/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/blastn")
OURS = os.environ.get("OURS", f"{HOME}/rmfast-work/build/blast_rs-target/release/blastn")
filt = re.compile(sys.argv[sys.argv.index("--filter") + 1]) if "--filter" in sys.argv else None
CACHE = os.environ.get("CACHE", f"{HOME}/rmfast-work/blastn-e2e-cache")
NO_CACHE = "--no-cache" in sys.argv
JOBS = int(sys.argv[sys.argv.index("--jobs") + 1]) if "--jobs" in sys.argv else 4

Q = {
    "sars2": f"{C}/q/sars2.fa", "sars1": f"{C}/q/sars1.fa", "16S": f"{C}/q/16S_q.fa",
    "reads": f"{C}/q/reads_short.fa", "gator": f"{C}/q/gator_200k.fa",
    "trN": f"{SG}/trN.fa", "locmix": f"{SG}/locmix.fa", "lcmix": f"{SG}/lcmix.fa",
    "e9000": f"{SG}/e9000.fa", "iupac": f"{SG}/iupac5000.fa", "c3000": f"{SG}/c3000@100000.fa",
    "c100k": f"{SG}/c100000@350000.fa",
    "pbound": f"{SG}/p3000@4998500.fa", "pbound20k": f"{SG}/p20000@4990000.fa",
    "r3000": f"{SG}/r3000@100000.fa", "mixlen": f"{SG}/mixlen.fa", "nrun": f"{SG}/nrun.fa",
    "viral_q": f"{C}/q/viral_q.fa", "reads_long": f"{C}/q/reads_long.fa",
    "short": f"{C}/q/short.fa", "adv": f"{C}/q/adversarial.fa", "chr1p2M": f"{C}/q/chr21_1p2M.fa",
    "corona": f"{C}/q/corona_subjects.fa",
    "inovl": f"{SG}/inovl.fa", "typedq": f"{SG}/typedq.fa", "typeds": f"{SG}/typeds.fa", "ecoli": f"{C}/q/ecoli.fa", "paeru": f"{C}/q/paeru_6M.fa",
}
DB = {"viral": f"{C}/db/viral", "bact": f"{C}/db/bact", "chr21": f"{C}/db/chr21_sub",
      "bact_mv": f"{C}/db/bact_mv", "bact_mv_ps": f"{C}/db_m1/bact_mv_ps", "bact3_v4": f"{C}/db_m1/bact3_v4",
      "viral_v4": f"{C}/db_m1/viral_v4", "viral_ps": f"{C}/db/viral_ps", "adv_db": f"{C}/db_m1/adv",
      "bact3": f"{C}/db/bact3", "edta": f"{C}/db/edta", "alias_two": f"{C}/db_alias/two",
      "alias_range": f"{C}/db_alias/range", "alias_stats": f"{C}/db_alias/stats",
      "alias_counts": f"{C}/db_alias/counts", "alias_nested": f"{C}/db_alias/nested_sum",
      "two_names": f"{C}/db/viral {C}/db/bact3",
      "16S": f"{C}/db16S/16S_ribosomal_RNA"}
DM = f"{C}/db_mask"
DB.update({"dm_chr": f"{DM}/chr_masked", "dm_multi": f"{DM}/chr8_multi", "dm_v4": f"{DM}/chr8_v4",
           "dm_named": f"{DM}/chr8_named", "dm_mv": f"{DM}/chr8_mv", "dm_edge": f"{DM}/bact_edge"})
Q["dmq"] = f"{DM}/dmq.fa"
AM = f"{C}/db_amb"
DB.update({"amb": f"{AM}/amb", "amb_dust": f"{AM}/amb_dust"})
Q["ambq"] = f"{AM}/ambq.fa"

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
    # -ungapped (docs/history/ungapped_plan.md): re-evaluation with ambiguities, no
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
    out += dbmask_cases()
    out += amb_cases()
    out += spot_cases()
    return out


def spot_cases():
    """The completion audit's spot checks (item 15) as gate cases: options
    and inputs so far checked by hand."""
    out = []
    cols = ["-outfmt", "6 std qlen slen sstrand btop"]
    opts = [("subject_loc", "sars2", "subj:sars1", ["-subject_loc", "2001-15000"]),
            ("min_raw", "trN", "chr21", ["-min_raw_gapped_score", "60"]),
            ("window", "trN", "chr21", ["-window_size", "20"]),
            ("offdiag", "trN", "chr21", ["-off_diagonal_range", "5"]),
            ("xdrop_gap", "trN", "chr21", ["-xdrop_gap", "20"]),
            ("searchsp", "16S", "viral", ["-searchsp", "1000000000"]),
            ("dbsize", "trN", "chr21", ["-dbsize", "3000000000"]),
            ("num_al", "16S", "16S", ["-num_alignments", "7"]),
            ("num_desc", "16S", "16S", ["-num_descriptions", "3", "-num_alignments", "3"]),
            ("threads", "trN", "chr21", ["-num_threads", "4"]),
            ("mt_mode", "trN", "chr21", ["-num_threads", "2", "-mt_mode", "1"])]
    for task in TASKS:
        for lab, q, t, ex in opts:
            out.append((f"spot/{task}/{lab}", task, q, t, cols + ex))
    for tl, tt in [("16", "coding"), ("18", "optimal"), ("21", "coding_and_optimal")]:
        out.append((f"spot/dc/template_{tl}_{tt}", "dc-megablast", "trN", "chr21",
                    cols + ["-template_length", tl, "-template_type", tt]))
    inputs = [("viral_q", "viral"), ("reads_long", "bact"), ("short", "viral"), ("adv", "viral"),
              ("adv", "adv_db"), ("sars2", "bact_mv"), ("e9000", "bact_mv"), ("e9000", "bact_mv_ps"),
              ("e9000", "bact3_v4"), ("sars2", "viral_v4"), ("sars2", "viral_ps"), ("sars2", "two_names"),
              ("sars2", "alias_two"), ("sars2", "alias_range"), ("sars2", "alias_stats"),
              ("sars2", "alias_counts"), ("e9000", "alias_nested"), ("corona", "viral")]
    for task in TASKS:
        for q, t in inputs:
            out.append((f"spot/{task}/{q}/{t}", task, q, t, cols))
    for task in ["blastn", "megablast"]:
        out.append((f"spot/{task}/viral_q/batch", task, "viral_q", "viral", cols, {"BATCH_SIZE": "20000"}))
    out.append(("spot/megablast/chr1p2M/chr21", "megablast", "chr1p2M", "chr21", cols))
    for c in ["small", "small_u3"]:
        wm = os.path.expanduser(f"~/rmfast-work/winmask-oracle/{c}.obinary")
        out.append((f"spot/blastn/winmask/{c}", "blastn", "trN", "chr21", cols + ["-window_masker_db", wm]))
        out.append((f"spot/megablast/winmask/{c}", "megablast", "trN", "chr21", cols + ["-window_masker_db", wm]))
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
    """Database id lists (docs/history/db_filters_plan.md): positive and negative,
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
    # taxonomy filters (expansion through taxonomy4blast.sqlite3 on BLASTDB;
    # without it, stock drops every taxid: ours reproduces it under
    # -warts-and-all)
    tx = os.path.join(d, "tax.txt")
    if not os.path.exists(tx):
        open(tx, "w").write("224325\n2\n")
    cdb = os.path.dirname(DB["16S"])
    tcols = "6 qseqid sseqid sallacc staxid staxids evalue bitscore"
    for task in ["blastn", "megablast"]:
        for env_lab, env in [("taxdb", cdb), ("notaxdb", "/nonexistent")]:
            for lab, ex in [("t224325", ["-taxids", "224325"]), ("t2157", ["-taxids", "2157"]),
                            ("t2157_exact", ["-taxids", "2157", "-no_taxid_expansion"]),
                            ("t224325_exact", ["-taxids", "224325", "-no_taxid_expansion"]),
                            ("neg", ["-negative_taxids", "224325,2157"]), ("list", ["-taxidlist", tx]),
                            ("neglist", ["-negative_taxidlist", tx])]:
                out.append((f"flt/tax/{task}/{env_lab}/{lab}", task, "16S", "16S",
                            ["-outfmt", tcols, "-max_target_seqs", "20"] + ex, {"BLASTDB": env}))
    for opt, f in [("seqidlist", "seq3.txt"), ("negative_gilist", "gi3.txt")]:
        out.append((f"flt/ug/{opt}/{f}", "blastn", "16S", "16S", ["-outfmt", cols, f"-{opt}", os.path.join(d, f), "-ungapped"]))
        out.append((f"flt/7/{opt}/{f}", "megablast", "16S", "16S", ["-outfmt", "7 std staxids", f"-{opt}", os.path.join(d, f)]))
    return out


def dbmask_fixtures():
    """The masked databases (docs/history/completion_audit.md item 11), built once
    with the stock tools from the corpus FASTA: chr_masked (2 sequences,
    dust), chr8_multi / chr8_v4 (8 sequences; dust 11, windowmasker 30,
    lower case 40; format 5 and 4), chr8_named (`-mask_id` names, ids 100
    and 101), chr8_mv (3 volumes), bact_edge (dust plus masks at position 0,
    the end and around the 5 Mb chunk boundary of NC_002516.2, adjacent and
    one-base masks), and the query dmq.fa (mutated chr21 slices)."""
    import random
    bin_ = os.path.dirname(STOCK)
    t = lambda n: os.path.join(bin_, n)
    os.makedirs(DM, exist_ok=True)
    run = lambda *a: subprocess.run(["nice", *a], cwd=DM, capture_output=True, check=True)
    if not os.path.exists(f"{DM}/chr.fa"):
        import shutil
        shutil.copy(f"{C}/dbfa/chr21_sub.fa", f"{DM}/chr.fa")
    seqs = []
    for l in open(f"{DM}/chr.fa"):
        l = l.strip()
        if l.startswith(">"):
            seqs.append([l[1:], []])
        elif l:
            seqs[-1][1].append(l)
    seqs = [(n, "".join(x)) for n, x in seqs]
    if not os.path.exists(f"{DM}/chr_masked.nin"):
        run(t("dustmasker"), "-in", "chr.fa", "-outfmt", "maskinfo_asn1_bin", "-out", "chr.dust.asnb")
        run(t("makeblastdb"), "-in", "chr.fa", "-dbtype", "nucl", "-out", "chr_masked", "-mask_data", "chr.dust.asnb")
    if not os.path.exists(f"{DM}/chr8.fa"):
        with open(f"{DM}/chr8.fa", "w") as f:
            k = 0
            for n, x in seqs:
                for i in range(0, len(x), 50000):
                    p = x[i:i + 50000]
                    f.write(f">{n}_p{i // 50000} piece {k}\n" + "".join(p[j:j + 60] + "\n" for j in range(0, len(p), 60)))
                    k += 1
    if not os.path.exists(f"{DM}/chr8.lc.asnb"):
        run(t("dustmasker"), "-in", "chr8.fa", "-outfmt", "maskinfo_asn1_bin", "-out", "chr8.dust.asnb")
        run(t("windowmasker"), "-mk_counts", "-in", "chr8.fa", "-out", "chr8.wm.counts", "-sformat", "obinary")
        run(t("windowmasker"), "-ustat", "chr8.wm.counts", "-in", "chr8.fa", "-outfmt", "maskinfo_asn1_bin",
            "-out", "chr8.wm.asnb")
        run(t("convert2blastmask"), "-in", "chr8.fa", "-masking_algorithm", "repeat", "-masking_options",
            "repeatmasker,default", "-outfmt", "maskinfo_asn1_bin", "-out", "chr8.lc.asnb")
    mk = t("makeblastdb")
    for out, extra in [("chr8_multi", ["-mask_data", "chr8.dust.asnb,chr8.wm.asnb,chr8.lc.asnb"]),
                       ("chr8_v4", ["-mask_data", "chr8.dust.asnb,chr8.wm.asnb,chr8.lc.asnb", "-blastdb_version", "4"]),
                       ("chr8_named", ["-mask_data", "chr8.dust.asnb,chr8.lc.asnb", "-mask_id", "dustA,rmsk",
                                       "-mask_desc", "dust defaults,lower case"]),
                       ("chr8_mv", ["-mask_data", "chr8.dust.asnb,chr8.wm.asnb", "-max_file_sz", "40000"])]:
        if not os.path.exists(f"{DM}/{out}.nal") and not os.path.exists(f"{DM}/{out}.nin"):
            run(mk, "-in", "chr8.fa", "-dbtype", "nucl", "-out", out, *extra)
    if not os.path.exists(f"{DM}/bact_edge.nin"):
        run(t("dustmasker"), "-in", f"{C}/dbfa/bact.fa", "-outfmt", "maskinfo_asn1_text", "-out", "bact.dust.asn")
        iv = {}
        txt = open(f"{DM}/bact.dust.asn").read()
        for m in re.finditer(r"from (\d+),\s*to (\d+),\s*id local id (\d+)", txt):
            iv.setdefault(int(m.group(3)), []).append((int(m.group(1)), int(m.group(2))))
        n4 = 6264404
        v = sorted(set(iv[4]) | {(0, 9), (4999850, 4999880), (4999950, 5000020), (5000021, 5000021),
                                 (5000022, 5000030), (5000097, 5000103), (4999899, 4999899), (n4 - 5, n4 - 1)})
        iv[4] = []
        for a, b in v:
            if not iv[4] or a > iv[4][-1][1]:
                iv[4].append((a, b))
        blocks = ",\n".join("      packed-int {\n" + ",\n".join(
            f"        {{\n          from {a},\n          to {b},\n          id local id {k}\n        }}" for a, b in iv[k])
            + "\n      }" for k in sorted(iv))
        open(f"{DM}/bact.edge.asn", "w").write(
            'Blast-db-mask-info ::= {\n  algo-id 2,\n  algo-program dust,\n  algo-options "window=64; level=20; '
            'linker=1",\n  masks {\n    masks {\n' + blocks + "\n    },\n    more FALSE\n  }\n}\n")
        run(mk, "-in", f"{C}/dbfa/bact.fa", "-dbtype", "nucl", "-out", "bact_edge", "-mask_data", "bact.edge.asn")
    if not os.path.exists(Q["dmq"]):
        rnd = random.Random(11)
        comp = str.maketrans("ACGTacgtN", "TGCAtgcaN")
        def mut(x, rate):
            return "".join(rnd.choice("ACGT") if rnd.random() < rate else c for c in x)
        a, b = seqs[0][1], seqs[1][1]
        recs = [("dmq_a67k", mut(a[67000:70500], 0.04)), ("dmq_a120k_rc", mut(a[120000:122000], 0.08)[::-1].translate(comp)),
                ("dmq_b30k", mut(b[30000:34500], 0.12)), ("dmq_a174k_short", a[174500:174900]),
                ("dmq_b150k", mut(b[150000:156000], 0.02))]
        with open(Q["dmq"], "w") as f:
            for n, x in recs:
                f.write(f">{n}\n" + "".join(x[j:j + 60] + "\n" for j in range(0, len(x), 60)))


def dbmask_cases():
    """Database masks (`-db_soft_mask` / `-db_hard_mask`): soft and hard,
    every task, several algorithms and databases (two formats, names,
    volumes, the 5 Mb chunk boundary); the errors (exit codes compared)."""
    dbmask_fixtures()
    out = []
    cols = "6 std sseq qseq btop nident"
    combos = [("trN", "dm_chr", "11"), ("dmq", "dm_chr", "11"), ("dmq", "dm_multi", "11"), ("dmq", "dm_multi", "30"),
              ("trN", "dm_multi", "40"), ("dmq", "dm_multi", "40"), ("trN", "dm_v4", "30"), ("dmq", "dm_v4", "40"),
              ("dmq", "dm_named", "rmsk"), ("dmq", "dm_named", "100"), ("trN", "dm_mv", "30"), ("dmq", "dm_mv", "11"),
              ("pbound", "dm_edge", "11"), ("pbound20k", "dm_edge", "11")]
    for task in TASKS:
        for kind in ["soft", "hard"]:
            for q, db, algo in combos:
                out.append((f"dbm/{task}/{kind}/{q}/{db}/{algo}", task, q, db,
                            ["-outfmt", cols, f"-db_{kind}_mask", algo]))
    for kind in ["soft", "hard"]:
        for task in ["blastn", "megablast"]:
            out.append((f"dbm/{task}/{kind}/ug/dmq", task, "dmq", "dm_multi",
                        ["-outfmt", cols, f"-db_{kind}_mask", "30", "-ungapped"]))
            out.append((f"dbm/{task}/{kind}/minus/trN", task, "trN", "dm_multi",
                        ["-outfmt", cols, f"-db_{kind}_mask", "11", "-strand", "minus"]))
            # identities without sequence columns: the traceback's count
            out.append((f"dbm/{task}/{kind}/noseq/trN", task, "trN", "dm_chr",
                        ["-outfmt", "6 std nident positive", f"-db_{kind}_mask", "11"]))
            out.append((f"dbm/{task}/{kind}/noseq_std/trN", task, "trN", "dm_chr",
                        ["-outfmt", "6 std nident", f"-db_{kind}_mask", "11"]))
            out.append((f"dbm/{task}/{kind}/7/dmq", task, "dmq", "dm_named",
                        ["-outfmt", "7 std nident", f"-db_{kind}_mask", "dustA"]))
            out.append((f"dbm/{task}/{kind}/mts2/dmq", task, "dmq", "dm_multi",
                        ["-outfmt", cols, f"-db_{kind}_mask", "40", "-max_target_seqs", "2"]))
    # errors and fallbacks: exit codes compared
    for lab, db, ex in [("both", "dm_chr", ["-db_soft_mask", "11", "-db_hard_mask", "11"]),
                        ("unknown5", "dm_chr", ["-db_soft_mask", "5"]), ("unknown5h", "dm_multi", ["-db_hard_mask", "5"]),
                        ("zero", "dm_chr", ["-db_soft_mask", "0"]), ("neg5", "dm_chr", ["-db_hard_mask", "-5"]),
                        ("neg1", "dm_chr", ["-db_soft_mask", "-1"]), ("noname", "dm_chr", ["-db_soft_mask", "dust"]),
                        ("plus11", "dm_chr", ["-db_hard_mask", "+11"]), ("lead0", "dm_chr", ["-db_soft_mask", "011"]),
                        ("space", "dm_chr", ["-db_soft_mask", " 11"]), ("nomask", "chr21", ["-db_soft_mask", "11"]),
                        ("nomask0", "chr21", ["-db_hard_mask", "0"]), ("nomask_n1", "chr21", ["-db_hard_mask", "-1"]),
                        ("subject", "subj:sars1", ["-db_soft_mask", "11"])]:
        out.append((f"dbm/err/{lab}", "megablast", "trN", db, ex))
    return out


def amb_fixtures():
    """Ambiguous subjects long enough for windowed decoding (>= 90 kb), built
    once with the stock tools (docs/plans/decode_free_traceback.md step 0):
    amb_short (NC_002516.2, 6.26 Mb: IUPAC runs of 1-15, all 11 codes, about
    1 per 90 bases, runs at 0, at the end and straddling the 5 Mb chunk
    boundary: makeblastdb's short format), amb_long (the same genome with N
    runs of 16, 4095, 4096, 4097, 10000: long format, split runs), amb_big
    (the four bact genomes, ~20 Mb, sprinkled codes: long format by length,
    positions past 2^24), amb_60k (60 kb, the whole-subject path); amb_dust
    the same database with dust masks (-db_hard_mask). The query ambq.fa:
    unambiguous slices of the original genomes over ambiguous regions."""
    import random
    os.makedirs(AM, exist_ok=True)
    if os.path.exists(f"{AM}/amb_dust.nin") and os.path.exists(Q["ambq"]):
        return
    bin_ = os.path.dirname(STOCK)
    run = lambda *a: subprocess.run(["nice", *a], cwd=AM, capture_output=True, check=True)
    gen = {}
    name = None
    for l in open(f"{C}/dbfa/bact.fa"):
        l = l.strip()
        if l.startswith(">"):
            name = l[1:].split()[0]
            gen[name] = []
        elif l:
            gen[name].append(l)
    gen = {n: "".join(x).upper() for n, x in gen.items()}
    rnd = random.Random(20261113)
    codes = "RYSWKMBDHVN"

    def sprinkle(x, every):
        x = list(x)
        k = rnd.randrange(every)
        while k < len(x):
            n = rnd.randint(1, 15)
            c = rnd.choice(codes)
            for j in range(k, min(len(x), k + n)):
                x[j] = c
            k += n + rnd.randrange(2 * every)
        return x

    pa = gen["NC_002516.2"]
    a = sprinkle(pa, 90)
    for lo, hi, c in [(0, 3, "N"), (len(a) - 2, len(a), "Y"), (4999990, 5000010, "N"), (5000000 - 1, 5000001, "R")]:
        for j in range(lo, hi):
            a[j] = c
    b = list(pa)
    runs = [(200000, 16), (400000, 4095), (600000, 4096), (800000, 4097), (1000000, 10000), (4997000, 6000)]
    for at, n in runs:
        for j in range(at, at + n):
            b[j] = "N"
    big = sprinkle("".join(gen[n] for n in gen), 400)
    small = sprinkle(gen["NC_000913.3"][100000:160000], 60)
    recs = [("amb_short", "".join(a)), ("amb_long", "".join(b)), ("amb_big", "".join(big)), ("amb_60k", "".join(small))]
    with open(f"{AM}/amb.fa", "w") as f:
        for n, x in recs:
            f.write(f">{n}\n" + "".join(x[j:j + 80] + "\n" for j in range(0, len(x), 80)))
    run(os.path.join(bin_, "makeblastdb"), "-in", "amb.fa", "-dbtype", "nucl", "-out", "amb")
    run(os.path.join(bin_, "dustmasker"), "-in", "amb.fa", "-outfmt", "maskinfo_asn1_bin", "-out", "amb.dust.asnb")
    run(os.path.join(bin_, "makeblastdb"), "-in", "amb.fa", "-dbtype", "nucl", "-out", "amb_dust",
        "-mask_data", "amb.dust.asnb")
    # queries: original (unambiguous) bases over ambiguous subject regions
    off_big = sum(len(gen[n]) for n in list(gen)[:3])  # NC_002516.2 starts here in amb_big
    qs = [("q_short_a", pa[150000:153000]), ("q_short_edge", pa[4998000:5002000]), ("q_short_end", pa[-2500:]),
          ("q_short_head", pa[:2500]), ("q_long_16", pa[199000:201500]), ("q_long_4095", pa[399000:405000]),
          ("q_long_4097", pa[799500:805000]), ("q_long_10k", pa[999000:1012000]),
          ("q_big_far", pa[off_big - off_big + 900000:off_big - off_big + 903000]),
          ("q_big_past24", "".join(gen[n] for n in gen)[16900000:16903000]),
          ("q_60k", gen["NC_000913.3"][120000:123000])]
    with open(Q["ambq"], "w") as f:
        for n, x in qs:
            f.write(f">{n}\n" + "".join(x[j:j + 80] + "\n" for j in range(0, len(x), 80)))


def amb_cases():
    """Ambiguous long subjects: every gapped task, -ungapped, -db_hard_mask,
    with the identity and sequence columns."""
    amb_fixtures()
    cols = "6 std nident positive qseq sseq btop"
    out = []
    for task in ["blastn", "megablast", "dc-megablast"]:
        out.append((f"amb/{task}", task, "ambq", "amb", ["-outfmt", cols]))
        out.append((f"amb/{task}/ug", task, "ambq", "amb", ["-outfmt", cols, "-ungapped"]))
        out.append((f"amb/{task}/hard", task, "ambq", "amb_dust", ["-outfmt", cols, "-db_hard_mask", "11"]))
        out.append((f"amb/{task}/minus", task, "ambq", "amb", ["-outfmt", cols, "-strand", "minus"]))
    return out


ALL40 = ("qseqid qgi qacc qaccver qlen sseqid sallseqid sgi sallgi sacc saccver sallacc slen qstart qend sstart "
         "send qseq sseq evalue bitscore score length pident nident mismatch positive gapopen gaps ppos frames "
         "qframe sframe btop stitle salltitles sstrand qcovs qcovhsp qcovus")
TAX10 = "staxid ssciname scomname sblastname sskingdom staxids sscinames scomnames sblastnames sskingdoms"


def tabular_cases():
    """M7 (docs/history/tabular_plan.md): every column, -outfmt 7, taxonomy names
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
    """Query splitting (docs/spec/query_split_plan.md §3): batches over the chunk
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


def _stat(h, path):
    try:
        st = os.stat(path)
    except OSError:
        return
    h.update(f"{os.path.abspath(path)}\0{st.st_size}\0{st.st_mtime_ns}\0".encode())


def _stat_dir(h, d):
    if os.path.isdir(d):
        for f in sorted(os.listdir(d)):
            _stat(h, os.path.join(d, f))


def stock_key(sa, env):
    """A hash of everything stock BLAST's result depends on (files by
    path, size and mtime: fixtures are regenerated, never edited in place)."""
    h = hashlib.sha256()
    _stat(h, STOCK)
    h.update("\0".join(sa).encode() + b"\1")
    for k in sorted(set(env) - set(os.environ)) + ["BLASTDB", "BLASTMAT"]:
        h.update(f"{k}={env.get(k, '')}\0".encode())
    for v in ("BLASTDB", "BLASTMAT"):
        if env.get(v):
            _stat_dir(h, env[v])
    for x in sa:
        if os.path.isfile(x):
            _stat(h, x)
        elif glob.glob(glob.escape(x) + ".*"):
            # a database: its whole directory (alias files name others there)
            _stat_dir(h, os.path.dirname(os.path.abspath(x)))
    return h.hexdigest()


def run_stock(sa, env):
    """(returncode, stdout, stderr) of stock BLAST, from the cache when the key matches."""
    key = stock_key(sa, env)
    base = os.path.join(CACHE, key[:2], key)
    if not NO_CACHE and os.path.exists(base + ".json"):
        with open(base + ".json") as f:
            meta = json.load(f)
        with open(base + ".out", "rb") as f:
            return meta["rc"], f.read(), meta["err"].encode()
    r = subprocess.run(["nice", STOCK] + sa, capture_output=True, env=env)
    os.makedirs(os.path.dirname(base), exist_ok=True)
    with open(base + ".out.tmp", "wb") as f:
        f.write(r.stdout)
    with open(base + ".json.tmp", "w") as f:
        json.dump({"rc": r.returncode, "err": r.stderr.decode(errors="replace"), "args": sa}, f)
    os.replace(base + ".out.tmp", base + ".out")
    os.replace(base + ".json.tmp", base + ".json")
    return r.returncode, r.stdout, r.stderr


def run_case(c):
    t0 = time.monotonic()
    c, st, msg = run_case_inner(c)
    return c, st, msg, time.monotonic() - t0


def run_case_inner(c):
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
    src, sout, serr = run_stock(sa, env)
    if src != 0 or ours.returncode != 0:
        if src != 0 and ours.returncode != 0:
            if label.startswith("dbm/") and src != ours.returncode:
                return c, "FAIL", f"exit {src} vs {ours.returncode}"
            return c, "PASS", "both refuse"
        if ours.returncode != 0:
            return c, "OURS-ERR", err.strip()[:200]
        return c, "STOCK-ERR", serr.decode(errors="replace").strip()[:200]
    if sout == ours.stdout:
        return c, "PASS", f"{sout.count(b'\n')} rows"
    b, o = sout.decode().splitlines(), ours.stdout.decode().splitlines()
    i = next((i for i, (x, y) in enumerate(zip(b, o)) if x != y), min(len(b), len(o)))
    return c, "FAIL", f"rows {len(b)} vs {len(o)}; first diff at {i}: blast {b[i] if i < len(b) else '-'} | ours {o[i] if i < len(o) else '-'}"


def main():
    cs = [c for c in cases() if not filt or filt.search(c[0])]
    if "--sample" in sys.argv:
        cs = cs[::int(sys.argv[sys.argv.index("--sample") + 1])]
    n = {"PASS": 0, "FAIL": 0, "SKIP": 0}
    t0 = time.monotonic()
    with ThreadPoolExecutor(JOBS) as ex:
        for done, (c, st, msg, dt) in enumerate(ex.map(run_case, cs), 1):
            n[st] = n.get(st, 0) + 1
            if st != "PASS" or "-v" in sys.argv:
                print(f"{st:9} {c[0]:36} {dt:7.1f}s {msg}"[:400], flush=True)
            if done % 50 == 0 or done == len(cs):
                print(f"progress {done}/{len(cs)} ({time.monotonic() - t0:.0f} s, "
                      f"{n.get('FAIL', 0)} differ so far)", file=sys.stderr, flush=True)
    print(f"{n.get('PASS', 0)} identical, {n.get('FAIL', 0)} differ, {n.get('SKIP', 0)} not yet implemented, "
          f"{len(cs) - sum(n.get(k, 0) for k in ('PASS', 'FAIL', 'SKIP'))} errors (of {len(cs)})")
    sys.exit(0 if n.get("FAIL", 0) == 0 and sum(n.values()) == n.get("PASS", 0) + n.get("SKIP", 0) else 1)


if __name__ == "__main__":
    main()
