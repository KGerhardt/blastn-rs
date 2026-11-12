#!/usr/bin/env python3
"""winmask_gate.py: blast-rs WindowMasker (src/mask/winmask.rs, via the
winmaskcheck bin) vs BLAST 2.17 (docs/spec/mask_ultra_windowmasker.md §2).

    winmask_gate.py [--filter REGEX] [--jobs N]

Oracles:
  (a) windowmasker -ustat COUNTS -in Q -outfmt interval: every counts format,
      exact interval lists;
  (b) blastn -query Q -subject tiny -window_masker_db COUNTS -outfmt 11: the
      formats blastn accepts, with -query_loc / -strand / -dust /
      -lcase_masking (blastn's masks are WindowMasker's alone: it replaces DUST
      and lower case, the wart blast-rs reproduces under -warts-and-all; this
      gate checks the masker, which equals that set).
  Plus the refusal of ascii/oascii counts by blastn and the taxid path lookup.

Counts files live in $WMDIR (default ~/rmfast-work/winmask-oracle; built by
stock `windowmasker -mk_counts`/-convert, see that directory's README);
derived variants (header-less, obinary v1, no bit array) are made here.
Every case must be identical.
"""
import argparse, os, random, re, shutil, struct, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HOME = os.path.expanduser("~")
BIN = f"{HOME}/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin"
BLASTN = os.environ.get("BLASTN", f"{BIN}/blastn")
WINDOWMASKER = os.environ.get("WINDOWMASKER", f"{BIN}/windowmasker")
CHECK = os.environ.get("WINMASKCHECK", f"{HOME}/rmfast-work/build/blast_rs-target/release/winmaskcheck")
WMDIR = os.environ.get("WMDIR", f"{HOME}/rmfast-work/winmask-oracle")
CORPUS = f"{HOME}/rmfast-work/corpus"
BCORPUS = f"{HOME}/rmfast-work/blastn-corpus"


def read_fa(path, limit=None):
    recs, cur = [], None
    for line in open(path):
        if line.startswith(">"):
            if limit is not None and len(recs) >= limit:
                break
            recs.append([line[1:].strip(), []])
        elif recs:
            recs[-1][1].append(line.strip())
    return [(n, "".join(s)) for n, s in recs]


def write_fa(path, recs):
    with open(path, "w") as f:
        for n, s in recs:
            f.write(f">{n}\n")
            for k in range(0, len(s), 70):
                f.write(s[k:k + 70] + "\n")


def fixtures(d):
    r = random.Random(20261110)
    chr21 = read_fa(f"{CORPUS}/A_chr21_2M.fa")[0][1]
    fx = {}

    def w(name, recs):
        p = os.path.join(d, name + ".fa")
        write_fa(p, recs)
        fx[name] = p

    w("chr21_2M", [("chr21_2M", chr21)])
    w("contigs", read_fa(f"{CORPUS}/contigs_chr21_400x5k.fa", 40))
    salm = read_fa(f"{BCORPUS}/dl/NC_003197.2.fa")[0][1]
    w("salm500k", [("salm500k", salm[:500_000])])
    paeru = read_fa(f"{BCORPUS}/q/paeru_6M.fa")[0][1]
    w("paeru300k", [("paeru300k", paeru[1_000_000:1_300_000])])
    # chr21 pieces with N runs, IUPAC codes, lower case, U
    syn = []
    for i in range(60):
        a = r.randint(0, len(chr21) - 6000)
        s = list(chr21[a:a + r.randint(300, 5000)])
        for _ in range(r.randint(0, 8)):
            p = r.randint(0, len(s) - 1)
            k = r.randint(1, 60)
            c = r.choice("NNNRYKMSWBDHVU")
            for j in range(p, min(len(s), p + k)):
                s[j] = c
        if r.random() < 0.3:
            p = r.randint(0, len(s) - 1)
            for j in range(p, min(len(s), p + r.randint(10, 400))):
                s[j] = s[j].lower()
        syn.append((f"syn{i}", "".join(s)))
    w("syn", syn)
    # short records around the window size (unit 9..10 -> window 13..14)
    short = []
    for i in range(120):
        a = r.randint(0, len(chr21) - 100)
        n = r.choice([1, 5, 8, 12, 13, 14, 15, 16, 20, 25, 30, 40])
        s = chr21[a:a + n].upper().replace("N", "A") or "A"
        if r.random() < 0.3 and len(s) > 2:
            p = r.randint(0, len(s) - 1)
            s = s[:p] + "N" + s[p + 1:]
        short.append((f"short{i}", s))
    w("short", short)
    w("subj", [("subj", "ACGTACGTAAACCCGGGTTTACGATCGATCGATGCATGCTAGCTAGCATCGATCG")])
    return fx


def variants(d):
    """Counts files: stock ones plus derived binary variants."""
    c = {}
    for g in ["chr21", "ecoli_like", "paeru", "small"]:
        for fmt in ["obinary", "binary", "ascii", "oascii"]:
            c[f"{g}.{fmt}"] = f"{WMDIR}/{g}.{fmt}"
    for x in ["small_u6_meta.obinary", "small_u6.binary", "small_u4_smem.obinary"] + \
            [f"small_u{u}.{f}" for u in (1, 2, 3, 12) for f in ("obinary", "binary")]:
        c[x] = f"{WMDIR}/{x}"

    def strip_header(src, dst):
        b = open(src, "rb").read()
        assert struct.unpack_from("<I", b, 0)[0] == 3
        n = struct.unpack_from("<I", b, 4)[0]
        open(dst, "wb").write(b[8 + n:])

    for g in ["chr21", "small"]:
        p = os.path.join(d, f"{g}_nohdr.obinary")
        strip_header(f"{WMDIR}/{g}.obinary", p)
        c[f"{g}_nohdr.obinary"] = p
        p = os.path.join(d, f"{g}_nohdr.binary")
        strip_header(f"{WMDIR}/{g}.binary", p)
        c[f"{g}_nohdr.binary"] = p
        # obinary v1 (no divisor word, no bit array) and v2 with divisor 0
        b = open(f"{WMDIR}/{g}.obinary", "rb").read()
        n = struct.unpack_from("<I", b, 4)[0]
        o = 8 + n
        words = struct.unpack_from("<11I", b, o)
        assert words[0] == 2 and words[10] > 0, words
        u = words[1]
        cba_bytes = 4 * ((1 << (2 * u)) // 32)
        rest = b[o + 44 + cba_bytes:]
        v1 = b[:o] + struct.pack("<10I", 1, *words[1:10]) + rest
        v2z = b[:o] + struct.pack("<11I", 2, *words[1:10], 0) + rest
        for name, data in [(f"{g}_v1.obinary", v1), (f"{g}_nocba.obinary", v2z)]:
            p = os.path.join(d, name)
            open(p, "wb").write(data)
            c[name] = p
    return c


INTERVAL = re.compile(r"^(\d+) - (\d+)$")
ASN = re.compile(r'from (\d+),\s*to (\d+),\s*(?:strand \w+,\s*)?id local str "(Query_\d+)"')


def merge(iv):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1] + 1:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def run(args, **kw):
    return subprocess.run(args, capture_output=True, text=True, **kw)


def ours(fq, counts, extra, any_format=True):
    args = [CHECK, "-query", fq, "-window_masker_db", counts] + extra + (["-any-format"] if any_format else [])
    p = run(args)
    if p.returncode != 0:
        return None, p.stderr.strip()[:300]
    m = {}
    for line in p.stdout.splitlines():
        q, a, b = line.split("\t")
        m.setdefault(q, []).append((int(a), int(b)))
    return m, None


def oracle_wm(fq, counts):
    p = run([WINDOWMASKER, "-ustat", counts, "-in", fq, "-outfmt", "interval"])
    if p.returncode != 0:
        return None, p.stderr.strip()[:300]
    m, q = {}, 0
    for line in p.stdout.splitlines():
        if line.startswith(">"):
            q += 1
            continue
        g = INTERVAL.match(line.strip())
        if g:
            m.setdefault(f"Query_{q}", []).append((int(g.group(1)), int(g.group(2))))
    return m, None


def oracle_blastn(fx, fq, counts, extra):
    p = run([BLASTN, "-query", fq, "-subject", fx["subj"], "-outfmt", "11", "-window_masker_db", counts] + extra)
    if p.returncode != 0:
        return None, p.stderr.strip()[:300]
    m = {}
    for a, b, q in ASN.findall(p.stdout):
        m.setdefault(q, []).append((int(a), int(b)))
    return {q: merge(v) for q, v in m.items()}, None


def cases(fx, counts):
    out = []
    qs = ["chr21_2M", "contigs", "salm500k", "paeru300k", "syn", "short"]
    # (a) windowmasker, every counts file
    for c in counts:
        for q in (qs if c.startswith(("chr21", "ecoli_like", "paeru")) and "_" not in c.split(".")[0]
                  else ["contigs", "syn", "short"]):
            out.append(("wm", q, c, []))
    # (b) blastn, accepted formats, modifiers
    for c in ["chr21.obinary", "chr21.binary", "ecoli_like.obinary", "small_u6_meta.obinary",
              "chr21_nohdr.obinary", "chr21_v1.obinary", "small_u4_smem.obinary",
              "small_u1.obinary", "small_u2.binary", "small_u3.obinary", "small_u12.obinary"]:
        for q in ["contigs", "syn", "short", "salm500k"]:
            out.append(("blastn", q, c, ["-dust", "no"]))
    for q in ["contigs", "syn"]:
        for ex in [["-query_loc", "101-2500"], ["-query_loc", "37-900"], ["-query_loc", "1-60"],
                   ["-strand", "minus"], ["-strand", "both"], ["-strand", "minus", "-query_loc", "37-900"],
                   [], ["-lcase_masking"]]:
            out.append(("blastn", q, "chr21.obinary", (["-dust", "no"] if ex and ex[0] != "-lcase_masking" else []) + ex))
    return out


def run_case(fx, counts, c):
    kind, q, cn, extra = c
    cf = counts[cn]
    if kind == "wm":
        o, err = oracle_wm(fx[q], cf)
        w, err2 = ours(fx[q], cf, [])
    else:
        o, err = oracle_blastn(fx, fx[q], cf, extra)
        # blastn's -strand minus masks are mirrored (a wart): reproduce them
        ex = [x for x in extra if x not in ("-dust", "no", "-lcase_masking")] + ["-warts-and-all"]
        w, err2 = ours(fx[q], cf, ex, any_format=False)
        if w is not None:
            w = {k: merge(v) for k, v in w.items()}
    if o is None:
        return c, "ORACLE-ERR " + err
    if w is None:
        return c, "OURS-ERR " + err2
    if o != w:
        diffs = [k for k in sorted(set(o) | set(w), key=lambda s: int(s[6:])) if o.get(k) != w.get(k)]
        detail = "; ".join(f"{k}: blast={o.get(k, [])[:4]} ours={w.get(k, [])[:4]}" for k in diffs[:3])
        return c, f"FAIL {len(diffs)} queries differ: {detail}"
    return c, f"PASS {sum(map(len, o.values()))} intervals"


def refusal_cases(fx, counts):
    """blastn refuses ascii/oascii; winmaskcheck must too (without -any-format)."""
    res = []
    for cn in ["chr21.ascii", "chr21.oascii"]:
        p = run([BLASTN, "-query", fx["short"], "-subject", fx["subj"], "-outfmt", "11", "-window_masker_db", counts[cn]])
        q = run([CHECK, "-query", fx["short"], "-window_masker_db", counts[cn]])
        ok = (p.returncode != 0 and "Only optimized binary windowmasker stat files are supported" in p.stderr
              and q.returncode != 0 and "Only optimized binary windowmasker stat files are supported" in q.stderr)
        res.append((f"refuse {cn}", "PASS" if ok else f"FAIL blastn rc={p.returncode} ours rc={q.returncode}"))
    return res


def taxid_cases(fx, counts, d):
    """-window_masker_taxid via WINDOW_MASKER_PATH and the current directory."""
    res = []
    root = os.path.join(d, "wmpath")
    os.makedirs(os.path.join(root, "9606"), exist_ok=True)
    shutil.copy(counts["chr21.obinary"], os.path.join(root, "9606", "wmasker.obinary"))
    env = dict(os.environ, WINDOW_MASKER_PATH=root)
    for label, kw in [("env", {"env": env}), ("cwd", {"cwd": root, "env": {k: v for k, v in os.environ.items() if k != "WINDOW_MASKER_PATH"}})]:
        p = run([BLASTN, "-query", fx["contigs"], "-subject", fx["subj"], "-outfmt", "11", "-dust", "no",
                 "-window_masker_taxid", "9606"], **kw)
        q = run([CHECK, "-query", fx["contigs"], "-window_masker_taxid", "9606"], **kw)
        o = {}
        for a, b, qq in ASN.findall(p.stdout):
            o.setdefault(qq, []).append((int(a), int(b)))
        o = {k: merge(v) for k, v in o.items()}
        w = {}
        for line in q.stdout.splitlines():
            k, a, b = line.split("\t")
            w.setdefault(k, []).append((int(a), int(b)))
        w = {k: merge(v) for k, v in w.items()}
        ok = p.returncode == 0 and q.returncode == 0 and o == w and o
        res.append((f"taxid via {label}", "PASS" if ok else f"FAIL rc {p.returncode}/{q.returncode}"))
    return res


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--filter")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    d = os.environ.get("SCRATCH") or tempfile.mkdtemp(prefix="winmask_gate_")
    os.makedirs(d, exist_ok=True)
    fx = fixtures(d)
    counts = variants(d)
    cs = cases(fx, counts)
    if a.filter:
        rx = re.compile(a.filter)
        cs = [c for c in cs if rx.search(f"{c[0]} {c[1]} {c[2]} {' '.join(c[3])}")]
    npass = ntot = 0
    with ThreadPoolExecutor(a.jobs) as ex:
        for c, status in ex.map(lambda c: run_case(fx, counts, c), cs):
            ntot += 1
            npass += status.startswith("PASS")
            print(f"{status[:4]} {c[0]:6s} {c[1]:9s} {c[2]:22s} {' '.join(c[3]):32s} {status}")
    if not a.filter:
        for label, status in refusal_cases(fx, counts) + taxid_cases(fx, counts, d):
            ntot += 1
            npass += status.startswith("PASS")
            print(f"{status[:4]} {label:40s} {status}")
    print(f"{npass}/{ntot} cases identical; fixtures in {d}")
    sys.exit(0 if npass == ntot else 1)


if __name__ == "__main__":
    main()
