#!/usr/bin/env python3
"""mask.py: blast-rs's optional query maskers (blastn -mask-algo X
-mask-out) against the reference tools, per record, masks merged where they
overlap or abut.

    mask.py [--filter REGEX] [--jobs N]

| masker   | reference                                                          |
|----------|--------------------------------------------------------------------|
| sdust    | lh3/sdust 89c42cb + two patches = blast-rs's specified SDUST mode: |
|          | symdust's end-of-run flush start, window state reset at N          |
|          | (sdust_oracle.c; stock sdust drops intervals at run ends and keeps |
|          | its window across N)                                               |
| longdust | lh3/longdust 1.4-r97 CLI (-k -w -t)                                |
| tantan   | tantan 7b3a4d4 -f 3 (-w -r -s)                                     |
| ultra    | ULTRA 1.2.2 (99418b9) -t 1 --disable_streaming_out --bed (-p -i -d |
|          | -s --win_size) on each record alone (first 60 records); blast-rs  |
|          | on the 60-record file at -num_threads 1 and 8                      |

Needs the blastn built with `--features tantan,ultra` (BLASTN_FX, default
~/rmfast-work/build/blast_rs-target-fx/release/blastn) and the reference
binaries in ~/rmfast-work/tools/maskers (TOOLS).
"""
import argparse, importlib.util, os, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HOME = os.path.expanduser("~")
HERE = os.path.dirname(os.path.abspath(__file__))
OURS = os.environ.get("BLASTN_FX", f"{HOME}/rmfast-work/build/blast_rs-target-fx/release/blastn")
TOOLS = os.environ.get("TOOLS", f"{HOME}/rmfast-work/tools/maskers")
REAL = [f"{HOME}/rmfast-work/corpus/A_chr21_2M.fa"]

spec = importlib.util.spec_from_file_location("dust_gate", os.path.join(HERE, "dust.py"))
dg = importlib.util.module_from_spec(spec)
spec.loader.exec_module(dg)

# (masker, label, our extra args, reference command builder)
PARAMS = []
for t, w in [(20, 64), (12, 64), (4, 16), (2, 8), (30, 32), (64, 64), (8, 20), (3, 9)]:
    PARAMS.append(("sdust", f"{t} {w}", ["-dust", f"{t} {w} 1"], lambda f, t=t, w=w: [f"{TOOLS}/sdust_oracle", "-t", str(t), "-w", str(w), f]))
for k, w, th in [(7, 5000, 0.6), (5, 1000, 0.8), (6, 2000, 0.5), (8, 20000, 0.6), (4, 200, 0.6)]:
    PARAMS.append(("longdust", f"{k} {w} {th}", ["-longdust", f"{k} {w} {th}"],
                   lambda f, k=k, w=w, th=th: [f"{TOOLS}/longdust", "-k", str(k), "-w", str(w), "-t", str(th), f]))
for lab, ours, ref in [
    ("default", [], []),
    ("r0.01", ["-tantan-r", "0.01"], ["-r", "0.01"]),
    ("w10", ["-tantan-period", "10"], ["-w", "10"]),
    ("s0.8", ["-tantan-min-prob", "0.8"], ["-s", "0.8"]),
]:
    PARAMS.append(("tantan", lab, ours, lambda f, ref=ref: [f"{TOOLS}/tantan", "-f", "3"] + ref + [f]))
for lab, ours, ref in [
    ("default", [], ["-p", "100", "-i", "3", "-d", "3"]),
    ("p10", ["-ultra-period", "10"], ["-p", "10", "-i", "3", "-d", "3"]),
    ("s10", ["-ultra-min-score", "10"], ["-p", "100", "-i", "3", "-d", "3", "-s", "10"]),
    ("i10", ["-ultra-indel", "10"], ["-p", "100", "-i", "10", "-d", "10"]),
    ("win5000", ["-ultra-window", "5000"], ["-p", "100", "-i", "3", "-d", "3", "--win_size", "5000"]),
]:
    PARAMS.append(("ultra", lab, ours, ref))
    # the same at 8 threads: windows and records in parallel, same masks
    PARAMS.append(("ultra", lab + " t8", ours + ["-num_threads", "8"], ref))


def merge(iv):
    iv = sorted(iv)
    out = []
    for a, b in iv:
        if out and a <= out[-1][1]:
            out[-1][1] = max(out[-1][1], b)
        else:
            out.append([a, b])
    return [tuple(x) for x in out]


def parse_bed(text):
    m = {}
    for line in text.splitlines():
        if not line.strip() or line.startswith("#"):
            continue
        t = line.split("\t")
        m.setdefault(t[0], []).append((int(t[1]), int(t[2])))
    return {k: merge(v) for k, v in m.items()}


SPLIT = {}


def split_records(path, scratch, cap=60):
    """The first `cap` records of `path`, as one file per record (computed
    once per fixture, before the parallel run)."""
    if path in SPLIT:
        return SPLIT[path]
    recs = []
    for line in open(path):
        if line.startswith(">"):
            if len(recs) == cap:
                break
            recs.append([line])
        elif recs:
            recs[-1].append(line)
    base = os.path.join(scratch, "rec_" + os.path.basename(path))
    files = []
    for i, r in enumerate(recs):
        f = f"{base}.{i}.fa"
        with open(f, "w") as o:
            o.writelines(r)
        files.append(f)
    sub = f"{base}.first{cap}.fa"
    with open(sub, "w") as o:
        for r in recs:
            o.writelines(r)
    SPLIT[path] = (sub, files)
    return sub, files


def run_ref(masker, ref, path, scratch):
    if masker == "ultra":
        # ULTRA on each record alone: its whole-file output depends on the
        # other records (an unstable sort of all records' repeats decides
        # joins at window boundaries; with streaming, so does the buffer's
        # flush timing), which blast-rs does not reproduce
        _, files = split_records(path, scratch)
        text = ""
        for f in files:
            out = f + f".{os.getpid()}.{abs(hash(tuple(ref)))}.bed"
            p = subprocess.run([f"{TOOLS}/ultra", "-t", "1", "--disable_streaming_out", "--hide_settings", "--bed",
                                "-o", out] + ref + [f], capture_output=True, text=True)
            if p.returncode != 0:
                return None, p.stderr[-300:]
            text += open(out).read()
            open(out, "w").close()
        return parse_bed(text), None
    p = subprocess.run(ref(path), capture_output=True, text=True)
    if p.returncode != 0:
        return None, p.stderr[-300:]
    return parse_bed(p.stdout), None


def run_ours(masker, ours, path, subj, scratch):
    out = os.path.join(scratch, f"ours_{os.getpid()}_{abs(hash((masker, path, tuple(ours))))}.bed")
    # hits to a scratch -out: with stdout, the run's kept result database
    # is `<query>.vs.<subject>.parquet` in the working directory, shared by
    # concurrent cases of one query
    hits = out + ".tsv"
    p = subprocess.run([OURS, "-outfmt", "6", "-query", path, "-subject", subj, "-mask-algo", masker,
                        "-mask-out", out, "-out", hits] + ours, capture_output=True, text=True)
    for f in (hits, hits + ".parquet"):
        if os.path.exists(f):
            os.remove(f)
    if not os.path.exists(out) or p.returncode not in (0, 1) or "error" in p.stderr.lower():
        return None, p.stderr[-300:]
    text = open(out).read()
    open(out, "w").close()
    return parse_bed(text), None


def run_case(c, fx, scratch):
    masker, label, ours, ref, name, path = c
    o, e = run_ref(masker, ref, path, scratch)
    if o is None:
        return c, f"REF-ERR {e}", 0
    if masker == "ultra":
        path, _ = split_records(path, scratch)
    w, e = run_ours(masker, ours, path, fx["subj"], scratch)
    if w is None:
        return c, f"OURS-ERR {e}", 0
    if o != w:
        diffs = [q for q in sorted(set(o) | set(w)) if o.get(q) != w.get(q)]
        det = "; ".join(f"{q}: ref={o.get(q, [])[:4]} ours={w.get(q, [])[:4]}" for q in diffs[:3])
        return c, f"FAIL {len(diffs)} records differ: {det}", 0
    return c, "PASS", sum(b - a for v in o.values() for a, b in v)


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--filter")
    ap.add_argument("--jobs", type=int, default=4)
    a = ap.parse_args()
    scratch = os.environ.get("SCRATCH") or tempfile.mkdtemp(prefix="mask_gate_")
    os.makedirs(scratch, exist_ok=True)
    fx = dg.fixtures(scratch)
    files = [(n, fx[n]) for n in ["syn", "synN", "longN", "homo", "short", "nstart", "fuzz"]]
    # several long records with N runs: ULTRA windows and joins per record
    import random
    r = random.Random(7)
    mp = os.path.join(scratch, "multi.fa")
    with open(mp, "w") as f:
        for i in range(6):
            f.write(f">m{i}\n" + dg.sprinkle(r, dg.tandem(r, r.randint(50000, 400000)), "N", 0.0005, 200) + "\n")
    files.append(("multi", mp))
    files += [(os.path.basename(p).split(".")[0], p) for p in REAL if os.path.exists(p)]
    for _, p in files:
        split_records(p, scratch)
    cases = [(m, lab, ours, ref, n, p) for (m, lab, ours, ref) in PARAMS for (n, p) in files]
    if a.filter:
        rx = re.compile(a.filter)
        cases = [c for c in cases if rx.search(f"{c[0]} {c[1]} {c[4]}")]
    npass = 0
    with ThreadPoolExecutor(a.jobs) as ex:
        for c, status, nb in ex.map(lambda c: run_case(c, fx, scratch), cases):
            if status == "PASS":
                npass += 1
            else:
                print(f"{c[0]:8s} {c[1]:14s} {c[4]:10s} {status}"[:600])
            sys.stdout.flush()
    print(f"{npass}/{len(cases)} cases identical; fixtures in {scratch}")
    sys.exit(0 if npass == len(cases) else 1)


if __name__ == "__main__":
    main()
