#!/usr/bin/env python3
"""Compares query batching and context layout (batch, context, offset,
length) between blast-rs's qlayercheck and the `P` lines of instrumented
blastn.

    qlayer.py [--filter REGEX]

With $BATCH_SIZE every batch is compared; with the default mixer only the
first (later sizes depend on the previous batch's search). Inputs are kept
below the query-splitting threshold. blastn.digest (RMBlast tree) aborts on
empty query records, so none are used here.
"""
import importlib.util, os, random, re, subprocess, sys

_s = importlib.util.spec_from_file_location(
    "gatelib", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gatelib.py"))
gl = importlib.util.module_from_spec(_s); _s.loader.exec_module(gl)
T = gl.testdata()
C = os.environ.get("CORPUS", f"{T}/blastn-corpus")
DIGEST = f"{T}/tools/rmblast-src/blastn.digest"
OURS = os.environ.get("QLAYERCHECK", f"{T}/build/blast_rs-target/release/qlayercheck")
SCRATCH = os.environ.get("SCRATCH", f"{T}/qlayer_gate")
filt = re.compile(sys.argv[sys.argv.index("--filter") + 1]) if "--filter" in sys.argv else None


def fixtures():
    os.makedirs(SCRATCH, exist_ok=True)
    r = random.Random(11)
    g = "".join(l.strip() for l in open(f"{C}/q/ecoli.fa") if not l.startswith(">"))

    def w(name, recs):
        p = os.path.join(SCRATCH, name + ".fa")
        with open(p, "w") as f:
            for n, s in recs:
                f.write(f">{n}\n")
                for i in range(0, len(s), 70):
                    f.write(s[i:i + 70] + "\n")
        return p

    fx = {
        "r40": w("r40", [(f"r{i}", g[i * 1000:i * 1000 + 300]) for i in range(40)]),
        "mixlen": w("mixlen", [(f"m{i}", g[50_000 + i * 9000:50_000 + i * 9000 + r.randint(30, 8000)]) for i in range(60)]),
        "short": w("short", [(f"s{i}", g[900_000 + i * 50:900_000 + i * 50 + r.randint(1, 40)]) for i in range(200)]),
        "big": w("big", [(f"b{i}", g[2_000_000 + i * 300_000:2_000_000 + i * 300_000 + 250_000]) for i in range(6)]),
        "16S": f"{C}/q/16S_q.fa",
        "reads": f"{C}/q/reads_short.fa",
        "subj_small": w("subj_small", [("ss", g[10_000:22_000])]),
    }
    return fx


TARGETS = {"viral": ["-db", f"{C}/db/viral"], "bact": ["-db", f"{C}/db/bact"], "16Sdb": ["-db", f"{C}/db16S/16S_ribosomal_RNA"],
           "subj": None}


def cases():
    out = []
    for task in ["blastn", "megablast", "dc-megablast", "blastn-short"]:
        for q in ["r40", "mixlen", "short", "16S", "reads"]:
            for t in ["viral", "bact", "subj"]:
                out.append((f"{task}/{q}/{t}", task, q, t, [], {}))
    for q in ["r40", "mixlen", "short", "big"]:
        for bs in ["5000", "1", "100000", "-1"]:
            out.append((f"bs{bs}/{q}", "blastn", q, "viral", [], {"BATCH_SIZE": bs}))
    for cs in ["3300", "5000", "-5"]:  # smaller sizes split the query
        for q in ["r40", "short"]:
            out.append((f"cs{cs}/{q}", "blastn", q, "viral", [], {"CHUNK_SIZE": cs}))
    out.append(("cs3300/mega", "megablast", "r40", "viral", [], {"CHUNK_SIZE": "3300"}))
    for st in ["plus", "minus"]:
        for q in ["r40", "mixlen"]:
            out.append((f"strand_{st}/{q}", "blastn", q, "viral", ["-strand", st], {"BATCH_SIZE": "20000"}))
    for loc in ["101-250", "1-30", "250-1000"]:  # from == len would be empty and abort
        out.append((f"loc{loc}/r40", "blastn", "r40", "viral", ["-query_loc", loc], {"BATCH_SIZE": "3000"}))
        out.append((f"loc{loc}/mixlen", "blastn", "mixlen", "viral", ["-query_loc", loc], {}))
    out.append(("16Sdb/mixlen", "megablast", "mixlen", "16Sdb", [], {}))
    return out


def run(prog, args, env, digest):
    e = dict(os.environ)
    for k in ("BATCH_SIZE", "CHUNK_SIZE"):
        e.pop(k, None)
    e.update(env)
    if digest:
        dg = os.path.join(SCRATCH, "gate.dg")
        open(dg, "w").close()
        e["RMB_DIGEST"] = dg
        p = subprocess.run(["nice", prog] + args + ["-num_threads", "1", "-out", "/dev/null"], env=e,
                           capture_output=True, text=True)
        if p.returncode != 0:
            return None, p.stderr.strip()[:300]
        rows = [l.split("\t") for l in open(dg).read().splitlines() if l.startswith("P\t")]
        return [(int(x[1]), int(x[2]), int(x[5]), int(x[6])) for x in rows], None
    p = subprocess.run([prog] + args, env=e, capture_output=True, text=True)
    if p.returncode != 0:
        return None, p.stderr.strip()[:300]
    return [tuple(int(v) for v in l.split("\t")[1:]) for l in p.stdout.splitlines()], None


def main():
    fx = fixtures()
    fails = n = 0
    for label, task, q, t, extra, env in cases():
        if filt and not filt.search(label):
            continue
        n += 1
        tgt = TARGETS[t] or ["-subject", fx["subj_small"]]
        args = ["-task", task, "-query", fx[q], "-outfmt", "6"] + tgt + extra
        theirs, e1 = run(DIGEST, args, env, True)
        mine, e2 = run(OURS, args, env, False)
        if theirs is None or mine is None:
            print(f"ERROR {label}: {e1 or e2}")
            fails += 1
            continue
        if "BATCH_SIZE" not in env or env["BATCH_SIZE"] == "0":
            theirs = [x for x in theirs if x[0] == 0]
        nb = len({x[0] for x in theirs})
        q0 = sum(1 for x in theirs if x[0] == 0) // 2
        if theirs == mine:
            print(f"ok    {label:28} batches {nb:3}  batch-0 queries {q0}")
        else:
            fails += 1
            i = next((i for i, (a, b) in enumerate(zip(theirs, mine)) if a != b), min(len(theirs), len(mine)))
            print(f"FAIL  {label:28} first difference at row {i}: blast {theirs[i:i + 1]} ours {mine[i:i + 1]} "
                  f"(rows {len(theirs)} vs {len(mine)})")
    print(f"{n - fails}/{n} cases identical")
    sys.exit(1 if fails else 0)


if __name__ == "__main__":
    main()
