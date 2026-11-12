#!/usr/bin/env python3
"""dust_gate.py: blast-rs DUST (src/mask/dust.rs, via the dustcheck bin) vs
blastn's own DUST masks (`-outfmt 11`), docs/history/dust_compat_plan.md §8.

    dust_gate.py [--filter REGEX] [--jobs N] [--keep]

BLAST's merge is reproduced under -warts-and-all (DustMerge::BackOnly), so
every case runs dustcheck with -warts-and-all and must be identical. The
default (DustMerge::Union) is then compared too and its differences counted:
it may only ADD masked bases, never remove them.

Fixtures are generated (seeded) into $SCRATCH (default: a temp dir).
Environment: BLASTN (oracle, default stock 2.17.0), DUSTCHECK (default the
release build in ~/rmfast-work/build/blast_rs-target).
"""
import argparse, os, random, re, subprocess, sys, tempfile
from concurrent.futures import ThreadPoolExecutor

HOME = os.path.expanduser("~")
BLASTN = os.environ.get("BLASTN", f"{HOME}/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/blastn")
DUSTCHECK = os.environ.get("DUSTCHECK", f"{HOME}/rmfast-work/build/blast_rs-target/release/dustcheck")

IUPAC_AMB = "RYMKSWBDHV"


def rnd_seq(r, n, alpha="ACGT"):
    return "".join(r.choice(alpha) for _ in range(n))


def tandem(r, n):
    """Random sequence with tandem repeats of period 1-12 sprinkled in."""
    out = []
    while sum(map(len, out)) < n:
        if r.random() < 0.5:
            out.append(rnd_seq(r, r.randint(20, 300)))
        else:
            unit = rnd_seq(r, r.randint(1, 12))
            rep = (unit * 200)[: r.randint(10, 250)]
            # point mutations
            rep = "".join(c if r.random() > 0.05 else r.choice("ACGT") for c in rep)
            out.append(rep)
    return "".join(out)[:n]


def sprinkle(r, s, alpha, p, maxrun):
    s = list(s)
    i = 0
    while i < len(s):
        if r.random() < p:
            k = r.randint(1, maxrun)
            c = r.choice(alpha)
            for j in range(i, min(len(s), i + k)):
                s[j] = c if alpha != "ANY" else r.choice(IUPAC_AMB + "N")
            i += k
        i += 1
    return "".join(s)


def fixtures(d):
    r = random.Random(20261110)
    fx = {}

    def w(name, seqs):
        p = os.path.join(d, name + ".fa")
        with open(p, "w") as f:
            for i, s in enumerate(seqs):
                f.write(f">{name}_{i}\n")
                for k in range(0, len(s), 70):
                    f.write(s[k:k + 70] + "\n")
        fx[name] = p

    w("syn", [tandem(r, r.randint(2000, 4000)) for _ in range(120)])
    w("synN", [sprinkle(r, tandem(r, r.randint(1500, 3000)), "N" + IUPAC_AMB, 0.01, 6) for _ in range(120)])
    w("longN", [
        ("N" * r.randint(0, 40)) + sprinkle(r, tandem(r, r.randint(1000, 2500)), "N", 0.003, 300) + ("N" * r.randint(0, 40))
        for _ in range(80)
    ])
    homo = []
    for _ in range(100):
        s = tandem(r, r.randint(300, 2000))
        for _ in range(r.randint(1, 4)):
            pos = r.choice([r.randint(0, 80), len(s) - r.randint(0, 80), r.randint(0, len(s))])
            c = r.choice("ACGTNRY")
            s = s[:pos] + c * r.randint(20, 200) + s[pos:]
        homo.append(s)
    w("homo", homo)
    w("short", [rnd_seq(r, r.randint(1, 80), r.choice(["ACGT", "A", "N", "AC", "AN", "ACGTN"])) for _ in range(300)])
    w("nstart", ["N" * r.randint(1, 12) + tandem(r, r.randint(50, 600)) for _ in range(200)])
    w("fuzz", [rnd_seq(r, r.randint(3, 1500), r.choice(["ACGT", "AC", "AT", "ACG", "ACGTN", "AN", "CGTNR", "A"])) for _ in range(800)])
    w("subj", ["ACGTACGTAAACCCGGGTTTACGATCGATCGATGCATGCTAGCTAGCATCGATCG"])
    return fx


PARAMS = ["20 64 1"]
for lv in [2, 3, 4, 5, 7, 8, 12, 16, 30, 64]:
    PARAMS.append(f"{lv} 64 1")
for wn in [8, 9, 13, 16, 20, 24, 32, 40, 48, 63]:
    PARAMS.append(f"20 {wn} 1")
for lk in [2, 3, 5, 7, 16, 32]:
    PARAMS.append(f"20 64 {lk}")
PARAMS += ["4 16 3", "12 32 5", "8 20 2", "3 9 7", "30 48 16", "2 8 32",
           "1 64 1", "65 64 1", "20 7 1", "20 65 1", "20 64 0", "20 64 33"]


def cases(fx):
    out = []
    for name in ["syn", "synN", "longN", "homo", "short", "nstart", "fuzz"]:
        for p in PARAMS:
            out.append((name, p, []))
    for name in ["synN", "longN", "homo"]:
        for p in ["20 64 1", "12 64 1", "4 16 3"]:
            for loc in ["101-2500", "37-900", "1-60"]:
                out.append((name, p, ["-query_loc", loc]))
            for strand in ["plus", "minus", "both"]:
                out.append((name, p, ["-strand", strand]))
            out.append((name, p, ["-strand", "minus", "-query_loc", "37-900"]))
    out.append(("synN", "yes", ["-task", "blastn-short", "-dust", "yes"]))
    return out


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


def seq_lens(path):
    lens, cur = [], None
    for line in open(path):
        if line.startswith(">"):
            lens.append(0)
        else:
            lens[-1] += len(line.strip())
    return {f"Query_{i + 1}": n for i, n in enumerate(lens)}


def oracle(fx, name, dust, extra):
    args = [BLASTN, "-query", fx[name], "-subject", fx["subj"], "-outfmt", "11", "-dust", dust] + extra
    if extra[:2] == ["-task", "blastn-short"]:
        args = [BLASTN, "-query", fx[name], "-subject", fx["subj"], "-outfmt", "11"] + extra
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode != 0:
        return None, p.stderr.strip()[:300]
    m = {}
    for a, b, q in ASN.findall(p.stdout):
        m.setdefault(q, []).append((int(a), int(b)))
    return {q: merge(v) for q, v in m.items()}, None


def ours(fx, name, dust, extra, warts):
    args = [DUSTCHECK, "-outfmt", "6", "-query", fx[name], "-subject", fx["subj"], "-dust", dust] + extra
    if extra[:2] == ["-task", "blastn-short"]:
        args = [DUSTCHECK, "-outfmt", "6", "-query", fx[name], "-subject", fx["subj"]] + extra
    if warts:
        args.append("-warts-and-all")
    p = subprocess.run(args, capture_output=True, text=True)
    if p.returncode != 0:
        return None, p.stderr.strip()[:300]
    m = {}
    for line in p.stdout.splitlines():
        q, a, b = line.split("\t")
        m.setdefault(q, []).append((int(a), int(b)))
    # -outfmt 11 does list whole-query masks (dust_compat_plan.md §4.5 said
    # otherwise; checked 2026-11-10 on all-A records)
    return {q: merge(v) for q, v in m.items()}, None


def nbases(m):
    return sum(b - a + 1 for v in m.values() for a, b in v)


def covers(big, small):
    """every interval of small inside some interval of big"""
    for q, v in small.items():
        bv = big.get(q, [])
        for a, b in v:
            if not any(x <= a and b <= y for x, y in bv):
                return False
    return True


def run_case(fx, c):
    name, dust, extra = c
    o, err = oracle(fx, name, dust, extra)
    if o is None:
        return c, "ORACLE-ERR " + err, None
    w, err = ours(fx, name, dust, extra, True)
    if w is None:
        return c, "OURS-ERR " + err, None
    if w != o:
        diffs = [q for q in sorted(set(o) | set(w), key=lambda s: int(s[6:])) if o.get(q) != w.get(q)]
        detail = "; ".join(f"{q}: blast={o.get(q)} ours={w.get(q)}" for q in diffs[:3])
        return c, f"FAIL {len(diffs)} queries differ: {detail}", None
    u, err = ours(fx, name, dust, extra, False)
    if u is None:
        return c, "OURS-ERR(default) " + err, None
    if not covers(u, o):
        return c, "FAIL default mode lost masked bases", None
    nq = sum(1 for q in set(u) | set(o) if u.get(q) != o.get(q))
    return c, "PASS", (nq, nbases(u) - nbases(o))


def main():
    ap = argparse.ArgumentParser()
    ap.add_argument("--filter")
    ap.add_argument("--jobs", type=int, default=4)
    ap.add_argument("--keep", action="store_true")
    a = ap.parse_args()
    d = os.environ.get("SCRATCH") or tempfile.mkdtemp(prefix="dust_gate_")
    os.makedirs(d, exist_ok=True)
    fx = fixtures(d)
    cs = cases(fx)
    if a.filter:
        rx = re.compile(a.filter)
        cs = [c for c in cs if rx.search(f"{c[0]} {c[1]} {' '.join(c[2])}")]
    npass = 0
    gained_q = gained_b = 0
    with ThreadPoolExecutor(a.jobs) as ex:
        for c, status, extra in ex.map(lambda c: run_case(fx, c), cs):
            label = f"{c[0]:7s} {c[1]:9s} {' '.join(c[2])}"
            if status == "PASS":
                npass += 1
                gained_q += extra[0]
                gained_b += extra[1]
                if extra[0]:
                    print(f"PASS {label}  (default mode: {extra[0]} queries gain {extra[1]} bases)")
            else:
                print(f"{status[:4]} {label}  {status}")
    print(f"{npass}/{len(cs)} cases identical under -warts-and-all; "
          f"default (union) adds {gained_b} masked bases over {gained_q} query-cases; fixtures in {d}")
    sys.exit(0 if npass == len(cs) else 1)


if __name__ == "__main__":
    main()
