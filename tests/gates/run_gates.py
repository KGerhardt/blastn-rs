#!/usr/bin/env python3
"""run_gates.py: build once, then run a set of gates one after another (never
two at once), printing each gate's verdict line and wall time.

    run_gates.py [quick|full|windowcheck] [--only NAME,...] [--no-build]

quick (a few minutes): build, lib tests, frontend, ka, check_cli
alu_chr21_1M. full: every component gate and the three RepeatMasker
replays. windowcheck: the replays with BLAST_RS_WINDOW_CHECK. The e2e gate
(e2e.py) is not in any set: local changes are checked by localized
before/after comparisons (docs/plan.md, gate tiers). The verdict of each
gate is its exit status; the table repeats each gate's last output line.
Builds: `--features devtools` (gate checkers) into BLAST_RS_TARGET (default
~/rmfast-work/build/blast_rs-target) and `--features devtools,tantan,ultra`
into BLAST_RS_TARGET_FX for the mask gate.
"""
import os, subprocess, sys, time

HERE = os.path.dirname(os.path.abspath(__file__))
ROOT = os.path.dirname(os.path.dirname(HERE))
HOME = os.path.expanduser("~")
TGT = os.environ.get("BLAST_RS_TARGET", f"{HOME}/rmfast-work/build/blast_rs-target")
TGT_FX = os.environ.get("BLAST_RS_TARGET_FX", f"{HOME}/rmfast-work/build/blast_rs-target-fx")
ORACLE = f"{ROOT}/tests/oracle"
NICE = ["nice", "-n", "10"]
PY = NICE + ["python3", "-I"]
CARGO = NICE + ["cargo"]


def cli(run):
    return ("check_cli " + run, ["bash", "-c", f"{ORACLE}/check_cli.sh {run} {HOME}/rmfast-work/scratch/cli_{run}.tsv"
                                 f" && ! grep -q DIFFER {HOME}/rmfast-work/scratch/cli_{run}.tsv"
                                 f" && echo \"$(grep -c identical {HOME}/rmfast-work/scratch/cli_{run}.tsv) identical\""])


BUILD = [
    ("build", CARGO + ["build", "--release", "-j", "4", "--features", "devtools", "--target-dir", TGT]),
    ("build fx", CARGO + ["build", "--release", "-j", "4", "--features", "devtools,tantan,ultra", "--target-dir", TGT_FX]),
]
LIB = ("lib tests", CARGO + ["test", "--release", "-j", "4", "--features", "devtools", "--lib", "--target-dir", TGT])
TESTS = ("cargo tests", CARGO + ["test", "--release", "-j", "4", "--features", "devtools", "--target-dir", TGT])
G = lambda name, *a: (name, PY + [f"{HERE}/{name}.py", *a])
CONF = ("conformance", ["bash", "-c", f"JOBS=4 {' '.join(NICE)} bash {HERE}/conformance.sh run gates "
                        f"{HOME}/rmfast-work/build/blastrs-warts.sh >/dev/null && bash {HERE}/conformance.sh cmp a gates"])
SETS = {
    "quick": [LIB, ("frontend", NICE + ["bash", f"{HERE}/frontend.sh"]), G("ka"), cli("alu_chr21_1M")],
    # windowed subject decoding checked against whole-subject decoding
    # (BLAST_RS_WINDOW_CHECK) on the RepeatMasker replays
    "windowcheck": [("check_cli alu_chr21_1M windowcheck", ["env", "BLAST_RS_WINDOW_CHECK=1"] + cli("alu_chr21_1M")[1]),
                    ("check_cli gator_slice windowcheck", ["env", "BLAST_RS_WINDOW_CHECK=1"] + cli("gator_slice")[1])],
    "full": [TESTS, G("qlayer"), G("params"), G("ka"), G("db"), G("subject"), G("dust"), G("mask"), G("winmask"),
             ("frontend", NICE + ["bash", f"{HERE}/frontend.sh"]), CONF, G("seed_scan"),
             cli("gator_slice"), cli("alu_chr21_1M"), cli("contigs_chr21_400x5k")],
}


def main():
    which = next((a for a in sys.argv[1:] if a in SETS), "quick")
    steps = ([] if "--no-build" in sys.argv else BUILD) + SETS[which]
    if "--only" in sys.argv:
        keep = sys.argv[sys.argv.index("--only") + 1].split(",")
        steps = [s for s in steps if s[0] in keep or s[0].split()[0] in keep]
    os.makedirs(f"{HOME}/rmfast-work/scratch", exist_ok=True)
    env = dict(os.environ, BLAST_RS_BIN=f"{TGT}/release")
    rows, ok = [], True
    for name, cmd in steps:
        t0 = time.monotonic()
        r = subprocess.run(cmd, cwd=ROOT, capture_output=True, text=True, env=env)
        keep = lambda t: [l for l in t.splitlines() if l.strip() and not l.startswith("progress")]
        lines = keep(r.stdout) or keep(r.stderr)
        last = lines[-1][:110] if lines else ""
        good = r.returncode == 0
        ok &= good
        rows.append((name, "ok" if good else f"FAIL ({r.returncode})", f"{time.monotonic() - t0:.0f} s", last))
        print(f"{name:28} {rows[-1][1]:10} {rows[-1][2]:>7}  {last}", flush=True)
        if not good and name.startswith("build"):
            break
    print("ALL PASS" if ok else "FAILED", flush=True)
    sys.exit(0 if ok else 1)


if __name__ == "__main__":
    main()
