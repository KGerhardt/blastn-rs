"""gatelib.py: what every gate shares: paths, the common options, the summary.

Gates load this by file path (under `python3 -I` a script's own directory is
not on sys.path):

    import importlib.util, os
    _s = importlib.util.spec_from_file_location(
        "gatelib", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gatelib.py"))
    gl = importlib.util.module_from_spec(_s); _s.loader.exec_module(gl)

Paths (each overridable by the environment variable of the same name):
- HOME, CORPUS (the blastn corpus), WORK (~/rmfast-work)
- BLAST_RS_BIN: the directory holding blast-rs's binaries (release build)
- STOCK: stock NCBI BLAST 2.17.0's bin directory; RMB: RMBlast 2.17.1's
- DIGEST_BIN: the instrumented oracles (blastn.digest, rmblastn.digest)
- MATDIR: RepeatMasker's NCBI matrices (BLASTMAT for rmblastn)
- SCRATCH: scratch(gate) = $SCRATCH or ~/rmfast-work/scratch/<gate>

Options: --filter REGEX (case labels), --jobs N, --sample N (every Nth case),
-v (print passing cases too).
"""
import os
import re
import sys

HOME = os.path.expanduser("~")
WORK = os.environ.get("WORK", f"{HOME}/rmfast-work")
CORPUS = os.environ.get("CORPUS", f"{WORK}/blastn-corpus")
BLAST_RS_BIN = os.environ.get("BLAST_RS_BIN", f"{WORK}/build/blast_rs-target/release")
STOCK = os.environ.get("STOCK", f"{WORK}/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin")
RMB = os.environ.get("RMB", f"{WORK}/tools/rmblast-2.17.1/bin")
DIGEST_BIN = os.environ.get("DIGEST_BIN", f"{WORK}/tools/rmblast-src")
MATDIR = os.environ.get("MATDIR", f"{WORK}/src/RepeatMasker/Matrices/ncbi/nt")


def ours(name):
    """A blast-rs binary by name."""
    return os.path.join(BLAST_RS_BIN, name)


def ours_warts():
    """blastn with -warts-and-all, as a program path (conformance.sh runs a
    program; the oracle comparisons run ours with BLAST's defects
    reproduced): ~/rmfast-work/build/blastrs-warts.sh."""
    return os.environ.get("BLASTN_WARTS", f"{WORK}/build/blastrs-warts.sh")


def stock(name):
    """A stock NCBI BLAST 2.17.0 program by name."""
    return os.path.join(STOCK, name)


def scratch(gate):
    """The gate's scratch directory (created)."""
    d = os.environ.get("SCRATCH") or f"{WORK}/scratch/{gate}"
    os.makedirs(d, exist_ok=True)
    return d


def _opt(name, conv, default):
    if name in sys.argv:
        return conv(sys.argv[sys.argv.index(name) + 1])
    return default


FILTER = _opt("--filter", re.compile, None)
JOBS = _opt("--jobs", int, 4)
SAMPLE = _opt("--sample", int, 1)
VERBOSE = "-v" in sys.argv


def select(cases, label=lambda c: c[0]):
    """The cases this run covers: --filter on the label, then every
    --sample'th one."""
    cs = [c for c in cases if FILTER is None or FILTER.search(label(c))]
    return cs[::SAMPLE] if SAMPLE > 1 else cs


def summary(counts, total):
    """The closing line every gate prints: counts per verdict, and whether
    the gate passed (no verdict other than PASS/SKIP)."""
    parts = ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
    ok = sum(v for k, v in counts.items() if k not in ("PASS", "SKIP")) == 0
    print(f"{parts} (of {total}){'' if ok else ' FAILED'}", flush=True)
    return ok
