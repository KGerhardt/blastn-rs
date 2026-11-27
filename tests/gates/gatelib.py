"""Shared paths, options and summary for the comparison scripts in this
directory.

Scripts load it by file path, since `python3 -I` leaves the script's own
directory off sys.path:

    import importlib.util, os
    _s = importlib.util.spec_from_file_location(
        "gatelib", os.path.join(os.path.dirname(os.path.abspath(__file__)), "gatelib.py"))
    gl = importlib.util.module_from_spec(_s); _s.loader.exec_module(gl)

External reference data is found under BLASTN_RS_TESTDATA (see
tests/oracle/README.md); testdata() returns it. Paths below it, each
overridable by an environment variable of the same name:
- CORPUS: the blastn test corpus
- BLAST_RS_BIN: directory with the blast-rs release binaries
- STOCK, RMB: bin directories of NCBI BLAST 2.17.0 and RMBlast 2.17.1
- DIGEST_BIN: instrumented BLAST builds (blastn.digest, rmblastn.digest)
- MATDIR: RepeatMasker's NCBI matrices, used as BLASTMAT for rmblastn
- SCRATCH: working directory for a script's outputs

Options: --filter REGEX (case labels), --jobs N, --sample N (every Nth case),
-v (print passing cases too).
"""
import os
import re
import sys


def testdata():
    """Root of the external reference data, from BLASTN_RS_TESTDATA."""
    d = os.environ.get("BLASTN_RS_TESTDATA")
    if not d:
        sys.exit("set BLASTN_RS_TESTDATA to the test data root (see tests/oracle/README.md)")
    return d


WORK = testdata()
CORPUS = os.environ.get("CORPUS", f"{WORK}/blastn-corpus")
BLAST_RS_BIN = os.environ.get("BLAST_RS_BIN", f"{WORK}/build/blast_rs-target/release")
STOCK = os.environ.get("STOCK", f"{WORK}/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin")
RMB = os.environ.get("RMB", f"{WORK}/tools/rmblast-2.17.1/bin")
DIGEST_BIN = os.environ.get("DIGEST_BIN", f"{WORK}/tools/rmblast-src")
MATDIR = os.environ.get("MATDIR", f"{WORK}/src/RepeatMasker/Matrices/ncbi/nt")


def ours(name):
    """Path of a blast-rs binary."""
    return os.path.join(BLAST_RS_BIN, name)


def ours_warts():
    """Path of a wrapper that runs blast-rs blastn with -warts-and-all, for
    comparisons that need BLAST's defects reproduced."""
    return os.environ.get("BLASTN_WARTS", f"{WORK}/build/blastrs-warts.sh")


def stock(name):
    """Path of a stock NCBI BLAST 2.17.0 program."""
    return os.path.join(STOCK, name)


def scratch(gate):
    """Create and return the script's scratch directory."""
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
    """Apply --filter to the labels, then keep every --sample'th case."""
    cs = [c for c in cases if FILTER is None or FILTER.search(label(c))]
    return cs[::SAMPLE] if SAMPLE > 1 else cs


def summary(counts, total):
    """Print counts per verdict. Returns True when every case is PASS or
    SKIP."""
    parts = ", ".join(f"{k} {v}" for k, v in sorted(counts.items()))
    ok = sum(v for k, v in counts.items() if k not in ("PASS", "SKIP")) == 0
    print(f"{parts} (of {total}){'' if ok else ' FAILED'}", flush=True)
    return ok
