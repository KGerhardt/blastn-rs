"""Tests of the blast_rs package (run: python -m pytest python/tests, or
python python/tests/test_blast_rs.py). Self-contained: BLAST text written
here, imported, converted and read back."""

import os
import tempfile

import polars as pl

import blast_rs

COLS = "qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen btop"
ROWS = [
    "q1\ts1\t100.000\t20\t0\t0\t1\t20\t101\t120\t1.23e-05\t40.1\t30\t500\t20",
    "q1\ts2\t95.000\t20\t1\t0\t1\t20\t220\t201\t0.002\t30.2\t30\t400\t10AG9",
    "q1\ts1\t90.000\t10\t1\t0\t21\t30\t300\t309\t1.5\t20.0\t30\t500\t4CT5",
    "q2\ts3\t99.123\t114\t1\t0\t1\t114\t1\t114\t0.0\t  99\t114\t114\t50AT63",
]
TEXT = "\n".join(ROWS) + "\n"


def _write(d, name, text):
    p = os.path.join(d, name)
    with open(p, "w") as f:
        f.write(text)
    return p


def test_import_view_round_trip():
    with tempfile.TemporaryDirectory() as d:
        src = _write(d, "hits.tsv", TEXT)
        fmt = "6 " + COLS
        hits = blast_rs.read(src, format=fmt)
        assert isinstance(hits, pl.DataFrame) and hits.height == 4
        assert hits["evalue"].to_list()[0] == 1.23e-05
        # a column the text lacks is null, not computed
        assert hits["nident"].null_count() == 4
        for ext in ("parquet", "arrow", "sqlite"):
            out = os.path.join(d, f"hits.{ext}")
            blast_rs.convert(src, out, format=fmt)
            assert blast_rs.view(out, fmt) == TEXT
            assert blast_rs.read(out).equals(hits)
        # a copy of one import is lossless (two imports differ in their
        # "imported" time when a second passes between them)
        copy = os.path.join(d, "copy.sqlite")
        blast_rs.convert(os.path.join(d, "hits.parquet"), copy)
        assert blast_rs.compare(os.path.join(d, "hits.parquet"), copy) == []
        # outfmt 6 lists queries with hits only: no queries table
        assert not blast_rs.has_queries(os.path.join(d, "hits.parquet"))
        try:
            blast_rs.queries(os.path.join(d, "hits.parquet"))
            raise AssertionError("queries() without a queries table")
        except ValueError:
            pass
        md = blast_rs.metadata(os.path.join(d, "hits.parquet"))
        assert md["runs"][0]["source"] == "import" and md["runs"][0]["format"] == "6"


def test_filters_and_helpers():
    with tempfile.TemporaryDirectory() as d:
        src = _write(d, "hits.tsv", TEXT)
        pq = os.path.join(d, "hits.parquet")
        blast_rs.convert(src, pq, format="6 " + COLS)
        assert blast_rs.read(pq, max_evalue=1e-3).height == 2
        assert blast_rs.read(pq, query="q2")["sseqid"].to_list() == ["s3"]
        assert blast_rs.read(pq, ["qseqid", "cigar"])["cigar"].to_list() == ["20M", "20M", "10M", "114M"]
        best = blast_rs.best_hits(pq)
        assert best["sseqid"].to_list() == ["s1", "s3"]
        assert blast_rs.best_hits(pq, 2, per_subject=True)["sseqid"].to_list() == ["s1", "s2", "s3"]
        ss = blast_rs.subject_summary(pq)
        assert ss.filter(pl.col("sseqid") == "s1")["covered"].item() == 30
        qc = blast_rs.query_coverage(pq)
        assert qc["coverage"].to_list() == [1.0, 1.0]
        # a DataFrame works where a file does
        df = blast_rs.read(pq).filter(pl.col("pident") > 92)
        assert blast_rs.best_hits(df, 5)["sseqid"].to_list() == ["s1", "s2", "s3"]
        assert blast_rs.scan(pq).filter(pl.col("bitscore") > 25).collect().height == 3


def test_merge():
    with tempfile.TemporaryDirectory() as d:
        src = _write(d, "hits.tsv", TEXT)
        a, b, m = (os.path.join(d, n) for n in ("a.parquet", "b.arrow", "m.sqlite"))
        blast_rs.convert(src, a, format="6 " + COLS)
        blast_rs.convert(src, b, format="6 " + COLS)
        blast_rs.merge([a, b], m)
        h = blast_rs.read(m)
        assert h.height == 8 and h["run"].unique().sort().to_list() == [0, 1]
        assert len(blast_rs.metadata(m)["runs"]) == 2


if __name__ == "__main__":
    for name, f in list(globals().items()):
        if name.startswith("test_"):
            f()
            print("ok", name)
