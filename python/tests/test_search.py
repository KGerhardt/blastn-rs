"""Searches through the package (run: python -m pytest python/tests).
Self-contained: a small random database built here, queries cut from it."""

import os
import random
import tempfile

import polars as pl
import pytest

import blast_rs

ORDER = ["query_index", "subject_rank", "hsp_rank"]


def _fixture(d):
    rng = random.Random(7)
    subj = ["".join(rng.choice("ACGT") for _ in range(3000)) for _ in range(4)]
    fa = os.path.join(d, "s.fa")
    with open(fa, "w") as f:
        for i, s in enumerate(subj):
            f.write(f">s{i}\n{s}\n")
    db = os.path.join(d, "sdb")
    log = blast_rs.makeblastdb(fa, db, title="test")
    assert "added 4 sequences" in log
    recs = []
    for i in range(12):
        s = subj[i % 4]
        a = rng.randrange(0, 2500)
        q = list(s[a:a + 200 + 10 * i])
        for _ in range(i):  # a few mismatches
            k = rng.randrange(len(q))
            q[k] = "ACGT"[("ACGT".index(q[k]) + 1) % 4]
        recs.append((f"q{i} from s{i % 4}", "".join(q)))
    qfa = os.path.join(d, "q.fa")
    with open(qfa, "w") as f:
        for t, s in recs:
            f.write(f">{t}\n{s}\n")
    return db, qfa, recs


def test_search_inputs_and_outputs_agree():
    with tempfile.TemporaryDirectory() as d:
        db, qfa, recs = _fixture(d)
        out = os.path.join(d, "hits.parquet")
        lf = blast_rs.search(qfa, db, out=out, task="blastn")
        assert isinstance(lf, pl.LazyFrame) and os.path.exists(out)
        file_rows = lf.collect().sort(ORDER, maintain_order=True)
        assert file_rows.height >= 12
        text = blast_rs.view(out, "6")
        data = open(qfa, "rb").read()
        for q in (data, data.decode(), recs):
            for threads in (1, 2):
                mem = blast_rs.search(q, db, out=None, task="blastn", threads=threads)
                assert isinstance(mem, pl.DataFrame)
                assert mem.equals(file_rows)
                assert blast_rs.view(mem, "6") == text
        dbs = blast_rs.Databases()
        for _ in range(2):
            assert blast_rs.search(data, db, out=None, task="blastn", databases=dbs).equals(file_rows)
        hits, queries = blast_rs.search(data, db, out=None, task="blastn", query_table=True, evalue=1e-5)
        assert queries.height == 12 and hits.height <= file_rows.height


def test_search_needs_out():
    with pytest.raises(TypeError, match="out=None"):
        blast_rs.search(">q\nACGT\n", "nodb")


def test_search_options_are_checked():
    with pytest.raises(TypeError, match="not a blastn option"):
        blast_rs.search(">q\nACGT\n", "nodb", out=None, no_such_option=3)
    with pytest.raises(TypeError, match="threads="):
        blast_rs.search(">q\nACGT\n", "nodb", out=None, num_threads=3)
    with pytest.raises(RuntimeError, match="-procs"):
        blast_rs.search(">q\nACGT\n", "nodb", out=None, procs=2, threads=2)
