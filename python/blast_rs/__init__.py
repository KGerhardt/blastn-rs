"""blast_rs: open BLAST results as polars DataFrames.

Works with the result files blast-rs writes (``blastn ... -out hits.parquet``,
``.arrow``/``.feather``, ``.sqlite``) and with ordinary BLAST text output
(``-outfmt 6``, ``7``, ``10``, ``20``, from blast-rs or NCBI BLAST/RMBlast),
SAM and PAF.

Searching runs blastn or rmblastn in this process, on one thread by default::

    import blast_rs
    blast_rs.makeblastdb("genome.fa", "genomedb")
    hits = blast_rs.search("reads.fa", "genomedb", out="hits.parquet")   # a LazyFrame of the file
    df = blast_rs.search(b">q1\nACGT...\n", "genomedb", out=None)       # in memory: a DataFrame
    df = blast_rs.search([("q1", "ACGT...")], "genomedb", out=None, task="blastn", evalue=1e-5)

Reading results::

    import blast_rs
    hits = blast_rs.read("hits.parquet")                      # a polars DataFrame
    good = blast_rs.read("hits.parquet", max_evalue=1e-10)    # filtered while reading
    best = blast_rs.best_hits("hits.parquet")                 # the top hit of each query
    info = blast_rs.metadata("hits.parquet")                  # how the search was run
    old  = blast_rs.read("old_run.tsv", format="6 std qlen")  # BLAST text works too
    blast_rs.convert("old_run.tsv", "old_run.parquet", format="6 std qlen")

Every function that takes a file also accepts a polars DataFrame (e.g. one
you have filtered yourself). Need pandas? Call ``.to_pandas()`` on any result.

Column names are BLAST's ``-outfmt`` names (qseqid, sseqid, pident, evalue,
bitscore, ...); ``evalue``, ``bitscore`` and ``pident`` are stored unrounded.
"""

from __future__ import annotations

import json
import os
from typing import Iterable, Optional, Sequence, Union

import polars as pl

from . import _native

__all__ = [
    "search",
    "rmblastn",
    "makeblastdb",
    "Databases",
    "read",
    "scan",
    "queries",
    "has_queries",
    "metadata",
    "best_hits",
    "subject_summary",
    "query_coverage",
    "view",
    "convert",
    "merge",
    "compare",
    "columns",
    "SCHEMA_VERSION",
]

SCHEMA_VERSION = _native.SCHEMA_VERSION

Source = Union[str, "os.PathLike[str]", pl.DataFrame]
Ids = Union[str, Sequence[str], None]


def _frame(stream) -> pl.DataFrame:
    """Arrow C stream from the native module to a polars DataFrame."""
    return pl.DataFrame(stream)


def _src(data: Source):
    """Path to str, or a DataFrame with the ``run`` and ``query_index``
    columns the native helpers group by added if missing."""
    if isinstance(data, pl.LazyFrame):
        data = data.collect()
    if isinstance(data, pl.DataFrame):
        df = data
        if "run" not in df.columns:
            df = df.with_columns(pl.lit(0, dtype=pl.UInt32).alias("run"))
        if "query_index" not in df.columns:
            q = next((c for c in ("qseqid", "qaccver", "qacc") if c in df.columns), None)
            if q is None:
                raise ValueError("the DataFrame needs a query id column (qseqid, qaccver or qacc)")
            # BLAST output is grouped by query, so a new id starts a new query.
            df = df.with_columns((pl.col(q) != pl.col(q).shift(1)).fill_null(True).cum_sum().cast(pl.UInt32)
                                 .sub(1).alias("query_index"))
        return df
    return os.fspath(data)


def read(
    source: Source,
    columns: Optional[Sequence[str]] = None,
    *,
    format: Optional[str] = None,
    query: Ids = None,
    subject: Ids = None,
    max_evalue: Optional[float] = None,
    min_bitscore: Optional[float] = None,
    min_pident: Optional[float] = None,
    min_length: Optional[int] = None,
    query_range: Optional[tuple] = None,
    subject_range: Optional[tuple] = None,
) -> pl.DataFrame:
    """Read the hits, one row per alignment, as a polars DataFrame.

    Args:
        source: a result file (.parquet, .arrow/.feather or .sqlite/.db,
            detected from its contents), a BLAST text file, or a DataFrame.
        columns: columns to return, default all. ``cigar`` and ``cigar_eqx``
            are derived from ``btop`` when not stored.
        format: for text files, the ``-outfmt`` string, e.g.
            ``"6 std qlen slen"``, ``"7"``, ``"10 qseqid sseqid evalue"``,
            ``"sam"`` or ``"paf"``. Defaults to ``"6 std"``.
        query, subject: keep only these ids (one id or a list).
        max_evalue, min_bitscore, min_pident, min_length: quality thresholds.
        query_range, subject_range: 1-based inclusive ``(start, end)``; keep
            hits overlapping it.

    Example::

        hits = blast_rs.read("hits.parquet", ["qseqid", "sseqid", "evalue"], max_evalue=1e-5)
    """
    return _frame(_native.read(_src(source), format, list(columns) if columns else None, query, subject, max_evalue,
                               min_bitscore, min_pident, min_length, query_range, subject_range))


def scan(source: Union[str, "os.PathLike[str]"], *, format: Optional[str] = None) -> pl.LazyFrame:
    """The hits as a polars LazyFrame. Parquet and Arrow files are scanned
    lazily; other formats are read first.

    Example::

        (blast_rs.scan("hits.parquet")
            .filter(pl.col("pident") > 97)
            .group_by("sseqid").len()
            .collect())
    """
    path = os.fspath(source)
    kind = _native.detect(path) if format is None else "text"
    if kind == "parquet":
        return pl.scan_parquet(path)
    if kind == "arrow":
        return pl.scan_ipc(path)
    return read(path, format=format).lazy()


def queries(source: Source, *, format: Optional[str] = None) -> pl.DataFrame:
    """One row per searched query, including queries without hits, with
    ``query_index``, ``qseqid``, ``query_title``, ``qlen`` and the number of
    ``subjects`` and ``hsps`` hit.

    Only files searched with ``-query-table`` or imported from ``-outfmt 7``
    have this table; others raise ValueError (see :func:`has_queries`).

    Example (queries without any hit)::

        blast_rs.queries("hits.parquet").filter(pl.col("hsps") == 0)
    """
    return _frame(_native.queries(_src(source), format))


def has_queries(source: Union[str, "os.PathLike[str]"], *, format: Optional[str] = None) -> bool:
    """Whether the file lists every searched query (``-query-table``)."""
    return _native.has_queries(os.fspath(source), format)


def metadata(source: Union[str, "os.PathLike[str]"], *, format: Optional[str] = None) -> dict:
    """How the results were made. Returns a dict with ``schema_version`` and
    ``runs``, one entry per search with program, version, command line,
    options, database, query file and times. Merged files have several runs,
    and the hits' ``run`` column says which run each row came from.

    Example::

        md = blast_rs.metadata("hits.parquet")
        md["runs"][0]["command_line"]
    """
    raw = _native.metadata(os.fspath(source), format)
    out = {"schema_version": raw.get("blast_rs.schema_version")}
    out["runs"] = json.loads(raw.get("blast_rs.runs", "[]"))
    return out


def best_hits(
    source: Source,
    n: int = 1,
    *,
    per_subject: bool = False,
    format: Optional[str] = None,
    columns: Optional[Sequence[str]] = None,
    **filters,
) -> pl.DataFrame:
    """The best ``n`` hits of each query, by bit score, then e-value, then
    BLAST's order.

    Args:
        n: hits per query.
        per_subject: return the best ``n`` subjects per query, each with its
            best alignment.
        filters: as for :func:`read`, applied first.

    Example::

        top3 = blast_rs.best_hits("hits.parquet", 3, per_subject=True, max_evalue=1e-20)
    """
    _unknown(filters)
    return _frame(_native.best_hits(_src(source), n, per_subject, format, list(columns) if columns else None,
                                    filters.get("query"), filters.get("subject"), filters.get("max_evalue"),
                                    filters.get("min_bitscore"), filters.get("min_pident"), filters.get("min_length")))


def subject_summary(source: Source, *, format: Optional[str] = None, **filters) -> pl.DataFrame:
    """One row per subject with query and alignment counts, best e-value and
    bit score, and covered bases (``covered``, and ``coverage`` as a fraction
    of ``slen``). Sorted by best bit score. ``filters`` as for :func:`read`.

    Example::

        blast_rs.subject_summary("hits.parquet", max_evalue=1e-10).head()
    """
    _unknown(filters)
    return _frame(_native.subject_summary(_src(source), format, filters.get("query"), filters.get("subject"),
                                          filters.get("max_evalue"), filters.get("min_bitscore"),
                                          filters.get("min_pident"), filters.get("min_length")))


def query_coverage(source: Source, *, format: Optional[str] = None, **filters) -> pl.DataFrame:
    """One row per query with subject and alignment counts, best e-value and
    bit score, and covered bases (``covered``, and ``coverage`` as a fraction
    of ``qlen``). Queries without hits are included when the file has a
    queries table. ``filters`` as for :func:`read`.

    Example (queries less than half covered)::

        blast_rs.query_coverage("hits.parquet").filter(pl.col("coverage") < 0.5)
    """
    _unknown(filters)
    return _frame(_native.query_coverage(_src(source), format, filters.get("query"), filters.get("subject"),
                                         filters.get("max_evalue"), filters.get("min_bitscore"),
                                         filters.get("min_pident"), filters.get("min_length")))


def view(source: Source, outfmt: str = "6", *, out: Optional[str] = None, format: Optional[str] = None,
         threads: int = 1) -> Optional[str]:
    """The results as BLAST tabular text (``"6 ..."``, ``"7 ..."``,
    ``"10 ..."``, ``"20 ..."``), SAM or PAF. For a blast-rs search file this
    is what the search would have printed with that ``-outfmt``.

    Returns the text, or writes it to ``out`` and returns None. ``threads``
    does not change the output.

    Example::

        blast_rs.view("hits.parquet", "sam", out="hits.sam", threads=4)
    """
    return _native.view(_src(source), outfmt, format, os.fspath(out) if out is not None else None, threads)


def convert(source: Source, dest: Union[str, "os.PathLike[str]"], *, to: Optional[str] = None,
            format: Optional[str] = None) -> None:
    """Write ``source`` as Parquet, Arrow (Feather v2) or SQLite, chosen by
    ``to`` or by ``dest``'s extension. Conversion between these formats is
    lossless. Imported BLAST text keeps values as printed, and columns the
    text lacks are left empty.

    Example::

        blast_rs.convert("run1.tsv", "run1.parquet", format="6 std qlen slen")
    """
    _native.convert(_src(source), os.fspath(dest), to, format)


def merge(sources: Iterable[Source], dest: Union[str, "os.PathLike[str]"], *, to: Optional[str] = None) -> None:
    """Combine several result files into one. The ``run`` column tells the
    sources apart.

    Example::

        blast_rs.merge(["chr1.parquet", "chr2.parquet"], "all.parquet")
    """
    _native.merge([_src(s) for s in sources], os.fspath(dest), to)


def compare(a: Source, b: Source) -> list:
    """Differences between two result files; empty if they hold the same
    columns, rows, queries and metadata."""
    return _native.compare(_src(a), _src(b))


def columns() -> dict:
    """Every column a result file can have, with its type."""
    return dict(_native.columns())


# Searches

#: Sentinel so a missing ``out`` can be told apart from ``out=None``.
_MISSING = object()

#: Result file extension to ``-outfmt`` format name.
_DB_EXT = {".parquet": "parquet", ".pq": "parquet", ".arrow": "arrow", ".feather": "arrow", ".ipc": "arrow",
           ".sqlite": "sqlite", ".sqlite3": "sqlite", ".db": "sqlite"}

#: Options set through the search's own arguments, not ``**flags``.
_OWN = {"query": "query", "db": "db", "out": "out", "outfmt": "columns", "num_threads": "threads",
        "task": "task", "query-table": "query_table"}

_OPTIONS: dict = {}


def _options(program: str) -> dict:
    if program not in _OPTIONS:
        _OPTIONS[program] = dict(_native.options(program))
    return _OPTIONS[program]


Databases = _native.Databases
Databases.__doc__ = """Databases kept open across searches: pass ``databases=`` to
:func:`search` / :func:`rmblastn` and each database (with its filters) is
opened once and reused while its files are unchanged. Memory: an open
database's index and filters (its sequence files are memory-mapped) for as
long as the object lives.

Example::

    dbs = blast_rs.Databases()
    for f in files:
        blast_rs.search(f, "nt", out=f + ".parquet", databases=dbs)
"""


def _flags(program: str, flags: dict) -> list:
    """Turn ``**flags`` into arguments. ``evalue=1e-5`` becomes
    ``-evalue 1e-5`` and ``ungapped=True`` becomes ``-ungapped``. Hyphenated
    options may use underscores (``mask_algo="dust"``)."""
    table = _options(program)
    argv = []
    for k, v in flags.items():
        name = k if k in table else k.replace("_", "-")
        if name in _OWN:
            raise TypeError(f"{k}: give it as the search's {_OWN[name]}= argument")
        if name not in table:
            raise TypeError(f"{k}: not a {program} option")
        takes_value = table[name]
        if v is None or (v is False and not takes_value):
            continue
        if not takes_value:
            if v is not True:
                raise TypeError(f"{k}: an on/off option; give True or leave it out")
            argv.append(f"-{name}")
            continue
        if isinstance(v, bool):
            v = "true" if v else "false"
        elif isinstance(v, (list, tuple)):
            v = " ".join(str(x) for x in v)
        argv += [f"-{name}", str(v)]
    return argv


def _query(q):
    """Returns (in-memory query or None, extra arguments). Paths become
    ``-query``; text, bytes and records are passed in memory."""
    if isinstance(q, os.PathLike):
        return None, ["-query", os.fspath(q)]
    if isinstance(q, str):
        if q.lstrip()[:1] in (">", "@"):
            return q, []
        return None, ["-query", q]
    if isinstance(q, (bytearray, memoryview)):
        return bytes(q), []
    if isinstance(q, bytes):
        return q, []
    if q is None:
        raise TypeError("query: a FASTA/FASTQ path, text or bytes, or (title, sequence) pairs")
    return list(q), []


def _run(program: str, query, db, out, columns, query_table: bool, threads: int, task, matrix_dir, databases,
         flags: dict):
    if out is _MISSING:
        raise TypeError(
            "out: where to write the result database (a .parquet, .arrow/.feather or .sqlite path), "
            "or out=None to keep the results in memory only (nothing is saved)"
        )
    qarg, argv = _query(query)
    if db is not None:
        argv += ["-db", os.fspath(db)]
    if task is not None:
        argv += ["-task", task]
    argv += ["-num_threads", str(int(threads))]
    cols = " ".join(columns) if isinstance(columns, (list, tuple)) else (columns or "")
    if out is None:
        if cols:
            argv += ["-outfmt", f"6 {cols}"]
    else:
        out = os.fspath(out)
        if cols:
            ext = os.path.splitext(out)[1].lower()
            argv += ["-outfmt", f"{_DB_EXT.get(ext, ext.lstrip('.') or 'parquet')} {cols}"]
        argv += ["-out", out]
    if query_table:
        argv.append("-query-table")
    argv += _flags(program, flags)
    res = _native.search(program, argv, qarg, out is None,
                         os.fspath(matrix_dir) if matrix_dir is not None else None, databases)
    if out is not None:
        return scan(out)
    hits, queries, _meta = res
    hits = _frame(hits)
    if query_table:
        return hits, _frame(queries)
    return hits


def search(
    query,
    db=None,
    *,
    out=_MISSING,
    task: str = "megablast",
    columns: Union[str, Sequence[str], None] = None,
    query_table: bool = False,
    threads: int = 1,
    databases: Optional["Databases"] = None,
    **flags,
):
    """Run blastn in this process. ``task`` may be ``megablast`` (the
    default, as in BLAST), ``blastn``, ``blastn-short``, ``dc-megablast`` or
    ``rmblastn``.

    Args:
        query: a FASTA/FASTQ path, FASTA/FASTQ text (``str`` starting with
            ``>`` or ``@``, or ``bytes``), or ``(title, sequence)`` pairs.
        db: the BLAST database, or pass ``subject="file.fa"``.
        out: required. A ``.parquet``, ``.arrow``/``.feather`` or ``.sqlite``
            path to write, returning a LazyFrame of it; or ``None`` to return
            the hits as a DataFrame without writing anything.
        columns: ``-outfmt`` columns, default ``std``.
        query_table: also record every query (``-query-table``). With
            ``out=None`` the result is then ``(hits, queries)``.
        threads: ``-num_threads``, default 1. Results do not depend on it.
        databases: a :class:`Databases` to keep databases open across calls.
        flags: any other blastn option by name, e.g. ``evalue=1e-5`` or
            ``ungapped=True``.

    Rows in a written file are in completion order. Sort by
    ``query_index``, ``subject_rank``, ``hsp_rank`` for BLAST's order;
    :func:`read` and :func:`view` already return that order.

    Example::

        lf = blast_rs.search("reads.fa", "ecoli", out="hits.parquet", threads=4, evalue=1e-10)
        lf.filter(pl.col("pident") > 99).collect()
    """
    return _run("blastn", query, db, out, columns, query_table, threads, task, flags.pop("matrix_dir", None),
                databases, flags)


def rmblastn(
    query,
    db=None,
    *,
    out=_MISSING,
    matrix_dir=None,
    columns: Union[str, Sequence[str], None] = None,
    query_table: bool = False,
    threads: int = 1,
    databases: Optional["Databases"] = None,
    **flags,
):
    """Run rmblastn in this process. Arguments are as for :func:`search`;
    ``matrix_dir`` is where ``matrix=`` files are found (default
    ``$BLASTMAT``).

    Example::

        lf = blast_rs.rmblastn("slice.fa", "dfam", out="slice.parquet", matrix_dir="Matrices/ncbi/nt",
                               matrix="20p37g.matrix", gapopen=24, gapextend=6, complexity_adjust=True,
                               mask_level=101, word_size=8, dust="no")
    """
    return _run("rmblastn", query, db, out, columns, query_table, threads, None, matrix_dir, databases, flags)


def makeblastdb(fasta: Union[str, "os.PathLike[str]"], out: Union[str, "os.PathLike[str]", None] = None, *,
                title: Optional[str] = None, threads: int = 1) -> str:
    """Build a version 5 nucleotide BLAST database from a FASTA file, like
    ``makeblastdb -dbtype nucl``. The database does not depend on
    ``threads``. Returns makeblastdb's log text.

    Example::

        blast_rs.makeblastdb("genome.fa", "db/genome")
    """
    argv = ["-dbtype", "nucl", "-in", os.fspath(fasta)]
    if out is not None:
        argv += ["-out", os.fspath(out)]
    if title is not None:
        argv += ["-title", title]
    argv += ["-num_threads", str(int(threads))]
    return _native.makeblastdb(argv)


def _unknown(filters: dict) -> None:
    known = {"query", "subject", "max_evalue", "min_bitscore", "min_pident", "min_length"}
    bad = set(filters) - known
    if bad:
        raise TypeError(f"unknown filter(s): {', '.join(sorted(bad))} (known: {', '.join(sorted(known))})")
