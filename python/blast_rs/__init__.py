"""blast_rs: open BLAST results as polars DataFrames.

Works with the result files blast-rs writes (``blastn ... -out hits.parquet``,
``.arrow``/``.feather``, ``.sqlite``) and with ordinary BLAST text output
(``-outfmt 6``, ``7``, ``10``, ``20``, from blast-rs or NCBI BLAST/RMBlast),
SAM and PAF.

Quick start::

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
    """A table from the Rust side (an Arrow C stream) as a polars DataFrame."""
    return pl.DataFrame(stream)


def _src(data: Source):
    """A path as text; a DataFrame as an Arrow stream, with the bookkeeping
    columns the helpers group by added when missing."""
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
            # a new query where the id changes, as in BLAST's output order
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
    """Read the hits (one row per alignment) as a polars DataFrame.

    Args:
        source: a result file (.parquet, .arrow/.feather, .sqlite/.db, detected
            from its contents), a BLAST text file, or a DataFrame.
        columns: only these columns (default: all). ``cigar`` and ``cigar_eqx``
            can be asked for even when not stored (made from ``btop``).
        format: for text files only: the BLAST format and columns, as given to
            ``-outfmt``, e.g. ``"6 std qlen slen"``, ``"7"`` (columns read from
            the file), ``"10 qseqid sseqid evalue"``, ``"sam"``, ``"paf"``.
            Plain text without it is read as ``"6 std"``.
        query, subject: keep only these ids (one id or a list).
        max_evalue, min_bitscore, min_pident, min_length: keep only hits this good.
        query_range, subject_range: ``(start, end)`` (1-based, inclusive): keep
            hits overlapping this interval.

    Example::

        hits = blast_rs.read("hits.parquet", ["qseqid", "sseqid", "evalue"], max_evalue=1e-5)
    """
    return _frame(_native.read(_src(source), format, list(columns) if columns else None, query, subject, max_evalue,
                               min_bitscore, min_pident, min_length, query_range, subject_range))


def scan(source: Union[str, "os.PathLike[str]"], *, format: Optional[str] = None) -> pl.LazyFrame:
    """The hits as a polars LazyFrame: nothing is read until ``.collect()``,
    and polars reads only the columns and row groups a query needs.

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
    """One row per searched query, with or without hits: ``query_index``,
    ``qseqid``, ``query_title`` (the FASTA definition line), ``qlen``, and how
    many ``subjects`` and ``hsps`` it hit.

    Only files searched with ``-query-table`` (or imported from ``-outfmt 7``
    text) have this table; for others a ValueError is raised (see
    :func:`has_queries`). Without it, a query that has no rows had no hits,
    as with most aligners.

    Example (queries without any hit)::

        blast_rs.queries("hits.parquet").filter(pl.col("hsps") == 0)
    """
    return _frame(_native.queries(_src(source), format))


def has_queries(source: Union[str, "os.PathLike[str]"], *, format: Optional[str] = None) -> bool:
    """Whether the file lists every searched query (``-query-table``)."""
    return _native.has_queries(os.fspath(source), format)


def metadata(source: Union[str, "os.PathLike[str]"], *, format: Optional[str] = None) -> dict:
    """How the results were made: a dict with ``schema_version`` and ``runs``,
    a list with one dict per search (program, version, command line, options,
    database, query file, start and finish times; for imported text: the
    source format and columns). Merged files have several runs; the ``run``
    column of the hits says which row came from which.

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
    """The best ``n`` hits of every query: highest bit score first, then the
    lowest e-value, then BLAST's own order.

    Args:
        n: how many per query.
        per_subject: count subjects, not alignments: the best ``n`` subjects of
            each query, each with its best alignment.
        filters: as for :func:`read` (``max_evalue=...``, ``query=...``, ...),
            applied first.

    Example::

        top3 = blast_rs.best_hits("hits.parquet", 3, per_subject=True, max_evalue=1e-20)
    """
    _unknown(filters)
    return _frame(_native.best_hits(_src(source), n, per_subject, format, list(columns) if columns else None,
                                    filters.get("query"), filters.get("subject"), filters.get("max_evalue"),
                                    filters.get("min_bitscore"), filters.get("min_pident"), filters.get("min_length")))


def subject_summary(source: Source, *, format: Optional[str] = None, **filters) -> pl.DataFrame:
    """One row per subject: how many queries and alignments hit it, the best
    e-value and bit score, and how much of the subject the alignments cover
    (``covered`` bases and ``coverage``, the fraction of ``slen``).
    Sorted by best bit score. ``filters`` as for :func:`read`.

    Example::

        blast_rs.subject_summary("hits.parquet", max_evalue=1e-10).head()
    """
    _unknown(filters)
    return _frame(_native.subject_summary(_src(source), format, filters.get("query"), filters.get("subject"),
                                          filters.get("max_evalue"), filters.get("min_bitscore"),
                                          filters.get("min_pident"), filters.get("min_length")))


def query_coverage(source: Source, *, format: Optional[str] = None, **filters) -> pl.DataFrame:
    """One row per query (also those without hits, when the file has the
    queries table, ``-query-table``; else the queries with hits):
    how many subjects and alignments it has, the best e-value and bit score,
    and how much of the query the alignments cover (``covered`` bases and
    ``coverage``, the fraction of ``qlen``). ``filters`` as for :func:`read`.

    Example (queries less than half covered)::

        blast_rs.query_coverage("hits.parquet").filter(pl.col("coverage") < 0.5)
    """
    _unknown(filters)
    return _frame(_native.query_coverage(_src(source), format, filters.get("query"), filters.get("subject"),
                                         filters.get("max_evalue"), filters.get("min_bitscore"),
                                         filters.get("min_pident"), filters.get("min_length")))


def view(source: Source, outfmt: str = "6", *, out: Optional[str] = None, format: Optional[str] = None,
         threads: int = 1) -> Optional[str]:
    """The results as text: BLAST tabular (``"6"``, ``"6 std qlen"``, ``"7 ..."``
    with comment lines, ``"10 ..."`` CSV, ``"20 ..."`` CSV with a header),
    ``"sam"`` or ``"paf"``. For a blast-rs search file the text is exactly
    what the search would have printed with that ``-outfmt``.

    Returns the text, or writes it to ``out`` and returns None. ``threads``
    read and render a search's own file in parallel (default 1); the text
    never depends on it.

    Example::

        blast_rs.view("hits.parquet", "sam", out="hits.sam", threads=4)
    """
    return _native.view(_src(source), outfmt, format, os.fspath(out) if out is not None else None, threads)


def convert(source: Source, dest: Union[str, "os.PathLike[str]"], *, to: Optional[str] = None,
            format: Optional[str] = None) -> None:
    """Write ``source`` as a result file: Parquet, Arrow (Feather v2) or
    SQLite, chosen by ``to`` (``"parquet"``, ``"arrow"``, ``"sqlite"``) or by
    ``dest``'s extension. Between these formats nothing is lost. From BLAST
    text (``format="6 std ..."``, ``"7"``, ``"sam"``, ...), the values are kept
    as printed, the columns the text lacks are empty, and the file records
    that it was imported.

    Example::

        blast_rs.convert("run1.tsv", "run1.parquet", format="6 std qlen slen")
    """
    _native.convert(_src(source), os.fspath(dest), to, format)


def merge(sources: Iterable[Source], dest: Union[str, "os.PathLike[str]"], *, to: Optional[str] = None) -> None:
    """Combine several result files into one; the ``run`` column (and
    ``metadata(...)["runs"]``) tells them apart.

    Example::

        blast_rs.merge(["chr1.parquet", "chr2.parquet"], "all.parquet")
    """
    _native.merge([_src(s) for s in sources], os.fspath(dest), to)


def compare(a: Source, b: Source) -> list:
    """The differences between two result files (an empty list: the same
    columns, rows, queries and metadata)."""
    return _native.compare(_src(a), _src(b))


def columns() -> dict:
    """Every column a result file can have, with its type."""
    return dict(_native.columns())


def _unknown(filters: dict) -> None:
    known = {"query", "subject", "max_evalue", "min_bitscore", "min_pident", "min_length"}
    bad = set(filters) - known
    if bad:
        raise TypeError(f"unknown filter(s): {', '.join(sorted(bad))} (known: {', '.join(sorted(known))})")
