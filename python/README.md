# blast-rs for Python

Open BLAST results as [polars](https://pola.rs) DataFrames: the result files
blast-rs writes (Parquet, Arrow/Feather, SQLite) and ordinary BLAST text
output (`-outfmt 6/7/10/20` from blast-rs, NCBI BLAST or RMBlast; SAM; PAF).

## Install

From a checkout of blast-rs (needs Rust, `cargo`, and Python 3.9 or later):

```sh
python -m venv .venv && . .venv/bin/activate
pip install maturin polars
cd python
maturin develop --release        # or: pip install .
```

## Getting results into a file

```sh
blastn -query q.fa -db nt -out hits.parquet                       # by extension
blastn -query q.fa -db nt -outfmt "parquet std qlen slen staxid" -out hits.parquet
blastn -query q.fa -db nt -outfmt "sqlite" -out hits.sqlite       # or arrow / feather
```

Without `-out` (or with `-outfmt 6`) blastn prints its usual text. A
database file holds everything the text would, unrounded, plus the alignment
(`btop`), the query and subject ranks, and how the search was run. As with
most aligners, a query with no rows had no hits. To also list every searched
query (definition line, length, hit counts), add `-query-table`: SQLite then
has a second table, `queries`; a Parquet or Arrow file gets a small companion
`hits.parquet.queries` (keep the two together).

## Reading

```python
import blast_rs
import polars as pl

hits = blast_rs.read("hits.parquet")                  # every hit
hits = blast_rs.read("hits.parquet", ["qseqid", "sseqid", "pident", "evalue"],
                     max_evalue=1e-10, min_pident=90)
one  = blast_rs.read("hits.parquet", query="NR_044838.1")
text = blast_rs.read("old.tsv", format="6 std qlen")  # BLAST text: say its columns
sevn = blast_rs.read("old.out", format="7")            # outfmt 7 names its own columns

lazy = blast_rs.scan("hits.parquet")                   # polars LazyFrame: reads only what is needed
lazy.filter(pl.col("bitscore") > 200).group_by("sseqid").len().collect()

pandas_df = hits.to_pandas()                           # if you need pandas
```

## The usual questions

```python
blast_rs.best_hits("hits.parquet")                          # top hit per query
blast_rs.best_hits("hits.parquet", 5, per_subject=True)     # top 5 subjects per query
blast_rs.subject_summary("hits.parquet")                    # per subject: queries, hits, coverage
blast_rs.query_coverage("hits.parquet")                     # per query: subjects, coverage (no-hit queries too with -query-table)
blast_rs.queries("hits.parquet").filter(pl.col("hsps") == 0) # queries without hits (-query-table)
blast_rs.metadata("hits.parquet")["runs"][0]["command_line"] # how the search was run
```

All of them also take a DataFrame you have filtered yourself:
`blast_rs.best_hits(hits.filter(pl.col("length") > 100))`.

## Converting

```python
blast_rs.view("hits.parquet", "6 std")                 # BLAST text, exactly as blastn would print it
blast_rs.view("hits.parquet", "sam", out="hits.sam")   # SAM or PAF
blast_rs.convert("hits.parquet", "hits.sqlite")        # Parquet <-> Arrow <-> SQLite, lossless
blast_rs.convert("old.tsv", "old.parquet", format="6 std qlen slen")   # import text
blast_rs.merge(["a.parquet", "b.parquet"], "all.parquet")              # a `run` column tells them apart
```

Text imports keep the values as printed (BLAST rounds e-values, bit scores
and identities); columns the text did not have are empty. The file records
that it was imported and from which columns.

The same operations exist on the command line (`blastres view|convert|import|merge|info`)
and in Rust (`blast_rs::results`).

## Columns

The names are BLAST's `-outfmt` names. Always present: `run`, `query_index`,
`qseqid`, `qlen`, `subject_oid`, `sseqid`, `slen`, `subject_rank`, `hsp_rank`,
`qstart`, `qend`, `sstart`, `send` (BLAST's coordinates: 1-based, `sstart > send`
on the minus strand), `sstrand`, `length`, `nident`, `mismatch`, `gapopen`,
`gaps`, `pident`, `score`, `bitscore`, `evalue`, `btop`. Any other column you
list after `-outfmt parquet` is stored too. `blast_rs.columns()` lists them all.
