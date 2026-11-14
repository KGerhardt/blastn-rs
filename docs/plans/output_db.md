# Database output format: evaluation and proposal (2026-11-14, against bee02d8)

Goal: replace BLAST tabular text as blast-rs's **default** output with a
typed, compressed, self-contained file that bioinformaticians can open
without blast-rs. Text output (`-outfmt 6/7`, CSV, SAM/PAF via `alnfmt`)
stays: it is the byte-identity gate against stock BLAST.

Prototype, data and scripts (outside the repo): `~/rmfast-work/agents/outdb/`
(`proto/` the Rust crate, `py/readbench.py`, `py/read.R`, `run_writes.sh`,
`build_time.sh`, logs `A.log`, `BC.log`, `ND.log`, `readA.log`).

## 0. Short version

- **Recommendation: Apache Parquet (arrow-rs `parquet` crate, zstd).** One
  flat `hits` table per file. Run metadata goes in the footer key/value map.
  It is the only candidate that is fast to write, the smallest on disk, and
  opens directly in pandas, polars, pyarrow, DuckDB, R (`arrow`,
  `nanoparquet`, `duckdb`) and Spark.
- Measured on 20–50 M real-shaped rows:
  - it writes 3.8–4.4 M rows/s with `std` columns on one thread;
  - files are 14.4 B/row, 0.71× the size of gzipped TSV;
  - pandas loads 20 M rows in 0.96 s (gzipped TSV: 11.5 s);
  - a point lookup by query takes 0.02–0.04 s.
- **Runner-up: SQLite.** It adds no build cost (rusqlite is already linked)
  and handles appends and multiple runs naturally. Every tool reads it.
  But the files are uncompressed (87 B/row, the same as plain TSV), and
  analytic scans are slow (pandas load 86 s, aggregate 22 s).
- **Rejected:**
  - DuckDB: the clean build takes 9 min 16 s and adds 51 MB to the binary.
    The `.duckdb` file it writes (storage v2.0) **cannot be opened by the
    current R duckdb 1.5.5**; this was tested.
  - Arrow IPC: larger than Parquet, no statistics, weaker R/CLI support.
  - Lance (829 crates) and Vortex (360 crates): too heavy, and few readers.
  - HDF5: a static build needs a system `cmake`; it handles string tables
    poorly and has no SQL.
  - KV stores (redb/LMDB): opaque bytes that nobody can read without
    blast-rs.
- **Main Parquet risk:** a file is immutable, and it is unreadable until
  its footer is written. That means no in-place append, a killed run leaves
  a useless file, and there is one table per file. Mitigations are in §5.

## 1. Candidates and measurements

Setup:
- Host and data:
  - 20-thread WSL2 workstation; `nice`, `cargo -j 4`; timings taken under
    `flock ~/rmfast-work/bench/.lock`; data on ext4.
  - Base data: real blast-rs output, `te-bn-edta` (101,668 rows, 830
    queries, 7,336 subjects).
  - The same search was rerun with `-outfmt "6 std nident positive qseq
    sseq btop"` to get the alignment columns.
  - Replicated ×200 / ×500 / ×100, renaming the queries per replicate. The
    subjects are kept (the database is fixed, as in real runs).
  - Replication does not flatter compression: un-replicated 1× Parquet is
    16.1 B/row (std) and 42.8 B/row (btop), against 14.4 and 40.9
    replicated. Gzipped TSV is 20.0 / 46.3 at 1×.
- Writer: one writer thread is fed one query's hits at a time, in query
  order (the order blast-rs's sequencer commits in), and flushes every 64 Ki
  rows. The time includes building the columns from typed rows; generating
  the rows costs < 0.2 s.
- Schemas:
  - Parquet/IPC: one flat table, with `qseqid`/`sseqid` as strings (Parquet
    dictionary-encodes them).
  - SQLite/DuckDB: normalised tables `run`, `query`, `subject`, `hit` plus a
    `hits` view. SQLite has indexes on `hit(query_id)`, `hit(subject_id)`
    and the two name columns, built after the load and included in its time.
- The TSV baseline is formatted single-threaded in the prototype. (blast-rs
  formats in its worker pool, so TSV is cheaper in production.)

### 1.1 Build cost (clean release build, `-j 4`, prototype crate)

| backend | crates | clean build | stripped binary (base 0.46 MB) | system needs |
|---|---|---|---|---|
| TSV + gzip (flate2/zlib-rs) | 3 | 2.0 s | +0.1 MB | none |
| **Parquet** (`parquet` 60.1, `default-features = false, features = ["arrow","zstd"]`) | 47 | 42.8 s | +5.5 MB | C compiler for zstd-sys (blast-rs already needs `cc`) |
| Arrow IPC (`arrow-ipc` 60.1 + zstd) | 43 | 28.5 s | +1.8 MB | same |
| SQLite (`rusqlite` 0.37 bundled) | 15 | 27.5 s | +1.9 MB | already in blast-rs: **+0** |
| DuckDB (`duckdb` 1.20000.2 = DuckDB 2.0, `bundled`) | 112 | **9 min 16 s** | **+51.3 MB** | C++ compiler; libduckdb-sys is one huge cc build |
| Lance 14.0 (tree only, not built) | 829 | — | — | needs rustc 1.94 (MSRV = current) |
| Vortex 0.84 (tree only; 0.93 needs newer rustc) | 360 | — | — | — |
| HDF5 (`hdf5-metno` 0.15 `static`) (tree only) | 51 | — | — | **system `cmake`** (hdf5-metno-src) |

All the licences are permissive:
- Parquet/Arrow, Lance and Vortex: Apache-2.0.
- rusqlite: MIT; SQLite itself is public domain.
- duckdb-rs: MIT.
- hdf5-metno: MIT/Apache-2.0.
- redb: MIT/Apache-2.0.

Parquet's 5.5 MB is mostly arrow-array/select kernels and zstd. blast-rs's
release binary is 53 MB (`debug = 1`).

### 1.2 Write throughput and size

`std` = the 12 standard columns (+ `query_index` for Parquet/IPC).
`btop` = `std` + nident, positive, btop. `seqs` = `btop` + qseq, sseq.

| set | rows | TSV | TSV.gz (level 6) | **Parquet zstd-3** | Arrow IPC zstd | SQLite (+indexes) | DuckDB (Appender) |
|---|---|---|---|---|---|---|---|
| std | 20.3 M | 2.15 M/s, 89.1 B | 0.58 M/s, 20.2 B | **4.41 M/s, 14.4 B** | 3.41 M/s, 24.4 B | 1.87 M/s insert, 0.74 M/s with indexes, 86.9 B | 0.68 M/s, 26.8 B |
| std | 50.8 M | 1.79 M/s, 89.4 B | — | **3.80 M/s, 14.4 B** | — | 29 s insert + 47 s index = 0.67 M/s, 87.7 B | 0.50 M/s, 26.8 B |
| btop | 10.2 M | 1.82 M/s, 154.7 B | 0.29 M/s, 46.4 B | **1.36 M/s (1.52 without btop dictionary), 40.9 B** | 1.33 M/s, 52.6 B | 0.69 M/s, 150.5 B | 0.21–0.24 M/s, 58–60 B |
| seqs | 10.2 M | 1.62 M/s, 375.6 B | 0.13 M/s, 85.8 B | **0.66–0.69 M/s, 85.9 B** | 0.62 M/s, 99.8 B | 0.35 M/s, 402.3 B | did not finish (killed after ≈3 min: 16.8 GB written for a 4.4 GB file, WAL/checkpoint churn) |

Parquet zstd level:
- level 1: 4.45 M/s, 14.5 B/row;
- level 3: 4.41 M/s, 14.4 B/row;
- level 9: 2.74 M/s, 14.2 B/row.
- Bloom filters on `qseqid`/`sseqid` add 0.1 % to the size and cost 8 % of
  write time.

DuckDB numbers:
- wall time is fsync-bound on WSL (btop: 43.9 s wall, 17.9 s user);
- its Arrow appender (not tried) would be faster on CPU, but not on fsync
  or build cost.

**Is the writer a bottleneck?**
- blast-rs's own throughput on this data (te-bn-edta, fw.log): 101,668
  rows in 8.85 s on 1 thread, which is 11.5 k rows per thread-second.
- So one Parquet writer thread keeps up with:
  - about 380 search threads on `std` columns;
  - about 130 on btop;
  - about 60 when qseq/sseq are stored.
- At 1 thread the writer costs 0.26 % of the run (std) to 1.5 % (seqs).
- If the seqs case ever matters, the work splits further:
  - workers build per-batch Arrow arrays in parallel, as `TabularWriter`
    formats text in the pool today;
  - parquet-rs encodes columns on separate threads
    (`ArrowWriter::get_column_writers`/`ArrowColumnWriter`).

### 1.3 Reading

The 20.3 M-row `std` set, 4 threads (`POLARS_MAX_THREADS=4`, pyarrow cpu
count 4, DuckDB `threads=4`). Python 3.13 venv: duckdb 2.0.0, polars 2.1.0,
pyarrow 26.0.1, pandas 3.1.1. R 4.x conda env: duckdb 1.5.5, arrow 25.0.1,
nanoparquet 0.5.2, RSQLite 3.53.3.

| task | Parquet | Arrow IPC | DuckDB file | SQLite | TSV.gz |
|---|---|---|---|---|---|
| load all into pandas | **0.96 s** | 0.83 s (pyarrow) | 9.2 s | 86.4 s (`read_sql` of the view) | 11.5 s |
| load all into polars | **0.50 s** | 0.79 s | — | — | 2.27 s |
| one query's hits (39 rows) | polars lazy 0.022 s, DuckDB 0.042 s, pyarrow 0.43 s | polars 0.53 s | 0.027 s | **0.001 s** (indexed) | DuckDB 4.7 s |
| evalue filter + group by subject | DuckDB 0.077 s, polars 0.053 s | — | 0.11 s | 22.0 s | DuckDB 4.6 s |
| best hit per query joined to an annotation | DuckDB 0.34 s | — | 0.32 s | — | — |
| R: load all | nanoparquet 2.9 s, arrow 0.88 s | — | **cannot open** (see below) | — | — |
| R: point lookup | duckdb 0.011 s | — | — | RSQLite 0.011 s | — |
| CLI | `duckdb -c "from 'x.parquet' …"` (single binary); also `blast-rs view` (§4) | `duckdb` with the arrow extension | `duckdb` CLI ≥ 2.0 only | `sqlite3` (preinstalled on macOS and most Linux), 0.06 s point lookup | `zcat \| awk` |
| read metadata | `pq.read_schema(f).metadata`, `parquet_kv_metadata()`, `nanoparquet::read_parquet_metadata` | schema metadata | `meta` table | `meta` table | none |

**DuckDB file compatibility, tested.**
- duckdb-rs 1.20000.2 writes `storage_version v2.0.0+`.
- R duckdb 1.5.5 (the current conda-forge build) refuses the file: "Trying
  to read a database file with version number 999, but we can only read
  versions between 64 and 68."
- A shareable `.duckdb` therefore forces every reader onto the same major
  DuckDB release. The writer could pin `storage_compatibility_version`, but
  then blast-rs owns DuckDB's version policy.
- Parquet written by parquet-rs 60 opened in all seven readers tried (pandas, pyarrow, polars, Python duckdb, R nanoparquet, R arrow, R duckdb 1.5.5).

### 1.4 Feature matrix

| | Parquet | SQLite | DuckDB | Arrow IPC | Lance / Vortex | HDF5 | redb/LMDB |
|---|---|---|---|---|---|---|---|
| pure `cargo build`, no system libs | yes (cc for zstd) | yes (in tree) | yes, but 9 min, +51 MB | yes | yes, very heavy | needs cmake | yes |
| self-contained shareable file | 1 file per table | 1 file, many tables | 1 file, many tables | 1 file | directory (Lance), file (Vortex) | 1 file | 1 file |
| readers without blast-rs | pandas, polars, pyarrow, duckdb, R arrow/nanoparquet/duckdb, Spark, Julia… | everything (Python stdlib, R, CLI) | duckdb only, same major version | pyarrow, polars, R arrow | pylance / vortex-data, DuckDB extension | h5py, rhdf5 | none |
| typed columns | yes | dynamic typing (affinity) | yes | yes | yes | yes | bytes |
| compression | zstd/dict/RLE: 14 B/row | none: 87 B/row | yes: 27 B/row | zstd buffers: 24 B/row | yes | filters | no |
| statistics / indexes | row-group and page min/max, optional bloom | B-tree indexes | zone maps, ART | none | yes | none | key order |
| append / several runs | new file per run, or a rewrite that copies column chunks; glob read | yes, transactional | yes | stream append only | yes (versioned) | yes | yes |
| crash mid-run | file unreadable (no footer) | committed batches survive | committed survive | file format: unreadable | ok | risky | ok |
| metadata | footer key/value map | `meta`/`run` tables | tables | schema metadata | yes | attributes | — |
| format stability | very stable, ~12 years, many independent implementations | very stable (to 2050 per SQLite) | storage breaks across majors (tested above) | stable | young (Vortex stable only since 0.36) | stable | — |

## 2. Recommendation

1. **Parquet becomes the default result format.** `blastn … -out
   hits.parquet` (or `-outfmt parquet`) writes one Parquet file.
2. **Text stays opt-in and exact.** `-outfmt 6/7/10`, SAM/PAF are unchanged.
   `blast-rs view hits.parquet -outfmt "6 …"` renders the stored values
   through the same `output::tabular` formatting, so a stored run can be
   turned back into BLAST's bytes.
3. **SQLite is a second output mode, later and only if asked for**
   (`-outfmt sqlite`): a growing project database, many runs appended
   transactionally, indexed point lookups. It costs nothing to build, but
   files are about 6× larger than Parquet.
4. **DuckDB is not linked.** DuckDB *reads* Parquet very well (it is the
   query engine users will reach for), so users keep that benefit without
   blast-rs building DuckDB or freezing its storage version.

Main risk and its handling: see §5.

## 3. Proposed schema (`blast_rs.schema_version = 1`)

### 3.1 `hits` (the Parquet file's single table)

Row order is blast-rs's commit order: query record order, then BLAST's hit
order. The file declares `sorting_columns = [run, query_index]`, and its
row-group statistics prune on `query_index` exactly.

| column | type | notes |
|---|---|---|
| `run` | uint16 | 0 in a single-run file; distinguishes runs after a merge (§5). RLE costs about 0 bytes |
| `query_index` | uint32 | 0-based query record number in the input; a monotone key |
| `qseqid` | string (dict) | as printed by `-outfmt 6 qseqid` (`-parse_deflines` honoured) |
| `qlen` | uint32 | |
| `subject_oid` | uint32 | database OID (stable within the db named in metadata) |
| `sseqid` | string (dict) | as printed |
| `slen` | uint32 | |
| `hsp_rank` | uint32 | order within (query, subject), so the text order can be rebuilt |
| `qstart`, `qend`, `sstart`, `send` | uint32 | BLAST conventions (1-based; `sstart > send` on the minus strand) |
| `minus` | bool | the subject strand (`sstrand`) |
| `length`, `nident`, `mismatch`, `gapopen`, `gaps`, `positive` | uint32 | |
| `pident` | float64 | 100·nident/length, as BLAST computes it before rounding |
| `score` | int32 | raw score |
| `bitscore` | float64 | unrounded |
| `evalue` | float64 | unrounded. Unrounded values are what make `view` byte-identical: BLAST's printf rules are applied at render time |
| `btop` | string (dictionary off) | **the alignment by default**; lossless with the two sequences, 41 B/row total versus 86 with qseq/sseq |
| `qseq`, `sseq` | string, optional | only when asked for (`-outfmt "parquet … qseq sseq"`) |
| `staxid` | uint32, optional | taxonomy; names and lineages come from a join with the taxdb, not stored per row |
| RMBlast (rmblastn only) | | `perc_sub`, `perc_query_gap`, `perc_db_gap`, `kdiv`, `cpg_kdiv` as int32 hundredths (= `Dec2`, lossless); `transitions`, `transversions`, `cpg_sites` as uint32 with their **true** meanings, and RMBlast's printed swap documented in the metadata |

CIGAR, PAF and SAM are derived from `btop` + coordinates by `alnfmt`, the
same converters as today, so they need no stored column. Opt-in
`cigar` / `cigar_eqx` columns could be added for users who never touch
blast-rs.

### 3.2 Run metadata (footer key/value; all values UTF-8, JSON where structured)

| key | example |
|---|---|
| `blast_rs.schema_version` | `1` |
| `blast_rs.program` / `blast_rs.task` | `blastn` / `megablast` |
| `blast_rs.version` | `0.9.0 (develop 8ff8fa7)` |
| `blast_rs.command_line` | the argv as JSON |
| `blast_rs.options` | every resolved option, defaults included (matrix, reward/penalty, gap costs, word size, evalue, masker, searchsp, max_target_seqs …), as JSON |
| `blast_rs.database` | JSON: path as given, title, number of sequences, total length, date, and the alias's volume list |
| `blast_rs.query` | JSON: file name, number of records, total length (optionally a checksum) |
| `blast_rs.started` / `blast_rs.finished` | RFC 3339 |
| `blast_rs.statistics` | JSON: Karlin–Altschul λ, K, H for gapped and ungapped (outfmt 7's numbers) |
| `blast_rs.runs` | after a merge: a JSON array of the per-run objects above, indexed by `run` |

Hostname and user are not stored, because the file is meant to be shared.

Queries with zero hits do not appear, exactly as in outfmt 6. Outfmt 7's
"0 hits found" needs them, so `blast_rs.query` keeps the record count. If
per-query effective search spaces or no-hit lists are wanted, they go in an
optional sidecar `<out>.queries.parquet` (decision Q4).

## 4. How it plugs in

- **Writer (`output::parquet::ParquetWriter`).** It mirrors
  `TabularWriter`'s `start / batch / finish` API and takes the same
  `Resolved`, `Target`, `QueryRecord` and `QueryHits`.
  - `batch` runs the per-row computation `TabularWriter` already uses
    (`Row`, `output::render`'s coordinates and statistics; no letters
    unless qseq/sseq are requested; `btop` from the edit script).
  - It appends into Arrow builders, one builder set per pool worker for the
    batch's slice, joined in order.
  - It hands the `RecordBatch` to `parquet::arrow::ArrowWriter`, which
    starts a row group every 1 Mi rows. The sequencer's in-order commit
    stays exactly as it is.
  - `finish` writes the footer with the metadata of §3.2.
  - In the blastn binary the writer replaces the `Vec<u8>` sink at
    `src/bin/blastn.rs:116`. rmblastn's text calls are untouched.
- **Typed hits API.** `RmHits` (`src/repeatmasker/hits.rs`) stays the
  in-memory API for MaskerAide, with no file in between. Two cheap
  additions are possible:
  - `RmHits::to_record_batch()`, so MaskerAide can persist its search
    results (a cache, or a debugging dump) in the same schema with the
    RMBlast columns;
  - a generic `Hits` (the blastn columns) as the `hits_batch` analogue for
    library users.
  Both reuse the schema of §3.1, so one reader serves both.
- **`blast-rs view <file.parquet> [-outfmt …]`.** It reads the file and
  renders the requested text format with the existing formatter.
  - Columns that depend only on stored values print without the database.
  - Defline-derived variants (`sacc`, `sallseqid`, `stitle`, …) and
    qseq/sseq without stored sequences open the database named in the
    metadata.
  - This keeps the CLI usable with no other tools installed, and it gives a
    new gate: `view` of the Parquet output equals the direct text output on
    every case of the existing identity suite.
- **Dependency.** `parquet = { version = "60", default-features = false,
  features = ["arrow", "zstd"] }` plus `arrow-array`/`arrow-schema`. MSRV
  1.88 is below the toolchain in use (1.94).

## 5. Risks and mitigations

1. **The file is invalid until `finish`.** A killed or failed run leaves an
   unreadable file.
   - Write `<out>.partial` and rename it on success.
   - For very long runs, offer `-out_parts N`: roll to `out/part-00000.parquet`
     every N rows. A directory of parts is read as one table by DuckDB,
     polars, pyarrow and R arrow.
   - Rolling also gives resume-at-part-boundary for free.
2. **No in-place append, one table per file.**
   - Several runs or several databases are either separate files read
     together (`read_parquet('runs/*.parquet', filename = true)`), or merged
     by `blast-rs merge a.parquet b.parquet -o all.parquet`. The merge
     copies column chunks without re-encoding, sets `run`, and concatenates
     `blast_rs.runs`.
   - If users want one evolving project database, that is the SQLite mode
     (or DuckLake: a SQLite catalog plus Parquet files, which DuckDB reads;
     not evaluated here).
3. **The writer as a bottleneck at high thread counts with qseq/sseq
   stored** (0.66 M rows/s single-threaded). Use parallel per-batch array
   building and per-column encoding (§1.2). Measure under the M9 thread
   gates before adding it.
4. **Binary to a terminal or pipe.** If `-out` is absent and stdout is a
   TTY, print text (or refuse) rather than dump Parquet bytes. Parquet can
   stream to a non-seekable pipe; the writer never seeks.
5. **Values stored unrounded mean the file is more precise than the text.**
   This is intended; `view` reproduces the text exactly. Users comparing
   Parquet `evalue` to an old text file will see unrounded numbers;
   document it.

## 6. Questions for the user

1. **What does "default" mean?** Options:
   - (a) the output format when `-outfmt` is absent, which breaks drop-in
     use in scripts that read stdout;
   - (b) chosen from the `-out` extension (`.parquet` → Parquet, anything
     else → text);
   - (c) a new `-outfmt parquet` that the docs recommend.
   Proposed: (b) + (c) now, and (a) after a release.
2. **Alignments by default:** `btop` only (proposed: 41 B/row), or also
   qseq/sseq (86 B/row), or none (14 B/row)? Should CIGAR be stored too?
3. **SQLite mode:** build it now as the appendable multi-run option, or
   wait for a user who needs it?
4. **A per-query sidecar** (no-hit queries, qlen, effective search space):
   wanted, or is the record count in the metadata enough?
5. **Should `view` be gated** against the direct text output on the full
   identity suite? It is cheap and proves the stored values are lossless.

## 7. Not verified

- macOS/aarch64 builds were not tried. parquet/arrow-rs CI covers macOS and
  aarch64, and zstd-sys builds with the system C compiler. Windows was not
  tried.
- The DuckDB Arrow appender, Lance and Vortex were not built or measured;
  their numbers are dependency counts only.
- The HDF5 static build was not built (the cmake requirement comes from the
  hdf5-metno-src build dependency).
- R readers were tested against Parquet and SQLite only; R arrow's
  `open_dataset` filter was skipped (dplyr was not installed).
- The duckdb CLI was not installed. CLI reads of Parquet were done through
  Python duckdb.
- The DuckDB `seqs` write was killed, not finished. Its large WAL churn may
  come from the prototype's 64 Ki-row appender flushes; a single flush at
  the end was tried only for `btop` (40.6 s, versus 47.1 s).
