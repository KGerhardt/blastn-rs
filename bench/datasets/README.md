# Benchmark datasets

Reproducible inputs for comparing blast-rs with stock NCBI BLAST 2.17 and
RMBlast 2.17.1 (docs/plans/anvil_tests.md, docs/plans/parts_parallel.md §4).
Public sources are fetched by URL and checked against the md5 the source
publishes. Query sets, probes, slices, partitions and databases are then
derived from them deterministically. The `small` tier runs on a laptop. The
`large` tier is for Anvil and contains everything in `small`, byte for byte.

```
bash build_datasets.sh [--makeblastdb PATH] [--parts 4,16,64] OUTDIR small|large
bash build_datasets.sh --check-urls  OUTDIR large   # HEAD every source, compare sizes
bash build_datasets.sh --download-only OUTDIR large # fetch + md5 only (login node)
bash build_datasets.sh --verify OUTDIR small        # sha256sum -c MANIFEST.sha256
```

| file | what |
|---|---|
| `sources.tsv` | name, tier, kind, accession, URL, bytes, md5, licence, use case |
| `build_datasets.sh` | fetch → verify → derive → makeblastdb → cases.tsv → MANIFEST |
| `derive.py` | stdlib-only derivations (sample, probes, slices, partition, fasta, stats) |
| `build_datasets.sbatch` | the large tier as an Anvil job (8 cores = 16 GB) |
| `expected_small.sha256` | MANIFEST of the reference small build (without cases.tsv); `sha256sum -c` it from any OUTDIR |

## Output layout

```
OUTDIR/src/                 downloads, md5-verified (sources.verified.tsv: md5 + sha256)
OUTDIR/fa/                  whole genomes, transcripts, TE libraries (decompressed)
OUTDIR/q/NAME.K.fa          query sets; K = record count (1k, 10k, 1M, ... or exact)
OUTDIR/q/parts/NAME.K/P{p}/partNNN.fa   disk partitions (contiguous, balanced by bases)
OUTDIR/db/NAME/NAME.*       BLAST databases (v5)
OUTDIR/cases.tsv            the benchmark cases (below)
OUTDIR/MANIFEST.sha256      sha256 of every derived file
OUTDIR/build_info.tsv       tier, seed, script commit, tool versions, manifest digest
```

`cases.tsv` columns are `id tier task shape query db q_records q_bases
db_records db_bases parts args purpose`. Paths are relative to OUTDIR. `shape`
is one of these:
- `query-heavy`: many queries against a small database;
- `db-heavy`: few or long queries against a large genome;
- `massive`: 10^5 to 10^7 queries, for tuning the in-memory partition strategy
  (part size, tails, RAM);
- `rm`: rmblastn with a captured RepeatMasker `-lib` parameter set. `-matrix`
  names a RepeatMasker matrix, so set `BLASTMAT` to
  `RepeatMasker/Matrices/ncbi/nt`.

`args` is `-` when the task defaults apply. The test scripts add `-task`,
`-outfmt`, threads and modes.

## Reproducibility

- **Sampling** is bottom-k by BLAKE2b(seed, read id). It is exact-k, keeps
  file order, and is nested: the 1k set is a subset of the 10k set. It does
  not depend on Python's `random` or on the Python version. The seed is
  `BENCH_SEED`, default 20261114.
- **Probes** (25 to 40 bp, either strand, ACGT only) come from a counter-mode
  BLAKE2b stream. The smaller sets are prefixes of the largest one.
- **Slices** are the first B bases of the genome in 60 kb records, the way
  RepeatMasker batches its input.
- **Partitions**: each record goes to the part that holds its midpoint on the
  cumulative-bases axis. Concatenating the parts in order gives back the query
  file exactly.
- **Databases** are built without `-parse_seqids`, because blast-rs's
  makeblastdb has no such option and the stock and blast-rs builds are compared
  file by file. Pass `--makeblastdb .../blast-rs/makeblastdb` into a second
  OUTDIR and run `cmp` on the volumes. `.nin` and `.njs` embed the build time
  to the minute, so they are left out of MANIFEST. Every other volume file is
  in it.
- **Idempotent**: outputs are written as `*.tmp` and renamed, so an existing
  output is complete and gets skipped. Downloads resume. A rerun produces the
  same MANIFEST.
- **Pinned 16S**: NCBI rebuilds `16S_ribosomal_RNA.tar.gz` weekly and does not
  keep old builds on its FTP (the S3 mirror keeps about three weeks). The md5
  in `sources.tsv` is the 2026-11-05 build used by the local corpus
  (`blastn-corpus/dl`). Copy that tarball (73 MB) into a `BENCH_SRC_CACHE`
  directory. `BENCH_ALLOW_DRIFT=1` accepts a newer build instead; it is
  recorded, and the 16S-derived checksums will then differ.
- **EDTA library** (`edta_gator`, large tier) is private. It is used only when
  `edta_gator.fa` is found in `BENCH_SRC_CACHE`. Otherwise cases l12, l13 and
  l18 are skipped, and l14 and l19 are their public Dfam alternatives.

## Tools

bash, curl, gzip (pigz is used when present), coreutils (sha256sum, md5sum),
tar, python3 ≥ 3.6 (stdlib only), and stock BLAST 2.17.0 `makeblastdb` and
`blastdbcmd` (`BLAST_BIN`). No seqtk, seqkit or sra-tools: reads come from
ENA's FASTQ mirror over HTTPS, and derive.py does the sampling. Network
requests send a generic User-Agent and no contact details. No E-utilities are
used.

## Anvil

```
ROOT=/anvil/scratch/x-gerhardt/blastrs_bench
mkdir -p $ROOT/{logs,cache}
# upload: the blast_rs tree (or just bench/datasets), the stock BLAST tarball,
# 16S_ribosomal_RNA.tar.gz (pinned) and optionally edta_gator.fa -> $ROOT/cache
BENCH_SRC_CACHE=$ROOT/cache BLAST_BIN=$ROOT/ncbi-blast-2.17.0+/bin \
  bash build_datasets.sh --download-only $ROOT/datasets large   # login node, ~14 GB
sbatch build_datasets.sbatch                                     # derive + makeblastdb
```

The large build needs about 14 GB of downloads and roughly 35-40 GB on disk once
decompressed and partitioned. Because the large tier contains the small tier
under the same paths, `cd $ROOT/datasets && sha256sum -c
.../expected_small.sha256` checks that Anvil built the same small inputs as the
workstation.
