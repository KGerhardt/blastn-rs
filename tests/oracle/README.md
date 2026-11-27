# tests/oracle: BLAST as the reference

- `check_cli.sh <run> <out.tsv>`: every captured RepeatMasker rmblastn call of
  a run (`gator_slice` 106, `alu_chr21_1M` 216, `contigs_chr21_400x5k` 324)
  replayed through blast-rs's rmblastn and compared byte for byte with the
  captured output. It runs from `$BLASTN_RS_TESTDATA/oracle/blastprof/`
  (or `ORACLE`), writes its temporary files with `mktemp`, and finds the
  binary through `BLAST_RS_BIN`.
- `instrument_*.py`: the patches that turn BLAST 2.17's source into the
  instrumented oracles (`blastn.digest`, `rmblastn.digest`, in
  `$BLASTN_RS_TESTDATA/tools/rmblast-src/`): each inserts digest lines (`O` options,
  `D` totals, `S` subjects, `K` chunks, `P/E/EP/G` parameters, seeds,
  ungapped and gapped stages, traceback) at the matching place. To rebuild an oracle: apply them to a BLAST 2.17
  source tree, build, then relink the app in `ReleaseMT/build/app/blast`
  with `make -f ../../Makefile.app.tmpl srcdir=<src>/app/blast TMPL=blastn`
  (after core edits, run make in `algo/blast/api` too: core objects are
  copied into libxblast.a).
- `ka_oracle/ka.c`: the C harness for Karlin–Altschul values
  (`$BLASTN_RS_TESTDATA/build/ka_harness/ka`), used by `tests/gates/ka.py`.

## External reference data: `BLASTN_RS_TESTDATA`

The gates, benchmarks and oracle scripts, the dev binaries `callcheck` and
`callmany`, and a few Rust tests read reference material that is not in
the repository. `BLASTN_RS_TESTDATA` names its root directory. Scripts stop
with a message when it is unset; Rust tests that need it are skipped.
Individual paths can still be overridden through the variables each script
lists (`CORPUS`, `ORACLE`, `BLAST_RS_BIN`, ...). Layout below the root:

- `tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/`: stock NCBI BLAST 2.17.0
- `tools/rmblast-2.17.1/bin/`: RMBlast 2.17.1
- `tools/rmblast-src/`: instrumented builds (`blastn.digest`,
  `rmblastn.digest`)
- `tools/maskers/`: reference masker binaries (`mask.py`)
- `build/`: blast-rs build targets (`blast_rs-target`, `blast_rs-target-fx`),
  `blastrs-warts.sh` (blast-rs blastn with `-warts-and-all`), and
  `ka_harness/ka` (built from `ka_oracle/ka.c`)
- `src/RepeatMasker/`: a RepeatMasker install; `Matrices/ncbi/nt` (used as
  BLASTMAT) and `Libraries/CONS-Dfam_4.0/` (rmblastn case databases)
- `blastn-corpus/`: the blastn test corpus (`tests/corpus/make_corpus.py`,
  `build_dbs.sh`, `build_m1_dbs.sh`; queries in `q/`, databases in `db/`,
  `db_m1/`, `db_amb/`, `db_alias/`, `db_big/`, `db16S/`)
- `corpus/`: source genomes for the corpus and masker gates
  (`A_chr21_2M.fa`, `gator_slice.fa`)
- `libs/edta_gator.fa`: a repeat library built into the corpus
- `runs/<run>/oracle/engine/`: captured RepeatMasker rmblastn calls
  (`rmblastn/*.meta`, `*.out.zst`, `blobs/`)
- `oracle/blastprof/`: directory the captured calls' `-db` paths are
  relative to
- `winmask-oracle/`: WindowMasker counts files
- `datasets/small/`: small benchmark databases (`athal`)
- `plan-prelim-data/`, `alnout/`: extra queries for `store.sh` and
  `pairwise.sh`
- work directories the scripts create: `scratch/`, `seed_scan_gate/`,
  `qlayer_gate/`, `blastn-conformance/`, `blastn-e2e-cache/`, `pairwise/`,
  `bench/`

In `tests/gates/cases/rmblastn_cases.tsv`, `{T}` stands for this root and
`{C}` for the corpus.
