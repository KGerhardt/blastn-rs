# tests/oracle: BLAST as the reference

- `check_cli.sh <run> <out.tsv>`: every captured RepeatMasker rmblastn call of
  a run (`gator_slice` 106, `alu_chr21_1M` 216, `contigs_chr21_400x5k` 324)
  replayed through blast-rs's rmblastn and compared byte for byte with the
  captured output. (Copied from `~/rmfast-work/oracle/blastprof/`, which
  stays until removed; this copy changes into that directory itself,
  writes its temporary files with `mktemp`, and finds the binary through
  `BLAST_RS_BIN`. Unlike the original it also folds stderr onto one line in
  the report.)
- `instrument_*.py`: the patches that turn BLAST 2.17's source into the
  instrumented oracles (`blastn.digest`, `rmblastn.digest`, in
  `~/rmfast-work/tools/rmblast-src/`): each inserts digest lines (`O` options,
  `D` totals, `S` subjects, `K` chunks, `P/E/EP/G` parameters, seeds,
  ungapped and gapped stages, traceback) at the matching place. Copied from
  `~/rmfast-work/build/`. To rebuild an oracle: apply them to a BLAST 2.17
  source tree, build, then relink the app in `ReleaseMT/build/app/blast`
  with `make -f ../../Makefile.app.tmpl srcdir=<src>/app/blast TMPL=blastn`
  (after core edits, run make in `algo/blast/api` too: core objects are
  copied into libxblast.a).
- `ka_oracle/ka.c`: the C harness for Karlin–Altschul values
  (`~/rmfast-work/build/ka_harness/ka`), used by `tests/gates/ka.py`.
