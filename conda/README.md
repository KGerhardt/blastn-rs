# Conda recipe

`blastn-rs/` is the bioconda recipe: one package with the programs
(`blastn-rs`, `rmblastn-rs`, `makeblastdb-rs`, `blastres`, `alnconvert`) and
the `blast_rs` Python module. The stock names are left to the `blast` and
`rmblast` packages so both can share an environment. ULTRA is built in;
tantan (GPL-3) is not.

## Local test build

From the repository root:

```sh
BLAST_RS_SRC=$PWD CPU_COUNT=4 conda build conda/blastn-rs \
    -m conda/local_build_config.yaml -c conda-forge -c bioconda \
    --croot ~/conda-bld --no-anaconda-upload
```

`BLAST_RS_SRC` builds the checkout instead of the release tarball.

## Submitting to bioconda

1. Tag the release (`v0.1.0`) on the public repository.
2. Fill in the tarball's `sha256` in `meta.yaml`
   (`curl -L <url> | sha256sum`).
3. Copy `blastn-rs/` to `recipes/blastn-rs/` in a fork of
   bioconda/bioconda-recipes and open a pull request (the `BLAST_RS_SRC`
   branch is inert there).
