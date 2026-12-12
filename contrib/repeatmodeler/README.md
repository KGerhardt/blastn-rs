# RepeatModeler patches

## batch-blastdbcmd.patch

`runAllvsOtherMatrixRow` built each all-vs-other query batch by running
`blastdbcmd -entry "gi|N"` once per sequence. The patch writes the batch's
ids to `batch-N.entries` and makes one `blastdbcmd -entry_batch` call, which
gives the same `batch-N.fa` byte for byte. The round cleanup also removes the
`.entries` files.

Works with NCBI's blastdbcmd and blast-rs's. Applies to RepeatModeler 2.0.6
(as installed by conda) and to current master (with offset):

    cd /path/to/RepeatModeler && patch -p1 < batch-blastdbcmd.patch

Measured on 5,000 sequences in batches of 500 (10 batches):

| blastdbcmd          | per-sequence calls | patched |
|---------------------|-------------------:|--------:|
| NCBI 2.17           | 181.9 s            | 0.42 s  |
| blast-rs (static)   | 6.0 s              | 0.022 s |

## query-from-db.patch

Use instead of `batch-blastdbcmd.patch` (it includes it). When the
`rmblastn` in `RMBLAST_DIR` is blast-rs's (its `-version` says
`blast_rs`), each all-vs-other batch is searched with

    rmblastn ... -query-db <sample>.masked -query-batch batch-N.entries

so the queries are read from the sample database itself: no blastdbcmd
call and no batch FASTA. With NCBI's rmblastn it falls back to the single
`blastdbcmd -entry_batch` call of `batch-blastdbcmd.patch`.

RepeatMasker's `NCBIBlastSearchEngine` always passes its query file as
`-query`. Rather than patch RepeatMasker too, RepeatModeler hands it the
entries file and, for that one search, wraps `getParameters` to replace
`-query <entries>` with the two options above.

Applies to RepeatModeler 2.0.6 and current master:

    cd /path/to/RepeatModeler && patch -p1 < query-from-db.patch
