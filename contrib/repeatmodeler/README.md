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

See docs/plan-query-from-db.md for the next step: rmblastn reading the
queries from the database, with no blastdbcmd call and no batch file.
