# Plan: queries read from a BLAST database

Status: agreed 2026-12-12; steps 1-4 done; branch `repeatmodeler-blastdb`. Merging waits
until the improvements are done.

## Why

RepeatModeler builds each all-vs-other search batch by running
`blastdbcmd -entry "gi|N"` once per sequence, appending the FASTA to a
file, then running rmblastn with that file as `-query` against the same
database. Every hand-off is text through a file between processes: decode
to letters, write, parse back. blast-rs already reads databases quickly
(the ISAM lookups, `seqread::IupacReader`), so any engine can take its
queries from a database directly.

## Steps

1. **RepeatModeler batching patch** (`contrib/repeatmodeler/`). One
   `blastdbcmd -entry_batch` per batch instead of one process per
   sequence. Works with NCBI's tools and ours, and the batch FASTA is
   byte-identical. It's a baseline for step 4.

2. **`db/fetch`: database selections.** A selection is a database plus
   items, each an id with an optional range and strand, in blastdbcmd's
   grammar (`-entry` lists, `-entry_batch` lines). It resolves ids with
   blastdbcmd 2.17's lookup rules (moved out of `db/blastdbcmd/lookup.rs`)
   and yields each item as:
   - the FASTA header blastdbcmd prints (`>` dropped: the query title),
   - the letters, through `IupacReader`.
   `blastdbcmd` becomes a printer over it. Check: the 1,880-case comparison
   against NCBI blastdbcmd is unchanged.

3. **Database query sources in the engines.** A query source is a FASTA
   file or a selection, which yields `QueryRecord`s with the titles and
   residues the FASTA path would give. New options in blastn and rmblastn,
   hyphenated as blast-rs extensions:
   - `-query-db DB`: the database to take queries from,
   - `-query-entries LIST`: comma-separated ids, as `blastdbcmd -entry`,
   - `-query-batch FILE`: lines as `blastdbcmd -entry_batch` (`-` reads stdin).

   `-query-db` excludes `-query` and `-query_loc`, and needs one of the
   other two. Ids with no sequence are skipped and reported on stderr in
   blastdbcmd's words; an -entries list with none found is an error.
   The selection is rendered in memory as the FASTA blastdbcmd prints and
   read by the engine's own FASTA reader (blastn's and rmblastn's differ),
   so results equal the file path's by construction; like standard input,
   it is read whole and not split across -procs workers. The API (`rmblastn::call` family) gains a variant that takes
   a selection. Check: for many batches, results from `-query-db` equal
   those from `-query` on the FASTA blastdbcmd writes, byte for byte, for
   both blastn and rmblastn.

4. **RepeatModeler patch, database queries.** `runAllvsOtherMatrixRow`
   passes `-query-db <sample>.masked -query-batch <entries>` to rmblastn,
   with no blastdbcmd call and no batch FASTA. It needs blast-rs's rmblastn,
   so it applies only when RMBLAST_DIR holds blast-rs tools. Check:
   identical rmblastn output per batch, and a full RepeatModeler run giving
   the same families as with step 1.

## Later, optional

- Decode packed bases straight to the engine's blastna, skipping the
  letters.
- Share one open database when the query and subject databases are the
  same, as in RepeatModeler.
- Selections restricting subjects, as a general id-list replacement.
- Static, non-PIE builds of the tools pipelines start per item (see
  architecture.md, "Static builds").
