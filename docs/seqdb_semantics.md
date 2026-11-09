# SeqDB semantics (BLAST 2.17): how a `-db` string becomes a database

Read from `objtools/blast/seqdb_reader/` (RMBlast 2.17.1 tree,
`~/rmfast-work/build/rmblast-instr/c++/src`) on 2026-11-09, with points marked
**[verified]** checked on toy databases with the built binaries. Basis for
M1 (database layer) of `blastn_plan.md`.

## Call path
- blastn trims leading and trailing spaces from `-db` (`NStr::TruncateSpaces`,
  `CBlastDatabaseArgs::ExtractAlgorithmOptions`) and passes the string to
  `CSearchDatabase` → `CSeqDB(name, eNucleotide)`.
- `CSeqDBImpl` builds, in order: the alias tree (`CSeqDBAliasFile`), the
  volume set, the LMDB set (v5), then the totals.

## 1. Splitting names; OID order
- **Splitting** (`SeqDB_SplitQuoted`):
  - Only space and `"` separate names. A tab stays inside a name, runs of
    spaces give no empty names, and `"…"` groups text with spaces.
  - Each name then has `/` and `\` turned into the OS separator.
  - Duplicates are kept at this point.
- **OID order is not command-line order.** All leaf volume paths go into a
  set and are sorted by `SeqDB_CompareVolume`: the base file name (no
  directory; a `.nal/.nin/.ndb`-style extension removed), then the full
  path. OIDs are assigned in that order. **[verified]** `-db "zeta alpha"`
  puts alpha first.
- **Duplicates:**
  - Volume paths are deduplicated, both per node and globally.
  - Alias nodes are **not** deduplicated, and the totals walkers visit every
    node.
  - `"a a"` with `a` a plain volume is the same as `"a"`.
  - With `a` an alias (any multi-volume database included), the OIDs are
    not repeated, but NSEQ, LENGTH and TITLE count twice. The title becomes
    `"T; T"` and the e-values change. **[verified]** The same happens for
    `"aliasX volY"` when aliasX includes volY.

## 2. Path resolution
- **Search path:** cwd, then `$BLASTDB`, then `.ncbirc` `[BLAST] BLASTDB`,
  each normalised (links followed) and split on `:`, empty parts dropped
  (`CSeqDBAtlas::GenerateSearchPath`, `s_SeqDB_TryPaths`).
- **Lookup:**
  - Each search-path entry is tried in order. An entry matches when
    `NAME.nal` **or** `NAME.nin` exists, and the first match wins.
  - An absolute name skips the search path.
  - An `index.alx` group alias file in the candidate directory is checked
    first.
- **Same directory:** `.nal` wins over `.nin`. **[verified]**
- **An alias whose DBLIST names itself** is the volume `NAME.nin` in the
  alias's own directory. **[verified]**
- **Names with an extension:**
  - Nothing is stripped. `-db zeta.nin` / `zeta.nal` / `zeta.nsq` fail
    with "No alias or index file found". **[verified]**
  - `./zeta` works.
  - `NAME.00` keeps its `.00`.
- **"Skip local"** is set only for top-level names that contain a `/`.
- **One DBLIST entry X of an alias in directory D**, tried in order:
  - (0) X has no directory and `basename(X) == basename(alias)`: the volume
    `D/X`.
  - (1) `D/X.nal` (or X itself if absolute), or `index.alx` has X: a
    sub-alias. A cycle is an error ("mutually recursive").
  - (2) Unless skip-local: `cwd/basename(X).nin` is the volume. This uses
    the base name only and runs **before** D, so a stray `cwd/NAME.00.nin`
    takes over a multi-volume database elsewhere.
  - (3) `D/X.nin`: the volume.
  - (4) X on the whole search path: `.nal` gives an alias, else `.nin` a
    volume.
  - (5) Otherwise an error ("Could not find volume or alias file").
- Symlinked directories are normalised, so they deduplicate.

## 3. Alias files
- **Syntax** (`x_ReadValues`):
  - Lines end at `\n` or `\r`.
  - Only leading spaces are skipped (not tabs). A `#` as the first
    character after them makes a comment.
  - The key runs up to the first space or tab. The value is the rest,
    trimmed, with inner tabs turned into spaces. A key alone stores `""`.
  - A repeated key keeps the last value. Keys are case-sensitive.
  - An empty DBLIST is an error.
- **Totals walker** (`WalkNodes`): a node that has the key contributes its
  value and is not descended into. Otherwise its sub-aliases (DBLIST order)
  and then its own volumes contribute. Siblings add up; an outer value
  overrides everything below it. **[verified]**
- **TITLE:**
  - The node's TITLE, or each volume's `.nin` title, joined with `"; "`.
    Empty titles are skipped, repeats are kept, and sub-aliases come before
    direct volumes.
  - `GetTitle` cuts at the first NUL.
- **NSEQ / LENGTH:** override `GetNumSeqs` / `GetTotalLength`. Without
  them, the volumes' counts and lengths. They don't change which OIDs are
  searched.
- **STATS_NSEQ / STATS_TOTLEN:** `GetNumSeqsStats` / `GetTotalLengthStats`.
  Volumes contribute 0, so these are 0 unless an alias sets them.
- **MIN_SEQ_LENGTH:** the minimum length. The volume minimum is always 0,
  so without the key the search uses `BLAST_SEQSRC_MINLENGTH` = 10.
- **MAX_SEQ_LENGTH:** unused. The maximum comes from the volumes' `.nin`.
- **FIRST_OID / LAST_OID:**
  - 1-based and inclusive, in the **global** OID space.
  - Combined (AND) with the node's other filters.
  - The totals are **not** rescanned. **[verified]**
- **OIDLIST / GILIST / TILIST / SEQIDLIST / TAXIDLIST:** filters, with file
  names relative to the alias directory. MEMB_BIT and MASKLIST don't remove
  OIDs.
- **Combining masks:** a node's mask is the union of its children's, AND
  its own filters. Filters apply only when the node's DBLIST is non-empty.
- **Totals rescan:**
  - Triggered by a list filter (GILIST, TILIST, SEQIDLIST, TAXIDLIST,
    OIDLIST) in a node that doesn't also set both NSEQ and LENGTH, or by a
    user `-gilist`, `-seqidlist`, `-taxids` and the like.
  - The rescan sets NumSeqs to the count of included OIDs, and TotalLength
    and the max/min to the sum, max and min of **approximate** lengths,
    `(seq_bytes - 1) * 4 + (oid & 3)` (`GetSeqLengthApprox`).
  - STATS_* still come from the walkers.

## 4. Multi-volume databases
- makeblastdb `-max_file_sz` writes `NAME.00…`, a `NAME.nal` (comment
  lines, `TITLE`, `DBLIST NAME.00 NAME.01 …`) and one shared
  `.ndb/.njs/.not/.ntf/.nto`.
- Volume order is a string sort, so more than 100 volumes would sort out
  of order (untested).
- v5: volumes that share an `.ndb` are matched against its volume list.
  Opening a subset (`-db NAME.01`) adjusts the OID offsets.

## 5. Version 5
- The `.nin` adds a volume number and the LMDB file name.
- The **`.ndb` is required** to open a v5 database ("File …ndb not
  found"). **[verified]**
- `.nos/.not/.ntf/.nto/.njs` are not needed. **[verified]**
- `.nhr` / `.nsq` are opened lazily.
- Mixing v4 and v5 volumes is an error.

## 6. Titles and the maximum length
- outfmt 7's `# Database:` line is the trimmed `-db` string, not a title.
  **[verified]**
- `stitle` is the subject's defline title.
- The database title appears only in the pairwise and XML headers, which
  open one CSeqDB per `-db` token.
- **Max length:** the maximum of the volumes' `.nin` values (alias filters
  don't lower it), or the approximate maximum after a rescan. Greedy
  (megablast) alignment uses it: `max_d = MIN(1000, MIN(maxlen, 5e6)/2 + 1)`.

## 7. What the search reads (`seqsrc_seqdb.cpp`, `blast_setup.c`)
- **seqsrc:**
  - `TotLen` = `GetTotalLength`; `NumSeqs` = `GetNumSeqs`.
  - `TotLenStats` / `NumSeqsStats` = the STATS_* values.
  - `AvgSeqLen` = `TotalLength / max(1, NumSeqs)`, non-stats.
  - `Max` / `Min` = max length / min length.
- **E-values** (`BLAST_GetSubjectTotals`, `BLAST_CalcEffLengths`):
  - total length = `TotLenStats` if > 0, else `TotLen`;
  - only if that is > 0: number of sequences = `NumSeqsStats` if > 0, else
    `NumSeqs`.
  - `-dbsize` overrides the database length; `-searchsp` overrides the
    search space.
  - blastn: `min_subject_length` = total / count (the stats values) goes to
    the hit-saving parameters.
- **Non-stats values used elsewhere:**
  - The average subject length sets the ungapped cutoff when the search is
    ungapped or uses matrix-only scoring (rmblastn), and the sum-statistics
    cutoffs.
  - `NumSeqs` sets the database iterator's chunk size.
- `GetNumSeqs` is an `int`; lengths are 64-bit.

## Edge cases for the gate
1. `-db "b a"`: OIDs in base-name order; the title in command-line order.
2. `-db "x x"` with x an alias or multi-volume database: counts and title
   doubled, OIDs not. `"aliasX volY"` with aliasX including volY.
3. `X.nal` and `X.nin` in one directory; `X.nin` in cwd vs `X.nal` in
   `$BLASTDB` (cwd wins).
4. An alias in D with `DBLIST v` while cwd has `v.nin` (cwd wins), versus
   `-db D/alias`.
5. An alias that lists its own name.
6. Absolute and relative paths in DBLIST; `\` in paths; a quoted name with
   a space; a name with a tab; double spaces.
7. `-db name.nin` (error); `./name` (works).
8. NSEQ/LENGTH vs STATS_* precedence; nested override vs sibling sums;
   `TITLE` with no value.
9. FIRST_OID / LAST_OID in a sub-alias of a multi-name list.
10. List filters with and without NSEQ + LENGTH in the same node (the
    approximate-length rescan changes e-values).
11. CRLF alias files, `#` after tabs, repeated keys.
12. A v5 database without its `.ndb` (error) or without `.not/.ntf/.nto/.nos`
    (fine); v4 and v5 mixed (error); a subset of a v5 multi-volume
    database's volumes.
13. Megablast with a max length below 2000 (greedy `max_d`).
14. A volume title containing a NUL; a volume with an empty title.
