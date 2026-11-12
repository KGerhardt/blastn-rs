# Database sequence filters: plan

**Status (2026-11-11, later):** steps 1–3 and 6 done (`seqdb::IdFilter`, `SeqDb::apply_filter`); e2e `flt/` 92/92. Two warts registered in decisions.md: approximate lengths in filtered statistics, and `gi|` entries dropped from v5 seqidlists. A missing list file is a departure (stock: uncaught exception, exit 255). Step 4 done for `GILIST`/`SEQIDLIST` (scoped to the alias's sequences, combined with a command-line list; `SeqDb::open_filtered` + `apply_filters`); `TILIST`, `TAXIDLIST`, `OIDLIST`, `MIN_SEQ_LENGTH` still refused. Departure: a seqidlist alias beside a database without accession indexes works in blast-rs; stock fails ("Database memory map file error", exit 3). Step 5 done (2026-11-11): `-taxids`, `-taxidlist`, negatives, `-no_taxid_expansion`, in `src/dbfilter.rs` (with the id lists, moved out of seqdb.rs: labelling features kept apart from the search core, per the user); expansion via rusqlite (bundled SQLite) with BLAST's recursive query; a positive list matching nothing is a database error (exit 2); v4 databases refused. Wart: missing taxonomy database drops every taxid.

Written 2026-11-11 from stock blastn 2.17.0 runs on `db16S/16S_ribosomal_RNA`
(v5, `-parse_seqids`, multi-defline OIDs). Completion audit item 9.

## Observed rules (stock, verified)

**Filters work on deflines, not OIDs.** A list keeps or drops each
definition line of a sequence; a sequence is searched when at least one
defline remains, and every id, title and taxonomy column then shows only the
remaining deflines.

- OID with deflines `NR_074334.1`, `NR_118873.1`, `NR_119237.1`:
  - `-seqidlist [NR_118873.1]`: hit reported as `gi|645322035|ref|NR_118873.1|`
    (sseqid, saccver, sgi, sall\*, stitle, salltitles all from that defline);
  - `-negative_seqidlist [NR_118873.1]`: hit kept, sall\* lists the other two;
  - `-negative_seqidlist` of all three: the sequence is not searched;
  - `-gilist [645322503]`: reported as `NR_119237.1`.
- **Statistics use the filtered set.** With a 2-entry `-seqidlist`, the
  effective search space drops from 1,849,197,892 to 173,637 (the filtered
  total length and count go into the length adjustment and search space),
  while BLAST's own report footer still prints the full database totals.
  blast-rs's `Totals::used_*` already carry this for alias-file masks.

**`-seqidlist` matching:**
- accession without version matches any version (`NR_043861` → `.1`);
  with a version it must match (`NR_043861.2` matches nothing);
- case-insensitive (`nr_043861.1` matches);
- typed FASTA ids work (`ref|NR_043861.1|`);
- a bare number matches nothing (it is not a gi);
- `gi|343198840` in a seqidlist **disables filtering** (all hits returned):
  `s_ProcessSeqIDsForV5` drops gi entries and an emptied list filters
  nothing. Registered as a wart.
- the filtered totals are scanned with **approximate lengths**
  (`GetSeqLengthApprox`); registered as a wart.

**List files:**
- text: one id per line;
- binary gilist (`blastdb_aliastool -gi_file_out`): `ff ff ff ff`, count
  (BE u32), sorted gis (BE u32);
- binary seqidlist (`-seqid_file_out`): header (`00 52 …`, count, source
  file name, date), then entries — format to be read from
  `seqidlist_reader.cpp`;
- an empty file is a database error (exit 2): "Failed to map seqidlist
  file" / "Specified file is empty."
- stock prints a performance warning for text seqidlists (stderr only).

## Implementation plan

1. `seqdb`: a `DeflineFilter` (positive and negative id sets: gis, and
   accessions with or without version, normalised to upper case) applied when
   the database is opened: per OID, the kept defline indices; `included(oid)`
   = at least one kept; `totals()` over included OIDs; `deflines(oid)`
   returns only the kept ones (so `tabular::SubjectInfo` needs no change).
   Matching walks every OID's deflines once (no LMDB/ISAM lookup yet; exact,
   O(database) at open).
2. List readers: text and binary gilist, text and binary seqidlist.
3. Front end: lift `-gilist -seqidlist -negative_gilist -negative_seqidlist`
   from NOT_PORTED_EARLY; the BLAST rules on combining them (one list kind at
   a time; `-subject` refuses them).
4. Alias-file keys (`GILIST`, `SEQIDLIST`, `TILIST`, `TAXIDLIST`, `OIDLIST`,
   `MIN_SEQ_LENGTH`) next, with the same mechanism.
5. Taxonomy filters (`-taxids`, `-taxidlist`, negatives) need taxid
   expansion through `taxonomy4blast.sqlite3` (descendants) unless
   `-no_taxid_expansion`; reading SQLite needs a decision (a crate, or a
   minimal reader of that one table).
6. Gate: e2e cases on db16S (positive/negative × gi/seqid × text/binary ×
   multi-defline OIDs × tasks), comparing all id/title/taxonomy columns and
   e-values.
