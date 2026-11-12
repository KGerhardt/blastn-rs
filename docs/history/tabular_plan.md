# M7 plan: complete tabular output (`-outfmt 6` / `7`) for blastn

Written 2026-11-11 by a planning agent (read-only).

**Status (2026-11-11, later):** steps 1–8 and 10 done in `src/blastn/tabular.rs` (taxdb reader `seqdb::TaxDb`): conformance.sh 445 identical + 4 registered departures of 449 (stdout identical in all), e2e `tab/` 117/117 (every column, `-outfmt 7`, taxonomy with and without taxdb, delimiters, column lists). W1 and W2 registered as warts. The taxdb search's end-of-record quirk (§ seqdbtax.cpp) cannot fire (proved over the 2.3 M-entry 16S taxdb). Plus blast-rs's `cigar` / `cigar_eqx` columns (decisions.md). Step 9 (`-parse_deflines`) done, partially as decided (typed ids and bare RefSeq accessions; other bare accessions, id ranges and duplicate ids refused): e2e `tab/pd/` 32/32; W3 registered. M7 complete. This builds on `docs/spec/traceback_output.md` §3 ("TO §3.x"), whose verified tables still hold. **[verified]** = run with stock 2.17.0.

Databases used:
- `db16S/16S_ribosomal_RNA`: gis, taxids, 324 multi-defline OIDs, `taxdb.bti/.btd` alongside;
- `db_m1/ids_ps`, `db_m1/ids2_ps`: parse_seqids, every Seq-id type;
- `db/viral`: a plain database.

Sources under `~/rmfast-work/build/rmblast-instr/c++/`:
- `src/objtools/align_format/{tabular.cpp, align_format_util.cpp, showdefline.cpp, format_flags.cpp}`;
- `src/algo/blast/format/{blast_format.cpp, blastfmtutil.cpp}`;
- `src/objtools/readers/fasta_reader_utils.cpp`;
- `include/util/{range.hpp, range_coll.hpp}`;
- `src/objtools/alnmgr/alnmap.cpp`.

## 1. Rules

### 1.1 Command line
- **`-outfmt` parsing** (`CFormattingArgs::ParseFormattingString`) is ported in `frontend.rs parse_outfmt`.
  - The first space splits the number from the spec.
  - A spec starting with `delim` takes its first token. The delimiter is everything after the first `=`, and every copy of that token is removed from the spec.
  - **Delimiters [verified]:**
    - `delim=,` → `q1,s1`;
    - `delim=` → tab;
    - `delim=,,` → `,,`;
    - `delim=a=b` → `a=b`;
    - `delimX=,` → `,`;
    - `delim=\t` → the two literal characters;
    - `6 qseqid delim=, sseqid`: the non-first `delim` is an unknown column, ignored; the tab stays.
  - **Errors:**
    - `6 delim` → "Delimiter format is invalid. Valid format is delim=<delimiter value>".
    - `6x` → "'6x' is not a valid output format".
  - With `7`, only data rows use the delimiter; `# Fields:` always joins with `", "`.
- **Column list** (`x_SetFieldsToShow`, tabular.cpp:70):
  - split on single spaces; empty tokens are ignored;
  - `std` inserts the 12 defaults;
  - `-name` removes a column;
  - duplicates are not added again;
  - unknown names are ignored silently (wrong case, `-std`, tokens with a tab, RMBlast columns in stock);
  - an empty result means `std`.
  - **[verified]:**
    - `6 qseqid<TAB>sseqid` → std;
    - `6 -qseqid` → std;
    - `6 std -std` → std;
    - `7 sseqid -qseqid` → `sseqid`;
    - `6  qseqid   sseqid ` → 2 columns.
- **Specifiers:** stock blastn accepts 50:
  - the 34 alignment/id columns of TO §3.3;
  - 10 taxonomy columns;
  - `stitle salltitles sstrand qcovs qcovhsp qcovus`.

  RMBlast adds 8 (`kdiv cpg_kdiv cpg_sites transi transv perc_sub perc_query_gap perc_db_gap`). Stock ignores them; keep them for `Program::Rmblastn` only.
- **`-show_gis`** has no effect on 6/7 **[verified]** (qseqid, qacc, qgi identical). blast-rs refuses it today; accept it as a no-op.
- **`-parse_deflines`** changes query ids, `# Query:`, `Query_N` numbering and `-subject` ids (§1.7). blast-rs accepts it and **ignores it silently**: refuse it now, implement later.
- **Formats 10, 17, 20** are refused as NotPorted. CSV (10/20) is cheap afterwards (adds `NStr::Quote` on taxonomy-name columns).

### 1.2 Columns: `# Fields` labels and values
Labels are from `PrintFieldNames` (tabular.cpp:1336); value rules as in TO §3.3. Corrections and additions:
- **Label quirk:** `scomname` is labelled `subject com names` (plural, like `scomnames`).
- **Other taxonomy labels:** `subject tax id`, `subject sci name`, `subject blast name`, `subject super kingdom`, `subject tax ids`, `subject sci names`, `subject com names`, `subject blast names`, `subject super kingdoms`.
- **RMBlast labels:** `kimura divergence`, `kimura cpg adjusted`, `cpg sites`, `transitions`, `transversions`, `perc. substitution`, `perc. query gaps`, `perc. db gaps`.
- **`slen`** is always the full subject length; for `-subject`, `Subject.full_len`, not `Target::len` (the searched range).
- **`qlen`** is the `-query_loc` **argument** length (`to-from+1`) whenever `-query_loc` is given, even past the query end; otherwise the record length.
- **`positive`** = nident.
- **`ppos`** is `%.2f` and **`pident`** `%.3f` of `x/length*100`, giving `0` if length is 0.
- **Frames:** `frames` is `1/1` or `1/-1`; `qframe` is always 1; `sframe` is −1 iff sstart > send; `sstrand` is `plus`/`minus`.

### 1.3 Per-row computation (`SetFields`, tabular.cpp:749)
- Only requested fields are filled, but values don't depend on the other columns, with one exception: the source of nident.
  - With none of `qseq sseq positive ppos btop` requested, `nident`, `pident` and `mismatch` use the core `num_ident`.
  - Otherwise identities are recounted from the aligned strings (`m_QuerySeq[i]==m_SubjectSeq[i]`).
  - For blastn both agree **[verified]**:
    - N vs N counts as an identity in both (`126 0 100.000` with and without `btop`);
    - N vs R is a mismatch in both (`121 5 96.032`, btop `60NRNRNRNRNR61`).
  - Use one implementation, with a `debug_assert` that they agree.
- `mismatch = length - nident - gaps`.
- `gaps`/`gapopen` come from `GetAlignLengths` per row. A run of query-gap columns and a run of subject-gap columns are separate openings even when adjacent (TO §3.3). Count **runs of columns**, merging adjacent same-type edit operations.

### 1.4 Number formatting
`output.rs tabular_evalue`/`tabular_bit_score` already implement TO §3.4.
- **E-value bands [verified]:**
  - sci: `3.39e-94`;
  - `%4.3lf`: `0.002`, `0.021`, `0.074`;
  - `%3.2lf` (trailing zero kept): `0.26`, `0.42`, `0.90`;
  - `%2.1lf`: `1.7`, `6.6`;
  - `%2.0lf`: `26`, `102`, `405`;
  - `0.0` below 1e-180.
- **Bit scores [verified]:** `233`, `212`, `53.6`, `13.9`.
- `CTOOLKIT_COMPATIBLE` (read in `GetScoreString`) has no effect on stock's output **[verified]**; ignore it.
- **pident [verified]:** `96.875`, `73.529`, `100.000`. **ppos:** `96.88`, `100.00`.
- `qcovs`, `qcovus`, `qcovhsp` print as integers, or `N/A` when negative or unset.

### 1.5 Aligned strings, btop, orientation
- **Orientation:** the query is shown on its plus strand. For a minus-strand HSP the Dense-seg is reversed: `qseq` is the query plus strand, `sseq` the reverse complement of the subject. IUPAC complements: R↔Y, K↔M, B↔V, D↔H; W, S, N unchanged.
- **Letters are upper case** even for lower-case input and with `-lcase_masking` **[verified]**.
- **Masked regions** (DUST or lower case) show their real letters, never N.
- **Subjects show their true ambiguity codes** (`R`, and `Y` on a minus row) **[verified]**.
- **btop:** identical columns add to a running count. A differing or gap column flushes the count, then writes the query letter followed by the subject letter. **[verified]:**
  - `10CR4NG44T-T-66`: two query letters against subject gaps, written `T-`;
  - `6C-3NC8GA-T-C8...`: a minus-strand row.
- **Coordinates:** qstart/qend on the plus strand; minus HSPs have sstart > send; coordinates are in full-sequence terms under `-query_loc`/`-subject_loc`. The current `std_row` logic is correct.

### 1.6 Query ids and titles
- **Reader title** (`CFastaDeflineReader::ParseDefline`, fasta_reader_utils.cpp:147; not yet in blast-rs):
  - skip leading `isspace` after `>`;
  - without id parsing, the title runs **up to the first byte < 0x20**;
  - with `-parse_deflines`, the id is the leading run of bytes > 0x20, and the title starts after the following whitespace and also stops at the first control byte.
  - **[verified] (default mode):**
    - `>a b\tc d e` → `# Query: a b`, qseqid `a`;
    - `>a\tb\tc d` → `a`;
    - `>\tlead tab` → `lead tab`;
    - `>x  y` → `x  y`.
  - `QueryRecord::id()` splits on any whitespace. That matches for tabs but not for other control bytes (`>a\x01b c`). Derive the title once (queries and `-subject`), then take the first `' '`-separated token.
- **Default mode:**
  - qseqid, qacc and qaccver are the first token, or `Query_N` for an empty title. N counts every record, including empty and dropped ones.
  - qgi is `0`.
  - Examples in TO §3.5 **[re-verified]**: `gi|555|gb|AB123.1|`, `lcl|abc`, `abc.`, `gnl|db|tag`, `emb|X1|NAME`; `Subject_9` stays.
- **`-parse_deflines`** needs a FASTA Seq-id parser. **[verified]:**
  - `NM_000001.2` → qseqid `ref|NM_000001.2|`, qacc `NM_000001`;
  - `AB123456` → `dbj|AB123456|`. Bare accessions are typed by `CSeq_id::IdentifyAccession`, which needs `src/objects/seqloc/accguide2.inc` (about 25k lines);
  - `12345` → local `12345`; `a|b` → local `a|b`;
  - `gi|9|ref|NC_1.1|x` → qseqid `gi|9|ref|NC_1.1|x`, qacc `NC_1`, qgi `9`;
  - `gnl|db|tag` → qacc `db:tag`;
  - `lcl|12` → `12`;
  - `q1:10-50` → `Query_1` (`ParseRange` strips the range; the record gets a generated id);
  - `Query_N` counts **only records without a usable id** (an empty second record is `Query_1`);
  - duplicate ids resolve to the first record (`query_layer.md`).
- **qseqid/qacc/qgi printing:** `s_GetSeqIdListString` (TO §3.5); `"Unknown"` whenever the string would be empty.

### 1.7 Subject ids, titles, lengths
TO §3.5 (a)–(c) stands. New:
- **parse_seqids DB [verified]:**

  | Defline id | Prints |
  |---|---|
  | `gb\|AB000002\|` | sacc and saccver `AB000002` |
  | `sp\|P12345.2\|PROT_HUMAN` | `P12345` |
  | `pir\|\|S00001` | `S00001` |
  | `prf\|\|1234567A` | `1234567A` |
  | `pdb\|1ABC\|A` | `1ABC_A` |
  | `pdb\|2XYZ\|BB` | `2XYZ_BB` |
  | `pat\|US\|1234567\|8` | `US1234567_8` |
  | `bbs\|1234` | `1234` |
  | `gnl\|MYDB\|42` | `MYDB:42` |
  | `lcl\|99` | sseqid `99` |
  | `gi\|123456` | sseqid `gi\|123456`, sacc `123456` |

  - **Multi-defline with the gi on a later defline** (`gb|AB100001.1| first title` ^A `ref|NM_100001.1| second title` ^A `gi|444 third`):
    - sseqid `gi|444`; sacc and saccver `444`; sgi `444`;
    - sallseqid `gb|AB100001.1|;ref|NM_100001.1|;gi|444`;
    - sallacc `AB100001;NM_100001;444`; sallgi `0;0;444`;
    - stitle `first title`; salltitles `first title<>second title<>third`.
  - **Deflines without titles** give `N/A<>N/A<>no title variety` and stitle `N/A`.
  - **16S multi-defline:** sallseqid `gi|444303911|ref|NR_074334.1|;gi|645322035|ref|NR_118873.1|;gi|645322503|ref|NR_119237.1|`, sallgi `444303911;645322035;645322503`.
- **The `lcl|Subject_` rule** (`CShowBlastDefline::GetSeqIdList`, showdefline.cpp:213):
  - a subject id whose FASTA form contains `gnl|BL_ORD_ID` **or `lcl|Subject_`** is replaced by the first token of `CDeflineGenerator().GenerateDefline(bh)` (the cleaned title);
  - applies to sseqid, sacc, saccver, sgi and the DB sall* columns. For `-subject`, the sall* columns skip it.
- **`-subject` [verified]:**
  - Default mode keeps the first title token uncleaned: `TPA:`, `x..`, `gi|111|ref|NC_000111.2|` with sgi `0`.
  - An empty title gives `Subject_N`, N = record index. `>Subject_77 foo` gives `Subject_77`.
  - stitle and salltitles are `N/A`.
  - With `-parse_deflines`:
    - ids are parsed (`db:t1`, `loc9`, `NC_000111`/`111`);
    - an empty title gives `Subject_1` (id-less records only);
    - `>Subject_77 foo` gives **sseqid `foo` but sallseqid `Subject_77`** (W3).
- **`gim|` ids:** stock prints sseqid `Unknown`, then crashes in `x_PrintSubjectAccession`. Pick our own: the FASTA form `gim|91011`, label `91011`.
- **The GenBank-family type in `sseqid` depends on run history [verified]** (W4):
  - on `ids_ps`, OID 24 (`gi|222|gb|AB000004.1|`) alone prints `gi|222|gb|AB000004.1|`;
  - after OID 22 (`dbj|AB000003.1|`) it prints `gi|222|dbj|AB000004.1|`, while sallseqid stays `gb|`;
  - likely the object manager's shared Seq-id handles: same prefix and digit layout, first registered type wins.
- **Plain DB:** TO §3.5(a), using `clean_title` in `engine.rs`.

### 1.8 Coverage
- **qcovhsp** = the core `hsp_percent_coverage`: `100*(q.end-q.off)/L`, +0.5 when below 99, then cast to int. L is the clipped searched length.
- **qcovs** (`InsertSubjectScores`, blastfmtutil.cpp:572):
  - per run of rows with the same subject, sort the plus-strand query ranges by start and merge when they intersect;
  - `pct = 100*covered/Lf`, +0.5 when below 99, cast to int. Lf is the `-query_loc` argument length or the full record length;
  - the value is stored on the run's first row and reused.
- **qcovhsp vs qcovs with `-query_loc` past the end [verified]** (W2): a 600-base query with `-query_loc 501-800` gives `501 600 qlen=300 qcovs=33 qcovhsp=100 qcovus=33`.
- **qcovus** (`GetUniqSeqCoverage`, align_format_util.cpp:4838):
  - start with the first row's subject and query ranges;
  - per later row, take subject range S minus the covered subject collection:
    - nothing left → skip the row;
    - all of S left → add the row's query range and S;
    - otherwise, for each leftover piece [a,b], map a and b to alignment columns, then to query positions via `CAlnMap::GetSeqPosFromAlnPos(0, col)` (default `eNone`).
  - **That call returns −1 at a query-gap column.** The resulting `CRange<u32>(from=-1 → 0xFFFFFFFF, to)` is swapped by `s_FixMinusStrandRange` into a range with `ToOpen = 0`. It is then inserted into a `CRangeCollection` whose `std::lower_bound` (**binary search**) now sees an unsorted vector.
  - **Confirmed wart W1:** conformance case c0266 (blastn-short, 18-base query vs NC_005831.2) prints **qcovus 116** (> 100 and > qcovs 89) on 43 stock rows.
    - `-max_hsps 2/3/4/8` gives 44/89/105/116.
    - A Python port with u32 arithmetic and binary `lower_bound` reproduces 44/89/105/116 exactly; a linear search gives 89. Binary search is required for warts mode.
    - The correct value maps each leftover subject piece to the query residues aligned inside its column span (nearest residue inward), with proper interval sets. For c0266 at 2 HSPs that gives 67, not 44.
- qcovus is computed for every blastn task (`m_Program` = `blastn`; the header says `BLASTN` for megablast too).

### 1.9 Taxonomy columns (`x_SetTaxInfo`/`x_SetTaxInfoAll`, tabular.cpp:582/639)
- **staxid:** the first non-zero `taxid` among the deflines, else `N/A`.
- **staxids:** the set of every defline's `taxid` (**including 0 when the field is set**) plus `links`, in numeric order, joined by `;`. `N/A` if empty.
- **Names** come from `taxdb.bti`/`.btd`, found via `SeqDB_ResolveDbPath`: the current directory, `BLASTDB`, then `.ncbirc` BLASTDB (= `seqdb::search_path()`). The database's own directory is **not** searched **[verified]**.
  - `bti`: big-endian u32 magic `0x8739`, count, 4 reserved words, then (taxid, offset) pairs.
  - `btd`: records `sci\tcommon\tblast\tkingdom`, back to back.
  - `sblastname`/`sskingdom` treat `-` and `unclassified` as empty.
  - `sscinames` and `scomnames` follow taxid order; `sblastnames` and `sskingdoms` are sorted unique strings.
  - A failed lookup pushes `N/A` into the name lists only when `staxids` is also requested.
- **[verified]:**
  - 16S with taxdb: `224325  Archaeoglobus fulgidus DSM 4304 (sci = com)  euryarchaeotes  Archaea`, plurals likewise;
  - 16S without taxdb: staxid and staxids printed, all names `N/A`;
  - plain DB (taxid 0): staxid `N/A`, **staxids `0`**, names `N/A`;
  - `-subject`: everything `N/A`.
- **stderr warning without taxdb:** "Taxonomy name lookup from taxid requires installation of taxdb database with ftp://ftp.ncbi.nlm.nih.gov/blast/db/taxdb.tar.gz".
  - Printed **once per query** (formatter construction) and once more for the `-outfmt 7` footer.
  - Only when a **plural** name column is requested.

### 1.10 `-outfmt 7`
Per query:
```
# BLASTN 2.17.0+
# Query: <id+title>
# Database: <db>
# Fields: …              (only if ≥1 row)
# N hits found
```
After the last query: `# BLAST processed Q queries`. The rules in TO §3.8 stand. Additions **[verified]**:
- **`# Query:`** is `TruncateSpaces(GetSeqIdString(ids, believe) + " " + title)`.
  - Default mode doesn't believe local ids, so the line is the reader title. An empty title gives `# Query: ` (trailing space).
  - `-parse_deflines` mode uses `GetBareId(WorstRank)`: `NM_1.2`, `X1 desc`, `db:tag t`, `12 numeric`, `gi|77 gi only`, `Query_1`.
- **Dropped records:** a record dropped because `-query_loc` starts past its end gets **no block and is not counted** in Q, but its number is used up. The next empty-title record is `Query_4` with Q = 3.
- **Empty records:**
  - each gets a block with `# 0 hits found` and is counted;
  - the warning is "Warning: [blastn] Query_2: Sequence contains no data " (trailing space);
  - an empty file gives only `# BLAST processed 0 queries` (exit 0);
  - only-empty input stops with an engine error (exit 3).
- **`# Database:`** is the `-db` string, trimmed (`a b` stays verbatim). For `-subject`: `User specified sequence set (Input: <arg>)`.
- One block per query, even with many `-subject` records. N counts rows (HSPs).
- `outfmt 6` with no hits writes nothing.

## 2. What blast-rs has vs needs
**Has:**
- `TbHsp`: context, score, offsets, `num_ident`, edit script (one SUB op for ungapped), e-value, bit score.
- The final hit-list order.
- `QueryRecord`: n, raw defline, upper-case residues, range.
- `Target`: true-code blastna, `offset`, `saccver` rules, `SeqDb::deflines` (ids, titles, taxid, links).
- `defline.rs`: `fasta()`, `text_score` (= Score = WorstRank), `label_content`, `bare_id`, `worst_rank`.
- `output.rs`: e-value and bit-score formatting; aligned strings with complement inside `format_row`.
- Front end: `-outfmt` and delimiter parsing; `seqdb::search_path`.
- Stock conformance outputs: 450 cases × the 40 non-taxonomy columns, in `~/rmfast-work/blastn-conformance/a`.

**No engine change is needed.** Every column is a function of (`QueryRecord`, `Target`, `HitList`, options).

**Needs:**
1. A column model and parser, labels, and `-show_gis` accepted.
2. The reader-title rule for queries and `-subject` deflines.
3. A generic aligned-string, counts and btop builder; refactor `format_row` to use it.
4. Subject id info per OID:
   - the Seq-id lists (sseqid list, per-defline lists, titles, taxids);
   - the `lcl|Subject_`/BL_ORD_ID replacement;
   - `FindBestChoice(Score)`, `FindGi`, `GetSeqIdListString`, `"Unknown"`;
   - `Subject.full_len` for slen.
5. Coverage: the `-query_loc` argument length (`Resolved.query_loc`) next to the clipped length; qcovs; qcovus in both modes.
6. A taxdb reader.
7. outfmt 7 iteration over every non-dropped record, not only those with hits (`engine::run` returns only queries with hits; look records up by index).
8. `-parse_deflines`: a Seq-id string parser plus the accession guide, id-less numbering, duplicate ids. The largest piece.

## 3. Implementation order (each step gated)
1. **Front end:**
   - accept `-show_gis` for 6/7;
   - refuse `-parse_deflines` (NotPorted) until step 9;
   - `search()` stops refusing non-std column lists.

   Gate: `frontend.sh`, unit tests.
2. **`output::Column`** (50 + 8 RMBlast specifiers, name and label) and `parse_columns(tokens, rmblast)`. Unit tests from §1.1.
3. **Row core** in `output.rs`:
   - `aligned_strings(h, query_letters, subj_blastna, minus)`;
   - `align_counts` (run-merged openings);
   - `btop`;
   - re-express `format_row` on them (the rmblastn regression must stay identical).

   Gate: unit tests on the §1.5 rows; e2e with `6 qseq sseq btop nident mismatch gaps gapopen length pident positive ppos` on every e2e target kind.
4. **`output::TabularWriter`** (the bin calls it per query):
   - numeric, coordinate, strand and frame columns;
   - qlen, slen, qcovhsp, qcovs, sstrand;
   - the nident source rule with a debug assert.

   Gate: e2e with all 40 non-taxonomy columns minus ids on the grid.
5. **Ids and titles:**
   - `fasta::title(defline)`;
   - query default ids;
   - subject ids for plain DB, parse_seqids DB and `-subject` (with `lcl|Subject_` and `"Unknown"`);
   - stitle, salltitles;
   - `db_saccver`/`clean_title` move from `engine.rs` into the subject-id code.

   Gate:
   - `db/viral`, `db16S` (multi-defline OIDs, e.g. the NR_074334.1 query), `db_m1/ids_ps` (all but OID 20, `gim`), `ids2_ps` (`-task blastn-short`), `empty_title`, `longid`;
   - a `-subject` FASTA with the §1.7 deflines;
   - queries with tabs and ^A.
6. **qcovus:**
   - default: the correct span mapping;
   - `-warts-and-all`: a verbatim port of `CRange<u32>`, `CRangeCollection::{x_CombineWith, x_Subtract}` (binary `lower_bound`, `PRangeLessPos`), `GetSeqPosFromAlnPos` returning −1, `s_FixMinusStrandRange`, the int cast.

   Gate: c0266 under warts gives 116, and 44/89/105/116 with `-max_hsps 2/3/4/8`; all conformance rows; a c0266-like e2e case. Register W1.
7. **Taxonomy:** staxid/staxids from deflines; a taxdb reader in `seqdb.rs` via `search_path()`; names; the per-query warning. Gate: 16S with `BLASTDB=<db16S dir>` and without, `db/viral`, `-subject`.
8. **`-outfmt 7`:** header, footer, dropped and empty records, 0 queries, `# Database:` strings, labels. Gate: multi-query fixtures × {db, `-subject`} × {6, 7}.
9. **`-parse_deflines`** (own sub-milestone):
   - a FASTA Seq-id string parser in `defline.rs` (typed ids, `gi|`, `lcl|`, `gnl|`, pdb/pat, bare-accession typing from `accguide2.inc`, `ParseRange`);
   - id-less `Query_N`/`Subject_N`;
   - duplicate ids;
   - GetBareId in `# Query:`;
   - the W3 rule.

   Gate: the §1.6/§1.7 tables.
10. **Final gate:** `conformance.sh run rs <blast-rs>` (ours `-warts-and-all`), then `cmp a rs` on all 450 cases. Default mode may differ only on documented warts.

**e2e extensions:**
- An `outfmt` field in the case tuple (`args_of` hard-codes `-outfmt 6` today).
- Column sets: `ALL40` (`run_case.sh` `COLS`), `ALL40+TAX10`, the nident-source pairs, the §1.1 grammar cases.
- `ALL40` and `outfmt 7` over one case per task × {viral, bact, chr21, 16S, `subj:sars1`}, plus the ug/cull/filter families.
- A fixture script (`tests/blastn/make_tabular_fixtures.py` → `~/rmfast-work/tabular_fixtures`):
  - a multi-query FASTA: empty records, no-hit records, a record dropped by `-query_loc`, tab/^A/leading-space titles, gi/ref/lcl/gnl/bare-accession deflines;
  - a `-subject` FASTA with the §1.7 deflines;
  - stock `makeblastdb -parse_seqids` databases with multi-deflines (gi on a later defline, several gis, deflines without titles, taxids via `-taxid_map`);
  - a plain database with empty and `TPA:`/`&amp;` titles.

## 4. Open questions and candidate defects (not decided)
**Wart candidates:**
- **W1 qcovus:** a leftover piece whose boundary column is a query gap maps to −1 and corrupts the range collection. Values above 100 and above qcovs appear; contributions are lost or invented. Confirmed (c0266); exactly reproducible.
- **W2 `-query_loc` past the query end:** qlen and qcovs use the argument length (300), qcovhsp the searched length (100). Proposal: the searched length for all three.
- **W3 `-subject` + `-parse_deflines` with a local `Subject_*` id:** sseqid becomes the title's first word, sallseqid stays `Subject_77`. Proposal: the id.
- **W4 the gb/emb/dbj type in sseqid depends on previously registered ids.** Proposal: always print the defline's own type, and don't reproduce it even under warts (like the RMBlast hybrid). Real NCBI databases type accessions consistently.
- **W5 duplicate query ids under `-parse_deflines`** search the first record's bases (`query_layer.md`); decide with step 9.

**Reproduce as is (not warts):**
- titles cut at the first control byte;
- the `subject com names` label;
- `-show_gis` as a no-op;
- `staxids` printing `0` without taxids;
- the per-query taxdb warning (stderr).

**Stock crash:** `gim|` ids crash on `sacc`; choose our own output.

**Decisions:**
- **Taxonomy names:** build the taxdb reader (small; the corpus ships taxdb), recommended, or print N/A with the warning?
- **`-parse_deflines` scope:** the accession guide (about 25k lines of data) is needed for bare accessions. Is a partial version acceptable (typed ids only, refuse the rest)?
- **RMBlast columns in blastn:** ignore them as stock does (recommended); keep them for rmblastn.
- **CSV (10/20):** nearly free after step 8.
- **`.ncbirc [BLAST] LONG_SEQID=1`** changes the `# Query:` id form: ignore or honour?

**Unverified:**
- the ` 99` bit-score case (99.9 < b < 100);
- the giim workaround;
- qcovus on ungapped (Dense-diag) runs.
