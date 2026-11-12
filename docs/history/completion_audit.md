# Completion audit: what blocks blast-rs `blastn` from replacing stock BLAST+ 2.17.0 `blastn`

Audited 2026-11-11 against `develop` at 636a6b0 (single thread). Every "SAME"/"DIFF" is from a run in the audit: stock, then ours with `-warts-and-all`, comparing stdout, stderr and exit code unless marked "stdout only".

Command shorthands:
- `S` = `~/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin/blastn`
- `O` = `~/rmfast-work/build/blast_rs-target/release/blastn`
- `SG` = `~/rmfast-work/seed_scan_gate`
- `C` = `~/rmfast-work/blastn-corpus` (commands run from inside it)

Query splitting and full tabular output (M7) have their own plans: docs/spec/query_split_plan.md and docs/history/tabular_plan.md.

**Bottom line.** On every option set blast-rs accepts, the search engine matched stock wherever it was tested:
- all tasks, `-subject` / `-subject_loc`;
- multi-batch queries;
- v4, multi-volume and alias databases;
- WindowMasker;
- every scoring and filter option sampled.

The blockers are elsewhere:
- the input reader: two bugs giving silent or wrong results;
- RMBlast options silently ignored in the blastn program;
- `-parse_deflines` silently ignored;
- error and exit-code fidelity;
- output formats: the default `-outfmt 0` is refused, so a plain `blastn -query q -db d` fails;
- database filtering and masking options: all refused.

## 1. Options and edge cases

### Legend
- **G**: gated byte-identical in `tests/blastn/e2e_gate.py`.
- **F**: gated in the front end only (the `frontend.sh` O-line).
- **spot ✓**: checked against stock in this audit.
- **R**: refused by blast-rs.
- **SI**: silently ignored (dangerous).
- **W**: warning only; the option has no effect on tabular output, and stock does the same.

### Options

| Option | Status | Evidence / note |
|---|---|---|
| `-h`, `-help` | differs | ours 4 lines, stock 381 |
| `-version` | differs | second line `build Jul 1 2025…` vs `(blast_rs 0.1.0)` |
| `-query` | G | stdin `-` spot ✓; **pipes/FIFOs: BUG, 0 rows** (§2.1) |
| `-query_loc`, `-strand` | G | |
| `-task` | G | 4 tasks; `vecscreen` is an arg error, as in stock; `rmblastn` extra |
| `-db` | G | several names spot ✓; error prefix and exit code differ (§2.5) |
| `-out` | accepted, untested | ours buffers all output and opens the file at the end; an unwritable path gives exit 3 after the search, stock exit 1 at parse time |
| `-evalue`, `-gapopen`, `-gapextend` | G | |
| `-word_size` | G (9) | spot ✓ 4 (blastn), 64 (megablast) |
| `-penalty`, `-reward` | G | 3/−1 and 0/0 are departure 5 |
| `-use_index` | `false` ok; `true` R | stock `true` with no index on disk: warning, then identical output |
| `-index_name` | R | stock ignores it unless `-use_index true` |
| `-subject` | G | **pipes: BUG** (§2.1); empty subject file: exit 0 vs stock exit 3 |
| `-subject_loc` | not in gate; spot ✓ | 3 tasks × 2 ranges |
| `-outfmt 6` std | G | `delim=,` spot ✓ |
| `-outfmt 6` with columns, `7` | "not implemented" | M7 |
| `-outfmt 0–5, 8–18, 20` | R | §3 |
| `-show_gis`, `-html` | R | stock ignores them with 6/7 (identical md5) |
| `-num_descriptions`, `-line_length`, `-sorthits`, `-sorthsps` | W | warnings identical |
| `-num_alignments` | accepted (sets the hit list) | spot ✓ 3 tasks; not gated |
| `-dust`, `-soft_masking`, `-lcase_masking` | G | |
| `-filtering_db` | R | stock runs a repeat-filter search |
| `-window_masker_db`, `-window_masker_taxid` | winmask_gate | e2e spot ✓; not in e2e_gate |
| `-gilist`, `-seqidlist`, `-negative_gilist`, `-negative_seqidlist` | R | the alias-file equivalents (`GILIST`, …) are also refused (exit 3) |
| `-taxids`, `-negative_taxids`, `-taxidlist`, `-negative_taxidlist`, `-no_taxid_expansion` | R | stock works on db16S (has taxonomy4blast.sqlite3): `-taxids 562` → 5 rows |
| `-entrez_query`, `-remote` | R | network |
| `-db_soft_mask`, `-db_hard_mask` | G | `dbm/` cases (146): soft and hard × 4 tasks, dust/windowmasker/lower case, v4 and v5, `-mask_id` names, 3 volumes, masks at the 5 Mb chunk boundary; error exit codes |
| `-perc_identity`, `-qcov_hsp_perc`, `-max_hsps`, `-culling_limit`, `-best_hit_*`, `-subject_besthit`, `-max_target_seqs` | G | `-culling_limit 0` spot ✓ |
| `-template_type`, `-template_length` | not in gate; spot ✓ | blastn options error: stderr misses one line |
| `-dbsize` | G (ungapped); spot ✓ gapped and `-subject` | |
| `-searchsp` | params gate; spot ✓ e2e | |
| `-import_search_strategy`, `-export_search_strategy` | R | stock export writes a Blast4-request and still searches |
| `-xdrop_ungap` | G (ungapped); spot ✓ gapped | |
| `-xdrop_gap` | not in gate; spot ✓ | |
| `-xdrop_gap_final`, `-no_greedy`, `-ungapped` | G | |
| `-min_raw_gapped_score` | not in gate; spot ✓ | |
| `-window_size`, `-off_diagonal_range` | not in gate; spot ✓ | |
| `-parse_deflines` | **SI** | §2.3 |
| `-num_threads`, `-mt_mode` | accepted (single-thread result) | spot ✓; the 64→20 warning is identical |
| RMBlast `-matrix*`, `-complexity_adjust` | R unless `-task rmblastn` | **under `-task rmblastn`, `-complexity_adjust` is SI** (§2.2) |
| RMBlast `-mask_level`, `-mask_level_algo` | **accepted for every task, then SI** | stock blastn: unknown argument (§2.2) |

### Input and database edge cases

| Case | Status |
|---|---|
| Empty query file | stdout and exit equal; the stock warning `Query is Empty!` is missing |
| Empty record in the middle | stdout identical; the warning is missing |
| **Trailing empty record** | **BUG**: ours exits 3 (`Unexpected end of input`); stock prints all results |
| Only empty records | both exit 3; ours via a needletail parse error (departure 1 never reached) |
| Whitespace-only input | both exit 3; the message differs |
| **Headerless FASTA** | **BUG**: stock searches it as `Query_1`; ours exits 3 |
| FASTQ | differs: needletail parses FASTQ; stock reads it as FASTA, dropping invalid residues (`Query_1`, coordinates shifted by 1, different e-values) |
| gzip | ours decompresses; stock gives a plausibility error (an undocumented superset) |
| CRLF, `;` comments, `>?N` gap lines, bare `>`, digits, U, IUPAC, lower case, duplicate ids, very short and all-N queries | stdout identical; stderr warnings missing |
| Multi-batch (`viral_q`, `reads_long`, `BATCH_SIZE=300`) | spot ✓ 4 tasks |
| 1.2 Mb query (gapped and ungapped) | spot ✓; splitting only starts above about 2 Mb (blastn) or 10 Mb (megablast) |
| v4, multi-volume (± parse_seqids), `viral_ps`, alias dbs (`two`, `range`, `stats`, `nested_over`, `counts`), the same db twice | spot ✓ (also db_gate) |
| Alias errors (missing volume, loop, empty list, gilist) | stock `BLAST Database error:` exit 2; ours `BLAST engine error:` exit 3 |
| `ids2_ps` | stdout differs: query id `gnl|X|agnl|X|blcl|c` vs stock `gnl|X|a` (M7 ids) |
| `ids_ps` | **stock crashes** (exit 255, null pointer in `x_PrintSubjectAccessionVersion`); ours prints 660 rows; departure candidate |

## 2. Silent ignores and mismatches

### 2.1 Query/subject reader (`src/fasta.rs`), highest severity

1. **FIFOs and pipes read as empty.** `read_file` returns nothing when `metadata().len() == 0`, giving 0 rows and exit 0. This also affects `/dev/stdin`.
   - Repro: `O -query <(cat q/sars2.fa) -db db/viral -outfmt 6 | wc -l` gives 0 (stock 6).
   - `-subject <(cat q/sars1.fa)` gives 0 rows (stock 4).
2. **A trailing empty record is fatal.**
   - Repro: `printf ">a\nACGT…(200bp)\n>e\n" | O -db db/viral -outfmt 6` gives `BLAST engine error: Unexpected end of input (line 3)`, exit 3.
   - Stock prints the rows and a warning.
3. **Headerless FASTA is rejected.**
   - Repro: `printf "ACGTACGTACGGGATTACAGATTACAGGGCCCATTAGGACCATTTAGACCCGATTAAGACCAGATTTAAACC\n" | O -task blastn -db db/viral -outfmt 6` exits 3.
   - Stock prints 2 rows for `Query_1`. docs/spec/query_layer.md marks stock's behaviour [verified].
4. **FASTQ is parsed as FASTQ.**
   - Repro: `printf "@r1\n<180bp>\n+\n<quals>\n" | O -task blastn -db db/viral -outfmt 6` reports `r1` with qstart 1.
   - Stock reports `Query_1`, qstart 2, e-value 2.08e-90 vs 2.07e-90, plus 3 warnings.
5. **gzip is decompressed** (needletail's `compression` feature). Stock errors out.
6. **An empty `-subject` file** gives exit 0 with no output. Stock: `BLAST engine error: Empty CBlastQueryVector`, exit 3.

### 2.2 RMBlast options in the blastn program

`-mask_level N` (and `-mask_level_algo`) are accepted for every blastn task and **never reach the engine**: there is no reference in engine.rs. Stock blastn rejects them as unknown arguments.
- Repro: `O -query q/sars2.fa -db db/viral -outfmt 6 -mask_level 80` prints rows, exit 0.

Under `blastn -task rmblastn`, `-complexity_adjust` and `-mask_level` are silently ignored (`TbParams.complexity: None` in engine.rs). Common options: `BLASTMAT=…/Matrices/ncbi/nt`, `-query $SG/trN.fa -db db/chr21_sub -outfmt 6 -matrix 25p41g.matrix -gapopen 25 -gapextend 5 -min_raw_gapped_score 200 -dust no`.

| Extra | Ours (`blastn -task rmblastn`) | `rmblastn` |
|---|---|---|
| none | 88adce8c… | 88adce8c… |
| `-complexity_adjust` | 88adce8c… (unchanged) | 4853034b… |
| `-mask_level 80` | 88adce8c… (unchanged) | d8022fdc… |

docs/decisions.md (2026-11-10) allows `-task rmblastn` and `-mask_level` in blastn, which conflicts with "RMBlast-only options rejected outside rmblastn" (§5).

### 2.3 `-parse_deflines` silently ignored

`Resolved.parse_deflines` is set but never read.
- **Query ids.** Repro: `O -task blastn -query q/adversarial.fa -db db/viral -outfmt 6 -parse_deflines`.
  - Ours prints `gb|AB000001.1|`, `ref|NC_999999.1|`, `lcl|my_local_id`, `gi|12345|gb|AB000002.1|`.
  - Stock prints `AB000001.1`, `NC_999999.1`, `my_local_id`, `AB000002.1`.
- **Duplicate ids.** `dup_id` gives 28 rows vs stock's 32. With `-parse_deflines`, stock resolves a duplicate id to the first record's sequence: the second record is searched as the first one's first `len2` bases, and a longer second record is fatal.
- **Subjects.** Same for subject ids with `-subject … -parse_deflines`.

The id formatting belongs to M7. The duplicate-id sequence substitution is search behaviour (query layer).

### 2.4 Id formatting without `-parse_deflines` (M7)

`O -task blastn -query db_m1/ids2.fa -db db_m1/ids2_ps -outfmt 6`: query `>gnl|X|agnl|X|blcl|c` prints as itself; stock prints `gnl|X|a`. Stock's tabular code re-parses a local-id string that looks like a FASTA id list.

### 2.5 Errors, exit codes, stderr

**Exit codes**
- **Database errors:** stock prints `BLAST Database error: … [path::]. Please verify the spelling of the BLAST database and its molecule type.` and exits **2**. Ours prints `BLAST engine error:`, exit **3**.
  - Repro: `-db db/nonexist`; alias files `db_alias/missing`, `loop_a`, `empty_list`, `gilist`.
- **`-out /nonexistent/dir/x`:** stock gives `Command line argument error: … File is not accessible:  \`…'`, exit 1 before searching. Ours exits 3 after the search.

**Message formats**
- **Argument errors:** stock prints the USAGE block, `Error: Argument "word_size". Illegal value, expected >=4:  \`2'`, then an `Error:  (CArgException::eConstraint) …` line. Ours prints one line.
- **Options errors:** stock adds `Please refer to the BLAST+ user manual.`
- **Engine errors:** stock prefixes `Error: ` and lists the supported gap pairs.

**Missing stderr warnings**
- `Query is Empty!`
- `Sequence contains no data`
- `Could not calculate ungapped Karlin-Altschul…`
- FASTA-Reader warnings
- `Subject sequence contains no data`

`engine::run` drops the read report (`let (recs, _rep)`).

### 2.6 Stock crash where ours succeeds (departure candidate)

`S -task blastn-short -query db_m1/ids.fa -db db_m1/ids_ps -outfmt 6` exits 255 after `Warning: Error pre-fetching sequence data`, with a null pointer while printing saccver. With `6 qseqid sseqid`, stock prints `Unknown` for those subjects; ours prints `91011`.

### 2.7 Gate weaknesses (`e2e_gate.py`)

- "Both refuse" passes without comparing the exit code or message class.
- Stderr is never compared.
- SKIP only when stderr says "not implemented"; other refusals show as OURS-ERR.

## 3. Remaining work, ranked (excluding query splitting and M7)

**Status (2026-11-11, later):** done: 1 (FASTA reader, with the user's
malformed-input rule), 3 (`-parse_deflines`, partial), 4 (exit codes: database
errors exit 2, `-out` checked first), 5 (`-use_index`/`-index_name`/`-html`
accepted as stock does), 6 (CSV 10/20), 13 (output streamed per batch), 9
(id lists and alias lists, docs/history/db_filters_plan.md), 10 (taxonomy filters,
`src/dbfilter.rs`), 11 (database masks, `src/dbmask.rs`), 15 (spot checks:
e2e `spot/`, 126 cases). Deferred by the user: 12 (`-filtering_db`, a query
mask step, after the engine and threading). Item 2 is M8 (rmblastn into the
engine). Out of scope (decided): 7, 8, 14.

1. **FASTA reader** (S).
   - Fixes:
     - stream FIFOs, pipes and `/dev/stdin`;
     - an empty last record;
     - headerless input as `Query_1` (under `-parse_deflines`: "Input doesn't start with a defline", exit 3);
     - FASTQ and gzip per §5;
     - all-empty batches and the empty `-subject` file;
     - read-report warnings with stock wording.
   - Source: `blastinput/blast_fasta_input.cpp`, `objtools/readers/fasta.cpp`, `app/blast/blastn_app.cpp`, `blastinput/blast_input.cpp`.
   - Gate: empty records (leading, middle, trailing, only); headerless ± `-parse_deflines`; FIFO `-query`/`-subject`; FASTQ; whitespace; empty subject file; × 4 tasks.
2. **RMBlast options in the blastn program** (XS to reject, M to implement).
   - Either reject `-mask_level` / `-mask_level_algo` (and `-task rmblastn` with its matrix options, if the stated policy holds) in `Program::Blastn`, or wire complexity adjustment (`traceback.rs` `complexity_lambda` → `TbParams`) and mask level (ported in `search.rs`) into `engine::run`.
   - Gate: refusal cases; if implemented, `-task rmblastn` ± `-complexity_adjust` ± `-mask_level` vs `rmblastn`.
3. **`-parse_deflines`** (M; the id printing depends on M7).
   - Seq-id parsing (`fParseRawID`).
   - `Query_n` numbering of id-less records.
   - Duplicate-id resolution: search the first record's first `len2` bases; fatal when the second record is longer.
   - Gate: adversarial and `ids*.fa` × query/subject × 4 tasks.
4. **Exit codes and error text** (S for codes, M for full text).
   - `Class::Database` (exit 2, stock wording with `[path::]`).
   - Validate `-out` at parse time.
   - `Please refer to the BLAST+ user manual.`
   - The `Error: ` prefix and the gap-pair list.
   - Optionally CArgs USAGE text.
   - Gate: compare the exit code (and the first stderr line) when both refuse; db error cases from `db_alias/*`.
5. **Cheap acceptance fixes** (XS each).
   - `-use_index true` with no index files: stock's warning, then a normal search.
   - `-index_name` without `-use_index`: ignore.
   - `-html`, `-show_gis` with 6/7: no-ops.
6. **`-outfmt 10` and `20`** (CSV, CSV with header): XS after M7.
7. **Pairwise `-outfmt 0` (the default) and 1–4** (L, about 15k lines of NCBI source).
   - Covers `-num_descriptions`, `-num_alignments`, `-line_length`, `-sorthits`, `-sorthsps`, `-show_gis`, `-html`, and masked-query display.
   - Needs Bioseq titles, db title and counts, KA parameters and search space per query, and "No hits found".
   - Source: `showalign.cpp`, `showdefline.cpp`, `align_format_util.cpp`, `blast_format.cpp`.
8. **Structured formats.**

   | Format | Size | Notes |
   |---|---|---|
   | 5 XML | M | |
   | 16 XML2, 14 multi-file XML2 | M | |
   | 15 JSON, 13 multi-file JSON | M | shares the XML2 data |
   | 17 SAM | S–M | |
   | 12 Seq-align JSON, 8 ASN.1 text, 9 BER | M | needs an NCBI ASN.1 serializer |
   | 11 Blast4-archive | L | |
   | 18 organism report | M | needs taxonomy |

9. **Database sequence filters** (M–L).
   - Covers `-gilist`, `-seqidlist`, the negatives, alias keys `GILIST`/`TILIST`/`SEQIDLIST`/`TAXIDLIST`/`OIDLIST`/`MIN_SEQ_LENGTH`, and `index.alx`.
   - Needs id-list readers, accession → OID (v5 LMDB `.ndb`; v4 `.nog`/`.nos`/`.nni`), and verification of which statistics the search uses afterwards.
   - Source: `seqdbgilistset.cpp`, `seqidlist_reader.cpp`, `seqdblmdb.cpp`, `seqdbvol.cpp`.
10. **Taxonomy filters** (M, after 9).
    - `-taxids`, `-taxidlist`, the negatives, `-no_taxid_expansion`: `.ntf`/`.nto` LMDB plus `taxonomy4blast.sqlite3`.
    - Fixture: db16S.
11. **`-db_soft_mask` / `-db_hard_mask`** (M). **Done** (branch `dbmask`, `src/dbmask.rs`).
    - Mask column read per volume, algorithm ids remapped as SeqDB does, numeric ids or names. Every subject then scans on the masked path. Soft: the gaps between masks are the scan ranges. Hard: each gap is chunked on its own (`s_BackupSubject` hard ranges), and the re-evaluation/traceback subject has masked bases as `B` (ncbi4na 14), while sseq/btop show the real bases.
    - Gate: e2e `dbm/` (146 identical; fixtures built by `dbmask_fixtures()` in `~/rmfast-work/blastn-corpus/db_mask`). Wart: GetVolAlgo stale cache (decisions.md), not reproduced.
    - Open: GI-based masks (`makeblastdb -gi_mask`, alias `MASKLIST`) not supported; nident/pident/mismatch differ by column set under hard masking (stock, reproduced in both modes).
12. **`-filtering_db`** (M): a megablast search against the filtering database whose hits become query masks (`repeats_filter.cpp`); can reuse the engine.
13. **Stream output per batch** (S): today everything is buffered until exit.
14. **Search-strategy export/import** (M–L): Blast4-request ASN.1 text.
15. **Extend the e2e gate with the spot checks.**
    - `-subject_loc`, `-min_raw_gapped_score`, `-window_size`/`-off_diagonal_range`, `-template_*`, `-xdrop_gap`, gapped `-searchsp`/`-dbsize`, `-num_alignments`, `delim=,`, `-num_threads`/`-mt_mode`.
    - `BATCH_SIZE` multi-batch, `viral_q`, `reads_long`, `short.fa`, adversarial × 4 tasks, `db_m1/adv`, `-window_masker_db`, `bact_mv(_ps)`, `bact3_v4`, alias dbs, several `-db` names, the 1.2 Mb query.

Dependencies: items 3, 5, 6, 7 and 8 sit on M7's ids and columns. Items 9–12 are independent. Query splitting matters only for 7 and 8 (per-query statistics in the footer).

## 4. Recommended out of scope (user decides)

- **`-remote`, `-entrez_query`:** network.
- **`-use_index true` with a real megablast index:** deprecated; refuse only when an index exists.
- **Byte-identical `-help` and the `-version` build line.**
- **`-outfmt 9`, `11`, strategy import/export:** large ASN.1 surface, little use.
- **`-outfmt 18` and taxonomy columns:** only if taxonomy is out.
- **Stock's multi-threaded output differences:** already policy.
- **Stock crashes:** departures.

## 5. Open questions

1. Is stderr part of "byte-identical"? At minimum, should the gate compare exit codes?
2. RMBlast options in the blastn program: decisions.md (2026-11-10, allowed) vs the stated policy (rejected). Either way, the silent ignores of `-mask_level` and `-complexity_adjust` must go.
3. FASTQ input: reproduce, treat as a wart, or refuse? Is gzip a documented departure?
4. Is pairwise `-outfmt 0` (the default) in scope? Which structured formats matter (XML 5, SAM 17)?
5. `ids_ps` stock crash: a departure? Which output is the reference for subjects stock reports as `Unknown`?
6. Sequence-list filters: which db length and count stock uses for e-values under `-gilist`/`-seqidlist`/`-taxids` (verify before implementing).
7. Stale docs: docs/plan.md line 4 ("Next: M1"); the comment in `src/bin/blastn.rs` saying the engine is unported.
