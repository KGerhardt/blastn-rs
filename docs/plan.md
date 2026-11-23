# Plan: blast-rs as a general `blastn` replacement

Written 2026-11-09; milestones reordered the same day into functional
order (database first). Status (2026-11-11): M0–M6 done; query
splitting done end to end (gated identical). Next: FASTA reader fixes and
empty query records, then M7 tabular output. See docs/decisions.md for the
order (M8 convergence + SIMD, structural refactor, M9 threads).

## Goal

A `blastn` program (and crate API) that can replace any use of NCBI
`blastn` for nucleotide-vs-nucleotide search, under every task
(`megablast`, `dc-megablast`, `blastn`, `blastn-short`), with tabular
output (`-outfmt 6` and its `7` commented variant) in any column list.

Held to the rule the rmblastn port follows:

- **Byte-identical** tabular output to NCBI `blastn` 2.17 on every option
  set we claim to support.
- **Anything not ported is refused with an error**, never searched
  differently. The supported set grows milestone by milestone.

The rmblastn compatibility mode, its drop-in binary, and MaskerAide's use
of it are untouched: a regression gate on the 670 captured calls runs at
every milestone.

### In scope

- All four nucleotide tasks and their defaults, plus every option of theirs
  that changes which alignments are found or how they're scored or filtered.
- Query masking: DUST (on by default), soft masking (mask at hash),
  lower-case masking.
- Karlin-Altschul statistics for reward/penalty scoring, e-values, bit
  scores, effective lengths.
- Hit saving and filters: `-evalue`, `-max_target_seqs` / `-num_alignments`,
  `-max_hsps`, `-perc_identity`, `-qcov_hsp_perc`, `-culling_limit`,
  `-best_hit_*`, `-subject_besthit`, `-ungapped`, `-strand`, `-query_loc`,
  `-min_raw_gapped_score`, `-searchsp`, `-dbsize`.
- Queries of any length, including BLAST's chunking above 1 Mb (blastn) or
  5 Mb (megablast and dc-megablast).
- Databases:
  - multi-volume databases and alias files (`.nal`);
  - databases built with `-parse_seqids`;
  - databases far larger than memory (nt-sized);
  - several `-db` names;
  - `-subject` / `-subject_loc` (the two-sequence mode).
- `-outfmt 6` / `7` with every column that doesn't need taxonomy data.
- `-num_threads` inside one call, on our own many-core design (not BLAST's
  threading), with output identical to BLAST's single-thread output.

### Out of scope (for now)

- Output formats other than 6 and 7: pairwise (0), XML/JSON/ASN.1 (5, 8–16),
  SAM (17), and others.
- Taxonomy columns (`staxid`, `ssciname`, …; they need `taxdb`) and the
  taxonomy filters (`-taxids`, `-taxidlist`).
- `-remote` and `-entrez_query`, the megablast index (`-use_index`),
  `-import_search_strategy` / `-export_search_strategy`, and `vecscreen`.
- Subject filtering via `-gilist` / `-seqidlist` / `-negative_*`: likely
  wanted later. They only restrict which OIDs are searched, but the statistics
  then use the restricted database size, so they need care.
- `-window_masker_db` / `-filtering_db` (masks from another database):
  later, if asked for.

## The oracle

- **RMBlast's `blastn`** (`~/rmfast-work/tools/rmblast-2.17.1/bin/`) is the
  oracle. **Confirmed 2026-11-09** (`tests/gates/conformance.sh`, 449
  cases): its output equals stock NCBI 2.17.0's on every case (all tasks,
  every reward/penalty/gap row, filters, databases, `-subject`, outfmt 6/7);
  only the version string differs.
  - The one disagreement: an **empty FASTA record**. Stock warns
    "Sequence contains no data" and skips it; RMBlast aborts with
    "BLAST engine error" (exit 3) and loses the rest of that query batch
    (its output is an exact prefix of stock's). Stock is the reference
    there, and blast-rs goes further (see below).
  - Query sets in the harness stay small (a few sequences per file): a
    scoring difference shows on every alignment, so more sequences add time,
    not coverage.
- `makeblastdb` 2.17 for databases (ours is already byte-identical for
  non-`-parse_seqids` builds; M1 extends it).

## Design rules (user, 2026-11-09)

- **Superset of BLAST and RMBlast.** For each feature, the
  more feature-complete tool is the target: RMBlast's matrices and columns
  are available everywhere, and stock's tolerance of empty records is
  kept. Details in docs/decisions.md.

- **Output never depends on the thread count.** BLAST's own does:
  megablast's diagonal hash reuses cells across subjects
  (`s_BlastDiagHashInsert`, docs/spec/seed_order.md §6), so which subjects a
  thread saw before changes later extensions. blast-rs reproduces
  single-thread BLAST for every `-num_threads`. The M9 design has to
  rebuild, or prove irrelevant, the hash state at the start of each unit
  of parallel work, rather than inherit a thread's history.
- **One FASTA reader.** Queries, `-subject` and makeblastdb input go
  through a single Rust reader (planned: `needletail`). Each use applies a
  small function to the records it emits: NCBI's residue rules (dropped
  characters with their warnings, U→T, hyphens), the first-line
  plausibility check, `;` comments, `>?N` gap lines, lower-case masks,
  ids. The reader must keep line structure (needletail's `raw_seq`
  keeps line breaks), because several of those rules are per line. A
  header line like `>?N` is a gap inside a record, so the per-use layer
  merges it back into the previous record.

- **One engine for every task** (user, 2026-11-09). blastn, megablast,
  dc-megablast, blastn-short and rmblastn run the same code with
  different parameters. A separate path exists only where BLAST itself
  runs different code (e.g. greedy vs DP gapped extension), and is then a
  parameter of the shared engine. New work extends the existing modules
  (`ungapped.rs`, `xdrop_simd.rs`, `gapped.rs`, `traceback.rs`, `seed.rs` /
  `scan.rs`) and their parameter structs rather than adding parallel
  ones; scoring modes (reward/penalty vs RMBlast matrix) differ only in
  how the parameters are derived.

## Deliberate departures from BLAST

**Warts:** clearly wrong but non-crashing BLAST behaviour (for example the
search-space overflow) is corrected by default and reproduced exactly
under `-warts-and-all`. The register of warts is in docs/decisions.md.

Identity is owed wherever BLAST produces results. Where BLAST fails, crashes
or imposes an arbitrary limit, blast-rs may do better, and each such
departure is listed here and covered by a test.

1. **Empty records are skipped cleanly.** A record with no sequence gets one
   clear warning and the search continues with the other queries or
   subjects. The output is identical to stock's (stock also skips it); only
   the stderr wording may differ. RMBlast's batch abort is not reproduced.
   Stock BLAST itself is fatal (exit 3) when a query batch holds only
   empty records, even mid-run (docs/spec/query_layer.md); blast-rs skips them
   there too.
2. **Input cleaning option** (`-clean-input`): a
   mode that reports and repairs problem input before searching: empty
   records, duplicate IDs, characters BLAST would reject or silently
   convert (gaps, `U`, digits, stray whitespace), Windows line endings.
   Off by default, so default behaviour stays BLAST's.

Naming: options blast-rs adds use hyphens (`-clean-input`), the usual
bioinformatics style. Options BLAST already has keep BLAST's underscore
names, so existing command lines work unchanged.
3. **No sequence-ID length limit.** `makeblastdb -parse_seqids` rejects
   local IDs over 50 characters ("the local id is too long"); our
   makeblastdb and database reader accept any length. Stock blastn already
   accepts long query and subject IDs, so query handling is unchanged.
4. **Custom scoring matrices** (`-matrix`, as RMBlast offers) with
   `blastn -task rmblastn`, not only in the separate rmblastn program.
   **Narrowed (user, 2026-11-10):** the default invocation behaves like
   BLAST, and stock blastn has no `-matrix`, so the matrix options
   (`-matrix`, `-matrix_lambda/_k/_alpha/_beta`, `-complexity_adjust`) are
   refused for every task but rmblastn, in both programs. RMBlast's other
   tasks would run a reward/penalty-matrix hybrid (`matrix_only_scoring` is
   set only by reward = penalty = 0), which blast-rs does not reproduce.
   With a matrix the reference is RMBlast's rmblastn task.
5. **Scoring with no valid statistics is refused up front.** If the
   reward/penalty pair's expected score is not negative (for example
   `-reward 3 -penalty -1` or `6 -2`, where it is exactly 0, or any
   `-reward 0`), blast-rs exits with an error naming the problem. Stock
   2.17.0 instead behaves per query and can crash (see below), and
   `-reward 0 -penalty 0` (RMBlast's "a matrix supplies the scores" signal,
   which skips validation) dies with a floating-point exception in every
   task: `BLAST_Gcd(0, 0)` is 0 and `s_GetNuclValuesArray` divides by it.
   `-task rmblastn` without `-matrix` crashes the same way.

### Why stock crashes on `-reward 3 -penalty -1` (2026-11-09)

Traced with gdb on the 2.17.0 release binary plus the source:

1. The expected score of 3/-1 against uniform background is exactly 0, but
   `BlastScoreFreqCalc` computes it in floating point from each strand's
   composition, giving -2.2e-16, 0 or +1.1e-16 depending on the query.
   `Blast_KarlinBlkUngappedCalc` requires a negative average, so per
   strand it either "succeeds" with a meaningless tiny lambda or fails,
   and a failed strand is marked invalid and its `kbp` freed
   (`Blast_ScoreBlkKbpUngappedCalc`).
2. 3/-1 has no `blastn_values_*` table, so `Blast_KarlinBlkNuclGappedCalc`
   returns -1 with an error message for any valid strand.
3. `BLAST_MainSetUp`'s C++ caller (`api/setup_factory.cpp`, around line 174)
   aborts only if the **first** message in the list is an error. When one
   strand failed the ungapped step, its warning comes first, the gapped
   error is ignored, and the search runs.
4. An alignment on the invalid strand reaches `Blast_HSPListGetEvalues`,
   which dereferences that strand's freed (NULL) `kbp`; the guard is only an
   `ASSERT`, compiled out in release builds. Segmentation fault.

So per query: both strands invalid gives a warning and no hits (exit 0);
both "valid" gives the clean "not supported" error (exit 3); one of each
gives the crash.

## What we have vs. what's new

| Component | Today (rmblastn port) | Needed for blastn |
|---|---|---|
| Lookup tables (small / standard / MB contiguous) | all three kinds and their extenders, in BLAST's hit order (`seed.rs`) | the same; add discontiguous MB templates (dc-megablast) |
| Database index | **library side indexed**: every DB position as a `u64` sorted by its next 16 bases (8 bytes per base), merged against the query's words and replayed in BLAST's hit order | **FM-index over the database with order correction**: well under a byte per base, built once and stored next to the BLAST DB, with the same order replay (M1) |
| Ungapped X-drop (SIMD) | exact, matrix scoring | the same kernel on a reward/penalty matrix; X-drop converted from bits; two-hit window (dc-megablast) |
| Gapped DP score-only + `ALIGN_EX` traceback (SIMD lanes) | exact | reused as is for `blastn`, `blastn-short` and `dc-megablast` |
| **Greedy gapped alignment** (megablast) | none | new: `greedy_align.c`, both the non-affine and the affine variant, score-only and traceback |
| Scoring | `-matrix` files, RMBlast's KA table | reward/penalty matrix (`BlastScoreBlkNuclMatrixCreate`), the `blastn_values_*` tables, the allowed gap-cost combinations |
| Statistics | RMBlast's mode 1 or mode 3 (no e-values) | full gapped and ungapped KA: e-values, bit scores, `BLAST_Cutoffs` from e-values, gap trigger, length adjustment with alpha/beta |
| HSP handling | purge, traceback, RMBlast's complexity adjust / mask_level | add e-value filters, hit-list pruning, `max_hsps`, culling, best-hit, perc identity / qcov, the final sort rules |
| Query masking | `-dust no` only | symmetric DUST, mask-at-hash, lower case |
| Query splitting | refused above 1 Mb | `split_query.c` chunks and merge |
| Output | RepeatMasker's two column lists | `-outfmt 6/7`, any non-taxonomy column, BLAST's number formatting |
| Seq-ids | first token of the defline | Seq-id parsing of query deflines and `-parse_seqids` databases (`gb\|…\|`, `ref\|…\|`, `lcl\|`, `Query_N`) |
| Threads | one call is single-threaded | our own many-core design with a deterministic merge (BLAST's threading is not reproduced) |

## Milestones

The milestones follow the data's path through the program:

1. database;
2. query;
3. scoring and statistics;
4. seeding and ungapped extension;
5. gapped extension;
6. traceback and hit saving;
7. output;
8. performance (single-thread: SIMD and kernels);
9. threads (last).

BLAST's engine is shared by all tasks, so each stage is built once, for
every task, rather than task by task.

**How a stage is checked before end-to-end output exists:**
- RMBlast's `rmblastn` accepts `-task`, `-reward` and `-penalty`, and runs
  the same engine as `blastn`. So the stage-digest build used for the
  rmblastn port (`~/rmfast-work/tools/rmblast-src/rmblastn.digest`, made by
  `~/rmfast-work/build/instrument_*.py`) can check blastn tasks stage by
  stage.
- Each milestone extends that instrumentation to its stage.
- From M6 on, `-outfmt 6` rows are compared end to end.

### M0. Harness, oracle, front end

1. Fetch the stock blastn 2.17.0 binary and confirm RMBlast's `blastn`
   matches it on the corpus with default scoring (record the result here).
2. **Corpus** (in `~/rmfast-work/blastn-corpus/`, not in the repo):
   - short reads (Illumina-like, 150 bp; with N);
   - long reads (ONT-like, 10–50 kb, high indel rate);
   - 16S;
   - viral genomes;
   - bacterial genomes (~5 Mb);
   - a human chromosome slice (> 1 Mb);
   - very short queries (< 30 bp);
   - adversarial cases: all-N, IUPAC codes, lower case, empty records,
     duplicate IDs, Seq-id-like deflines;
   - databases: small, multi-volume, `-parse_seqids`, and later one larger
     than RAM.
3. **Option matrix:** per task, the defaults plus option sweeps.
4. `tests/gates/conformance.sh`: runs two programs and compares rows.
5. **Stage-digest oracle for blastn tasks.** Done 2026-11-09.
   - `rmblastn` can't stand in for blastn: its front end has its own
     defaults (with `-task blastn` it rejects the default gap costs:
     "Greedy extension must be used if gap existence and extension options
     are zero"). 219 of 449 cases differ from RMBlast's `blastn`.
   - Instead, **`blastn.digest`**: the `blastn` app relinked in the
     instrumented tree (`~/rmfast-work/build/rmblast-instr`; in
     `ReleaseMT/build/app/blast`, `make -f ../../Makefile.app.tmpl
     srcdir=<src>/app/blast TMPL=blastn`), copied to
     `~/rmfast-work/tools/rmblast-src/blastn.digest`. It is blastn's own
     front end on the instrumented engine.
   - Its output equals RMBlast's `blastn` on all 449 cases, with
     `RMB_DIGEST` off and on (`DIGEST=1 conformance.sh run ...` writes
     `<id>.dg` per case).
   - Coverage: every task produces `P`/`M` (parameters, matrix), seed and
     ungapped lines, `G` (gapped) and `T` (traceback) lines. `G`'s greedy
     flag is 1 on all megablast cases and 0 on the other tasks. The only
     cases without `G` lines have nothing to extend (`-ungapped`, no
     seeds, or `-reward 0`, which BLAST accepts and never searches).
6. **`blastn` front end.** Done 2026-11-09 (`src/blastn/`, binary
   `blastn`).
   - **Oracle:** `instrument_options.py` (in `~/rmfast-work/build/`, applied
     to `api/blast_options_local_priv.cpp`) makes `blastn.digest` dump every
     core option struct (extension, scoring, lookup, word, hit saving with
     its filters, query setup, effective lengths, database) as an `O` line
     in `CBlastOptionsLocal::Validate()`, before validation. blast-rs's
     `blastn` writes the same line (and a verdict line `V`) to
     `$BLAST_RS_DIGEST`.
   - **Code:** `args.rs` (NCBI `CArgs`: option table, value parsing,
     constraints, dependencies), `options.rs` (the structs and the `O`
     dump, with C's `%.17g`), `frontend.rs` (task defaults, then each
     argument group in `CBlastnAppArgs` order, `BLAST_ValidateOptions`, and
     the gapped-statistics table check BLAST makes at search start, from
     `src/nucl_ka.rs`, generated by `tools/gen_nucl_ka.py`).
   - **Gate:** same verdict class (argument error, input error, options
     error, engine error, accepted) and identical `O` line on
     `tests/gates/frontend.sh` (399 complete command lines: value parsing,
     constraints, dependencies, `-dust`, ranges, `-outfmt`, hit-list rules,
     validation, scoring tables) and on the 449-case search matrix. Result:
     no mismatches; 357 + 445 match, the rest are departures (18) or
     out-of-scope refusals (28).
   - **Parser facts found on the way** (2.17.0): `-name=value` works; a
     repeated option is an error; integers take a sign and `0x` hex (`011` is
     11); reals take C99 hex floats (`0x1p3`) and a bare exponent marker
     (`1e`, but not `1e+`), and overflow to inf; booleans take
     true/t/yes/y/1/on and their negatives; dependencies count only options
     on the command line (`-mt_mode` needs an explicit `-num_threads`);
     `-query_loc` / `-subject_loc` errors exit 3 (engine exception) and a
     non-numeric bound or `-outfmt` out of range exits 255; an unknown
     column name in `-outfmt` is ignored; `-num_descriptions` is ignored for
     tabular output; `-searchsp` sets `OLD_FSC=true` in BLAST's environment
     (changes effective lengths: M3); `-strand`, `-query_loc`,
     `-lcase_masking` stay in the C++ layer and never reach the core
     structs; megablast with `-db` looks for a megablast index unless
     `-use_index false` (blast-rs ignores indices).
   - **rmblastn in the same front end** (2026-11-09). `Program::Rmblastn`
     uses RMBlast 2.17.1's `rmblastn` option table (default task
     `rmblastn`, `-matrix ""`, `-mask_level -1`, `-mask_level_algo
     cross_subject`, `-matrix_lambda/_k/_alpha/_beta`, `-sum_stats`, no
     `-off_diagonal_range`) and `CRMBlastNArg`'s rules: a `-matrix` resets
     gap costs that were not given to 0 / 0 (RMBlast's matrices have no
     preferred row); without `-min_raw_gapped_score`, a given
     `-xdrop_ungap` is an argument error (RMBlast reads the real value as an
     integer); SAM output is refused. The task preset is blastn's defaults
     with reward / penalty 0 / 0. The `rmblastn` binary resolves its command
     line here first (same verdicts and exit codes as RMBlast), then searches
     as before; the search parameters still come from its own parser until
     the engine takes `CoreOptions` (M3/M4).
   - **blastn `-task rmblastn`** follows the rmblastn program (its defaults
     and matrix options), so blastn-mode runs can be compared with RMBlast.
     A deliberate departure: BLAST's blastn has no `-matrix` and dies on the
     task's 0 / 0 scores. `-task vecscreen` is refused.
   - **rmblastn gate:** `CASES=rmblastn_cases.tsv frontend.sh` against
     `rmblastn.digest` (relinked with `instrument_options.py`):
     `gen_rmblastn_cases.py` takes every distinct argument set RepeatMasker
     passed in the captured runs (101) plus 28 hand-written cases. Result:
     128 match, 1 not-ported (`vecscreen`).

### M1. Database layer

**Status:** step 1 done 2026-11-09 (`src/seqdb.rs`; rules in
`docs/spec/seqdb_semantics.md`).
- **Gate:** `tests/gates/db.py [--seqs]` compares `dbcheck` with
  stock `blastdbcmd` (`-info`, `-entry all`) and with `blastn.digest`'s `D`
  line. The `D` line comes from `instrument_dbtotals.py` and holds every
  total the search reads in `BLAST_GapAlignSetUp`.
- **Result:** all 44 cases agree, with sequences: single, multi-volume,
  v4, `-parse_seqids`, several names, duplicates, aliases (counts, stats,
  nested overrides, OID ranges, syntax), cwd / `$BLASTDB` resolution,
  quoted names, the v5 `.ndb` requirement, and BLAST's refusals.
- **Step 2a done** (`src/defline.rs`): `.nhr` definition lines (BER
  `Blast-def-line-set`, every Seq-id kind) decoded. On top of that:
  - `CSeq_id` FASTA form, `TextScore` ranking (`WorstRank`), content
    labels and blastdbcmd's bare id;
  - SeqDB's rewrite of `gnl|BL_ORD_ID|n` to the global OID.

  Gate: `db_gate.py --ids` against `blastdbcmd -outfmt '%o %T %i %a %g
  %t'`, one line per definition line. All 47 cases agree, including 16S
  and a fixture with every Seq-id kind.
- **Step 2b deferred (user, 2026-11-09):** writing `-parse_seqids`
  databases (ID parsing with NCBI's accession table; the `.nog/.nos/.not/
  .nnd/.nni` lookups; LMDB accession tables in `.ndb`). Reading them is
  done, and the search never uses the lookups. The database format will
  be revised later, and there's likely a better way to store the same
  information, so the writer waits until that format is settled.
- **Step 3 done** (`src/fasta.rs`, `src/subjects.rs`). `-subject` as
  BLAST builds it in memory (docs/spec/subject_mode.md):
  - the one FASTA reader (`needletail`, line structure kept), with NCBI's
    nucleotide transform: residues, masks, comments, `>?N` gap lines, the
    plausibility check;
  - `-subject_loc` cutting;
  - the 2-bit sequence with ambiguities resolved by `CRandom` seeded with
    the length;
  - true codes;
  - the doubled-mask scan ranges;
  - the totals.

  Gate: `tests/gates/subject.py` against `blastn.digest`'s `S` line
  (new `instrument_subjects.py`: per subject length, packed and blastna
  hashes, scan ranges) and `D` line. All 21 cases agree.

  Not yet: empty records (stock skips them and counts them; the RMBlast
  oracle stops), and wiring subjects behind one source interface with
  `SeqDb` (done when the search consumes them).
- **Step 4 done** (`seqdb::chunks`): subjects over 5,000,000 bases in
  chunks as `s_GetNextSubjectChunk` makes them:
  - starts at multiples of 4,999,900, overlapping by 100;
  - a single-chunk subject keeps its own scan ranges;
  - for soft-masked subjects, the walk over the scan ranges carries on
    from chunk to chunk, and a wholly masked chunk is skipped but keeps
    its index.

  Gate: new `instrument_chunks.py` `K` line (OID, chunk, offset, length,
  ranges), in both `db_gate.py` (47 cases) and `subject_gate.py` (26
  cases: boundary lengths 4,999,999 to 10,000,000; a 6.3 Mb genome with
  masks across the overlap; a 20 Mb subject whose middle chunk is all
  masked). All agree. Merging HSPs across chunks belongs to M5/M6.
- **Step 5: seeding, two exact tracks merged** (2026-11-09):
  - **A, BLAST's scan** (`src/scan.rs`, `seedscan`): every contiguous
    table/scanner/extender, all dc-megablast templates, query lower-case
    masks, `-strand`, subject soft masks. Gate `seed_scan_gate.py`:
    115/115 seed digests, 44/44 combinations, 16S included.
  - **B, FM-index** (`src/sais.rs`, `src/fmindex.rs`, `src/seed_fm.rs`,
    `seed_fm`): contiguous seeds from per-chunk-pack FM-indexes, restored
    to BLAST's order by the key `(OID, chunk, ⌈s_off/step⌉, diagonal)`.
    Gate `seed_fm_gate.sh`: 53/53, 26.3 M seeds.
  - Findings: docs/research/seed_scan_findings.md, docs/research/seed_fm_findings.md.
  - Still to come in seeding: DUST and other query masks through M2,
    multiple batches and query splitting, database masks.
- **Found on the way:**
  - stock makeblastdb 2.17.0 aborts with `-parse_seqids` when a record
    whose only id is a gi is followed by another record ("Input id list
    not in ascending oid order", `CWriteDB_LMDB`);
  - blastdbcmd's `%f` regenerates titles (adds or removes "TPA:",
    collapses whitespace) and isn't the stored data.
- **Rebuilding the instrumented tree:** core objects are copied into
  `libxblast.a`, so after a core change also run `make` in
  `algo/blast/api`, then touch the app's `.o` to force a relink.

1. **Reading databases:**
   - multi-volume databases, `.nal` alias files (including `LENGTH` /
     `NSEQ` overrides), and several `-db` names as one virtual database;
   - database length and sequence count as the statistics see them.
2. **Headers and Seq-ids:**
   - `-parse_seqids` databases: BER decoding of `.nhr` Seq-ids, and the
     `.nog`/`.nos`/`.not` lookups;
   - extend our byte-identical makeblastdb to `-parse_seqids`.
3. **FM-index over the database, with order correction.** Identical
   results are what matter, not BLAST's route to them. BLAST finds seeds
   by scanning every subject base through a query lookup table. We instead
   ask an index of the database where the query's words occur, then put
   the hits back into the order BLAST would have produced them.
   - **Why not today's index:** at 8 bytes per base, today's sorted-position
     index is right for repeat libraries and impossible for nt.
   - **What gets indexed:** an FM-index (BWT plus a sampled suffix array)
     of the database's own 2-bit sequence, ambiguous bases included as
     makeblastdb's random substitutes. Those substitutes are what BLAST
     seeds and extends on, and our makeblastdb port already reproduces them
     byte for byte.
   - **Query side:**
     - backward-search each query word (`lut` or `word_size` long, minus
       masked and ambiguous words);
     - share work across overlapping words by extending matches rather than
       restarting;
     - locate the occurrences, then map positions to OIDs.
   - **Order correction:** BLAST's diagonal / `last_hit` bookkeeping
     depends on the order in which hits arrive. Per subject (in OID order),
     and per subject chunk (item 4), sort the hits into BLAST's scan order:
     - subject offset at the scan stride;
     - within one offset, the lookup chain's order (decreasing `q_off` for
       megablast, increasing for the small and standard tables);
     - then the word-extension rule that decides which offset reports a
       word. Same rule set as `seed.rs`.

     `seed.rs` already proves this contract on all 670 captured calls by
     merging sorted tables; only the index underneath changes.
     Discontiguous templates need a spaced-word variant, designed in M4.
   - **Locate cost:** high-copy words have very large occurrence lists.
     BLAST pays for these too: it extends every one. So the index must not
     be the bottleneck. Options:
     - suffix array sample rate tuned per DB size;
     - batched locate;
     - an inverted list for the most frequent words.

     Measure on nt-sized data before choosing.
   - **Memory:** the BWT plus the samples, memory-mapped. Subjects that
     have hits are decoded from the `.nsq` on demand, as today.
   - **Index file:** a blast-rs file beside the standard BLAST database,
     built by a `blast-rs index` step or on first use, and tied to the
     database's `.nsq` size and modification time. The BLAST database stays
     the source of truth for sequences, headers and statistics.
   - **Prior art:** BWA / bowtie2 for FM-index seeding; Myers's FastGA
     for sorted-merge seeding (already used in `seed.rs`).
   - **Small databases:** keep today's sorted index for repeat libraries
     if it remains faster there. Choose per database; both give identical
     results by the order contract.
4. **Subject chunking.** BLAST splits subjects over 5,000,000 bases
   (`MAX_DBSEQ_LEN`) into chunks:
   - each chunk overlaps the previous one by 100 bases
     (`DBSEQ_CHUNK_OVERLAP`);
   - chunk starts are rounded down to a multiple of 4;
   - subject mask ranges are clipped per chunk (`s_GetNextSubjectChunk`).

   Each chunk is searched on its own, and its HSPs are merged with
   `Blast_HSPListsMerge`. Words in an overlap are seen twice, once per
   chunk, so the order correction works per chunk.
5. **`-subject` / `-subject_loc`** (the two-sequence mode) as a sequence
   source:
   - per-subject statistics (`BLAST_OneSubjectUpdateParameters` when the
     database length is 0);
   - several subjects in one FASTA.

**Gate:**
- (a) For every OID: sequence, length, title, Seq-ids and the database
  totals identical to `blastdbcmd`.
- (b) Seed digests from the FM-index seeder identical to the sorted-index
  seeder and to `rmblastn.digest`. Checked on the 670 captured calls, and
  on blastn-corpus runs covering every lookup table kind and
  > 5 Mb subjects.

**makeblastdb open items (Anvil dbcheck, 2026-11-14):** output is identical
to stock 2.17.0 on all 9 databases (8/8 volume files each). Two items were
open:
- **Speed:** about 15% slower than stock on the large genomes: gator 2.2 Gb
  29.0 s vs 25 s, zebrafish 20.6 vs 18, zebra finch 14.5 vs 12. Roughly equal
  on the small ones (silva 11.6 vs 12, athal 1.5 vs 2). One thread, untuned.
- **Memory:** peak RSS grew with database size (the whole FASTA, a list of
  its lines and every output file were held): gator 3417 MB, zebrafish
  2384, zebra finch 1585, silva 1242, athal 210.

**Streaming, parallel build (2026-11-15):** both items done, the database
unchanged (`src/db/makeblastdb/mod.rs` `build_into`, `fast.rs`):
- The input is memory-mapped and read in windows (16 MB per thread, at
  least 64 MB); `.nsq` and `.nhr` are written as records finish (under
  temporary names until the build succeeds), and input pages are released
  as each piece is done.
- **Fast path:** a record whose data holds only residues, whitespace and
  bytes the reader drops (no `-`, `;`, `!`, `#`, `>`, `?`) has the residue
  bytes in order as its sequence, so it splits into 4 MB pieces at any
  byte. A counting pass (byte histogram) gives each piece its first base
  and its number of random draws; the generator (seeded with the record's
  length) is advanced past the earlier pieces' draws; each piece then packs
  alone, and the pieces' ambiguity runs are joined across boundaries and
  cut at 0xFFF. Every other record goes through the full `CFastaReader`
  port, so its quirks (gaps, comments, line rules, error messages with the
  file's line numbers) are unchanged.
- `-num_threads N` (a blast-rs option; default 1).
- **Measured (workstation, 400 Mb gator):** one 400 Mb record: stock 4.1 s,
  1.17 GB; old 3.8 s, 1.05 GB; new 0.61 s, 104 MB at 1 thread, 0.24 s at
  4, 0.15 s at 8. The same bases as 1,067 records: stock 2.8 s, 26 MB; old
  3.7 s, 584 MB; new 0.53 s, 34 MB at 1 thread, 0.15 s at 8 (61 MB).
- **Identity:** old vs new on 400 generated edge-case files (CR/LF/CRLF,
  comments, gaps, `>?_`, junk bytes, long N runs, data before the first
  defline, empty records; 325 build, 75 refused) at 7 thread / window /
  piece settings down to 1-byte pieces: every file, message and exit code
  the same; and on the corpus genomes, EDTA library and the 400 Mb sets.

### M2. Query layer

1. **Reading queries:**
   - FASTA parsing as blastn's `CFastaReader` does it (flags, Seq-id
     parsing, `Query_N` / `lcl|`, `-parse_deflines`);
   - `-query_loc`, `-strand`.
2. **Masking:**
   - symmetric DUST (`dustmask/symdust.cpp`; level 20, window 64, linker
     1, and `-dust "l w k"`);
   - `-lcase_masking`;
   - mask at hash (soft, the default: masked words stay out of the lookup
     table only) vs hard masking (`BlastSetUp_MaskQuery`, which keeps the
     unmasked copy for identity counts).
3. **Query batching:** `CBatchSizeMixer` with the blastn and megablast
   chunk sizes (already ported for rmblastn).
4. **Query splitting:**
   - `split_query.c` / `split_query_cxx.cpp`: 1 Mb for blastn, 5 Mb for
     megablast and dc-megablast;
   - the overlap, context mapping, and masks per chunk;
   - the HSP merge across chunks (`BlastHSPStreamMerge`);
   - whole-query statistics.

   This must be exact. The existing performance mode is a different
   contract, so it is not a substitute.

**Gate:** mask-location digests (instrument the `lookup_segments`) and
seed digests with masking on and off, on split queries.

### M3. Scoring and statistics

**Status (2026-11-09):** steps 1–3 done in `src/blastn/stats.rs`:
- the reward/penalty matrix;
- score frequencies;
- ungapped λ, H and K (a literal port with BLAST's own `Expm1`/`Powi`,
  including K's unscaled-array quirk);
- the gapped table lookup (gcd scaling, non-affine row, infinite domain);
- α/β.

Gate: `tests/gates/ka.py` compares `kacheck` with the C oracle
(`tests/oracle/ka_oracle/ka.c`, built against the instrumented libblast as
`~/rmfast-work/build/ka_harness/ka`). 9,639/9,639 cases are bit-identical:
- every supported pair, gcd multiples, unsupported pairs under
  `-ungapped`;
- table, non-affine and infinite-domain gap costs;
- sequences of 1 base to 30 kb with IUPAC codes, N runs, all-N and
  homopolymers.

Step 4 done: `eff_lengths` (`BLAST_CalcEffLengths`), covering:
- α/β carried across contexts as in the C code;
- the `-dbsize` / `-searchsp` overrides;
- invalid contexts;
- the wrapping `Int8` multiply.

The same gate now compares the `efflen` lines, over database totals from
1 Mb to 2.16 Gb, `-dbsize`, `-searchsp` and the overflow
(`-dbsize 1e15` gives the same negative search space as BLAST): still
9,639/9,639.

Step 5 done (2026-11-09): cutoffs and X-drops, in **one derivation for
every task and both scoring systems** (`params::derive_batch`). It covers:
- context validity and the Karlin blocks;
- effective lengths;
- hit-saving cutoffs (`BLAST_Cutoffs` over the effective search space,
  or `-min_raw_gapped_score`);
- the ungapped cutoff (gap trigger, or `BLAST_Cutoffs` at E = 0.05 for
  `-ungapped`), its X-drop from bits, and `reduced_nucl_cutoff_score`;
- gapped X-drops from bits over the batch's smallest gapped λ.

How the modes differ:
- **Reward/penalty** fills the derivation from `blastn::stats`.
- **RMBlast's `-matrix`** fills it from RMBlast's table: modes 1–3,
  including `-matrix_lambda` etc. Its X-drops are raw and its
  `cutoff_score_max` is `min_raw_gapped_score / 2`.

rmblastn's engine (`search.rs`, `perf.rs`) now takes its parameters from
`derive_batch`. The old matrix-only `derive` / `derive_traceback` are gone,
and `kacheck` reads its effective lengths through the same function.
- **Gate:** `tests/gates/params.py`, 36/36 cases. `paramcheck` is
  compared with the first batch's P / E / EP / G digest lines across:
  - every task;
  - reward/penalty pairs (gcd, non-affine, infinite domain);
  - `-evalue`, `-ungapped` and `-min_raw_gapped_score`;
  - all three X-drops;
  - `-dbsize`, `-searchsp` and the overflow under `-warts-and-all`;
  - `-strand`.
- **Regressions:** the rmblastn 646-call regression is byte-identical, and
  the KA gate is still 9,639/9,639.
- **Not yet supported:** `-ungapped` with `-matrix` (it needs the
  matrix's ungapped block; it is refused).

Step 6 done (2026-11-09): e-values and bit scores.
- **Code:** `params::evalue` applies `round_down` to gapped reward/penalty
  searches only, and keeps RMBlast's 1.0 guard for missing statistics.
  `params::bit_score` uses the unrounded score. rmblastn's traceback now
  calls both.
- **Formatting:** BLAST's tabular e-value and bit-score formatting is
  `output::tabular_evalue` / `tabular_bit_score`.
- **Gate:** `params_gate.py` adds R rows: each reported HSP's raw score is
  recomputed into e-value and bit-score text and compared with BLAST's
  tabular output. 48/48 cases, about 107k rows. They cover every
  formatting band:
  - e-values `0.0`, scientific, <0.1, <1, <10 and ≥10;
  - bit scores below 10 (with the leading space), mid-range, above 99.9
    and scientific;
  - the cases also take in `round_down` pairs, `-ungapped`, `-dbsize`
    down to 1000 and the overflow.
- **Regression:** rmblastn 646/646 identical.

M3 is complete. Not yet supported: `-ungapped` with `-matrix`, which needs
the matrix's ungapped statistics.

1. **Reward/penalty matrices** as `BlastScoreBlkNuclMatrixCreate` builds
   them, with the ambiguity-code rows.
2. **Accepted and rejected combinations:**
   - the reward/penalty/gap combinations BLAST accepts, and its rejection
     of the others (`Blast_KarlinBlkNuclGappedCalc`, `blastn_values_*`);
   - how 0/0 (non-affine) gap costs are resolved.
3. **Karlin-Altschul parameters:**
   - ungapped (computed from the query composition) and gapped (from the
     tables), with alpha/beta;
   - no sum statistics: stock blastn `-ungapped` keeps `do_sum_stats=0`
     and has no `-sum_stats` option (corrected 2026-11-09,
     docs/spec/scoring_stats.md); `link_hsps.c` matters only for rmblastn.

   Spec: docs/spec/scoring_stats.md (oracle: the C harness in
   `~/rmfast-work/build/ka_harness`).
4. **Cutoffs and X-drops:**
   - `BLAST_Cutoffs` (e-value-driven, and the gap trigger at 27 bits);
   - `reduced_nucl_cutoff_score`;
   - X-drops converted from bits (20 / 30 / 25 for greedy / 100).
5. **Search space:**
   - length adjustment and effective search space;
   - `-searchsp`, `-dbsize`, and the per-subject variant from M1.

   Source: `blast_stat.c`, `blast_parameters.c`, `blast_setup.c`.

**Gate:** a per-context parameter digest from the instrumented build: KA
values, cutoffs, X-drops, adjustment and search space. `blast_parameters.c`
already has a debug printer for these.

### M4. Seeding and ungapped extension, all tasks

1. **Lookup table choice:** `BlastChooseNaLookupTable` for every word size
   and query size; the megablast table and scan stride at word sizes 16–64+
   (word size 28 is the default).
2. **Discontiguous templates:**
   - template types 0/1/2, lengths 16/18/21, word size 11/12;
   - the two-template scan and its hit order;
   - the FM-index variant for spaced words.
3. **Two-hit triggering:** window 40 (dc-megablast), the diagonal table /
   hash, and `last_hit` bookkeeping.
4. **Ungapped X-drop on reward/penalty matrices:** the existing SIMD
   kernel, with new parameters.

**Gate:** seed and ungapped-extension digests for every task and word size.

**Status (2026-11-10): done for the prelim ungapped stage.**
`ungapped::WordFinder` is a literal port of `s_BlastnDiagTableExtendInitialHit`
/ `s_BlastnDiagHashExtendInitialHit` (one-hit and two-hit with off-diagonals;
array with Uint1 `hit_len` and 31-bit `last_hit`, hash with every cell
field), `s_TypeOfWord` against the real lookup table (`Lookup::listed`),
`s_NuclUngappedExtend` (4-base approximation, packed query bytes with
BLAST's ambiguity aliasing, exact recompute above the reduced cutoff) and
the existing `extend_exact`. Cutoffs come from `params::derive_batch`; a
split batch's chunks read the full batch's effective search spaces by chunk
context index (`derive_batch_searchsp`). Gate: `seed_scan_gate.py` now
compares all 8 digest columns (seeds, seed hash, extensions, extension hash,
saved): every case identical, all 44 table/scanner/extender combinations,
query-layer and split cases included.

Open: rmblastn's `Ungapped` (SIMD, perf mode) still runs its own one-hit
path; move it onto `WordFinder` (one engine) behind the 646-call
regression. `matrix_only_scoring` with `-matrix` in blastn mode is wired but
not gated. BLAST may keep the per-context search spaces set by the first
split batch for later batches (the options object is shared); check with a
multi-batch split case at M6.

### M5. Gapped extension

1. **DP score-only:** already ported, with SIMD lanes. Check it on
   reward/penalty matrices.
2. **Greedy alignment** (`greedy_align.c`, the megablast default):
   - `BLAST_GreedyAlign` (non-affine; the default 0/0 costs derived from
     reward/penalty) and `BLAST_AffineGreedyAlign`;
   - score-only for prelim, with the X-drop in score units;
   - the integration in `BLAST_GetGappedScore` / `BLAST_GreedyGappedAlignment`:
     seed-point choice (greedy starts at the ungapped HSP's midpoint),
     interval-tree containment (min_diag_separation 6). The prelim keeps no
     greedy traceback; the traceback re-runs greedy (corrected 2026-11-09).

   Spec: docs/spec/gapped_extension.md (fuzz oracle: BLAST's own greedy code
   built standalone in `~/rmfast-work/build/greedy_harness`).

   Port it scalar and exact, and verify per HSP. SIMD only where the profile
   asks.

**Gate:** gapped digests (extend `instrument_gapalign.py` to the greedy
path) for every task.

**Status (2026-11-10): done for the prelim gapped stage.** DP tasks run on
the existing engine with blastn's parameters (`derive_batch`: reward/penalty
matrix, X-drop from bits, per-context hit cutoffs; `min_diag_separation`
from the options). Greedy is `src/greedy.rs`, a literal scalar port of
`BLAST_GreedyAlign` (incl. the four sentinel writes),
`BLAST_AffineGreedyAlign` (Gdb3, per-distance diagonal bounds, ring rows)
and the `BLAST_GreedyGappedAlignment` wrapper (retry on non-convergence,
score conversion, seed estimate as `gapped_start`); `GappedParams.greedy`
switches the replay to the midpoint start. Gate: `seed_scan_gate.py`
compares the digest's G lines for every case: all identical, including the
16S database under megablast (25,805 G lines), affine, odd/even reward,
IUPAC queries, minus strand, rmblastn `-matrix`. rmblastn 646/646.
Not done: fuzzing greedy against the C harness (G lines cover it so far);
speed (second pass, after feature completeness).

### M6. Traceback and hit saving

1. **Traceback:**
   - DP (`ALIGN_EX`, ported) and greedy traceback;
   - ambiguity re-evaluation (greedy re-evaluates every HSP);
   - identity and length tests (`-perc_identity`);
   - common-endpoint and containment purges;
   - e-values and bit scores with C's float operations in C's order.
2. **Preliminary hit saving:**
   - prelim e-value reaping;
   - the hit-list heap (`Blast_HitListUpdate`: rank by prelim e-value,
     then score, then OID, with tie replacement): the real `max_target_seqs`
     semantics;
   - culling and best-hit writers (prelim `culling_max + 3`).
3. **Traceback-stage filters:**
   - culling and best-hit pipes;
   - `-max_hsps`, `-qcov_hsp_perc`, `-subject_besthit`;
   - final sort by e-value and pruning to hitlist size.
4. ~~Sum statistics for `-ungapped`~~: not used by stock blastn (see M3).
5. **`-outfmt 6 std`** rows, enough to gate end to end.

**Gate:** first end-to-end check: corpus × options for every task,
`-outfmt 6 std`, identical rows. The rmblastn regression passes too.

### M7. Output

- Every non-taxonomy column from `format_flags.cpp` / `tabular.cpp`:
  - ID columns from M1/M2's Seq-ids;
  - `qcovs` / `qcovus` (per subject, over all HSPs);
  - `btop`, frames, `sstrand`.
- BLAST's number formatting: e-value bands, bit scores truncated over 99.9,
  `pident` to 3 decimals.
- `-outfmt 7` headers and the "hits found" lines.

**Gate:** the full corpus × options with every supported column.

### M8. Performance pass (before threads; user, 2026-11-10)

Order swapped with threads (user): single-thread speed first, threads
last. SIMD templates already exist for every stage except greedy
extension (rmblastn's ungapped SIMD kernel, the prelim DP's assembly and
lanes, the traceback lanes); in the blastn engine the exact ungapped
recompute and the traceback still call the scalar paths (see memory /
engine.rs), so wiring those in is the first step.


- Profile each task on the corpus against blastn 2.17 at equal threads.
- Expected hot spots:
  - megablast: the greedy aligner and the index lookups;
  - blastn: ungapped and gapped (the SIMD kernels already exist).
- The rule is unchanged: no speed-up that changes a row.


**Seeding speed (measured 2026-11-09, single thread, 53 cases on ≤40 Mb
databases; FM index build excluded, scan table build included):**
- **Measured costs:**
  - FM index: ~0.6 µs per seed, almost all of it locating hits;
  - scan: ~0.07 µs per seed plus one pass over the database at ~0.5 ns
    per base.
- **On small databases** the scan takes 0.2–0.45× the FM time (geometric
  mean); the FM index wins only on small queries with few seeds.
- **Crossover:** FM is cheaper below about 1 seed per 1,000 database
  bases. Large databases with specific queries favour FM; seed-heavy
  searches against small libraries favour the scan. Batching queries
  favours the scan, since one pass serves the whole batch.
- **Keep both seeders and choose per search** from database size and
  expected seed count.

**Large genome (zebra finch bTaeGut7v0.4, 2.16 Gb, 84 sequences;
2026-11-09; logs in `~/rmfast-work/bigtest/`):**

| Case (seeds) | Scan | FM, 5 Mb packs (405) | FM, 200 Mb packs (11) | BLAST whole search |
|---|---|---|---|---|
| megablast, 1,000 × 150 bp reads (14.2 M) | 2.36 s, 0.55 GB | 31.6 s | 15.8 s, 11.7 GB | 112 s |
| blastn, same reads (984 M) | 25.2 s | 186 s, **31.6 GB peak** | — | — |
| megablast, 40 kb region (281 k) | 1.19 s | 8.0 s | 2.7 s | — |
| blastn, 40 kb region (88.6 M) | 7.3 s | 41.1 s | — | — |

- **Correctness:** the two seeders agree on seed totals in all four
  cases, and BLAST's own digest matches the scan line for line on
  megablast reads.
- **Scan:** a pass over 2.16 Gb takes ~1.2 s on one thread
  (~0.53 ns/base), as on small databases.
- **FM layout correction:** search cost multiplies with the number of
  indexes. 405 packs of 5 Mb did 1.14 G search steps for 246 k words;
  11 packs of 200 Mb did 42 M. **Use large indexes** (one per volume, or
  hundreds of Mb), with chunk-relative positions from a segment table,
  not ~5 Mb packs.
- **FM limits once search is fixed:**
  - locate (~0.4 µs per occurrence at sample 32) and extend+sort;
  - candidates are held in memory for the whole run, which reached 31 GB
    on 984 M seeds. FM seeding must stream per chunk.
- **Seeding is a small share of a BLAST search** (2.4 s of 112 s for
  megablast reads), so the stages after seeding matter more for speed.
- **Choice:** the scan is the default seeder. FM becomes competitive only
  for specific queries against very large databases, and only once its
  locates are cut (dedupe per conserved run: 9 occurrences per seed on
  the 40 kb region; sample 8).

Improvement directions:
- **FM index:**
  - locate once per conserved run, since consecutive word matches fall in
    the same scan cell (up to step× fewer locates; 5–7 occurrences per
    seed on 16S);
  - a denser suffix-array sample (8–16: ~2× faster locate for ~1.5× the
    index size);
  - batched or cache-friendly locate.
- **Scan:**
  - a sparse lookup table for small queries (the dense 4^12 table is
    64 MB and takes 50–65 ms to build);
  - threads over OID ranges;
  - sharing one pass across a query batch (BLAST's batching already does
    this).
- **Both:** seeds are independent per chunk, so they parallelise over
  chunks, as long as the diagonal-hash state rules for thread-independent
  output are kept (M9).

### M9. Threads: our own many-core design (last; user, 2026-11-10)

**Goal (user, 2026-11-10):** where BLAST's parallelism is essentially
nonexistent, blast-rs takes `-threads N` (or `--threads N`, or BLAST's
`-num_threads N`) and means it: wall time ≈ CPU / threads in every phase,
output byte-identical to BLAST's single-thread output at every thread
count. BLAST's own threading (OpenMP over subject batches in traceback,
split-by-database or split-by-query modes, `-mt_mode` heuristics) is not
reproduced; `-mt_mode` is accepted and ignored.

**Worker processes (2026-11-23).** `-procs K|auto` shares the T threads
among K worker processes (about 8 threads each by `auto`), each its own
address space, so the per-process mmap_lock (page faults, allocator
mmap/munmap) is contended by T/K threads, not T. Units of the query file
are pulled by the workers from the parent; result rows come back to the
parent's result-database writer; output never depends on K
(decisions.md, "Worker processes: `-procs`"; `engine::procs`).

**The plan (2026-11-12): merged from docs/parallel_proposals/ (three
independent proposals), the user's decisions there (README.md) and the
DiagHash measurement (hash_measurement.md).** The preliminary design below
is kept for its reasoning; where they differ, this plan wins.

- **Units.** A setup's subject chunks, in runs sized by bases, are the
  parallel unit of the preliminary stage (`engine::prelim::run_setup`
  split into `run_unit`); queries are the reduction axis. Traceback runs
  as groups of (subject, query) lists (`engine::tback`). Perf mode cuts
  along the query instead (regions with warm-up), the only place the query
  axis is the unit.
- **Identity.** Every order-dependent effect (hit-list heap updates,
  chunk and split merges, culling/best-hit pipes, observer events, the
  digest counters, output) is applied in BLAST's order by a sequencer: a
  reorder buffer per stream (`engine/sched.rs`), drained by whichever
  thread completes the head unit. Output never depends on the thread count.
- **Diagonal state across units.** Array (concatenated query ≤ 8000) and
  exact (perf mode) carry nothing a later unit can read: a unit starts
  from a fresh table (proved by an assertion mode first). The hash carries
  bucket-chain layout: units run speculatively when their predecessor is
  unfinished, logging their hash lookups; a serial pass validates by
  comparing *decisions* (a stale cell decides like a miss), recomputing
  the rare unit that changed (measured: 0–0.3% per chunk, 0.4–2.3% for
  100 kb–1 Mb units). The per-bucket count rule is dropped (user). Fallback
  if recomputes are common in some run (user): parallel scan, serial hash
  step in subject order, the rest parallel.
- **Scheduler.** One rayon pool: the caller's (library API) or one from
  `-threads`/`--threads`/`-num_threads`; units spawned ahead in a bounded
  window (memory: 2 GB/thread on Anvil), downstream work spawned after a
  drain so it runs first. Choices (unit size, speculation, kernel) by input
  properties or in-run measurement only (decisions.md "Kernel selection").
- **MaskerAide (user).** `rmblastn::call` stays; a variant takes the
  caller's pool, so idle workers help inside calls without oversubscribing.

**Round 2 (2026-11-12): eight design documents in docs/parallel_proposals/
(array_review, small_calls, decode_ranges, scheduling, unit_sizing,
measurement, batch_pipelining, replay_cost). User decisions: setup data in
`Arc`-owned frames, no lifetime-erased pointers (safe Rust); order of work:
(1) benchmark harness (tests/bench/threads.py), (2) windowed subject
decoding in output and traceback, (3) unit 0 real / one-unit setups skip the
pool, (4) hash validation by per-bucket counts (one-hit) and fresh tables
(two-hit) under BLAST_RS_HASHCHECK, (5) one pool per process, query kernels
once per setup, Arc frames, (6) caller-first scheduling and
rmblastn::call_in, (7) units from measured work, (8) batch pipelining.
Real-scale runs (Anvil) later. Subject-major output order: dropped (it
cannot stream: hit lists prune per query across subjects).

**Scouting (2026-11-12, docs/parallel_proposals/scout_*.md: MMseqs2/DIAMOND,
minimap2/BWA-MEM/bowtie2, HMMER/LAST, HS-BLASTN/Magic-BLAST/mpiBLAST):** none
of these tools keeps output identical to a serial BLAST-like run at every
thread count; they confirm the design. Adjustments (user: work through
each): step 5 adds a parallel lookup build (a sort of unique keys: any sort
gives the same table) and parallel query masking/encoding before the batch
loop; step 6 adds idle-workers-take-new-calls-first, `call_many` (and an
optional cross-process job server); step 8 adds the earlier batch boundary
(sum the chain's counter as units finish); later: per-unit top-K prelim
pruning (needs a proof that nothing reads heap order; off under culling,
best-hit, split merges), memory bounds (recycled 2T buffer pool, capped
per-worker scratch, byte-bounded channels), and a threads x unit-size
identity gate. Gate tiers (revised 2026-11-13, user: "nobody should ever be
running e2e ... Before/after tests can always localize to the specific
modification"): per change, localized before/after checks only: lib tests
plus randomized tests of the changed code against its reference, and the
old vs new binary on inputs that exercise the change (outputs compared;
check modes such as BLAST_RS_WINDOW_CHECK where they apply); the
RepeatMasker replays (check_cli) when the change reaches rmblastn. No e2e
runs for local changes.

**Progress (2026-11-12).** Steps 1–4 done (c28d33c, 8994688, e1d6dec).
- **Step 5 done** (3813174, e51bb9d, a65fbec): parallel lookup build;
  each record's masks computed once (records in parallel) and shared by
  the full and chunk setups, chunk setups in parallel (paeru 6 Mb setup
  0.30 → 0.21 s at 1 thread, 0.13 s at 8); `seq::pool`, one pool per
  process per thread count (engine, TabularWriter, -mask-out; 17 → 9 OS
  threads at -num_threads 8); `QueryKernels` once per setup; DP scratch
  run-wide. Masking stays one thread per record (user: real targets are
  many-query; DUST is sdust); a piece-parallel DUST is parked unapplied
  in ~/rmfast-work/patches/. Arc frames deferred to step 8 (scoped
  helpers need none). Bench E_rel@8: zf .93, 16S .92, gator-heavy .74,
  g200k 1.13, chr21 1.12 (noisy), alu .20, rs-perf .50.
- **Step 6 done** (652b0c1, 79a93af, 41c572e, 5064538): `seq::sched::
  caller_first` (scoped rayon spawns, safe Rust): the caller runs items in
  order and takes helpers' results, threads − 1 helpers ahead (highest
  free item first); run merging when no helper started (busy pool); chaos
  merges at random. `sched::fill` for formatting
  and setups. `-num_threads N` now means N working threads (the old
  commit-only thread was an N+1th). `rmblastn::call_in` (caller's pool),
  `rmblastn::call_many` (new calls first, longest first, helping only at
  the tail), `blast_rs::rayon`. `callcheck` (devtools): captured runs
  through call / call_in idle / call_in busy / call_many, identical in all
  modes; a busy pool costs -num_threads 8 calls what -num_threads 1 calls
  cost (alu 1.88 vs 1.83 s; was 2.20). Not done: the progress-based
  take-over (§2.3; waiting suffices without in-unit cancellation), the
  optional cross-process job server.
- **Hash speculation dropped (user, 2026-11-13).** Real workloads are
  parallel per query (MaskerAide: one call per thread; blastn: many
  queries), so a diagonal-hash setup's preliminary stage runs on one
  thread, in order, with no speculation, logs or validation. Removed: the
  one-hit counted mode, the two-hit op log and replay, BLAST_RS_HASHCHECK,
  BLAST_RS_HASHSTAT (engine::hashstat), claim order. Why: speculative
  logs held in flight cost 236 MB on chr21 at 8 threads (units claimed
  before any commit logged ~31 MB each; peak 411 MB vs 79 MB at 1
  thread), for a speedup only single large hash-mode searches see (chr21
  0.79 s at 8 vs 3.6 s at 1; now 3.6 s, 102 MB). Traceback, formatting,
  masks and array/exact units still use helpers. Multi-batch default-mode
  blastn runs its batch chain serially at the preliminary stage (the
  mixer sizes batch k+1 from batch k's saved extensions): accepted as a
  small tail; single-thread speed is the lever there.
- **Memory (2026-11-13, 38d4e0d):** nothing may run on rayon's global
  pool (ULTRA keeps a 350-900 MB model per thread; the global pool gave
  one per CPU: 11.8 GB in one process). Parallel steps run on the run's
  pool or serially; the binaries pin the global pool to one thread.

- **Step 7 done, reduced (0a56e69):** the per-thread memory bound on
  unpacked chunks (4 MB, BLAST_RS_WAVE_BYTES; zf at 8 threads 1.3 →
  0.66 GB). Unit sizing from measurements, chunk units and tail balancing
  (guided or facultative claim sizes) dropped (user, 2026-11-13: the tail
  matters only on test sets with few queries and vanishes at scale;
  merging stays caller-local, on busy pools). A facultative attempt
  regressed 16S (0.41 → 0.7 s at 8) and was reverted.
- **Step 8 done, reduced (a98458f):** split-query chunk setups in
  parallel (paeru 6 Mb blastn 6.87 → 2.07 s at 8) and batches with
  boundaries known up front (-perf-mode, $BATCH_SIZE) in parallel
  (reads_short -perf-mode 0.27 → 0.06 s), output streamed in order;
  join-based parallelism off inside parallel items (seq::pool::join_ok).
  Overlapping a default-mode batch's traceback with the next batch's
  preliminary stage: not done (the serial multi-batch tail, accepted).
- **Bench (9db1c36):** workloads for the call and query axes (alu-many,
  contigs-many through rmblastn::call_many; paeru split chunks); E_rel at
  8 before step 8: alu-many 1.00, zf .87, 16S .87, rs-perf .45, paeru .26.

**Stages (each gated identical with the full set, plus a thread grid
1/2/3/8/N and a 1-thread chaos schedule):**

| # | Work | Extra gate |
|---|---|---|
| T0 | Assertion mode: every chunk also run from fresh diagonal state (array/exact) and compared | counters = 0 differences on the corpus |
| T1 | Units explicit at one thread: `run_unit(setup, chunks, start) -> UnitOut`, events as data, the sequencer, a chaos schedule (random order, one core) | identical in chaos mode |
| T2 | The pool and `--threads`: prelim units in parallel for array/exact setups; traceback groups in parallel; per-query pipes and formatting in parallel | thread grid |
| T3 | Hash speculation with the decision-level validator (or the serial-hash fallback) | grid + chaos; recompute counters |
| T4 | Batch pipelining (seeding of batch k+1 alongside the later stages of k), split-query setups concurrent | grid incl. split cases |
| T5 | `rmblastn::call` with a caller pool; library index shared through `Libraries` | `tests/api.rs`, check_cli |
| T6 | Few-unit cases: sub-chunk regions (array/exact), interaction groups of one huge list | chaos with random cut points |
| T7 | Perf mode: query regions with warm-up, the streaming library seeder, the memory fix chosen after measuring the candidates (user) | region-size and thread independence, check_cli -perf-mode |

**Preliminary design (2026-11-10; revisit once M4–M6 exist).**

Queries are logically independent, but BLAST shares one lookup table and
one scan of each subject among all queries of a batch. Parallelising per
query would rescan the database once per query instead of once per batch,
which wastes CPU (docs/decisions.md: efficiency over scale). So the subject
axis is the parallel axis and the query axis the reduction axis.

Where BLAST couples queries, and what each costs:

| Coupling | Effect | Parallel-safe? |
|---|---|---|
| Batch-level parameters | table type, `lut`, scan step, extender (from the batch's `approx`), diagonal array vs hash (concatenated length > 8000; `hit_len` is a Uint1 in the array): a query's seeds depend on its batch | yes, once the batch is fixed: constants for every task in it |
| Batch boundaries (`CBatchSizeMixer`) | batch k+1's size comes from batch k's saved ungapped extensions | serial chain, at the seed + ungapped stage only |
| Shared diagonal state (two-hit) | diagonals are in concatenated query coordinates: a hit in context A's last `window` bases can be the first hit for context B's first `window` bases (also plus/minus of one query) | real, confined to context boundaries |
| DiagHash cell reuse across subjects (docs/spec/seed_order.md §6; batches over 8000 bp, so most megablast batches) | **real** (corrected 2026-11-10): in one-hit mode a cell is stale once `s_off - level > 1 - word_size`, so a current-subject cell can be taken over while still informative and the diagonal forgets. Which cell an insert takes depends on the bucket chain's layout, and so on how many cells earlier subjects left | see "DiagHash speculation" below |
| Hit-list heap | top N subjects per query | yes: e-value, score, OID is a total order, so the kept set is arrival-order independent |

Work decomposition:
1. **Batches are sequential at the prelim stage, pipelined.** Batch k's
   ungapped stage fixes batch k+1's boundary as soon as it ends; batch k's
   gapped extension and traceback run alongside batch k+1. (After a split
   batch the next size is known at once: its chunks report 0 extensions.)
2. **Main unit: (batch or split chunk, subject chunk).** BLAST resets the
   diagonal state per subject and per 5 Mb subject chunk (offset jump), so
   these units are independent given the batch parameters (pending the
   DiagHash proof). One scan per unit serves all of the batch's queries.
   Split-query chunks are independent setups, merged afterwards in chunk
   order (BlastHSPStreamMerge rules).
3. **Per (query, subject) pair:** ungapped → gapped → traceback,
   sequential inside the pair (BLAST's containment checks are order
   dependent there), parallel across pairs.
4. **Per query, deterministic reductions:** top-N under the total order,
   culling, sorting; output streamed in query order.
   **DiagHash speculation (exact).** At a subject's start every leftover
   cell is stale and interchangeable (their `diag` values never matter: a
   walk takes the first stale cell, and a retrieve of an old cell acts like
   a miss), so the whole history is 512 per-bucket cell counts `L_b`. Run
   each subject in parallel with unlimited leftover cells, counting the old
   cells it consumes per bucket (`u_b`). A serial pass over the `u` vectors
   gives each subject's true `L` (`L' = L + max(0, u - L)` per bucket) and
   flags the subjects with some `L_b < u_b`; only those are recomputed with
   the exact chain state. `L` only grows, so after the first subjects nearly
   every subject validates. Gate: output identical to the serial history at
   every thread count, plus a count of recomputed subjects.
   **Superseded (measured 2026-11-12, docs/parallel_proposals/hash_measurement.md;
   user: no point in the per-bucket rule):** the `L_b < u_b` check rejects
   4-25% of per-chunk units and 47-100% of 100 kb-1 Mb units, against a real
   recompute need of 0-2.3%. M9 validates speculative units by replaying
   their logged hash operations and comparing decisions (stale cell = miss),
   not raw values or bucket counts.
5. **Few units** (many queries against one short subject): process query
   groups speculatively with empty incoming diagonal state; once the
   preceding group finishes, check whether its boundary state touches any of
   this group's first-`window` hits, and recompute the group only if so.
   Exact, no serial chain in the common case. Only worth building if those
   workloads matter.

Memory: units stream (bounded queues between stages); per-thread scratch
(diagonal arrays, DP rows) reused, never per unit.

Reuse what the rmblastn compat and perf modes learned (rayon, regions,
seams, the `cores.rs` budget in MaskerAide).

**Gate:** identical output at 1, 4, 16 and 20 threads on every task
(including megablast batches over 8000 bp, where the DiagHash speculation
is exercised); measured per-phase core use.

## Order and rough size

| Milestone | Size | Notes |
|---|---|---|
| M0 harness, oracle, front end | M | every later gate rests on it |
| M1 database layer | L | FM-index + order correction, subject chunking, ASN.1 Seq-ids |
| M2 query layer | M | DUST, masking, query splitting |
| M3 scoring and statistics | M | deterministic C, float order matters |
| M4 seeding and ungapped | M | discontiguous templates, two-hit |
| M5 gapped | L | greedy is the one new algorithm |
| M6 traceback and hit saving | L | heap pruning, culling, best-hit filters |
| M7 output | S–M | |
| M8 performance | open | SIMD templates exist except greedy |
| M9 threads | M | the batching chain is the hard part |

Usable checkpoints:
- after **M6**: every task end to end with `-outfmt 6 std`;
- after **M7**: any column.

## Risks and open questions

- **Oracle drift.** RMBlast's `blastn` is expected to match stock 2.17.0
  on BLAST's default scoring. M0 checks this rather than assuming it.
- **`max_target_seqs` semantics.** BLAST prunes the hit list in prelim by
  a score that isn't the final one, so the kept subjects can differ from
  "the top N by final e-value". We copy the behaviour, not the
  documentation.
- **Floating point.** E-values, bit scores and the length adjustment must
  use the same operations in the same order as C. libm `log`/`exp` results
  can differ across platforms. Record any platform dependence instead of
  hiding it.
- **Greedy alignment exactness.** Its offset arrays and tie handling are
  intricate. Port it scalar and verify per HSP before any speed work.
- **FM-index order correction.** The order contract must hold for every
  lookup table kind and scan stride, and for discontiguous templates.
  Before the index is trusted, check it against the existing sorted index
  on the 670 captured calls and on the blastn corpus. Locate cost on very
  repetitive databases is the main performance unknown.
- **Serial query batching.** BLAST's batch boundaries depend on the
  previous batch's extension count, and batch composition sets the lookup
  table. M9 has to parallelise around this chain without changing it.
- **Scope creep in output.** Formats other than 6/7 are excluded; adding
  one later reuses the same HSP structs.
