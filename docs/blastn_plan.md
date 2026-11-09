# Plan: blast-rs as a general `blastn` replacement

Written 2026-11-09. Status: **planned, not started.**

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
- `-num_threads` inside one call, with output identical to one thread.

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

- **RMBlast's `blastn`** (`~/rmfast-work/tools/rmblast-2.17.1/bin/`) is
  expected to serve.
  - The -RMH- patch should change results only when the scoring matrix
    differs from BLAST's default scoring (`-matrix`, complexity adjust,
    `-mask_level`). On reward/penalty scoring it should behave like stock
    blastn 2.17.0.
  - M0 confirms this: a stock NCBI 2.17.0 release binary
    (`ncbi-blast-2.17.0+-x64-linux.tar.gz`) and RMBlast's `blastn` run the
    whole corpus × option matrix, and their rows must agree.
  - If they agree, RMBlast's copy is the oracle, and we keep one BLAST
    install for both modes.
  - Any disagreement is recorded here, and the stock binary is the oracle
    for the affected options.
- `makeblastdb` 2.17 for databases (ours is already byte-identical for
  non-`-parse_seqids` builds; M7 extends it).

## What we have vs. what's new

| Component | Today (rmblastn port) | Needed for blastn |
|---|---|---|
| Lookup tables (small / standard / MB contiguous) | all three kinds and their extenders, in BLAST's hit order (`seed.rs`) | the same; add discontiguous MB templates (dc-megablast) |
| Database index | **library side indexed**: every DB position as a `u64` sorted by its next 16 bases (8 bytes per base), merged against the query's words and replayed in BLAST's hit order | **FM-index over the database with order correction** (M7): well under a byte per base, built once and stored next to the BLAST DB, with the same order replay |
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
| Threads | one call is single-threaded | intra-call threads with deterministic merge |

## Milestones

Each milestone ends with a conformance gate: the oracle and blast-rs run
on the corpus × option matrix for that milestone, and every `-outfmt 6`
row is identical with **all supported columns** selected. Per-stage digests
are added only where a failure needs locating, as in the rmblastn port.

### M0. Harness, oracle, front end

1. Fetch the stock blastn 2.17.0 binary and confirm RMBlast's `blastn`
   matches it on the corpus with default scoring (record the result here).
2. **Corpus** (in `~/rmfast-work/blastn-corpus/`, not in the repo):
   - short reads (Illumina-like, 150 bp; with N);
   - long reads (ONT-like, 10–50 kb, high indel rate);
   - 16S / amplicons against a SILVA slice;
   - viral genomes against each other;
   - bacterial genomes (~5 Mb, crossing the megablast split threshold);
   - a human chromosome slice (> 1 Mb, crossing the blastn split threshold);
   - very short queries (< 30 bp);
   - adversarial cases: all-N, IUPAC codes, lower case, empty records,
     duplicate IDs, Seq-id-like deflines;
   - databases: one small, one multi-volume (forced by
     `-max_file_sz`), one `-parse_seqids`, one larger than RAM on the test
     box.
3. **Option matrix:** per task, the defaults plus sweeps of word size,
   reward/penalty/gap costs (every supported combination), e-value,
   max_target_seqs, max_hsps, culling, strand, ungapped, dust on/off/params,
   lcase, soft masking, perc_identity, qcov_hsp_perc.
4. `tests/blastn_conformance.sh`: runs both programs and compares rows.
   Failures print the first differing row, with query and subject.
5. **`blastn` binary skeleton.** It parses BLAST's argument syntax with
   BLAST's task defaults (`blast_nucl_options.cpp`, `disc_nucl_options.cpp`,
   `blast_options_handle.cpp`) and option constraints (`blast_args.cpp`).
   It refuses everything not yet supported. Exact error-message wording is
   not a goal; refusing what BLAST refuses is.
6. **Internal options struct.** This replaces `SearchParams::from_rmblastn_args`
   as the single source of truth. rmblastn becomes one preset of it
   (matrix scoring, RMBlast statistics).

### M1. `-task blastn`, small databases, unmasked, `-outfmt 6/7`

This is the closest to what exists: same pipeline, different scoring and
statistics.

1. **Scoring from reward/penalty.** Build the matrix as
   `BlastScoreBlkNuclMatrixCreate` does, ambiguity-code rows included
   (they are averages, not the same as RepeatMasker's matrix files). Also:
   - the supported reward/penalty/gap combinations and BLAST's rejection of
     the others (`Blast_KarlinBlkNuclGappedCalc`, the `blastn_values_*`
     tables);
   - non-affine gap costs (0/0) as BLAST resolves them.
2. **Statistics:**
   - ungapped KA (computed) and gapped KA (from the tables), with alpha/beta;
   - `BLAST_Cutoffs`, both the e-value-driven path and the gap trigger
     (27 bits);
   - `reduced_nucl_cutoff_score`;
   - X-drops converted from bits (20 / 30 / 100);
   - length adjustment and effective search space over the whole database.

   Source: `blast_stat.c`, `blast_parameters.c`, `blast_setup.c`.
3. **E-values and bit scores** on every HSP, with BLAST's exact float
   operations and order.
4. **Hit saving:**
   - the e-value cutoff in prelim and traceback;
   - `hitlist_size` pruning (prelim keeps a heap; traceback re-sorts; the
     known `max_target_seqs` semantics);
   - `-max_hsps`, `-perc_identity`, `-qcov_hsp_perc`;
   - `min_diag_separation` (50 for blastn) in containment checks.

   Source: `blast_hits.c`, `blast_traceback.c`, `blast_engine.c`.
5. **HSP filters:** `-culling_limit` (`hspfilter_culling.c`) and
   best-hit (`hspfilter_besthit.c`), with their writer/pipe order.
6. **Final ordering** of subjects and of HSPs within a subject (e-value,
   then score, then subject OID, then coordinates; check every tie-breaker
   against the source).
7. `-strand`, `-query_loc`, `-ungapped`, `-searchsp`, `-dbsize`.
8. **`-outfmt 6/7`:**
   - every non-taxonomy column from `format_flags.cpp` / `tabular.cpp`;
   - BLAST's number formatting (e-value precision bands, bit score rounding,
     `pident` to 3 decimals);
   - `btop`;
   - `qcovs` / `qcovus` (per subject, over all HSPs);
   - frames and `sstrand`;
   - the `7` header and the "hits found" line.

   For ID columns on plain databases, take the first token of the defline;
   full Seq-id handling comes in M7.

**Gate:** corpus × options for `-task blastn`. The rmblastn regression
passes too.

### M2. Query masking

1. **Symmetric DUST** (`dustmask/symdust.cpp`; level 20, window 64,
   linker 1, and the `-dust "l w k"` form), applied per query and per strand
   as `dust_filter.cpp` does.
2. **Mask at hash** (soft masking, the default): masked regions are left
   out of the lookup table but still extended through. Hard masking
   (`-soft_masking false`) replaces them with N before search.
3. `-lcase_masking`.
4. Masked spans clipped by `-query_loc` and by query chunks.

**Gate:** M1's matrix with masking on (the default) and off.

### M3. `-task blastn-short`

- Word size 7, reward/penalty 1/−3, e-value 1000, no filtering.
- Small lookup table (already ported).
- Short-query statistics edge cases: the length adjustment exceeds the
  query length, and contexts are invalid.

**Gate:** short-query corpus.

### M4. Megablast (the default task)

1. **Megablast lookup table** with BLAST's choice of `lut` and scan stride
   for word sizes 16–64+ and query sizes. Seeding is mostly ported; verify
   it at word size 28 and its sweep.
2. **Greedy gapped alignment** (`greedy_align.c`):
   - `BLAST_GreedyAlign`, the non-affine case (the default 0/0 gap costs,
     with costs derived from reward/penalty);
   - `BLAST_AffineGreedyAlign`, used when gap costs are given;
   - both in score-only mode for prelim and in traceback mode, with the
     X-drop in score units (`BLAST_GAP_X_DROPOFF_GREEDY` = 25 bits) and
     BLAST's diagonal bookkeeping;
   - its integration in `blast_gapalign.c`: `BLAST_GreedyGappedAlignment`,
     the seed-point choice, and the `MB_HSP` containment checks
     (`min_diag_separation` 6).
3. Greedy traceback: the edit script and its conversion, and the
   ambiguity re-evaluation that the greedy path does differently from DP.
4. **SIMD for greedy:** port it exact and scalar first; vectorise only
   what the profile asks for.

**Gate:** corpus × megablast options (word sizes, gap costs, reward/penalty).

### M5. `-task dc-megablast`

1. **Discontiguous templates** (`blast_nalookup.c`, `blast_nascan.c`):
   - template types 0/1/2 (coding / optimal / both);
   - lengths 16/18/21;
   - word size 11/12;
   - the two-template scan and its hit order.
2. **Two-hit ungapped triggering**: window 40, the diagonal table and
   `last_hit` bookkeeping for two hits (`na_ungapped.c`).
3. DP gapped stage (already ported) with dc-megablast's scoring defaults.

**Gate:** corpus × dc-megablast options.

### M6. Long queries

- `split_query.c` / `split_query_cxx.cpp`:
  - the chunk size per program (1 Mb for blastn, 5 Mb for megablast and
    dc-megablast) and the overlap;
  - context mapping;
  - masked locations per chunk;
  - the HSP merge across chunk boundaries (`Blast_HSPListsMerge`, its
    containment and overlap rules);
  - statistics over the whole query, not per chunk.
- This must be exact. The existing performance mode feeds whole sequences
  differently, which is a different contract, so it is not a substitute.

**Gate:** > 1 Mb and > 5 Mb queries under each task.

### M7. Databases and Seq-ids

1. **FM-index over the database, with order correction.** Identical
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
     sort the hits into BLAST's scan order:
     - subject offset at the scan stride;
     - within one offset, the lookup chain's order (decreasing `q_off` for
       megablast, increasing for the small and standard tables);
     - then the word-extension rule that decides which offset reports a
       word. Same rule set as `seed.rs`.

     `seed.rs` already proves this contract on all 670 captured calls by
     merging sorted tables; only the index underneath changes. Discontiguous
     templates (M5) need a spaced-word variant: index lookups per template
     position set, or a check after a contiguous core match. The design
     choice is part of M5.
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
     database's `.nsq` size and modification time, as `Libraries` does now.
     The BLAST database stays the source of truth for sequences, headers
     and statistics.
   - **Prior art:** BWA / bowtie2 for FM-index seeding; Myers's FastGA
     for sorted-merge seeding (already used in `seed.rs`).
   - **Small databases:** keep today's sorted index for repeat libraries
     if it remains faster there. Choose per database; both give identical
     results by the order contract.
2. **Multi-volume databases and `.nal` alias files**, including database
   length and sequence count for the statistics, and alias-file overrides
   (`LENGTH`, `NSEQ`).
3. **Several `-db` names** (one virtual database).
4. **`-parse_seqids` databases:**
   - Seq-ids in the ASN.1 headers (`.nhr` BER decode) and the
     `.nog`/`.nos`/`.not` lookups;
   - `makeblastdb -parse_seqids`, extending our byte-identical builder;
   - the ID columns `sseqid`, `sallseqid`, `sacc`, `saccver`, `sgi`,
     `sallgi`, `stitle`, `salltitles`.
5. **Query Seq-ids:**
   - defline parsing (`CFastaReader` with blastn's flags);
   - `qseqid` / `qacc` / `qaccver` / `qgi`;
   - `Query_N` / `lcl|` handling;
   - `-parse_deflines`.
6. **`-subject` / `-subject_loc`** (the two-sequence mode):
   - each subject as its own search space and statistics;
   - the different output ordering;
   - several subjects in one FASTA.

**Gate:** each DB shape, and `-subject` vs `-db` on the same data.

### M8. Threads inside one call

- `-num_threads N`:
  - BLAST's database-chunk threading (`-mt_mode 0`) and query threading
    (`-mt_mode 1`, from 2.12);
  - the merge into the single-thread result, as BLAST's final sort produces
    it.

  Output must equal `-num_threads 1`.
- Our scheduler doesn't have to mirror BLAST's. It only has to merge
  deterministically: rayon over subjects or chunks, with a stable final
  sort.

**Gate:** each task at 1, 4 and 16 threads, outputs identical to each other
and to the oracle.

### M9. Performance pass

- Profile each task on the corpus against blastn 2.17 at equal threads.
- Expected hot spots:
  - megablast: the greedy aligner and the DB scan;
  - blastn: ungapped and gapped (the SIMD kernels already exist).
- The rule is unchanged: no speed-up that changes a row.

## Order and rough size

| Milestone | Size | Notes |
|---|---|---|
| M0 harness + front end | M | worth doing carefully; every later gate rests on it |
| M1 blastn task, stats, filters, outfmt 6/7 | L | biggest by line count; mostly porting deterministic C |
| M2 masking | S–M | symdust is ~300 lines |
| M3 blastn-short | S | mostly M1's edge cases |
| M4 megablast / greedy | L | the one new algorithm; the default task, so high value |
| M5 dc-megablast | M | templates + two-hit |
| M6 long queries | M | merge rules are subtle |
| M7 databases / Seq-ids | L | the FM-index with order correction is the main design change; ASN.1 header decode |
| M8 threads | S–M | deterministic merge |
| M9 performance | open | |

Usable checkpoints:

- after **M1 + M2**: `blastn -task blastn` on small databases;
- after **M4**: the default `blastn` on small databases;
- after **M7**: any database.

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
- **Scope creep in output.** Formats other than 6/7 are excluded; adding
  one later reuses the same HSP structs.
