# Decisions and ground rules

## Identical output is the policy for anything MaskerAide uses

> "Identical output would be the policy, here." (2026-09-25)

Exact mode must reproduce rmblastn's output byte for byte on the captured
calls. Speedups that change which hits are found (two-hit seeding, frequency
caps, chaining that skips lone seeds, adaptive seeds) belong only in research
modes.

## No GPU work

> "GPU acceleration is not something I'm very interested in simply because
> the hardware specificity tradeoff is never worthwhile." (2026-09-28)

Target commodity CPUs: portable SIMD (SSE2/AVX2 with fallbacks, or Rust
`std::simd` / `wide`-style crates) and ordinary threads. GPU papers are in
`research.md` only for their algorithmic ideas.

## Efficiency over scale

Get the most out of each CPU-second. Don't answer performance questions with
"more nodes". (Carried over from the MaskerAide work.)

## Pick fights: incremental, not a big-bang port

> "So picking and choosing fights is wiser. [...] Not as realistic with so
> many moving parts." (2026-09-25)

A full blastn port has many fidelity details (see `blast_internals.md`). So
the path is to replace BLAST's hot routines with Rust **inside rmblastn**,
each proven byte-identical, and to grow outward only when it pays. The
long-term goal remains a standalone Rust engine:

> "a genuine rust port of just blastn with flexibility for things like
> alternative matrices, multiple kmer-size chaining options, strobemer
> chaining, modern parallelism, and compute modernizations ala SIMD would be
> a revelation." (2026-09-28)

## Bandwidth

> "I REALLY want to do that project. On the other, I REALLY don't have THAT
> kind of bandwidth." (2026-09-25)

Parked, not rejected. Start with the cheap measurements in PLAN.md phase 0.

## Licensing

- NCBI BLAST source is **public domain** (a US Government Work; see the
  notice at the top of every core file). A Rust port or derivative carries no
  licence constraint from BLAST itself.
- RMBlast: the RMBlast 2.17.1 release is distributed under NCBI's
  public-domain notice (`LICENSE.rmblast` in the release tarball). MaskerAide
  redistributes those binaries since 2026-09-28. The patch file itself
  (`isb-2.17.1+-rmblast.patch.gz`) has no header of its own, so the release's
  notice is the operative statement for the RMBlast-specific code
  (`matrix_only_scoring`, complexity adjustment, `-mask_level`).
- For contrast: TRF is AGPL-3, which is why MaskerAide runs it as a separate
  `trf-server` process rather than linking it.

## Decided for the blastn generalisation (2026-11-09)

- **blast-rs is a superset of BLAST and RMBlast** (user, 2026-11-09).
  - For each task or feature, the more feature-complete of the two tools
    is the target, and its output is the reference.
  - RMBlast adds custom and extended matrices (`-matrix`,
    `-complexity_adjust`, `-mask_level`, the matrix statistics options) and
    extra tabular columns (`kdiv`, `cpg_kdiv`, `perc_sub`, …). blast-rs
    offers them in every mode.
  - Where one tool fails and the other doesn't (empty records: stock skips
    them, RMBlast stops), the working behaviour is the target.
  - Where both work but differ on the same input, the difference is
    recorded here.

- **Output independent of thread count.** blast-rs reproduces
  single-thread BLAST for any `-num_threads` (BLAST's own output isn't:
  docs/spec/seed_order.md §6).
- **One FASTA reader** (`needletail`) with per-use transforms
  (`src/fasta.rs`; `src/subjects.rs` is the first transform).
- **Deliberate departures from BLAST** are listed in `plan.md`.
  They cover empty records, `-clean-input`, ID lengths, custom matrices,
  scoring with no valid statistics, and `blastn -task rmblastn`.
- **The database format will be revised** for efficiency once the
  pipeline works. BLAST's format is read exactly in the meantime.

## Scoring matrices belong to task rmblastn (user, 2026-11-10)

The default invocation behaves like BLAST: a user copies a blastn command
line, and stock blastn has no `-matrix` (only `-reward`/`-penalty`).
RMBlast's matrix scoring is its matrix-only mode (`matrix_only_scoring`,
set only when reward = penalty = 0, i.e. the rmblastn task): exact
ungapped extensions, no greedy extension, raw-score statistics. RMBlast's
other tasks with `-matrix` run a hybrid (the 4-base approximate pass
filters by reward/penalty, the matrix scores). So:
- `-matrix`, `-matrix_lambda`, `-matrix_k`, `-matrix_alpha`, `-matrix_beta`
  and `-complexity_adjust` (which needs the matrix's FREQS) are refused
  unless the task is rmblastn, in blastn and rmblastn alike (input error
  naming the option);
- the hybrid is not reproduced, not even under `-warts-and-all` (stock
  BLAST never produces it);
- `-mask_level` stays available in every task (a hit filter, not scoring).
Gate: seed_scan_gate `mx_*` (task rmblastn at word sizes 7–28, SmallNa/MB,
array/hash, lower case, minus strand, two matrices) vs rmblastn.digest.

## Warts-and-all mode (user, 2026-11-09)

Clearly wrong BLAST behaviour, meaning output that is wrong rather than a
crash or a refusal, is **corrected by default**. **`-warts-and-all`** (also
`--warts-and-all`) reproduces it exactly, for byte-identity with BLAST.
Where BLAST doesn't hit the defect, both modes give the same output.

Crashes are not "warts": they have no output to reproduce. They stay
departures (refused up front or handled; plan.md, "Deliberate
departures").

Register of warts (add each one as it is found; each also gets an entry, with
why it is wrong, in [blast_bugs.md](blast_bugs.md)):

| Wart | Default (corrected) | `-warts-and-all` | Where |
|---|---|---|---|
| Effective search space overflow: `eff_db × (qlen − adj)` is an `Int8` multiply that wraps (negative for `-dbsize 1e15` or nt-sized databases with long queries), so the cutoff is 1 and e-values print as 0.0 | the exact product (`i128`), equal to BLAST's wherever BLAST doesn't overflow | BLAST's wrapping product | `stats::eff_lengths`; gate `ka_gate.py` (both modes) |
| DUST back-only merge (symdust.cpp:197–198): an interval saved on a restart pass that starts before `res.back().first` only extends `.second`, so `[b.first, back.first)` is lost (~1% of 3 kb queries at `20 64 1`; dust_compat_plan.md §5). Decided (user, 2026-11-10) | proper union of all saved intervals (`DustMerge::Union`) | `DustMerge::BackOnly` | `mask::dust`; gate `dust_gate.py` (both modes) |
| WindowMasker replaces DUST and lower-case masks (even an explicit `-lcase_masking`) when `-window_masker_db/-taxid` is given (mask_ultra_windowmasker.md §2.1, §2.5). Decided (user, 2026-11-10) | union with every other masker | BLAST's replacement, also when WindowMasker finds nothing (the query then has no masks at all) | `mask::MaskConfig::final_masks`; checked vs blastn `-outfmt 11` |
| WindowMasker with `-strand minus`: blastn masks the reverse complement of the range but adds the positions to the range start unflipped, so the masks land mirrored (winmask_filter.cpp `s_BuildMaskedRanges`; mask_ultra_windowmasker.md §2.6). Clearly wrong output, so registered under the standing warts-and-all rule (2026-11-10) | the plus-strand masks (as `-strand plus/both` get) | the mirrored masks | `winmask::mask_query_blast`; winmask_gate.py |
| Chunk masks of a split query, restriction off by one: `TMaskedQueryRegions::RestrictToSeqInt` reads the chunk interval's inclusive end as exclusive and writes the clipped exclusive end back as inclusive, so every stored mask ending inside a chunk grows by one base (and neighbouring masks can then touch without being merged, which leaves empty inverted lookup segments). Registered 2026-11-10 under the standing rule | the proper intersection | BLAST's restriction | `query_layer::chunk_masks`; seed_scan_gate `sp_*` cases (our side runs `-warts-and-all`); default differs in 13 of 17 split cases |
| Chunk masks of a split query with `-query_loc`: the stored masks (full-record coordinates) are restricted to the chunk interval *without* the `-query_loc` offset (`s_SetSplitQuerySeqInterval(…, 0, …)`), so in each chunk the masks of the last `from` bases are lost (only DUST's per-chunk rerun covers them; lower case is lost there). Registered 2026-11-10 | the proper intersection | BLAST's restriction | same; `sp_loc_lc`: 12,846 seeds under BLAST's masks vs 7,622 with the correct ones |
| Best-hit list rebuild (hspfilter_besthit.c `s_ExportToHitlist`/`s_ImportFromHitlist`, when a query's list passes `2*count`): the rebuild prunes nothing (its hit list is sized to the HSP count) and re-imports entries without the `len*overhang` widening, so rebuilt hits are harder to remove and worse at rejecting newcomers. Decided (user, 2026-11-11): skip the rebuild | no rebuild; entries keep their widening | BLAST's export/re-import | `engine::hspfilter::BestHit`; e2e cull/bh cases (ours `-warts-and-all`) |
| Culling misses dominators (hspfilter_culling.c `s_SaveHSP`): a new HSP is tested only against HSPs on its descent path, not those stored below the node where it stops, though they can overlap it heavily; so results depend on the tree shape (split at 20 HSPs per leaf). Decided (user, 2026-11-11) | exact: every stored HSP overlapping the new one is tested, both directions, with `s_DominateTest` (interval index by length class; unit test vs an all-pairs reference) | BLAST's tree | `engine::hspfilter::Culling`; same gate |
| Culling subtree markdown (`s_ProcessCTree` → `s_MarkDownCTree`): an HSP covering a node's whole range takes one merit from every HSP in that subtree without the dominance test, a speed shortcut; on the gate data 7 of ~3,100 markdowns hit HSPs it doesn't dominate, 5 of which dominate it (none fatal there). Decided (user, 2026-11-11) | the dominance test for each (part of the exact mode above) | BLAST's markdown | same; also selectable alone: `-culling-algo blast` (BLAST's tree and markdown without the other warts; user 2026-11-18: the most debatable wart, so made easy to match) |
| `-subject_besthit` early pass (blast_engine.c, after each subject chunk's `Blast_HSPListsMerge`): best-hit deconfliction runs on preliminary scores and extents (gapped: before traceback; ungapped: 2-bit scores before ambiguity re-evaluation), so an HSP can be removed by one that later shrinks, loses score or is deleted. Heuristically defensible but breaks the deconfliction rule: choose the best hit by the best evaluation available. Decided (user, 2026-11-11); measured on the gate's 108 best-hit cases: 20 change, 76 rows lost and 308 gained of 152,722 | best-hit only in the final pass (`s_FilterBlastResults`), on final scores | BLAST's per-chunk pass as well | `engine::run` chunk tail; e2e sbh cases (ours `-warts-and-all`) |
| Identities depend on the requested columns (tabular.cpp `SetFields` with `SetNoFetch`): without `qseq sseq positive ppos btop` the nident, pident and mismatch columns come from the traceback's count, with one of them from the printed letters. Under `-db_hard_mask` the traceback sees masked subject bases as `B`, so the same alignment reports fewer identities when no sequence column is asked for. Decided (user, 2026-11-11): "A reporting option should change what's reported, not what was done inside the program." Revised (user, 2026-11-22): "the hard mask SHOULD be applied in all cases when a user asks for it" (was: identities from the real letters always) | the mask in every column: masked subject bases (`render::MASKED`, `Target::hard_mask_window`) print as N in sseq/btop/cigar_eqx and are never identities, so nident/pident/mismatch/positive equal the traceback's count (= stock without sequence columns) | BLAST's column-dependent source, decided by the *requested* columns (the store always keeps btop; fixed 2026-11-22, it had used the stored ones: `dbm/*/hard/noseq_std`, `7`, `err/plus11` differed) | `output::tabular` and `output::store::writer`; e2e `dbm/` 150/150 (ours `-warts-and-all`); default checked against stock's no-sequence-column count on 16 searches × 5 column sets (0 differ); `render::tests::masked_subject_bases` |
| Taxonomy filter without `taxonomy4blast.sqlite3` (blast_args.cpp `s_GetTaxIDList`): when the taxonomy database is missing, stock warns and then inserts none of the user's taxids, so the empty list filters nothing: `-taxids 224325` on db16S searches the whole database (215 rows for one query instead of 1). Registered 2026-11-11 | an error naming the missing file (or `-no_taxid_expansion`) | the warning and the unfiltered search | `dbfilter::TaxFilter::new`; e2e `flt/tax/*/notaxdb` (ours `-warts-and-all`) |
| Approximate lengths in filtered statistics (seqdbimpl.cpp `x_ScanTotals(approx = true)` → `GetSeqLengthApprox`): with `-gilist`/`-seqidlist` (or negatives), the database length and count the statistics use are rescanned over the sequences left, but each length is approximated as packed bytes × 4 + `oid & 3` — a speed shortcut that shifts e-values (db16S, 3-entry list: effective search space 261,075 vs 260,898 exact; e-value `1.59e-31` vs `1.58e-31`). Registered 2026-11-11 under the speed-heuristic rule | exact lengths | BLAST's approximation (also max/min length) | `seqdb::SeqDb::apply_filter`; e2e `flt/` cases (ours `-warts-and-all`) |
| `gi|` entries in a `-seqidlist` on a v5 database (seqdbgilistset.cpp `s_ProcessSeqIDsForV5`): silently dropped, and a list left empty filters nothing ("Empty seqid list" warning only), so `-seqidlist` naming `gi|343198840` returns hits from 20 other subjects of db16S. Registered 2026-11-11 | gi entries match gis | dropped; an emptied list filters nothing | `seqdb::IdFilter`; same gate |
| qcovus range corruption (W1; align_format_util.cpp `GetUniqSeqCoverage`): a leftover subject piece whose end column is a query gap maps to query position −1 (`0xFFFFFFFF` in a `CRange<TSeqPos>`), and the bad range breaks the `CRangeCollection`'s sort order, whose binary-search merges then lose or invent coverage; values above 100 and above qcovs appear (conformance c0266: 116 on 43 rows). Decided (user, 2026-11-11) | each piece maps to the query residues aligned inside its columns, in a proper interval set (c0266: 89 on those rows) | BLAST's range collection, verbatim (`tabular::rangecoll`) | `blastn::tabular::qcovus`; conformance.sh (ours `-warts-and-all`) |
| `-subject` with `-parse_deflines` and a local `Subject_*` id (W3; showdefline.cpp `GetSeqIdList`): sseqid, sacc, saccver and sgi show the title's first word instead of the id, while sallseqid and sallacc keep the id (`>Subject_77 foo`: sseqid `foo`, sallseqid `Subject_77`). Decided (user, 2026-11-11) | the id in every column | BLAST's replacement | `blastn::tabular::SubjectInfo`; e2e `tab/pd/` (ours `-warts-and-all`) |
| qlen and qcovs with `-query_loc` past the query's end (W2): they use the argument's length while qcovhsp uses the searched length (a 600-base query with `-query_loc 501-800`: qlen 300, qcovs 33, qcovhsp 100). Decided (user, 2026-11-11) | the searched length for all three | the argument's length | `blastn::tabular::write` |
| Query coupling through whole-file batches (docs/plans/parts_parallel.md §1.1 C1–C7): BLAST searches the queries of a batch together (batch boundaries from the mixer chain, i.e. from earlier batches' results), so a query's hits depend on its unrelated neighbours in the file and, in stock, on `-num_threads`: diagonals are kept in batch-concatenated coordinates (a hit near the end of query A pairs with query B's first hit on a shared diagonal, C5), the diagonal array/hash is sized and aliased by the batch (C3, C4), the containment trees of the gapped stage and traceback are shaped by the whole batch's HSPs and length (C7: `s_MidpointTreeHasHSPEndpoint`'s list walk unlinks depending on the other queries' entries), and the table type, `lut` and query splitting are batch properties (C2, C6). Evidence (stock 2.17.0, 2026-11-14): 0 differing lines on 10 natural cases at any partition; 37 lines on 2 queries of `frag100-dc-plus` (100-base fragments of one TE, dc-megablast, plus strand), which gain hits by pairing with the previous fragment's seed. Decided (user, 2026-11-14) | each query as if run alone (= stock with that query alone): exact per-query diagonal state, per-query containment trees in the query's own frame, no DiagHash; parts and threads are scheduling only | BLAST's whole-file serial batches (mixer chain, array/hash containers, batch-wide trees), per query part: P parts = stock on P partition files, P = `-query-parts`, else the thread count ("Warts mode in query parts") | `engine::default_plan`/`run_plan`, `ungapped::WordFinder` (exact keys), `gapped::prelim::Replay`, `traceback::list` trees; parts-bench `check.py` (self-consistency, vs stock alone) |
| Database mask algorithm cache (seqdbimpl.cpp `CSeqDB_IdRemapper::GetVolAlgo`): with `-db_soft_mask`/`-db_hard_mask` on a multi-volume database where a volume lacks the requested algorithm, the lookup stores the new (volume, algorithm) key before `RealToVol` throws, so the next masked sequence of that volume hits the cache and reads the stale local id: the masks of whatever algorithm that volume has under it (or, before any successful lookup, an uninitialised value). Evidence (2026-11-11): alias over chr8 halves dusted at level 20 (ids 11) and level 40 (local 11, global 100); `-task blastn -db_soft_mask 11`: stock 1,298 rows vs 1,299 unmasked-volume rows, `-db_hard_mask 100`: 1,305 vs 1,311, i.e. stock masks sequences of the volume without the algorithm. Clearly wrong output (another algorithm's masks). Decided (user, 2026-11-21): "probably we should just report an error" (was: the volume searched unmasked) | an options error (exit 1) naming the volume without the algorithm | **not reproduced** (the stale id depends on the fetch history across stages and batches and, at first use, on uninitialised memory); the same error as the default | `db::mask::DbMasks::open` |

WindowMasker departures (not warts; stock refuses or crashes, so there is no output to reproduce): ascii and oascii counts files are accepted (stock refuses them with "Only optimized binary windowmasker stat files are supported", although its WindowMasker reads them; superset principle); an unreadable `-window_masker_db` is an input error (stock: uncaught exception, exit 255); a `-window_masker_taxid` without a file is an input error up front (stock: engine error at search time, exit 3).

Not a wart, but decided at the same time (user, 2026-11-10): the `sdust` mode uses symdust's end-of-pass flush start, not sdust.c:152's (which drops intervals), so it differs from stock sdust/minimap2 at run ends (dust_compat_plan.md §6).

## Completion scope and organisation (user, 2026-11-11)

From the four planning reports (completion_audit.md, query_split_plan.md,
tabular_plan.md, architecture_audit.md):

- **Default output is tabular.** Without `-outfmt`, blastn writes `-outfmt 6`
  (std columns) instead of BLAST's pairwise report; the search itself (hit-list
  size from `-num_descriptions`/`-num_alignments`) follows BLAST's default
  format. A deliberate departure. Pairwise `-outfmt 1`–`4` is not targeted;
  `-outfmt 0` is a `blastres view` conversion of a search's result database,
  not a search output (user, 2026-11-21; plans/alignment_output.md §3:
  `blastn -outfmt 0` is refused and points there); the other output formats
  and search strategies are undecided.
- **No network options**, ever (`-remote`, `-entrez_query`).
- **One search engine** for every search: the rmblastn program and its
  library API (`rmblastn::call`) converge onto `engine::run` (this is M8, together with wiring the SIMD
  kernels in). Performance mode (whole sequences unsplit, exact diagonal
  tracking) becomes a mode of that engine. *Superseded for query splitting by
  the follow-up below: long queries are chunked as BLAST does by default.*
- **Tabular warts** (tabular_plan.md §4): W1 qcovus range corruption, W2
  `-query_loc` past the query end, W3 `-subject` + `-parse_deflines` with a
  `Subject_*` id are warts (corrected by default, reproduced under
  `-warts-and-all`). **W4** (gb/emb/dbj type in sseqid depending on ids seen
  earlier in the run) is not reproduced in either mode.
- **RMBlast's columns** (kdiv, cpg_kdiv, transi, …) are allowed in both
  programs (superset), since they are computed from the alignment alone.
- Until ported, the blastn program refuses `-parse_deflines`, `-mask_level`,
  `-mask_level_algo` and `-complexity_adjust` (they were accepted and silently
  ignored).
- **Experiments** (grouped DP/traceback, exact-diagonal flag, FM seeder) stay,
  behind feature flags.
- **Packaging:** blast-rs ships everything it needs to build (build.rs and
  vendor/); MaskerAide's `tools/update_blast_rs.sh` copies both.
- Reorganisation: architecture_audit.md §3–4 is the target and order.

### Follow-up (user, 2026-11-11)

- **Long queries are split as BLAST splits them, in the default mode.**
  Chunking and the chunk merge are BLAST's design, not a wart, so the default
  output matches stock for any query length. Individual merge defects
  (query_split_plan.md D1–D6) still follow the warts rule: corrected by default
  only once shown to be bugs (evidence of inconsistency), reproduced under
  `-warts-and-all`. Searching whole queries unsplit stays performance mode,
  opt-in.
- **The structural refactor** (architecture_audit.md) is done before threading
  (M9), not interleaved with the identity milestones.
- The remaining small topics take the recommended defaults (user has no
  preference): stderr text is not matched, exit codes are (and the gate
  compares them); input formats: see the next item;
  build the taxonomy database reader; port `-parse_deflines` partly (typed ids,
  bare accessions refused); add CSV `-outfmt 10`; stock's crash on gi-list ids
  (`ids_ps`) is a departure, not reproduced. Search strategies and the
  non-tabular formats stay untargeted until asked for.
- **`-parse_deflines`, partial (2026-11-11, the recommended default the user
  accepted):** typed FASTA ids and bare RefSeq accessions (`NC_…`) are parsed;
  other bare accessions (`AB123456`, typed by NCBI's 25k-line accession
  table) and id ranges (`q1:10-50`) are refused with a message to type the
  id; duplicate query ids are refused (BLAST would search the first
  record's bases for both, W5). Departures, not warts.
- **Malformed input is the user's to fix (user, 2026-11-11).** needletail
  stays the FASTA/FASTQ reader; FASTQ and gzip input are read as it reads
  them (documented extras). Input it can't parse (headerless text, a
  trailing empty record, …) is refused with a message naming the file and
  asking the user to fix it; stock BLAST's lenient handling of such files is
  not reproduced (a departure, not a wart, and not gated). Pipes and FIFOs
  are read like files (fixed: they read as empty). An empty `-subject` file
  is an error, as in stock.
- **CIGAR columns (user, 2026-11-11)**, a blast-rs extension for
  interoperability (tabular → PAF/SAM, viewable alignments): `cigar` (with
  `M`) and `cigar_eqx` (with `=`/`X`), PAF/SAM style. The query is the read
  and the subject the reference; operations run along the subject's
  forward strand (minus-strand hits have the query reverse-complemented),
  `I` = query bases missing from the subject, `D` = subject bases missing
  from the query, no clipping (the coordinate columns give it), as
  minimap2's `cg:Z`. Not BLAST's `-outfmt 17` convention, which treats the
  query as the reference and the subject as the read. Stock BLAST ignores
  these names, so it prints fewer columns for the same command line.
- **MaskerAide is a separate tool, not part of blast-rs (user,
  2026-11-11).** blast-rs is called by MaskerAide, never the reverse; it is
  one external consumer of the library API (`rmblastn::call`,
  `makeblastdb::run`), which stays stable for it.
- **`-filtering_db` waits until after the engine and threading (user,
  2026-11-11):** it is a query mask step, independent of the search.
- **Kernel selection (user, 2026-11-11):** the engine may choose among its
  identical-output kernels (ungapped: SIMD/profile/scalar; gapped: lanes,
  waves, one DP at a time; seeding: dense or sparse lookup) per batch or
  chunk, and the choice may adapt during a run; output never depends on it
  and the choices are counted. Rules come from properties of the inputs
  (matrix and X-drop ranges, table size vs batch size) or from what the
  current run measures (e.g. the share of initial HSPs skipped as
  contained). A data feature such as a typical extension length is not
  baked in as a constant unless shown consistent across many datasets
  ("otherwise we're baking in a data feature as a design choice").
- **Order (user, 2026-11-11):** a reasonable engine first (SIMD wiring, wave
  scheduler, sparse lookup, selector), then the structural reorganisation,
  then parallelism: "No point building a parallel architecture around parts
  we're going to shift."
- **Algorithmic choices are not warts (user, 2026-11-11).** Behaviour that is
  BLAST's design rather than a clear bug or defect, but arguably undesirable
  (query chunking and its chunk-size dependence, the merge rules D1–D6,
  X-drop rather than optimal local alignment, …), stays BLAST's in the
  default mode. Alternatives become a set of separate, non-default flags,
  addressed later. `-warts-and-all` stays for demonstrated defects only.

## Performance mode in the engine (user, 2026-11-12)

`-perf-mode` (blast-rs option, off by default) is a departure: each query is
searched alone and whole (no BLAST query splitting), and the word finder
keeps exact per-diagonal state instead of BLAST's diagonal array/hash
(which alias diagonals and take over stale cells). Diagonal keys stay
BLAST's, over the query's concatenated strands. Evidence that it matches
BLAST given each sequence alone is empirical (all 646 captured RepeatMasker
calls identical; the old perf pipeline, 670 calls), not a proof, hence
opt-in. M8 adds the library-indexed seeder (perf.rs `WordIndex`) as a
second seeder for this mode, chosen by input sizes and gated identical to
the scan seeder; region streaming (warm-up windows) waits for M9 threads.

Update (2026-11-14): the default mode now has these semantics (each query
as if alone, exact per-query diagonal state; see "Query coupling through
whole-file batches"), and `-perf-mode` is the default without query
splitting (each query searched whole), run through the same in-memory
parts. Its output is unchanged on the 646 captured calls and the 16S cases.

## Warts mode in query parts (user, 2026-11-14)

"Warts should scale … with the partitioning approach … some will choose to
run it for continuity reasons." With P > 1, `-warts-and-all` cuts the query
file into P contiguous parts in memory and searches each part with BLAST's
whole-file semantics, as if that part were the whole query file (its own
batch-size mixer chain from the first size, batches, array/hash
containers, batch-wide trees, query splitting): parts run in parallel,
output is committed in query order. The output equals stock blastn T=1 run
on the same P partition files, outputs concatenated: what users who
partition by hand get today. Output depends on P (BLAST's query coupling,
"Query coupling through whole-file batches" in the warts register), so P is
fixed by a documented rule on the options alone and recorded.

- **P rule.** `-query-parts N` (blast-rs option, `-warts-and-all` only;
  refused without it), else the thread count as given: `-threads`, else
  `-num_threads`. Not capped at the CPU count and not read from
  `BLAST_RS_THREADS`, so P never depends on the machine. `-num_threads 1`
  (the default) = one part = the whole file = byte-identical to stock T=1,
  as before; `-query-parts 1` keeps the whole file at any thread count
  (serial batch chain, today's behaviour). The result database's run record
  (`output::store`) records `query_parts`.
- **Split rule** (`query::batch::query_parts`), exactly the benchmark's disk
  partitioner (`bench/datasets/derive.py partition`, used by
  new_tetrimmer/anvil/blastrs_tests/prepare.sh): with `len_i` record i's
  length as read (every record, empty ones too; masks and `-query_loc` do
  not count), `cum_i` the sum of the lengths before it and `tot` the sum of
  all (1 if 0), record i goes to part
  `min(P − 1, ⌊(2·cum_i + len_i)·P / (2·tot)⌋)`, the part holding its
  midpoint on the cumulative-bases axis. Contiguous and monotone; ties
  cannot arise (integer floor). Parts that get no record (fewer records
  than P, or a record longer than a part) are left out, as the bench skips
  empty part files; so at most min(P, records) parts. Lengths: blast-rs
  counts the residues it keeps, derive.py the letters on the sequence
  lines; equal for nucleotide FASTA (they would differ only for characters
  BLAST's reader drops, e.g. digits).
- **Inside a part**: the serial warts batch loop unchanged
  (`engine::warts_chain`, the `Runner::Chain` of the one parts framework
  `engine::run_plan`, which the default mode shares); array setups' subject units and a split batch's
  chunk setups still use idle threads, as at P = 1. No speculation.
- **Memory**: at most the scheduler's window (4T) of parts in flight; each
  batch's tables are dropped after the batch; a part run by a helper keeps
  its batches' hit lists until its commit, the caller's part streams.
- **Not reproduced from per-file runs**: file-level framing. Formats with a
  header or footer per output file (`-outfmt 0` report header and footer,
  `-outfmt 7`'s final "BLAST processed" line, XML/JSON documents) are
  written once per run, and `Query_<n>` numbering of id-less records
  continues over the whole file (stock restarts it per partition file).
  Hit rows (`-outfmt 6`, 10, the result databases) equal the concatenation.
- **RepeatMasker / rmblastn**: the API is unchanged; P comes from the call's
  options like every other option. Calls with one query are one part at any
  P.

## Result databases (user, 2026-11-14)

docs/plans/output_db.md (research, then Progress):

- **Text stays the default.** Without `-outfmt` blastn prints `-outfmt 6`;
  nothing about text output changes (it is the identity gate).
- **Three opt-in database formats**, all from one Arrow batch builder and
  losslessly interchangeable: Parquet (zstd, statistics, declared sort
  order), Arrow IPC (Feather v2) and SQLite. Chosen by `-outfmt "parquet|arrow|
  feather|sqlite [columns]"` or, when `-outfmt` is absent, by the `-out`
  extension (`.parquet`, `.arrow`, `.feather`, `.sqlite`, `.db`). No
  DuckDB-native files (their storage version breaks readers).
- **Python helpers return polars** (pandas only via `.to_pandas()`), built on
  Rust helpers (`blast_rs::results`) exposed through PyO3.
- **Text in, too:** BLAST tabular (6, 7, 10, 20; stock's too), SAM and PAF
  import into the same tables; lossy values are kept as printed and missing
  columns are null; viewing an import back in its own format and columns
  gives the text byte for byte.
- **The per-query table is opt-in** (`-query-table`): by default a result
  file holds the hits only, and a query without rows had no alignments (as
  with most read aligners). Database formats are on by default; off-by-
  default features are only for licensing (tantan).

## Combining query maskers: `-mask-combine` (2026-11-18; confirmed by the user: lowercase after the vote, M = final masker list, no chunk re-mask under a vote, vote + warts + WindowMasker refused)

`-mask-combine RULE` sets how the `-mask-algo` maskers' masks become one
query mask (src/query/mask/mod.rs `Combine`, `vote`):

- **`union`** (the default; omitting the option is byte-identical to the
  union of before): every base any listed masker masks.
- **`min:N`** (1 <= N <= M, M the listed maskers): every base at least N
  of them mask. `min:1` is the union; `min:M` is the intersection.
- **`all`**: shorthand for `min:M`, so the rule needn't change with the list.

Why one option with a rule rather than `-mask-min-votes N`: the vote count
has no meaning without the union as its N = 1 case, and a rule keyword
leaves room for other combinations later (e.g. weighted votes) without a
second option; `all` spares retyping M when the list changes.

How a vote counts:

- **Per base, once per masker:** each masker's own ranges are merged first
  (a masker whose ranges overlap or abut votes once), then the bases with
  >= N votes form the mask, merged where it overlaps or abuts (as the
  union is). Ranges of different maskers that only touch share no base.
- **Coordinates:** every masker reports full-query plus-strand coordinates
  over the searched `-query_loc` range, so the vote is the same on either
  strand; `dust` under `-strand minus` runs on the reverse complement as
  before, its masks still in plus-strand coordinates.
- **M is the final list:** `windowmasker` implied by a counts file counts;
  `dust` dropped by `-dust no` (or blastn-short's default) does not.
  `min:N` with N > M is an error from the front end (also `-mask-algo none
  -mask-combine min:1`); `all` of no maskers masks nothing.
- **Lower case (`-lcase_masking`) is not a voter;** it is unioned after the
  vote. It is the user's own explicit mask, not a detector's opinion: as a
  voter it would count as one detector agreeing everywhere it marks (and
  under `all` it would unmask everything not lower case), and BLAST keeps it
  as a separate mask source too.
- **Query splitting (chunks):** by default a chunk re-runs BLAST's own
  maskers (DUST, WindowMasker) on its interval and unions them in
  (docs/spec/query_layer.md §5). Under a vote (N > 1) a chunk keeps the
  whole-query vote restricted to it, with no re-run: a lone re-run masker
  would bring back masks the vote rejected. The chunk masks then equal the
  whole-query masks, as for every other masker.
- **`-warts-and-all` with WindowMasker** replaces every mask with
  WindowMasker's (BLAST's defect); a vote there is refused, since nothing is
  left to vote on.
- **`-mask-out`** writes the combined result (plus lower case).

## Worker processes: `-procs` (2026-11-23)

Anvil (2×64-core EPYC, kernel 4.18), one process at 64 threads on 100M
short reads: 863% CPU, 1106 s system time, 268M minor faults. Every page
fault and every allocator mmap/munmap/madvise goes through the process's
one mmap_lock (no per-VMA locks on 4.18). The structural answer: K worker
processes of about 8 threads (one CCX and its L3), each with its own lock.

- **Option.** `-procs K` (blastn and rmblastn programs; blast-rs option),
  or `-procs auto` = ⌈T/8⌉ (`frontend::PROCS_AUTO_THREADS`). T stays the
  run's thread count (`-threads`, else `-num_threads`); worker i gets T/K
  threads, the remainder one each to the first. K is capped at T. Default
  1: one process, exactly as before. Output never depends on K.
- **One engine.** The parent re-executes its own program with the same
  command line and `BLAST_RS_PROCS_WORKER` set; a worker is the ordinary
  engine (`run_on_inner`) on its threads. The switch is in the shared
  drained result-database search (`output::store::drain`), which both
  programs' text output (rendered from the kept database) and database
  output already go through; the worker protocol is `engine::procs`.
- **Work.** Default mode: a worker's query reader asks the parent for the
  next unit when it runs out: a byte range of the query file cut at record
  starts (`query::window::Starts`, the prescan's reader), about the window
  the worker wants (at most an even share of the file), with its first
  record's run-wide index and `-parse_deflines` count. Workers pull, so
  load balances dynamically; a worker holds about one window ahead. The
  one value the default mode takes from the whole input, the contiguous
  table rule, is computed by the parent as the one-process run computes it
  (records from the start until the choice is settled, else all) and sent
  to every worker. `-warts-and-all`: the parent reads the file once (as
  one process does) and gives each worker a contiguous share of the P
  partitions by threads; partitions are output-relevant and fixed by the
  options, so they map onto workers unchanged.
- **Output.** Workers send result rows, not text: each finished batch's
  result-database rows (Arrow IPC, tagged with its record range), on a
  pipe to the parent, which decodes them and appends them to the run's own
  writer, in completion order as one process's writer thread does; the
  order index puts them in query order, and text is rendered from the
  database at the end as before. So every output (text formats, the kept
  `<out>.parquet`, `-outfmt parquet|arrow|sqlite`, `-query-table`) is the
  one-process run's. No temp files; no reorder buffer (the database takes
  any order), memory bounded by the pipes and a channel of 4K decoded
  batches. `BLAST_RS_TIMING` phase times, faults, stage and scheduler
  counts are summed over the workers; a `timing procs` line gives K, the
  threads per worker, units dispatched and each worker's peak RSS.
- **Shared and split.** The database is memory-mapped by each worker
  (shared through the page cache, never copied). The decoded-subject
  budget (`subjcache::budget(T)`) is split among the workers by threads,
  so the total is unchanged.
- **One process instead** (a one-line note): standard input or a
  compressed query (no byte ranges), `-stream` (text rendered during the
  run), `-warts-and-all` under `$BATCH_SIZE`, a library caller (only the
  programs start workers), a build without the result database.
- **Measured** (workstation, 2026-11-23; 1M real E. coli reads megablast,
  T=8; output identical): K=1 2.73 s wall, 16.5 s user, 1.0 s sys, 426k
  minor faults, 1.70 GB peak; K=2 2.76 s, 17.4/1.5 s, 560k, 0.83+0.87 GB;
  K=4 2.69 s, 16.8/1.5 s, 547k, 4×0.44–0.47 GB. No contention to remove at
  8 threads on WSL2's newer kernel; the target is many-core 4.18 hosts
  (Anvil measurement pending).
- **Failures.** A worker that exits non-zero or ends without its summary
  fails the run with the worker named; the others are killed. Input errors
  found while cutting units fail the run before those records are
  searched.

## Parquet encoded on the search threads (2026-11-24)

With every search thread feeding one writer thread, Parquet encoding and
zstd compression on the writer is a serial stage that grows with the hit
rows (many short reads: the w12 shape). Under `-procs` the parent also
decoded every worker's Arrow IPC rows only to re-encode them.

- **Where.** A batch whose hits (or queries) table has at least
  `ENCODE_ROWS` = 8192 rows is encoded into whole Parquet row groups
  (split at the 1 Mi row limit) on the thread that built its rows
  (`output::store::pq::Encoder`, shared, the file's own writer
  properties); the writer thread only appends the encoded column chunks.
  Smaller batches go to the writer as record batches and join the open
  row group, as before, so a run of tiny batches keeps its file layout (a
  row group costs about 25 us and 100-200 bytes per column).
- **`-procs`.** A Parquet run's workers send each batch's encoded row
  groups as a small Parquet file's bytes (tag `P`; Arrow IPC, tag `I`, for
  small batches and for Arrow/SQLite output); the parent reads only its
  footer and appends the pages unchanged.
- **Output.** Values and the order index are unchanged; row group
  boundaries (so file bytes and sizes) may differ, which no reader depends
  on. Checked 33/33 identical against e1c74ca (text, database views in all
  three formats, warts, `-procs 2`).
- **Measured.** `BLAST_RS_TIMING` adds `timing output build / encode
  (thread-s) / write (s)`. Anvil w12 pending.
- **Memory.** No new tables. An encoded batch takes its record batch's
  place in the writer queue (compressed, so smaller); while it is encoded,
  its thread holds one row group's column writers and pages.

## Text rendered from the result database on threads (2026-11-24)

Text output is rendered from the kept database at the end of a run
(`results::view`). On Anvil w12 (100M reads, T=64) that pass took 127 s
on one thread, more than the search (73 s): the whole remaining gap to 64
disk partitions, which render their text in parallel.

- **How.** A search's own file is cut into units in query order: the
  order index's segments as whole row groups, each sliced into at most
  64 Ki rows (Parquet, read with a row selection), or record batches
  (Arrow IPC) (`results::OrderedUnits`). Threads take units in order,
  read and render them; the writer takes the texts in unit order. A
  thread starts unit k only when the writer has taken all but
  threads + 2 of the units before it. `-outfmt 7` renders rows on the
  threads and assembles query blocks on the writer. Session files,
  `-outfmt 0`, SAM and PAF are unchanged (one thread).
- **Threads.** `blastn` and `rmblastn`: the run's thread count;
  `blastres view -threads N` (default: all cores); library calls
  (`ViewOptions::threads`, default 0 = one thread). Output never depends
  on it.
- **Memory.** About 20 MB per thread (one decoded unit and its text) plus
  at most threads + 2 rendered units; freed when the text is written. At
  T = 64 about 1.3 GB, after the search's own memory is released.
- **Checked.** `blastres view` at 1, 3 and 8 threads == 3b6ee9f's on 32
  files x 5 formats (6, 7, 10, 20, qseq/sseq rebuilt from btop); blastn /
  rmblastn text and databases 33/33 identical. Local (1.24M rows, 19
  units): 0.70 s -> 0.18 s (T4) -> 0.13 s (T8).
- **SAM and PAF** (same units and threads; not streamed during the
  search). Each unit's rows go to records and text 8 Ki rows at a time
  (was: the whole file as tabular text, then every record, then the whole
  output as one string). SAM's `@SQ` lines come from a first pass over
  the subject id and length columns only. FLAG 256 marks a row whose
  query's previous row precedes it (was: a query name seen before; the
  same output unless two query records share an id, user 2026-11-24: not
  a case to keep).
- **Query records** (SAM's SEQ, qseq/sseq rebuilt from btop): a seekable
  query file is prescanned once for a checkpoint every 1024 records; each
  unit reads only its own records from the checkpoint before them (was:
  the whole file in memory, about 15 GB for w12). `-query` must be the
  file the search read: records are taken by position and their ids
  checked (a clear error otherwise; was: looked up by id). Standard input
  or a compressed file: read whole, as before.
- **SAM/PAF measured** (1.24M rows, 179 MB of SAM): SAM 4.44 s / 1.07 GB
  -> T1 3.86 s / 66 MB, T8 0.83 s / 307 MB; PAF 4.10 s / 1.11 GB -> T1
  3.35 s / 57 MB, T8 0.70 s / 290 MB. Identical to 3b6ee9f: 384 SAM/PAF
  views (32 files, recorded and given -query, T1/3/8).

## The run's parts start on the pool's workers (2026-11-24)

Anvil w03 (10,000 blastn-short probes vs gator, default mode) at T=64:
33 parts in flight on 64 threads, 353 s against 211 s for 64 disk
partitions. The calling thread's own part took 335 s; the 32 parts on
workers took 160-186 s, each helped by idle workers. A thread outside
the pool runs its part's nested streams serially (e4d1d49: its spawns
would go to the injector, which busy workers check only when out of
work, and the scope's end waits for them; w10 at T=16 lost 1,295 s that
way). That assumed every worker busy on another part, which fails when
parts are fewer than threads: the caller's part was then the run's tail.

- **Change.** The default mode's drained parts (`run_plan_drained`) and
  streamed windows (`run_stream`) run their scheduler as one of the
  pool's workers (`seq::sched::on_pool`: `install` from outside the
  pool, outside any item; at a run's top level the pool is idle, so the
  injected job starts at once). Every part then spawns its helpers to
  its worker's own deque. The serial rule stays for a thread outside the
  pool inside an item (library callers; `run_plan` without a drain,
  whose sink is not `Send`).
- **Threads.** Unchanged: the caller now waits in `install` while the
  pool's T workers run, where before it ran beside T-1 helpers. No new
  buffers.
- **Checked.** 33/33 blastn/rmblastn cases identical to 3384271 (text
  and databases). Local, 2,000 athal probes, blastn-short, T=8, 5 parts
  (`BLAST_RS_PARTS=5`): the caller's part 36.1 s against 16.2-22.4 s for
  the others, wall 37.8 s -> every part 24.0-26.8 s, wall 28.7 s;
  output identical.

## Open topics

Each entry: what's open, where it shows up, what decides it.

| Topic | Where | Status / what decides it |
|---|---|---|
| Output depends on `CHUNK_SIZE` (query splitting) | query_split_plan.md §5 | **Possible wart (user, 2026-11-11).** A long query is searched in chunks, and the result depends on the chunk size (16S, mts 100: 210 of 400 rows differ at `CHUNK_SIZE=1200`, 26 at 2000), so a query's hits depend on its length relative to the chunk size. Reproduced in both modes for now (the default splits as BLAST does). Candidate causes D1–D6 in query_split_plan.md; deciding it needs the evidence the warts rule asks for. A correction would search unsplit (performance mode) or fix the merge. |
| Alignment-bearing output: `-outfmt bb` preset and on-demand pairwise | plans/alignment_output.md | **Done (2026-11-21, feat/pairwise).** `-outfmt bb` = `6 std qlen slen score btop`; qseq/sseq/SAM/PAF rebuilt from btop + the query FASTA; the pairwise report (`-outfmt 0`) only as `blastres view <store> -outfmt 0` (user: "a blastres call just like the other format exchanges"), byte-identical to stock blastn -outfmt 0 for the same search (tests/gates/pairwise.sh). Masks and per-query statistics recomputed from the run's metadata, no stored columns added. Refused: -subject, -db_soft/hard_mask, -matrix runs, -html, -show_gis, -sorthits/-sorthsps, a -num_descriptions/-num_alignments pair whose larger value is not the run's hit-list size. |
| Subject ambiguities as random bases in the preliminary stages | spec/subject_mode.md (Encoding), spec/gapped_extension.md (Ns), history/ungapped_plan.md C5 | **Possible wart (user, 2026-11-20).** makeblastdb stores each subject ambiguity as a random base (`CRandom` seeded with the subject's length; N any base, 2–3-base codes one of theirs), and the scan, ungapped extension and prelim gapped (DP and greedy) all read that base as real: words can seed through an ambiguity by chance or miss where the true code allows it, and extensions continue or stop on the draw. Traceback rescores with the true codes (greedy: subject N a mismatch), but re-evaluation only shrinks, so a hit lost or shortened in prelim stays lost. Whether a hit near ambiguous bases survives thus depends on the subject's length through the RNG seed. Candidate correction: skip subject words overlapping an ambiguity run (as BLAST already does on the query side; the shared per-subject run lists make it a cursor check) and score subject ambiguities in prelim as traceback does; `-warts-and-all` keeps the substitutes. Decided by evidence first: counters for seeds touching an ambiguity run and final HSPs overlapping one, on gator (assembly-gap Ns) and the 16S db (IUPAC codes). Not started. |
| Writing `-parse_seqids` databases (ID parsing with NCBI's accession table, `.nog/.nos/.not/.nnd/.nni`, LMDB accession tables) | M1 step 2b | **Deferred** until the revised database format is settled. Reading them is done. |
| Revised database format (storage of sequences, ids, lookups; FM-index vs sorted index per seed kind) | M1 step 5, later | Open, with measured recommendations from the seeding tracks (docs/research/seed_fm_findings.md): keep the 2-bit sequence (with makeblastdb's random substitutes) as the source of truth; contiguous seeds from FM-indexes (SA-IS) over large packs (hundreds of Mb or one per volume; the ~5 Mb packs recommended from small databases multiply search cost by the pack count, measured on a 2.16 Gb genome), SA sample 8–16 for seed-heavy databases (~0.8–1.2 B/base); spaced (dc-megablast) seeds from a per-template sorted index (4–8 B/base) or BLAST's scan, not the FM-index (140–780x slower); no index per short sequence. Next: de-duplicate locates on conserved runs. |
| Empty FASTA records in `-subject` / queries | M1 step 3, M2 | Follow stock BLAST: skip with a warning, keep the OID, count it in the totals. The RMBlast oracle stops on them, so the gate needs stock BLAST (e-values / D totals). |
| One sequence-source interface for databases and `-subject` | M1 → M4 | Do it when the search reads subjects; a subject set is an in-memory volume. |
| Scan semantics of BLAST's inverted mask ranges (`(b_i, a_i)` from doubled masks) | M4 | Reproduced as data; how the scanner treats them is decided by the M4 seed digests. |
| Thread-independent diagonal-hash state | M8 | Rebuild or prove irrelevant the hash state at each parallel unit. |
| makeblastdb crashes on gi-only records followed by others | makeblastdb port | blast-rs should build such databases (a departure). Decide with the 2b writer. |
| Network lookups for accession-like headerless FASTA (BLAST fetches from GenBank) | M2 | Not reproduced; refuse or treat as sequence. Decide in M2. |
| rmblastn search parameters from `CoreOptions` | M3/M4 | The front end resolves rmblastn; the search still parses its own options until the engine takes `CoreOptions`. |
| RMBlast's extra tabular columns (`kdiv`, `cpg_kdiv`, `perc_sub`, …) in blastn mode | M7 | **Decided (superset rule):** printed in every mode, as RMBlast's blastn does. Stock ignores them as unknown names, so a command line asking for them gives more columns than stock. |
| Effective search space overflow | M3 | **Decided:** corrected by default; reproduced under `-warts-and-all` (see "Warts-and-all mode"). |
| Batches made only of empty query records (stock: fatal, exit 3, even mid-run) | M2 | Departure 1 already says empty records are skipped cleanly; this extends it. Gate on stock. |
| Revisit the FM-index seeder | after the pipeline works | **Deferred (user, 2026-11-09): the scan is the seeder; FM later.** Our FM-index is a first prototype: ~19–40 ns per LF step is far from tuned implementations, so the 2.16 Gb result (docs/plan.md M9) measures our code more than the technique. Researched (docs/research/grlbwt_research.md):
- **grlBWT** only *builds* a run-length BWT of highly repetitive collections (GPL-3). It gives no locate or text access and gains nothing on a single genome, so it isn't worth a prototype.
- The "easy flanking sequence" idea most likely matches bidirectional FMD-indexes (BWA-MEM, ropebwt3, b-move, move-rb), or GBWT. Our 2-bit sequence already gives the flanks.

Revisit in this order, behind the existing gate:
1. the left-maximal filter: locate only rows that can't extend left, then list each run's word matches from the 2-bit sequence (up to step× fewer locates);
2. batched locate and search with prefetch, and a one-cache-line rank block (count + sample bits + the separator correction);
3. one index per volume, huge pages, and a 4^12 k-mer interval table;
4. streaming per chunk;
5. libsais to build.

Expected result:
- the zebra finch genome reaches parity with the scan at best;
- FM should clearly win on nt-scale databases with modest query sets (one scan pass of 1.5 Tbp is ~800 s);
- move-r-style locate only for highly redundant collections. The exact order key `(OID, chunk, ⌈s_off/step⌉, diagonal)` and the gate (attic/seed_fm/seed_fm_gate.sh) stay valid for any index. |
| Query masking modes beyond BLAST's DUST (superset) | M2 | **Decided (user, 2026-11-09):**
- **`dust`:** a faithful port of BLAST's DUST, the default.
- **`sdust`:** Heng Li's SDUST.
  - It gives the same intervals as NCBI DUST on sequence without N, at default settings.
  - It differs around N and ambiguity codes, where it resets instead of drawing random bases.
  - It has no linker setting and no restart passes.
  - It is deterministic.
- **`longdust`:** an additional algorithm, for long low-complexity regions.
- **`tantan`:** through FFI, behind an optional Cargo feature that is off by default. tantan is GPL-3, and linking it brings a distributed binary under the GPL.
- **Composition:** each masker yields per-sequence interval lists, combined by union with the lower-case masks, so `-mask-algo dust,longdust` stacks them, with per-algorithm parameter options. `-mask-combine min:N|all` (2026-11-18, below) instead keeps the bases at least N maskers agree on; union stays the default.
- **Implementation route for `dust`** (user, 2026-11-09): use SDUST as the core and bridge the gaps to NCBI's output:
  - replace N with NCBI's `CRandom` draws (`c1` before `c2`) before SDUST runs;
  - apply NCBI's linker merge afterwards;
  - emulate the restart passes by rerunning on the tail with a fresh window.

  Gate against `blastn -outfmt 11` on the masking test set. If it matches, `dust` = SDUST + the NCBI layer and `sdust` = the bare core; if not, port `CSymDustMasker` directly. Call SDUST through FFI (C, MIT) or a Rust port (pydustmasker is correct at N), whichever bridges cleanly. Flexibility is the priority.
- **Licences:** GPL is acceptable to the user, but optional features are preferred for the freedom they leave.
- **`-mask-out FILE`:** a BED of the final masks.
- **Databases:** the same maskers available at database build time. |

