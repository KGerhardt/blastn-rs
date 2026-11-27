# Traceback, hit saving and tabular output (M6, M7)

Written 2026-11-09 from the BLAST 2.17 source (stock tree
`$BLASTN_RS_TESTDATA/ref/blastsrc_full/ncbi-blast-2.17.0+-src/c++`, RMBlast tree
`$BLASTN_RS_TESTDATA/build/rmblast-instr/c++`; they differ in these stages only by
RMBlast's `-RMH-` code: KA sentinels, mask level, complexity adjustment and its
extra tabular columns) and checked against the stock 2.17.0 `blastn`.

- **[verified]**: checked on the stock binary (experiments in
  throwaway scratch directories, or by recomputing a column on all 466,326
  full-column rows of the M0 conformance run, `$BLASTN_RS_TESTDATA/blastn-conformance/a`).
- No mark: read from the source, not yet checked.

Paths: `core/` = `src/algo/blast/core`, `api/` = `src/algo/blast/api`,
`fmt/` = `src/algo/blast/format`, `af/` = `src/objtools/align_format`.

## 0. The path from the prelim stage to text

| # | Where | What |
|---|---|---|
| 1 | `core/blast_engine.c` `s_BlastSearchEngineCore` | per subject: e-values from **prelim** scores, prelim e-value reap (§2.1) |
| 2 | `BlastHSPStreamWrite` → writer (`api/setup_factory.cpp CreateHspWriter`) | collector / best-hit / culling (§2.2–2.3) |
| 3 | `core/blast_hspstream.c BlastHSPStreamClose` | prelim pipes; flatten all lists; sort by OID descending, read from the end (§2.4) |
| 4 | `core/blast_traceback.c BLAST_ComputeTraceback_MT` | per OID batch, per query list: `Blast_TracebackFromHSPList` (§1) |
| 5 | same, `Blast_HSPResultsInsertHSPList` | second hit-list heap, now with **final** e-values, size `hitlist_size` (§2.5) |
| 6 | `BlastHSPStreamTBackClose` | traceback pipes: culling / best-hit (§2.6) |
| 7 | `s_FilterBlastResults` | `-max_hsps`, `-qcov_hsp_perc`, `-subject_besthit` (§2.7) |
| 8 | `Blast_HSPResultsSortByEvalue`, `s_BlastPruneExtraHits` | final subject order, cut to `hitlist_size` (§2.8) |
| 9 | `api/blast_seqalign.cpp` `BlastHitList2SeqAlign_OMF` | per subject `Blast_HSPListSortByEvalue`, HSP → Seq-align (§2.9) |
| 10 | `fmt/blast_format.cpp x_PrintTabularReport` → `af/tabular.cpp` | outfmt 6/7 (§3) |

Stages 4–8 run once per query batch; results are formatted query by query in
input order.

## 1. Traceback: `Blast_TracebackFromHSPList` (blastn)

Input: one (query, subject) HSP list, sorted by score (`ScoreCompareHSPs`:
score desc, `s.off` asc, `s.end` desc, `q.off` asc, `q.end` desc; context is
**not** a key). Subject: blastna with the true ambiguity codes.

### 1.1 Per HSP, in list order
1. **Containment**: `BlastIntervalTreeContainsHSP(tree, hsp, query_info,
   min_diag_separation)` against the HSPs already traced in this list. Contained
   HSPs are freed with no alignment.
2. **Start point**:
   - `gapped_start` both 0: `BlastGetOffsetsForGappedAlignment` (no start
     found: HSP dropped);
   - otherwise `BlastGetStartForGappedAlignmentNucl`.
3. `AdjustSubjectRange` (subject window `s_start`, `start_shift`); the HSP's
   `subject.gapped_start` takes the shifted value.
4. **Alignment with traceback**, X-drop = `gap_x_dropoff_final`
   (`s_SThreadLocalDataArraySetGapXDropoffFinal`):
   - `eTbackExt == eGreedyTbck` (megablast; `api/blast_nucl_options.cpp
     SetMBGappedExtensionDefaults`): `BLAST_GreedyGappedAlignment(...,
     do_traceback=TRUE)`;
   - otherwise (`blastn`, `blastn-short`, `dc-megablast`):
     `BLAST_GappedAlignmentWithTraceback` (`ALIGN_EX`).
   - No cutoff test here (RMBlast's complexity adjustment is the only one).
5. `Blast_HSPUpdateWithTraceback`: offsets, score, edit script from `gap_align`.
6. **DP only** (`!kGreedyTraceback`): `Blast_HSPGetNumIdentitiesAndPositives(
   query_nomask, adjusted_subject, ...)` → `num_ident`, `align_length` (sum of
   all edit-op lengths), then `Blast_HSPTest` (§1.4). Fail: HSP freed.
7. `Blast_HSPAdjustSubjectOffset(start_shift)` (offset, end, gapped_start),
   then the HSP enters the containment tree (`eQueryAndSubject`).

### 1.2 After the loop
1. `Blast_HSPListPurgeNullHSPs`.
2. `extra_start = Blast_HSPListPurgeHSPsWithCommonEndpoints(blastn, list,
   purge=FALSE)` (`core/blast_hits.c`):
   - sort by `s_QueryOffsetCompareHSPs`; an HSP sharing (context, `q.off`,
     `s.off`) with an earlier one is moved past the active part, and trimmed by
     `s_CutOffGapEditScript(cut_begin=TRUE)` to what lies beyond the kept one's
     end if it reaches further on the query, else freed;
   - same with `s_QueryEndCompareHSPs` on (context, `q.end`, `s.end`), trimming
     the front (`cut_begin=FALSE`);
   - returns the active count; the trimmed HSPs sit after it.
   - Ported literally: `traceback.rs purge_endpoints`.
3. **Greedy: `extra_start = 0`**, so every HSP is re-evaluated; DP re-evaluates
   only the trimmed tail.
4. For `index >= extra_start`:
   - `Blast_HSPReevaluateWithAmbiguitiesGapped(hsp, query (masked),
     ...subject (full)...)` (§1.3); `TRUE` = delete;
   - if kept: `Blast_HSPTestIdentityAndLength(query_nomask, subject)`:
     recomputes `num_ident` and applies §1.4.
5. Purge nulls; `Blast_HSPListPurgeHSPsWithCommonEndpoints(purge=TRUE)` (blastn
   only): duplicates are freed, not trimmed.
6. `Blast_HSPListSortByScore` (qsort only if not already sorted).
7. **Containment purge**: tree reset; in order, an HSP contained in an earlier
   kept one is freed.
8. `s_HSPListPostTracebackUpdate` (§1.5).

### 1.3 `Blast_HSPReevaluateWithAmbiguitiesGapped` (blast_hits.c:479)
Already ported (`traceback.rs reevaluate_with_ambiguities`) except:
- **Non-affine (gap costs 0/0, the megablast default):** `factor = 2` if
  `reward` is odd, else 1; `gap_open = 0`, `gap_extend = (reward - 2*penalty) *
  factor / 2` (penalty negative); substitutions score `factor *
  matrix[q & 0x0F][s]`; after the loop `score /= factor` (C integer division).
  The end extensions still add `ext * reward` (unscaled).
- `reward` is `score_params->reward` (rmblastn: 0; blastn: the real reward).
- The query is `query_blk->sequence` (**masked** when hard masking is on);
  identities use `sequence_nomask`.
- Cutoff: `hit_params->cutoffs[context].cutoff_score`.

### 1.4 Identity and length tests
`s_HSPTest`: delete if `num_ident * 100.0 < align_length * percent_identity`
or `align_length < min_hit_length`.
- `percent_identity` = `-perc_identity` (default 0).
- `min_hit_length` is always 0 for blastn (front-end `O` line).
- `align_length` counts every column (substitutions and both gap kinds).
- Identities compare blastna codes (`*q == *s`): N vs N counts as identical.

### 1.5 E-values and bit scores (`s_HSPListPostTracebackUpdate`)
No `link_hsp_params` for gapped blastn, so:
1. `Blast_HSPListGetEvalues(..., gapped=TRUE, RPS=FALSE, sbp, 0, 1.0)`:
   - kbp = `kbp_gap[context]` (RMBlast: `Lambda <= 0` → e-value 1.0);
   - **`score &= ~1` when `sbp->round_down`**, for the e-value only.
     `round_down` is set by `s_GetNuclValuesArray` for reward/penalty 2/7, 2/5,
     2/3 (the blastn task default) and 3/4 (`nucl_ka.rs` has the flag; the `EP`
     digest line prints it);
   - `sbp->gbp` is NULL for blastn: `BLAST_KarlinStoE_simple(S, kbp,
     eff_searchsp[context])` = `-1.0` if any of Lambda, K, H < 0, else
     `(double)searchsp * exp((double)(-Lambda * S) + logK)`;
   - `/ gap_decay_divisor` (1.0);
   - `best_evalue` = min over the list.
2. `Blast_HSPListReapByEvalue`: drop `evalue > expect_value`.
3. `s_HSPListRescaleScores`: no-op (scale factor 1).
4. `Blast_HSPListGetBitScores`: `(score * Lambda - logK) / NCBIMATH_LN2`
   (0.69314718055994530941723212145818), **unrounded** score.

`traceback.rs traceback_list_with` already does 1–4 without `round_down`.

### 1.6 Ungapped (`-ungapped`)
**Corrected 2026-11-11** (docs/history/ungapped_plan.md §0; implemented in the
engine): blastn `-ungapped` does **not** link HSPs. The C++ API never sets
`do_sum_stats` for blastn (`hit.do_sum_stats=0` in the options digest), so
`link_hsp_params` is NULL, e-values are plain `Blast_HSPListGetEvalues` with
the ungapped blocks and no round-down, and `sum_n` never appears. Per subject:
`BLAST_GetUngappedHSPList` → chunk merge (`allow_gap` false) →
`Blast_HSPListReevaluateUngapped` (ambiguity rescan with the word cutoff,
identities on the unmasked query, `s_HSPTest`) → e-values → e-value reap →
query-coverage reap → bit scores. The traceback stage only recomputes bit
scores. Full flow: ungapped_plan.md §1.

### 1.7 Other traceback facts
- Lists are traced per OID batch, OIDs ascending; within one OID, query
  lists come in **descending** query index (stable sort by OID descending, read
  from the end). Only the per-query heap order (OID ascending) matters.
- A `-subject` set has `TotLen > 0`, so `BLAST_OneSubjectUpdateParameters` is
  not called in traceback and the final sort runs (§2.8).
- RMBlast's per-subject mask level runs right after traceback, only when
  `mask_level < 101` (rmblastn mode).

## 2. Hit saving across subjects

### 2.1 Prelim stage, per subject (`s_BlastSearchEngineCore`)
1. Subject chunks (>5 Mb) are merged with `Blast_HSPListsMerge`. When
   `-subject_besthit` is set, `Blast_HSPListSubjectBestHit` runs after each
   chunk's merge (§2.7).
2. `Blast_HSPListGetEvalues` on the **prelim** scores (greedy score-only for
   megablast; DP score-only otherwise), with `round_down`.
3. `s_Blast_HSPListReapByPrelimEvalue`: drop `evalue > prelim_evalue`;
   `prelim_evalue == expect_value` without composition-based statistics
   (`blast_parameters.c:882`).
4. Empty list → freed. Else (the `U` digest line is here) `BlastHSPStreamWrite`.

### 2.2 Writer choice (`api/setup_factory.cpp CreateHspWriter`)
- Best-hit with `score_edge == 0` → the whole filter is ignored in prelim
  (collector).
- Best-hit (`best_hit_stage & ePrelimSearch`, always both stages from the CLI)
  → best-hit writer with **`overhang = 0`**.
- Culling → culling writer, `culling_max += 3` **if `culling_max > 1`**.
- Otherwise the collector.
- Traceback pipes (`CreateHspPipe`): best-hit (full overhang and score edge) or
  culling (unchanged `culling_max`).

### 2.3 Collector and the hit-list heap
`s_BlastHSPCollectorRun` (`hspfilter_collector.c`):
- With several queries in the batch, the list is split per query (HSPs keep
  their order, `Blast_HSPListSaveHSP`); each part goes to
  `Blast_HitListUpdate(hitlist[query])`.
- Hit-list capacity: `prelim_hitlist_size = GetPrelimHitlistSize(hitlist_size,
  cbs=0, gapped)`:
  - gapped: `MIN(MAX(2*h, 10), h + 50)` (so 500 → 550, 1 → 10, 5 → 10,
    20 → 40);
  - ungapped: `h`.
  - `hitlist_size` = `-max_target_seqs` (front end).
- `Blast_HitListUpdate` (blast_hits.c:3274):
  - not full: append; `worst_evalue`, `low_score` updated (unused for blastn);
  - full, first time: every stored list gets `Blast_HSPListSortByEvalue` and
    `best_evalue`; `s_CreateHeap` with `s_EvalueCompareHSPLists` (root = worst);
  - then the new list is sorted by e-value; `cmp(root, new) < 0` (root better)
    → new list freed; else the root is replaced and the heap re-sifted
    (`s_Heapify`). **Equal e-value and score: the comparator falls to OID, and
    the later (higher) OID wins.**
- `s_EvalueCompareHSPLists(a, b)`:
  1. empty lists last;
  2. `s_EvalueComp(best_evalue)`: equal if both `< 1.0e-180`;
  3. `hsp_array[0]->score` descending;
  4. `BLAST_CMP(b.oid, a.oid)`: **higher OID first**. **[verified]**:
     identical subjects at OIDs 0, 1, 3 with `-max_target_seqs 1/2/3` keep
     3, then 3,1, then 3,1,0, in that output order; the same holds for
     `-subject`. (Correction: an earlier note said lower OID wins.)
- `heapify` re-sorts **within** a list by e-value only on the heap path. That
  is a no-op for gapped lists (e-value order = score order); for ungapped
  lists only within a context (each strand has its own ungapped block, so
  equal scores on opposite strands can differ in e-value).
- `-max_target_seqs` < 5: stderr warning `Warning: [blastn] Examining 5 or more
  matches is recommended` **[verified]**.

**max_target_seqs subtlety:** a subject can drop out in prelim because its
**prelim** best e-value (prelim score) ranks below `prelim_hitlist_size` others,
even when its final score would rank in the top `hitlist_size`. Traceback then
applies a second heap (§2.5) on final values.

### 2.4 Stream close (`BlastHSPStreamClose`)
- `s_FinalizeWriter`: the writer's Final (culling and best-hit flush here),
  then prelim pipes.
- All lists of all queries are flattened (query 0's first), stable-sorted by
  OID descending, read from the end in OID batches.

### 2.5 Traceback hit lists
After each list is traced, a non-empty list goes to
`Blast_HSPResultsInsertHSPList(results, list, hitlist_size)`:
`Blast_HitListUpdate` on a hit list of capacity **`hitlist_size`**, so the heap
of §2.3 runs again with final e-values/scores, insertion in OID order. One
thread: `SThreadLocalDataArrayConsolidateResults` just copies.

### 2.6 Culling and best-hit algorithms
**Culling** (`hspfilter_culling.c`):
- One interval tree per query (blastn: context rounded down to the plus
  strand). Minus-strand HSPs map to plus coordinates `[qlen - q.end, qlen -
  q.off)`. Root range is `[0, qlen)`; nodes split at `(begin+end)/2`; a node
  forks when a leaf holds ≥ 20 HSPs (`kNumHSPtoFork`).
- Each HSP starts with `merit = culling_max`. `s_DominateTest(p, y)` (p
  dominates y):
  - false unless `2*overlap >= len(y)`;
  - `d = 4*s1*l1 + 2*s1*l2 - 2*s2*l1 - 4*s2*l2` (Int8);
  - if (`s1==s2 && b1==b2 && l1==l2`) or `d == 0`: higher score, then lower
    OID, then `p.s.off <= y.s.off`;
  - else `d > 0`.
- `s_SaveHSP`: descending the tree, every node list dominating the new HSP
  decrements its merit (0 → rejected). If kept, it is inserted at the deepest
  node it fits, and it decrements the merit of what it dominates there and
  below (`s_ProcessCTree`, whole-subtree markdown when it covers a node).
  Merit 0 → freed.
- **Final**:
  - HSPs ripped off the tree (node list, then left subtree, then right);
  - grouped into lists by OID in that order, **appended to the query's hit list
    without `Blast_HitListUpdate`** (no capacity limit);
  - each list sorted by score.
- **Pipe** (traceback): every list sorted by e-value, hit lists sorted by
  `Blast_HitListSortByEvalue`, then the same Run/Final.

**Best-hit** (`hspfilter_besthit.c`):
- Per query, a linked list sorted by `begin` (plus-strand query start), with
  `param_s = 1 - score_edge`.
- New HSP A (begin, end = begin+len, score, evalue). A is dropped if some B
  with `B.end >= A.end`, `B.begin <= A.begin`, `B.evalue <= A.evalue` and
  `B.score/B.len > A.score/A.len/param_s`.
- Otherwise:
  - `allowed = 2*len*overhang/(1-2*overhang)` (to int), and B in
    `[A.begin-allowed, A.end+allowed)` is removed when it lies within A ±
    `len*overhang`, `B.evalue >= A.evalue` and `B.score/B.len <
    A.score/A.len*param_s`;
  - A is inserted with begin/end widened by `len*overhang`.
- When the count passes `max_hsps` (initially `2*prelim_hitlist_size`): export
  to lists by OID, re-import, and `max_hsps = 2*count`.
- **Final**: per query, export to lists by OID (first-seen order), each sorted
  by score, `Blast_HitListSortByEvalue`, then `Blast_HitListUpdate` into a hit
  list of capacity `prelim_hitlist_size` (so it does prune).
- **Pipe**: `Blast_HSPResultsSortByEvalue` first, then Run per list, then Final.

**Ported** (src/blastn/engine/hspfilter.rs, prelim `Writer` and `tback_pipe`
in engine.rs). Three BLAST shortcuts are corrected by default and reproduced
under `-warts-and-all` (decisions.md warts register): the best-hit rebuild,
culling's missed dominators (tree shape), culling's subtree markdown. The
default culling compares each new HSP with every stored HSP overlapping it.
Gate: e2e cull*/bh* cases run ours with `-warts-and-all` (byte-identical);
the default departs in 46 of 280 cases (blastn-short mostly): of 475,065
BLAST rows 4,175 dropped, 477 added.
- (Not a defect, on review: the best-hit "is A bad" scan skips entries
  while `end < A.end` before scanning `begin <= A.begin`; every skipped
  entry fails containment, and the list is sorted by `begin`, so no
  candidate is missed. blast-rs starts the scan at `A.end - widest span`,
  the same verdict.)
- `-best_hit_score_edge 0` is rejected by the CLI, so the prelim
  "score_edge == 0 → collector" branch is unreachable from blastn.

### 2.7 `s_FilterBlastResults`
Runs if any of the three options is set. Per query, per list in current
order:
1. `Blast_TrimHSPListByMaxHsps`: keep the first `max_hsps` HSPs (score order).
2. `Blast_HSPListReapByQueryCoverage`:
   - drop an HSP when `Blast_HSPGetQueryCoverage < qcov_hsp_perc`;
   - coverage = `100.0 * (q.end - q.off) / query_length`, `+0.5` if `< 99`;
     query_length is the context length;
   - an emptied list is freed (NULL), and the hit list is compacted at the end.
3. `Blast_HSPListSubjectBestHit` (`max_range_diff = 3` for nucleotides):
   - Pass 1: for each HSP i (score order), later HSPs j of the same context
     with `q.off >= max(0, i.off-3)` and `q.end <= i.end+3` are deleted.
   - Pass 2 (blastn): the same against the other strand. `target_context =
     ctx ± 1` by `query.frame`; the window is flipped: `[qlen - (i.end+3),
     qlen - (i.off-3)]`.

**[verified]**:
- `-max_hsps 1` keeps a subject's top HSP, and `qcovs` is then computed from
  that HSP alone.
- `-qcov_hsp_perc 40` removes HSPs with qcovhsp 33/31, and with them the
  whole subject.

### 2.8 Final order and pruning
- `Blast_HSPResultsSortByEvalue` (when `TotLen > 0`, i.e. a database or a
  `-subject` set): qsort hit lists by `s_EvalueCompareHSPLists`, then
  `s_BlastHitListPurge` (drops empty lists from the end).
- **Note:** `best_evalue` is the value last stored, set by
  `Blast_HSPListGetEvalues` (traceback) or by `Blast_HitListUpdate`. Filters
  that remove HSPs refresh it only in the qcov reap. After `-max_hsps` it still
  refers to the full list, but the top HSP survives, so it is unchanged.
- `s_BlastPruneExtraHits(hitlist_size)`.
- The comparator is a total order on distinct OIDs, so qsort stability does not
  matter here.

### 2.9 C++ conversion (`BlastHitList2SeqAlign_OMF`)
- Per list: **`Blast_HSPListSortByEvalue`** (e-value via `s_EvalueComp`, then
  `ScoreCompareHSPs`). It sorts only if the list is not already sorted. This is
  the HSP order within a subject in the output.
- HSPs equal under both comparators (same score and coordinates, different
  strand) keep their order only because glibc 2.35's qsort is a stable merge
  sort (the stock binary uses the system glibc 2.35 **[verified]**). Rust's
  stable sort matches.
- Scores attached (`s_BuildScoreList`):
  - `score`;
  - `sum_n` if `num > 1`;
  - `e_value`/`sum_e` = `evalue < 1e-180 ? 0.0 : evalue` (`SMALLEST_EVALUE`);
  - `bit_score`;
  - `num_ident`;
  - `hsp_percent_coverage` = `Blast_HSPGetQueryCoverage(hsp, query_length)`.
- Subject Seq-id (`GetSequenceLengthAndId`): `FindBestChoice(all ids of all
  deflines, BestRank)`. A gi wins (BestRank 51 is the lowest), so: **the first
  gi in the OID's id list, else the first id of the first defline.**
- `RemapToQueryLoc` (`-query_loc` shift) and `s_RemapToSubjectLoc`
  (`-subject_loc`) map coordinates back to full sequences.
- Output order: subjects in final order; within a subject, the e-value order
  above.

## 3. Tabular output (`-outfmt 6`, `7`)

### 3.1 Column list (`CBlastTabularInfo::x_SetFieldsToShow`)
- Split on single spaces (empty tokens ignored). The front end has already
  taken a leading `delim=X` token.
- `std` inserts `qaccver saccver pident length mismatch gapopen qstart qend
  sstart send evalue bitscore` (`kDfltArgTabularOutputFmt`).
- `-name` removes `name` if already present; names are case-sensitive.
- A name already present is not added twice; unknown names (and `-std`,
  `STD`) are ignored. An empty result → `std`. **[verified]**: `6 std -evalue
  -bitscore sseqid sseqid` gives the 10 std columns then `sseqid`; `6 bogus`
  gives `std`.
- **RMBlast's columns** (`kdiv cpg_kdiv cpg_sites transi transv perc_sub
  perc_query_gap perc_db_gap`) exist only in RMBlast's `format_flags.cpp`:
  - stock 2.17.0 ignores them **[verified]** (`6 kdiv qseqid` → `qseqid`
    only);
  - RMBlast's `blastn` prints them. This is a real oracle difference.
    Proposal: blastn mode follows stock (ignore them); rmblastn mode keeps them.
- Taxonomy columns (`staxid ssciname scomname sblastname sskingdom staxids
  sscinames scomnames sblastnames sskingdoms`) are out of scope: refuse them.
- **Delimiter:**
  - default tab;
  - `delim=,` / any string (`delim=;;` gives `;;`); `delim=` with an empty
    value → tab;
  - with `7`, only data rows use it; `# Fields:` always joins with `, `
    **[verified]**.

### 3.2 Per row (`SetFields` + `Print`)
- Fields are joined with the delimiter; row ends `\n`.
- Rows: per query, `CBlastFormatUtil::PruneSeqalign(aln_set, hitlist_size)`
  (no-op after §2.8), then each Seq-align in order.

### 3.3 Columns

Row strings: in the alignment orientation BLAST prints, the query is on its plus
strand. For a minus-strand HSP (odd context), the Dense-seg is reversed
(`ds.Reverse()`), so qseq is the query plus strand and sseq the subject's
reverse complement.

| Name | `# Fields` label | Value |
|---|---|---|
| qseqid | query id | §3.5 |
| qgi | query gi | gi number or `0` |
| qacc | query acc. | §3.5 |
| qaccver | query acc.ver | §3.5 |
| qlen | query length | query length; with `-query_loc` the **range** length (§3.6) |
| sseqid | subject id | §3.5 |
| sallseqid | subject ids | per defline, `;`-joined |
| sgi | subject gi | |
| sallgi | subject gis | per defline, `;`-joined, `0` when none |
| sacc | subject acc. | |
| saccver | subject acc.ver | |
| sallacc | subject accs. | |
| slen | subject length | full subject length (also with `-subject_loc`) |
| qstart, qend | q. start, q. end | 1-based on the query plus strand: plus `q.off+1, q.end`; minus `qlen-q.end+1, qlen-q.off` |
| sstart, send | s. start, s. end | plus `s.off+1, s.end`; minus `s.end, s.off+1` (sstart > send) |
| qseq, sseq | query seq, subject seq | IUPAC uppercase, gaps `-`; subject letters are its true ambiguity codes |
| evalue | evalue | §3.4 |
| bitscore | bit score | §3.4 |
| score | score | raw integer |
| length | alignment length | columns, gaps included |
| pident | % identity | `NStr::DoubleToString(((double)nident)/length * 100, 3)` = `%.3f`, in that operation order |
| nident | identical | §3.7 |
| mismatch | mismatches | `length - nident - gaps` |
| positive | positives | = nident for blastn (the matrix is empty) |
| gapopen | gap opens | number of gap segments (a gap run in qseq next to one in sseq counts 2) |
| gaps | gaps | gap columns |
| ppos | % positives | `%.2f` of `positive/length*100` |
| frames | query/sbjct frames | `1/1` or `1/-1` |
| qframe | query frame | always `1` |
| sframe | sbjct frame | `-1` iff sstart > send |
| btop | BTOP | over qseq/sseq: a run of equal letters → its length; a mismatch or gap column → query letter then subject letter |
| stitle | subject title | first defline's title as stored; `N/A` if absent or empty |
| salltitles | subject titles | each defline's title (`N/A` if empty), joined `<>` |
| sstrand | subject strand | `plus` / `minus` |
| qcovs | % query coverage per subject | §3.6 |
| qcovhsp | % query coverage per hsp | §3.6 |
| qcovus | % query coverage per uniq subject | §3.6 |

**[verified]** on all 466,326 conformance rows:
- pident (formula and op order), mismatch, qcovhsp, btop, `len(qseq) ==
  length`;
- positive == nident;
- ppos is `%.2f`;
- frames == `1/` + sframe; qframe always 1;
- sframe −1 exactly on `minus` rows.

Minus-strand coordinates: `rcD 101 500 450 51` (plus) vs `minus 101 500 450
51` **[verified]**.

### 3.4 Number formatting
- **E-value** (`CBlastTabularInfo::SetScores` over
  `CAlignFormatUtil::GetScoreString`):

  | E | Format |
  |---|---|
  | `< 1e-180` (incl. the stored 0.0) | `0.0` |
  | `< 0.0009` | `NStr::DoubleToString(e, 2, fDoubleScientific)` = `%.2e` (`1.18e-180`, `8.98e-04`) |
  | `< 0.1` | `%4.3lf` (so 0.0009..0.001 prints `0.001`) |
  | `< 1` | `%3.2lf` |
  | `< 10` | `%2.1lf` |
  | else | `%2.0lf` (`38451`) |

  The tabular override replaces GetScoreString's `%2.0le`/`%3.0le` bands.
  **[verified]**: conformance patterns `d.dde-dd`, `d.dde-ddd`, `0.001`, max
  `8.98e-04`; blastn-short e-values up to `38451`.
- **Bit score**:

  | Bit score | Format |
  |---|---|
  | `> 99999` | `%5.3le` (`1.234e+05`) |
  | `> 99.9` | `%3.0ld` of `(long)bits`, truncated (99.95 → ` 99` with a leading space) |
  | else | `%4.1lf`, so values under 10 have a **leading space** (` 8.4`) |

  **[verified]**: ` 8.4`, `99.6`, `100`, `d.ddde+dd`. The ` 99` case is from
  the source and untested.
- C `printf` rounds the exact binary value half-to-even. Rust's `{:.N}` /
  `{:.Ne}` do the same, but the exponent form differs (`e-5` vs C `e-05`, at
  least 2 digits, signed): write the exponent by hand.

### 3.5 IDs

**Query** (`SetQueryId` → `s_ReplaceLocalId(bh, id, parse_local =
believe_query = -parse_deflines)`):
- Without `-parse_deflines`, the id is `lcl|Query_N` (N counts records,
  empty ones included) and the title is the whole defline (leading spaces
  dropped by the reader). Local ids become the **first `" "`-split token of
  `GetTitle(bh)`** (titles joined, each followed by a space), or `Query_N` if
  that token is empty.
- With `-parse_deflines`, ids are parsed (`fParseRawID`) and local ids keep
  their own string.
- Printing (`s_GetSeqIdListString`):
  - `qseqid` = `CShowBlastDefline::GetSeqIdListString(ids, show_gi=true)`:
    `gi|N` if a gi exists; then, if `FindBestChoice(ids, Score)` is not a gi,
    `|` (only after a gi) + (local ? content label : `AsFastaString`);
  - `qacc` = GetLabel(eContent) of the best by `Score` (= TextScore =
    WorstRank, `defline.rs text_score`); `qaccver` adds `.version`;
  - `qgi` = FindGi or `0`; an empty string prints `Unknown`.

**[verified]** examples (query defline → qseqid / qacc / qaccver / qgi):

| Defline | default | `-parse_deflines` |
|---|---|---|
| `>myq1 first query` | `myq1 myq1 myq1 0` | same |
| `>  spaced title here` | `spaced …` | |
| `>gi\|555\|gb\|AB123.1\| genbank style` | `gi\|555\|gb\|AB123.1\|` ×3, `0` | `gi\|555\|gb\|AB123.1\| AB123 AB123.1 555` |
| `>lcl\|abc local q` | `lcl\|abc` | `abc` |
| `>` (empty title) | `Query_1` | `Query_1` |
| `>abc.` | `abc.` (no title cleanup on queries) | |

**Subject**, by source. Fields come from `SetSubjectId` (sseqid, sacc,
saccver, sgi), `x_SetSubjectIds` (sall*), and
`CSeqDB::ExtractBlastDefline` (stitle, salltitles).

(a) **Plain database** (no `-parse_seqids`): the id is `gnl|BL_ORD_ID|<oid>`.
- `CShowBlastDefline::GetSeqIdList` replaces it with a local id made of the
  first `" "`-token of **`CDeflineGenerator().GenerateDefline(bh)`**, a
  *cleaned* title:
  - strip trailing `.,;~ `;
  - strip prefixes `MAG `, `MAG:`, `MULTISPECIES:`, `TLS:`, `TPA:`, `TPA_*:`,
    `TSA:`, `UNVERIFIED_*:` (case-insensitive, list in `create_defline.cpp
    s_tpaPrefixList`);
  - strip leading spaces;
  - `NStr::HtmlDecode`;
  - strip trailing `,;~ `;
  - `x_CleanAndCompress`.
- An empty result keeps the BL_ORD_ID id.
- **[verified]** (stored title → sseqid, stitle):

  | Stored title | sseqid | stitle |
  |---|---|---|
  | `abc.` | `abc` | `abc.` |
  | `x..` | `x` | `x..` |
  | `w,` | `w` | `w,` |
  | `z;` | `z` | `z;` |
  | `  lead` | `lead` | `  lead` |
  | `TPA: foo bar` | `foo` | `TPA: foo bar` |
  | `a&amp;b c` | `a&b` | `a&amp;b c` |
  | empty | `gnl\|BL_ORD_ID\|4` | `N/A` |

  For the empty title, sacc/saccver/sallacc are `BL_ORD_ID:4` and sgi is `0`.
- The OID is the global one (SeqDB's rewrite, `docs/spec/seqdb_semantics.md`).

(b) **`-parse_seqids` database:**
- The Seq-align carries the id of §2.9: the first gi of any defline, else the
  first defline's first id.
- The Bioseq fetched for it (`CSeqDBVol::GetBioseq` with a target id) has
  the ids of the **first defline containing that id**. sseqid, sacc, saccver
  and sgi come from that defline; stitle comes from the **first** defline;
  sall* and salltitles cover all deflines in stored order.
- **[verified]** with deflines `gb|AY111111.1| first title` ^A
  `gi|777|ref|NC_007777.3| second title` ^A `lcl|loc3 third`:
  - sseqid `gi|777|ref|NC_007777.3|`, sacc `NC_007777`, saccver
    `NC_007777.3`, sgi `777`;
  - sallseqid `gb|AY111111.1|;gi|777|ref|NC_007777.3|;loc3`, sallacc
    `AY111111;NC_007777;loc3`, sallgi `0;777;0`;
  - stitle `first title`, salltitles `first title<>second title<>third`.
- Single-defline examples:
  - `gb|AY000222.1|LOCUSX` → sseqid `gb|AY000222.1|LOCUSX`, sacc `AY000222`;
  - a plain token `plainid` (local) → `plainid`.

(c) **`-subject`**: subjects are `lcl|Subject_N` with the defline as title.
- Without `-parse_deflines`, `SetParseSubjectDefline(true)` →
  `s_ReplaceLocalId(parse_local=false)`: the first title token **uncleaned**
  (`x..` stays `x..`, `gi|111|ref|NC_000111.2|` stays one token for sacc too),
  or `Subject_N` if the title is empty.
- With `-parse_deflines`, ids are parsed like a `-parse_seqids` DB's.
- stitle / salltitles are always `N/A` (no Blast-def-line). **[verified]**.

`-parse_deflines` changes nothing for database subjects **[verified]**.

### 3.6 Coverage
- **qcovhsp:** `(int)` of the Seq-align's `hsp_percent_coverage`, i.e.
  `100.0*(q.end-q.off)/query_length (+0.5 if < 99)`.
- **qcovs** (`CBlastFormatUtil::InsertSubjectScores`):
  - computed only if the spec string contains `qcovs` (substring test);
  - per run of consecutive Seq-aligns with the same subject id (after
    PruneSeqalign): merge the query ranges (sorted by start; merged only when
    they intersect, `s_MergeRangeList`), sum their lengths; `pct = 100.0 *
    covered / query_len`, `+0.5` if `< 99`, `(int)`;
  - stored on the run's first Seq-align; later rows of the same subject reuse
    it (`x_SetQueryCovSubject`).
- **qcovus** (only when the program is blastn): `GetUniqSeqCoverage`.
  - Walk the run in order. A subject range not yet covered adds its query
    range.
  - A partly covered one adds, for each uncovered subject sub-range, the query
    range mapped through the alignment (`CAlnMap::GetAlnPosFromSeqPos` /
    `GetSeqPosFromAlnPos`).
  - Result = covered length of the query range collection; the rest as qcovs.
- `query_len` for coverage and `qlen` = `m_QueryRange.GetLength()` when
  `-query_loc` is given — the **argument's** range, not clipped per query.
  **[verified]**: `-query_loc 151-450` on queries of 600/400/200 bases gives
  qlen 300 for all three, and qcovs 100/83/17.
- **[verified]**: two HSPs of 200 and 183 bases on a 600-base query → qcovs
  64, qcovhsp 33 and 31.

### 3.7 nident: two sources
- blastn sets `SetNoFetch(true)`. Then `nident`/`pident`/`mismatch` use the
  core's `num_ident` (Seq-align score)
  **unless** one of `qseq sseq positive ppos btop` is also requested. Then
  sequences are fetched and `num_ident` is **recounted from the strings**
  (`m_QuerySeq[i] == m_SubjectSeq[i]`).
- Both should agree for nucleotides (blastna code equality vs IUPAC letter
  equality; identities use the unmasked query). Keep one implementation and
  test the column subsets.

### 3.8 `-outfmt 7` (`PrintHeader`, `x_PrintQueryAndDbNames`, `PrintNumProcessed`)
Per query, before its rows:
```
# BLASTN 2.17.0+
# Query: <id> <title>
# Database: <db>
# Fields: <labels joined by ", ">      (only if the query has ≥1 row)
# <N> hits found
```
- `# BLASTN 2.17.0+`: `NStr::ToUpper(program) + " " + CBlastVersion().Print()`.
  It is `BLASTN` for every task.
- `# Query: `:
  - `GetSeqIdString(bioseq, believe_query)`: empty for a local id when
    `!believe_query`, else `GetBareId(WorstRank best)` (`defline.rs bare_id`);
  - then `" " + title`, the whole thing `NStr::TruncateSpaces`;
  - default mode: `# Query: myq1 first query`; an empty title gives
    `# Query: ` with a trailing space (**[verified]**);
  - `-parse_deflines`: `# Query: Query_1`, `# Query: abc local q`.
- `# Database: `:
  - the `-db` string as given (trimmed): `./plain`, ` plain ` → `plain`;
  - `-subject`: `User specified sequence set (Input: <-subject argument>)`
    **[verified]**.
- `N` = number of rows (HSPs), not subjects **[verified]**: 2 subjects, one
  with 2 HSPs → `# 3 hits found`.
- Queries with no hits and empty records get the block with `# 0 hits found`
  and no `# Fields`. An empty record also writes to stderr: `Warning: [blastn]
  Query_2: Sequence contains no data`.
- Footer after the last query: `# BLAST processed <Q> queries`; Q counts every
  record, empty ones included (`1 queries` for one) **[verified]**.
- outfmt 6 with no hits writes nothing.

## 4. Instrumentation (`blastn.digest`, `instrument_traceback.py`)

What exists:
- **U** `oid hsps hash`, in `blast_engine.c` just before
  `BlastHSPStreamWrite`. It pins the prelim list after purge, sort and reap
  (context, score, offsets, gapped starts). It does **not** hash e-values.
- **EP** once per traceback call: `x_dropoff_final expect gbp round_down
  complexity mask_level per_subject matrix_lambda`.
- **E** per context: offsets, `eff_searchsp`, length adjustment, cutoff,
  Lambda, K, logK, H (`%.17g`).
- **T** `oid query_index hsps hash tries try_hash`, after each traced list (and
  RMBlast's per-subject mask level), before `Blast_HSPResultsInsertHSPList`.
  It pins every final HSP's coordinates, `num_ident`, edit script, and e-value
  and bit score as **64-bit patterns** (exact floats), plus each attempt in
  order (contained, or start, shift, raw score, extents, edit script).
- **Missing:**
  - T only when `perform_traceback` (gapped);
  - nothing pins which lists survive the prelim writer, the traceback heap,
    the pipes, the filters, or the final order.

Proposed additions (same hash, same file):
1. **W** — in `BlastHSPStreamClose` after the OID sort (`hsp_stream.c`): per
   list in read order `query oid hspcnt best_evalue(bits)`. Pins prelim
   e-values, `prelim_hitlist_size`, heap ties, and the culling/best-hit
   writers. Add the prelim e-value bits to `U` too.
2. **R** — in `BLAST_ComputeTraceback_MT` before `*results_out = results`: per
   query, per hit list in final order, `query rank oid hspcnt hash(per HSP:
   context score offsets num_ident evalue bits)`. Pins §2.5–2.8 (second heap,
   pipes, filters, sort, prune).
3. **N** — the ungapped path (`blast_engine.c` after
   `Blast_HSPListGetBitScores`): per subject list, the T hash. (No linking
   for blastn, §1.6; not needed: the ungapped path matched end to end.)
4. **C** (optional) — after `Blast_HSPListSortByEvalue` in
   `BlastHitList2SeqAlign_OMF`: per list the HSP order. Only matters for
   ungapped lists and strand ties; end-to-end rows also catch it.

Gate before text exists:
- U/T/W/R identical on the corpus × option matrix (tasks × `-max_target_seqs
  1,2,5,10` × `-max_hsps` × `-culling_limit` × `-best_hit_*` ×
  `-subject_besthit` × `-qcov_hsp_perc` × `-perc_identity` × `-ungapped`);
- then rows of `6 std` and of the full column list (`conformance.sh` already
  uses all 40 non-taxonomy columns).

## 5. Status and plan

### What existing code covers
- `traceback.rs`:
  - DP traceback (`ALIGN_EX`, SIMD lanes), start points, `AdjustSubjectRange`;
  - containment, common-endpoint purge with trimming, ambiguity re-evaluation
    (affine), identities;
  - e-values, reap, bit scores; T-line tries;
  - RMBlast complexity adjustment.
- `output.rs`:
  - the final hit-list sort (`order_hit_lists`, higher OID first, empty lists
    dropped);
  - minus-strand coordinates and reverse-complemented qseq/sseq;
  - first-token ids; RMBlast's columns.
- `defline.rs`: Seq-id decoding, `fasta()` (AsFastaString), `text_score`
  (= Score = WorstRank), `label_content` (GetLabel eContent ± version),
  `bare_id` (GetBareId), `worst_rank`.
- `subjects.rs`: `Subject_N` + titles; `-subject_loc` cutting.
- `frontend.rs`: outfmt parsing (kind, columns, delim), hitlist rules.

### What's missing
1. Traceback:
   - greedy traceback (M5's aligner with traceback);
   - greedy flow (`extra_start = 0`, no identity test in the first loop);
   - non-affine re-evaluation `factor`; the real `reward`;
   - `Blast_HSPTest` with `-perc_identity`; `query_nomask` for identities vs
     the masked query for re-evaluation;
   - `round_down` in e-values;
   - per-HSP `frame` (from the context).
2. Ungapped path: `Blast_HSPListReevaluateUngapped`, `link_hsps.c`, ungapped
   bit scores, Dense-diag formatting.
3. Hit saving:
   - prelim e-values and reap;
   - `GetPrelimHitlistSize`;
   - `Blast_HitListUpdate` heap (BLAST's `s_Heapify`/`s_CreateHeap` exactly:
     which list is the root decides ties);
   - per-query split;
   - the second heap at traceback;
   - culling (writer +3, pipe), best-hit (writer overhang 0, pipe);
   - `s_FilterBlastResults`, `s_BlastPruneExtraHits`;
   - `Blast_HSPListSortByEvalue` before output.
4. Output:
   - column parser;
   - every column of §3.3 and the formatting of §3.4;
   - `GetSeqIdListString`, `FindGi`, BestRank, `s_ReplaceLocalId`,
     BL_ORD_ID replacement with the `CDeflineGenerator` title cleanup;
   - multi-defline target selection;
   - qcovs/qcovus/qcovhsp;
   - `-query_loc` qlen; outfmt 7 header/footer; `-parse_deflines` query ids
     (M2 parses them).
5. Digest lines W, R, N (and the Rust side in `digest.rs`).

### Proposed implementation order
1. Digest W/R/N in the instrumented tree; parse them in `digest.rs`.
2. Generalize `TbParams`/`traceback_list_with`:
   - reward, gap-cost factor, `percent_identity`, `query_nomask`,
     `round_down`, greedy flag;
   - gate T on `-task blastn/blastn-short/dc-megablast`, then megablast once
     M5's greedy traceback exists.
3. Hit lists:
   - a `HitList` type with BLAST's heap;
   - prelim e-value/reap/collector; traceback insert; filters; sort; prune;
   - gate W and R on the option matrix (no culling/best-hit yet).
4. `6 std` writer: ids for plain DBs / `-subject` / `Query_N`, the number
   formatting, coordinates. First end-to-end gate (M6).
5. Culling and best-hit (writer + pipe); gate W/R with `-culling_limit`,
   `-best_hit_*`.
6. Ungapped path with `link_hsps.c`; gate N then rows.
7. All columns, parse_seqids ids, multi-defline, coverage, outfmt 7, delim,
   column-list edge cases (M7). Decide on RMBlast's columns in blastn mode.

### Edge cases worth testing
- **Ties:**
  - identical subjects at several OIDs with `-max_target_seqs` 1..n (higher OID
    wins), DB and `-subject`;
  - ties at the heap boundary (prelim size 10 for h ≤ 5; `2h` for h ≤ 50);
  - prelim-vs-final rank inversion (megablast greedy prelim score vs final);
  - equal e-values < 1e-180 with different scores;
  - `round_down` making scores 2k and 2k+1 tie in e-value (`-task blastn`);
  - palindromes: the same HSP on both strands (identical score and coordinates).
- **IDs:**
  - multiple deflines with and without a gi, gi on a later defline, several
    gis;
  - empty title in each mode; titles ending `.,;~ `; `TPA:` / `&amp;`;
    titles with tabs;
  - `lcl|` / `gnl|` ids;
  - `-parse_deflines` duplicate ids; `Subject_`-prefixed titles;
  - long ids (no 50-char limit for us).
- **Empty input:**
  - empty query records (outfmt 7 block, Query_N numbering, footer count);
  - queries without hits; a whole run without hits.
- **E-values and scores:**
  - e-values ≥ 10 (blastn-short, `-evalue 1e6`): `%2.0lf` and rounding;
  - the 0.0009 / 0.1 / 1 / 10 boundaries;
  - exactly 1e-180; values printing `9.99e-05` vs `1.00e-04` rounding;
  - bit scores in (99.9, 100), < 10, > 99999.
- **Coordinates:**
  - minus strand: coordinates, qseq/sseq complement of ambiguity codes
    (R↔Y, K↔M, B↔V, D↔H, W/S/N unchanged), btop on minus;
  - `-strand minus` only.
- **Ranges:**
  - `-query_loc` (qstart in full coordinates, qlen = range argument, coverage
    vs range, query shorter than the range);
  - `-subject_loc` (sstart/send mapped back, slen full, minus strand inside a
    cut);
  - subjects > 5 Mb (chunk merge) with hits across the 100-base overlap.
- **Coverage and filters:**
  - `-max_hsps` with qcovs; `-qcov_hsp_perc` emptying a subject;
  - qcovus with overlapping subject ranges;
  - `-subject_besthit` across strands;
  - `-culling_limit 1` vs 2 (the +3 rule);
  - `-best_hit_score_edge 0` (no prelim writer).
- **`-perc_identity`:** on DP vs greedy (different test point), at exactly the
  threshold, with N in the query vs N in the subject.
- **Masking:** hard masking (`-soft_masking false`), where re-evaluation uses
  the N-masked query and identities don't.
- **Column lists:** `std` mixed with `-name`, duplicates, unknown names, the
  RMBlast columns, `delim=` variants with outfmt 7.
