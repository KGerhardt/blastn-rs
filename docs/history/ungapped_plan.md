# `-ungapped` end to end in the blastn engine: plan

**Status (2026-11-11): implemented** (steps 0–7; `gapped::ungapped_hsps`,
`traceback::reevaluate_ungapped_list`, engine hooks). One correction to the
flow below: §1.2b.

Written 2026-11-11 from the RMBlast 2.17 tree. `core/` means `~/rmfast-work/build/rmblast-instr/c++/src/algo/blast/core`; `api/`, `fmt/` and `af/` are its siblings (`af/` = `src/objtools/align_format`). Line numbers are from that instrumented tree, so stock lines are off by the digest inserts (about 15 to 30 lines in `blast_engine.c`).

Three cheap checks were run under `nice`:
1. **Instrumented blastn, options digest.** `-task blastn -ungapped`, sars2 against `-subject` sars1, with `RMB_DIGEST`. The digest prints `score.gapped_calculation=0` and **`hit.do_sum_stats=0`**.
2. **Stock against instrumented.** The same command through stock 2.17.0 gives byte-identical output (69 rows).
3. **Location and strand options.** Stock `-ungapped` with `-query_loc`, `-subject_loc` and `-strand minus` gives sane coordinates and `gapopen` 0.

## 0. A correction to docs/spec/traceback_output.md first

§1.6 is wrong: **blastn `-ungapped` does not link HSPs.** There are no sum statistics and `link_hsps.c` is not involved.
- In the C core, `BlastHitSavingOptionsNew` (`core/blast_options.c:1461-1471`) turns `do_sum_stats` on for ungapped searches.
- But the C++ API allocates the hit-saving options with `calloc` (`api/blast_options_local_priv.cpp:204`). Only blastx, tblastn and tblastx call `SetSumStatisticsMode()`; blastn never does. So `do_sum_stats` stays 0, and the digest confirms it.
- With `do_sum_stats = 0`, `hit_params->link_hsp_params` is NULL (`core/blast_parameters.c:795`). The engine then takes the `Blast_HSPListGetEvalues` branch (`blast_engine.c:1565-1575`).
- The formatter's `m_ShowLinkedSetSize` stays false (`fmt/blast_format.cpp:165`).
- Every HSP keeps `num = 1`, so `sum_n` is never emitted.

Two lines in §2.3 need the same fix: "heapify re-sorts within a list by e-value … not for linked ungapped lists". The corrected statement is: an ungapped list's e-value order equals its score order **within a context**. Across the plus and minus contexts of one query, each context has its own composition-derived ungapped Karlin block. So equal scores on opposite strands can get different e-values, and then e-value order decides. The code sorts per context already; it only needs `ka_gate`'s bit-exact λ/K/H.

## 1. BLAST's control flow, from the preliminary stage to the tabular row

### 1.1 Setup
- **Statistics block.** There are no gapped Karlin blocks (`sbp->kbp_gap == NULL`). Everything uses `kbp` (= `kbp_std`, the per-context composition blocks): hit cutoffs (`BlastHitSavingParametersUpdate`, `blast_parameters.c:880-889`), effective lengths (ungapped α/β), e-values and bit scores.
- **Ungapped (word) cutoff** (`BlastInitialWordParametersUpdate`, `blast_parameters.c:346-377`):
  - `BLAST_Cutoffs(E = CUTOFF_E_BLASTN = 0.05, kbp_std, searchsp = MIN(avg_subj_len, 2*qlen) * avg_subj_len, dodecay = TRUE, gap_decay_rate = 0)`. The decay rate is 0 because there are no link parameters, so no decay is applied.
  - The result is capped by `MIN(…, hit cutoff_score_max)`.
  - blastn skips the `gap_trigger` cap.
  - X-drop is in bits; `reduced = (int)(0.8*cutoff)`.
  - `params.rs derive_batch` already does all of this and `params_gate` checks it (cases `ungapped`, `ungapped_e`, `mb_ungapped`, `noisy_ungapped`).
- **Hit-list capacities:**
  - `prelim_hitlist_size = hitlist_size` (`GetPrelimHitlistSize`, `blast_hits.c:44-70`; the gapped `MIN(MAX(2h,10),h+50)` is skipped);
  - `hsp_num_max = 0`, which means `INT4_MAX` (`BlastHspNumMax`, `blast_hits.c:213`).
- **Query batches and splitting.**
  - The batch size is unchanged (`GetQueryBatchSize`; the ungapped branch is commented out).
  - **No query splitting** for ungapped: `query_layer::plan_chunks(..., gapped=false)` already returns `None`.
  - So long queries such as `gator_200k` work end to end under `-ungapped` even though gapped splitting is not done yet.

### 1.2 Per subject chunk (`s_BlastSearchEngineCore`, `blast_engine.c:478-615`)
1. `s_GetNextSubjectChunk`: chunks of about 5 Mb with a 100-base overlap (`DBSEQ_CHUNK_OVERLAP`).
2. **WordFinder** (`BlastNaWordFinder`, `na_ungapped.c:~1780-1806`). It is the same scan and extension as in gapped mode (`ungapped_extension` is always TRUE, `blast_parameters.c:188-192`).
   - It ends with **`Blast_InitHitListSortByScore`** (`na_ungapped.c:1803-1804`; `score_compare_match` at `blast_extend.c:274`). That is score descending, then `s_start`, length descending, `q_start` (concatenated coordinates).
   - glibc 2.35's qsort is a stable merge sort. This is `gapped::compare_init`.
3. No init hits: skip the chunk (`blast_engine.c:513`).
4. `!gapped_calculation` → **`BLAST_GetUngappedHSPList`** (`blast_gapalign.c:4810-4867`). For each init HSP in sorted order:
   - context = `BSearchContextInfo(q_off)`, where `q_off` is the seed offset in the concatenated query;
   - `s_AdjustInitialHSPOffsets` makes `q_off` and `q_start` context-relative;
   - `Blast_HSPInit(q_start, q_start+len, s_start, s_start+len, gapped_start = (q_off, s_off), context, frame, score = ungapped score)`, then `Blast_HSPListSaveHSP` (no cap);
   - finally `Blast_HSPListSortByScore`: `ScoreCompareHSPs` (score desc, `s.off`, `s.end` desc, `q.off`, `q.end` desc), only if not already sorted, stable.
   - Ties between contexts (same keys, different strand) keep the init order, and with it the concatenated `q_start` order: plus strand first.
5. **No common-endpoint purge and no containment purge** on the ungapped path. The gapped path purges at `blast_engine.c:554`.
6. `Blast_HSPListAdjustOffsets(backup.offset)` (`:594`) shifts `s.off`, `s.end` and `s.gapped_start`.
7. `Blast_HSPListsMerge(..., overlap = 0 for the first chunk else 100, allow_gap = gapped_calculation = FALSE)` (`:595-600`, `blast_hits.c:2888-3063`):
   - overlap-strip candidates, as in gapped mode;
   - `s_BlastMergeTwoHSPs` (`blast_hits.c:1488`) **refuses off-diagonal pairs** when `!allow_gap`;
   - a merged HSP gets the union of the extents and the synthetic score `max((int)(density*len), max score)`. Re-evaluation recomputes it later.
   - `s_BlastHSPListsCombineByScore` appends and re-sorts by score.
8. `-subject_besthit`: `Blast_HSPListSubjectBestHit` on the combined list after every chunk (`:602-607`). It sees the pre-re-evaluation scores.

### 1.2b Per subject, end of `s_BlastSearchEngineCore` (added 2026-11-11)
**Missed in the first draft of this plan, found by the e2e gate.** After the
per-chunk loop, `s_BlastSearchEngineCore` (`blast_engine.c:~895-925`) runs
`Blast_HSPListGetEvalues` (round-down only when gapped) and
`s_Blast_HSPListReapByPrelimEvalue` for **every** search, ungapped included,
on the word finder's scores (2-bit, ambiguities as their random stand-ins).
So an ungapped HSP whose e-value is over `-evalue` *before* re-evaluation is
gone even when re-evaluation would raise its score (an N scores −2 against a
base with reward 2/penalty −3, where the random stand-in was a −3 mismatch).
Case: 16S query vs the 16S database, NR_112163.1 (OID 3569), q 843–866: 2-bit
score 33 (e-value just over 10), re-evaluated 35. Located with temporary
`RMB_UGDBG` prints in the instrumented tree (removed afterwards).

### 1.3 Per subject, after all chunks (`s_BlastSearchEngine`, `blast_engine.c:1529-1592`)
The branch runs only if `hsp_list->hspcnt > 0`.
1. **`Blast_HSPListReevaluateUngapped`** (`blast_hits.c:2640-2768`):
   - It fetches the **full blastna subject**, true ambiguity codes, through `sequence_start + 1`.
   - **Per HSP, in list order:**
     - `Blast_HSPReevaluateWithAmbiguitiesUngapped` (`blast_hits.c:676-742`) is a Kadane-style rescan over `[q.off, q.end)`:
       - each step adds `matrix[q & 0x0F][s]`, where q is `query_blk->sequence`, **masked under hard masking**, the same query the gapped re-evaluation uses;
       - `sum < 0` → `sum = 0` and the current start moves; **only if `score < cutoff`** are the best start, the best end and `score` reset;
       - `sum > score` → `score = sum`, the best end is set to here and the best start to the current start;
       - **the cutoff is `word_params->cutoffs[ctx].cutoff_score`, the ungapped cutoff, not the hit-saving one**;
       - there is no extension past the old ends (unlike the gapped version).
     - `s_UpdateReevaluatedHSP(gapped=FALSE)` (`blast_hits.c:440-477`) sets `hsp->score = score` and, if `score >= cutoff`, new offsets (the q and s lengths stay equal). Otherwise the HSP is deleted.
     - If kept: `Blast_HSPGetNumIdentitiesAndPositives(query **nomask**, subject, hsp)`. In the ungapped case (`blast_hits.c:774-790`) `align_length = q_len` and `num_ident` counts `*q == *s` in blastna codes, so N against N counts.
     - Then `Blast_HSPTest` (`s_HSPTest`, `:993`) deletes the HSP when `num_ident*100.0 < align_length*percent_identity` (`min_hit_length` is 0).
   - **After the loop:** purge the nulls, `Blast_HSPListSortByScore` (stable, only if unsorted), then `Blast_HSPListAdjustOddBlastnScores(FALSE)`, which is a no-op.
2. `link_hsp_params == NULL` → **`Blast_HSPListGetEvalues(..., gapped=FALSE, ..., gap_decay_rate=0, 1.0)`** (`blast_hits.c:1811-1912`):
   - kbp = `sbp->kbp[ctx]` (ungapped);
   - **no `round_down`**, because that applies only when `gapped_calculation`;
   - `gbp` is NULL → `BLAST_KarlinStoE_simple(score, kbp, eff_searchsp[ctx])`;
   - `best_evalue` = min over the list.
3. `s_Blast_HSPListReapByPrelimEvalue` (`blast_engine.c:659-689`): drop `evalue > prelim_evalue (= -evalue)`.
4. **`Blast_HSPListReapByQueryCoverage`** (`blast_hits.c:2041-2077`). This is new in the preliminary stage for ungapped; in gapped mode it only runs in `s_FilterBlastResults`.
   - It drops `Blast_HSPGetQueryCoverage < qcov_hsp_perc` and refreshes `best_evalue` if anything was removed.
5. `Blast_HSPListGetBitScores(gapped=FALSE)`: `(score*λ − logK)/NCBIMATH_LN2` with the ungapped kbp.
6. `BlastHSPStreamWrite` (`:1603`). Every writer handles an empty list as nothing (the collector frees it, `hspfilter_collector.c:153-166`).

### 1.4 Writers, the stream close, and the "traceback" stage
- **Preliminary writer** (`CreateHspWriter`), as in traceback_output.md §2.2:
  - collector with capacity `prelim_hitlist_size = h`;
  - culling writer with `culling_max+3` if `> 1`;
  - best-hit writer with overhang 0 and capacity `h`.
- **Hit-list heap** (`Blast_HitListUpdate`, `blast_hits.c:3274`): unchanged. When full it sorts lists by e-value, which within a context equals score order (§0).
- **Stream close:** the preliminary pipes, flattening, OID sort, read in OID batches (OID ascending, queries descending).
- **`BLAST_ComputeTraceback_MT`** (`blast_traceback.c:1602-1820`) with `perform_traceback = gapped_calculation = FALSE`:
  - it fetches no subject and does no `OneSubjectUpdate`;
  - per list it calls only **`Blast_HSPListGetBitScores(hsp_list, FALSE, sbp)`** (`:1771`), which recomputes identical values;
  - **no T digest line** (it is guarded by `perform_traceback`, `:1788`);
  - then `Blast_HSPResultsInsertHSPList(hitlist_size)` (`:1814`), the second heap with capacity `h`. Final e-values equal the preliminary ones, so the preliminary and final ranks cannot invert.
- **Then, unchanged:**
  - `BlastHSPStreamTBackClose` (traceback pipes: culling / best-hit);
  - `s_FilterBlastResults` (`:1874-1878`): `-max_hsps` trim, qcov reap (a second, idempotent time), `-subject_besthit`;
  - `Blast_HSPResultsSortByEvalue` (`TotLen > 0`, i.e. a database or a `-subject` set);
  - `s_BlastPruneExtraHits(hitlist_size)`.

### 1.5 C++ conversion and tabular output
- **Seq-align.** `BlastHitList2SeqAlign_OMF` (`api/blast_seqalign.cpp:1550`) calls `Blast_HSPListSortByEvalue` per list (`:1577`; e-value, then `ScoreCompareHSPs`, stable).
  - Then `BLASTUngappedHspListToSeqAlign` (`:1397-1449`) builds one Seq-align of type `diags` holding one Dense-diag per HSP (`x_UngappedHSPToDenseDiag`, `:1274`):
    - `len = q.end - q.off`;
    - minus-query start = `qlen - q.end`;
    - scores from `s_BuildScoreList`: `score`, `e_value` (0 if < 1e-180), `bit_score`, `num_ident`; no `sum_n` because `num == 1`.
  - `RemapToQueryLoc` / `s_RemapToSubjectLoc` handle `-query_loc` and `-subject_loc`.
- **Tabular.** `x_PrintTabularReport` (`fmt/blast_format.cpp:760-765`) calls `PrepareBlastUngappedSeqalign` (`af/showalign.cpp:3409`), which splits the diags into one Seq-align per HSP in the same order.
  - `CBlastTabularInfo::SetFields` (`af/tabular.cpp:928`) converts each to a Dense-seg (`CreateDensegFromDendiag`) and reverses it for a minus query, as in the gapped path.
  - Scores are read at the segment level (`GetAlnScores`, `af/align_format_util.cpp:811-849`).
- **Row content:**
  - length = HSP length;
  - gaps = gapopen = 0;
  - mismatch = length − nident;
  - pident = `nident/length*100` as `%.3f` (`SetNoFetch(true)`, so `num_ident` comes from the core);
  - coordinates and number formatting as in the gapped path.
- Stock rows for plus, minus, `-query_loc` and `-subject_loc` were checked: all well formed with `gapopen` 0.

### 1.6 How the options interact
| Option | Ungapped behaviour |
|---|---|
| `-evalue` | hit cutoffs, the cutoff cap, the preliminary reap (no second reap) |
| `-max_target_seqs h` | preliminary capacity `h` (not `2h`), the second heap `h`, the prune `h`; warning below 5 as before |
| `-perc_identity` | `Blast_HSPTest` inside `ReevaluateUngapped` |
| `-qcov_hsp_perc` | preliminary reap (§1.3 step 4) **and** `s_FilterBlastResults` |
| `-max_hsps` | `s_FilterBlastResults` only (the first `max_hsps` in list order) |
| `-subject_besthit` | per chunk on pre-re-evaluation scores, and in `s_FilterBlastResults` |
| `-culling_limit`, `-best_hit_*` | the same writer and pipe code; the best-hit writer's capacity is `h` |
| `-soft_masking false` | re-evaluation scores the masked query; identities use `sequence_nomask` |
| `-lcase_masking`, `-dust` | only through the masks, as in gapped mode |
| `-strand` | the ungapped cutoff still uses `2*qlen` (already reproduced in `params.rs`) |
| subjects > 5 Mb | per-chunk list, offset shift, merge with `allow_gap=FALSE`, re-evaluation over the full subject |

## 2. What blast-rs already has, and what is missing

| Step | Existing | Missing |
|---|---|---|
| Ungapped parameters (Karlin blocks, cutoffs, X-drop, effective lengths, hit cutoffs) | `params.rs derive_batch`, gated by `ka_gate` (bit-exact ungapped λ/K/H) and `params_gate` (ungapped P/E and R rows) | nothing |
| Scan, WordFinder, init hits under `-ungapped` | `engine.rs` chunk loop, `ungapped::WordFinder`; `seed_scan_gate` `ws*` cases are already `-ungapped` | nothing |
| Init-hit sort | `gapped::compare_init` (used on the gapped branch) | call it on the ungapped branch too |
| `BLAST_GetUngappedHSPList` | context lookup exists (`gapped::start_of`, `ungapped::context_at`) | a small `InitHsp → Hsp` mapper with a stable `cmp_score` sort |
| Offset shift, `Blast_HSPListsMerge` with `allow_gap=false`, per-chunk subject best-hit | `gapped::merge_subject_chunk(.., allow_gap)`, `merge_two` (honours `allow_gap`), `engine::subject_besthit` | wire into the ungapped branch; factor the shared tail out of the gapped branch |
| `Blast_HSPReevaluateWithAmbiguitiesUngapped` and `ReevaluateUngapped` (identities, `s_HSPTest`, purge, sort) | `traceback::identities_len`, the `fails` closure | the re-evaluation itself (about 40 lines, new) |
| E-values (no `round_down`), preliminary reap, preliminary qcov reap, bit scores | `params::evalue(.., round_down=false)`, `params::bit_score`, `engine::query_coverage` | the per-subject preliminary finish for ungapped |
| Writer, heap, culling, best-hit | `Writer`, `HitHeap`, `hspfilter` (generic over `ListHsp`; no change needed) | `PHsp` must carry `num_ident` and `bit_score` |
| Traceback stage | the `jobs` order, the `fin` heap, `tback_pipe`, `filter_list`, sort, prune, `sort_by_evalue` | an ungapped branch: `PHsp → TbHsp` with `edit = [(OP_SUB, len)]`, bit score, insert; no `obs.traced` |
| Row | `engine::std_row` (works for a single substitution op) | nothing |
| Refusal | `engine.rs` (`-ungapped is not implemented yet`) | remove it |
| `-ungapped -matrix` (rmblastn scoring) | refused in `params.rs` | out of scope; keep refusing |

## 3. Implementation plan, in order

**Step 0: docs.**
- Fix `docs/spec/traceback_output.md` §1.6 and the §2.3 remark (§0 above).
- Cite the digest evidence (`hit.do_sum_stats=0`).
- Point §1.6 at this plan.

**Step 1: `traceback.rs`, the re-evaluation (pure, unit-tested).**
- `pub fn reevaluate_ungapped(h: &mut TbHsp, q: &impl Fn(i32)->u8, s: &impl Fn(i32)->u8, m: &[[i32;16];16], cutoff: i32) -> bool`. It is a literal port of `blast_hits.c:676-742` plus `s_UpdateReevaluatedHSP(gapped=FALSE)`:
  - the delete flag;
  - `score` is always written;
  - offsets change only when kept.
- `pub fn ungapped_list(p: &UgParams, q: &Query, nomask: Option<&[u8]>, sb: &[u8], list: &[Hsp]) -> Vec<TbHsp>`, which is `Blast_HSPListReevaluateUngapped`:
  - per HSP: re-evaluate with `q.coder` (the masked query), using the context's ungapped cutoff (`bp.context.cutoff[ctx]`);
  - `identities_len` on the nomask query, with `edit = [(OP_SUB, q_end-q_off)]`;
  - `s_HSPTest`;
  - drop the nulls; stable sort by `cmp_score`.
- Keep the subject access as a closure (`sub(k)`). A later step can then decode only HSP ranges instead of the whole subject, and the loop stays a candidate for a SIMD prefix scan.
- Unit tests:
  - a hand-built HSP with N runs (the reset below the cutoff against keeping the first piece above the cutoff);
  - an all-mismatch HSP → deleted;
  - `-perc_identity` at the boundary.

**Step 2: `gapped.rs` (or `ungapped.rs`), `BLAST_GetUngappedHSPList`.**
- `pub fn ungapped_hsps(q: &Query, inits: &mut [InitHsp]) -> Vec<Hsp>`:
  - `inits.sort_by(compare_init)` (the WordFinder's final sort);
  - map each init through a `BSearchContextInfo` on `q_off`, as `start_of` does: `q_off = q_start - cs`, `q_end = +len`, `s_off = s_start`, `gapped_start = (q_off - cs, s_off)`;
  - stable sort by `cmp_score`.

**Step 3: `engine.rs` chunk loop** (the `if o.gapped_calculation && !inits.is_empty()` block).
- Add the ungapped branch: `hsps = ungapped_hsps(q, &mut inits)`, then the shared tail:
  - shift `s_off`, `s_end`, `s_gapped_start` by `c.offset`;
  - `merge_subject_chunk(&mut combined, hsps, c.offset, overlap, o.gapped_calculation)`;
  - per-chunk `subject_besthit`.
- Factor that tail out so gapped and ungapped share it (gapped keeps its purge and sort before it).
- `obs.gapped` stays gapped-only.

**Step 4: `engine.rs`, the per-subject preliminary finish.**
- Extend `PHsp` with `num_ident: i32, bit_score: f64` (0 for gapped).
- When `!o.gapped_calculation`:
  - `sb = tgt.blastna(oid)`;
  - `ungapped_list(...)`;
  - e-values with `bp.stats.karlin` / `eff_searchsp` and `round_down=false` (`bp.round_down` is already false);
  - reap `> expect`;
  - if `o.query_cov_hsp_perc > 0`, the qcov reap (reuse `query_coverage`);
  - bit scores;
  - skip if empty;
  - `obs.prelim`;
  - `writer.write`.
- **Gapped path unchanged.**

**Step 5: `engine.rs`, the traceback stage.**
- Keep `PHsp` in `jobs` instead of stripping it to `Hsp`.
- If ungapped, each list becomes `TbHsp { from_prelim(h), num_ident, edit: Some(vec![(OP_SUB, len)]), evalue, bit_score: params::bit_score(..) }` (recomputed exactly as BLAST does), then `fin[qi].update`. No `obs.traced`.
- Everything after (`tback_pipe`, `filter_list`, sort, prune, `sort_by_evalue`, `std_row`) is shared.

**Step 6: remove the `-ungapped` refusal.** Then update the module doc comment and `docs/plan.md` status.

**Step 7: gates** (add an ungapped block to `tests/blastn/e2e_gate.py`). Stock ungapped runs are quick.

The task × pair grid, `-ungapped` alone:
- tasks: blastn, blastn-short, dc-megablast, megablast;
- pairs:
  - sars2 / viral and sars2 / `subj:sars1` (the `-subject` mode);
  - 16S / viral, trN / chr21, e9000 / bact;
  - iupac / bact (query ambiguity codes in re-evaluation);
  - c3000 / chr21 (N runs in the subject);
  - reads / viral (multi-query batches);
  - **gator / chr21** (a 200 kb query: unsplit under `-ungapped`, so it must run end to end).

Options × {blastn, dc-megablast, megablast} on (trN, chr21), (16S, viral), (lcmix, chr21), each with `-ungapped`:
- `-strand plus`, `-strand minus`;
- `-evalue 1e-20`, `-evalue 100`, `-evalue 1000` (many near-cutoff HSPs, so ties);
- `-max_target_seqs` 1 / 3 / 5 (capacity `h`, not `2h`);
- `-perc_identity` 80 / 95 / 100;
- `-soft_masking false`, `-soft_masking false -lcase_masking`, `-lcase_masking`, `-dust no`;
- `-query_loc 101-2500`, `-word_size 9`;
- `-reward 1 -penalty -3`;
- `-reward 2 -penalty -3`: a `round_down` pair; this proves round-down is **not** applied;
- `-xdrop_ungap 10` / `40`, `-dbsize 1e9`;
- `-warts-and-all` (must equal the default).

Filters, culling and best-hit with `-ungapped`, for every task on (trN, chr21), (16S, 16S), (sars2, `subj:sars1`), (reads, viral):
- `-max_hsps` 1 / 3;
- `-qcov_hsp_perc` 5 / 50 / 99 (the preliminary qcov reap plus the filter);
- `-subject_besthit`, `-subject_besthit -strand minus`;
- `-culling_limit` 1 / 2;
- `-best_hit_overhang 0.1`, `-best_hit_score_edge 0.1`;
- `-qcov_hsp_perc 20 -max_target_seqs 2`.

(Culling and best-hit cases run ours with `-warts-and-all`, as the gapped ones do; decisions.md.)

Subjects over 5 Mb:
- pbound and pbound20k / bact × {none, `-strand minus`, `-subject_besthit`, `-culling_limit 2`}. pbound20k is the 20 kb alignment across 4,999,900, so it exercises the same-diagonal merge, then re-evaluation of the merged extent.

Further fixtures (generate them in `SEEDGATE`):
- a `-subject` FASTA with IUPAC codes and lower case, plus `-subject_loc` (subject-side ambiguity re-evaluation; `-subject_loc` remap);
- a palindromic query (the same HSP on both strands: the strand-tie order);
- a database with identical subjects at several OIDs × `-max_target_seqs` 1 / 2 (heap ties, higher OID wins);
- the multi-volume `bact_mv`.

Regressions after each step:
- the whole existing e2e gate is unchanged;
- rmblastn 646/646;
- `seed_scan_gate` (the chunk-loop refactor touches it);
- `params_gate`.

**Step 8 (fallback, only if an e2e diff can't be localized): an `N` digest.**
- In the instrumented tree, `blast_engine.c` right after `Blast_HSPListGetBitScores`, before `BlastHSPStreamWrite`, print `N oid hspcnt hash`. The hash uses the T-line recipe: `ctx score q.off q.end s.off s.end q.gs s.gs num_ident evalue-bits bitscore-bits`, with no edit script.
- Optionally an `NM` line before `Blast_HSPListReevaluateUngapped` (after the chunk merges), to separate merge problems from re-evaluation problems.
- On the Rust side: an `Observer::ungapped(oid, before: &[Hsp], after: &[TbHsp])` hook and parsing in `digest.rs`.
- This means rebuilding only the core objects and relinking blastn. Row text already shows each HSP's score, coordinates, identities and e-value, so this is probably unnecessary.

**Later, not blocked:**
- Re-evaluation is independent per subject (thread-friendly). The rescan is a prefix max-sum, so SIMD-able.
- `tgt.blastna(oid)` decodes the whole subject per hit subject; replace it with range decode plus the ambiguity table once identity holds.

## 4. Open questions and candidate BLAST defects (flagged, not decided)

Open questions:
1. **Strand-dependent e-values for equal scores.** Plus and minus contexts get separate composition-derived ungapped blocks (counts swap A↔T, C↔G). Floating-point summation order may make λ/K differ in the last bits, which would make within-subject and heap order strand-dependent; not confirmed. Reproduced automatically if per-context blocks stay bit-exact (`ka_gate`). A palindromic query case pins it.
2. **Ungapped `-matrix` (rmblastn scoring)** stays refused. It needs the matrix's ungapped block. Out of scope for this milestone?
3. **Column scope.** The gate covers `-outfmt 6 std` only. For M7, ungapped `qseq`, `sseq` and `btop` come out of a single substitution op, and `sum_n` never appears, so `-outfmt 7` and the other columns need nothing extra.

Candidate defects (each is reproduced by default unless the user decides otherwise; register any that are accepted as warts in `docs/decisions.md`):
- **C1. Preliminary `-subject_besthit` runs on pre-re-evaluation scores and extents.** These are the word finder's 2-bit scores, where ambiguities are random bases, plus chunk-merge synthetic scores. A dominating HSP that later shrinks, or is deleted below the cutoff, can already have removed an HSP the final best-hit pass would keep. The gapped path has the same pattern with preliminary scores, so one policy should cover both.
- **C2. Ungapped cutoff, `-strand plus/minus`.** The cutoff's search space still uses `2*qlen` (`blast_parameters.c:351-354`). The code comment says "include the length of reverse complement for blastn searches", so it may be intended. `params.rs` already reproduces it; it is not registered.
- **C3. Same cutoff for every subject.** The re-evaluation cutoff is the ungapped word cutoff, built from the database's *average* subject length, not each subject's, and capped by the hit cutoff. An HSP whose e-value would pass `-evalue` is still dropped if its score falls below that cutoff after ambiguity re-evaluation. This is consistent with the word finder's own save test, so probably by design.
- **C4. No duplicate or containment purge on the ungapped path.** Same-diagonal duplicates from the 100-base chunk overlap are removed only when one HSP's start or end lies inside the other (`CONTAINED_IN_HSP`) and the diagonals match exactly. Watch the pbound cases for duplicate rows. Not shown to happen.
- **C5. Re-evaluation only shrinks an HSP.** It never re-extends, unlike the gapped re-evaluation's end extension. A word-finder extension that stopped on a random substitute for an ambiguity therefore stays short. This is a BLAST design asymmetry, not a clear defect.
