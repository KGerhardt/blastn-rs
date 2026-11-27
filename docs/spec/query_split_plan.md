# Query splitting end to end (gapped blastn): plan

Written 2026-11-11 by a planning agent; nothing was edited or built.

**Status (2026-11-11, later):** steps 0–6 and 9 done; the split grid (163
cases in `e2e_gate.py --filter ^split/`, plus `SLOW=1` natural splits) is
byte-identical to stock on the first run, so step 7's extra digests weren't
needed. The default mode splits as BLAST does (user decision); step 8 (D1–D6
as warts) waits on evidence per decisions.md. BLAST sources are cited relative to `$BLASTN_RS_TESTDATA/build/rmblast-instr/c++/src/algo/blast/`. Results of stock and instrumented runs (under `nice`, with `RMB_DIGEST=/dev/stderr`) are marked **[run]**.

## 1. What BLAST does with a split batch

### 1.0 Setup, before any chunk
- **Full setup.** `api/blast_aux_priv.cpp:132-260 BlastSetupPreliminarySearchEx` runs on the full batch. It builds:
  - the full `BlastQueryInfo` and score block (full-query ungapped and gapped KA, validity);
  - the full HSP stream (writer `CreateHspWriter`, traceback pipe `CreateHspPipe`, `:225-240`);
  - the full eff search spaces (`BLAST_MainSetUp` → `BLAST_CalcEffLengths`, full query lengths).

  When split, it skips the lookup table (`:207`), then frees the full sequence and sets `m_Queries = NULL` (`:249-255`).
- **Split decision.** `api/split_query_cxx.cpp:50-62` (`CQuerySplitter`), `api/split_query_aux_priv.cpp:107-147` (`SplitQuery_CalculateNumChunks`). Ungapped is never split (`:60`, SB-1082). In blast-rs: `plan_chunks`.

### 1.1 Preliminary stage (`api/prelim_stage.cpp:206-299 CBlastPrelimSearch::Run`)
1. **Search spaces.** `:219` `CEffectiveSearchSpacesMemento` (`api/blast_memento_priv.hpp:107-140`) swaps in a copy of the eff-length options and restores the original on return. `:220` `SplitQuery_SetEffectiveSearchSpace` (`split_query_aux_priv.cpp:150-182`) fills `searchsp_eff[0..=last_context]` from the full batch, unless `-searchsp` is set.
   - **These do not persist into later batches or into the traceback.** The traceback recomputes them from the full `query_info` (`BLAST_GapAlignSetUp` → `BLAST_CalcEffLengths`): the normal full values.
2. **Split.** `:235` `Split()` (`split_query_cxx.cpp:858-890`): chunk ranges, query indices, contexts (`:338-430`), offsets (`:579-683`).
3. **Per chunk `i` (`:237-287`).**
   - `SplitQuery_CreateChunkData` (`split_query_aux_priv.cpp:185-208`) does a complete setup on the chunk: own buffer, masks (DUST again), KA, `is_valid`, lookup table, diagnostics, and **its own HSP stream with its own writer** (collector, culling or best-hit, sized by the chunk's query count).
   - `CPrelimSearchRunner` runs the normal per-subject engine on chunk-local contexts. That includes the subject 5 Mb chunk merge, the per-subject-chunk `-subject_besthit`, the purge, the score sort, prelim e-values and the e-value reap.
   - Prelim e-values use the chunk's gapped KA and `eff_searchsp[c] = searchsp_eff[c]`, where `c` is the **chunk** context index (`core/blast_setup.c:711-733`; `derive_batch_searchsp` does this).
   - `:269` `BlastHSPStreamMerge(split_blk, i, chunk_stream, full_stream)`.
   - `:274-287`: a chunk whose setup fails with "search cannot proceed due to errors in all contexts/frames" or `kBlastErrMsg_CantCalculateUngappedKAParams` is skipped (no merge). Other errors are rethrown.
4. **Full query rebuilt for the traceback** (`:290-297`): full-query masks; the full setup's `m_ScoreBlk` and `m_QueryInfo` are kept.

### 1.2 `core/blast_hspstream.c:399-566 BlastHSPStreamMerge`
- **`:425-426` `s_FinalizeWriter` on both streams** (`:101-128`).
  - The chunk's writer is finalized and its results are taken as they are:
    - collector: a no-op (`hspfilter_collector.c:68`);
    - culling: rips its trees into lists (`hspfilter_culling.c:501-575`; count unbounded, `hsplist_max = prelim_hitlist_size`);
    - best-hit: `hspfilter_besthit.c:195-225`.
  - **The full stream's writer is finalized empty at chunk 0 and never receives an HSP.** So writer filtering happens per chunk only; the traceback pipe still runs over the full query.
- **Per chunk-local query `i` (`:459-536`)**, with `global_query = query_list[i]`:
  - **Split points.** `split_points[0..2] = -1`. For each local context `2i+j` whose absolute context is ≥ 0: `split_points[abs % 2] = offset_list[2i+j]`.
  - **Remap.** For each HSP:
    - `context = context_list[local]`;
    - `query.offset`, `query.end`, `query.gapped_start` += `offset_list[local]`;
    - the frame is recomputed: +1 for even contexts, −1 for odd.

    The subject side is unchanged.
  - `Blast_HitListMerge(chunk hitlist i → results2[global_query], 2, split_points, overlap, allow_gap = TRUE)`.
- **`:539-546` score sort.** Every list of every query in the full results is then score-sorted (`Blast_HSPListSortByScore`: only if unsorted, stable). At traceback every split-batch list is in `ScoreCompareHSPs` order.

### 1.3 Offsets (`split_query_cxx.cpp:579-683 x_ComputeContextOffsets_NonTranslatedQueries`)
Chunk query `j` has contexts `2j` / `2j+1`, mapping to absolute `2q` / `2q+1`. The strand not searched gets `kInvalidContext` and offset `INT4_MAX` (`:639-641`).

Notation:
- `SC` = the first chunk holding the query (`GetStartingChunk`);
- `clen(x, c)` = the length of context `x` in chunk `c` (0 if absent or `c < 0`);
- `O` = `OVERLAP_CHUNK_SIZE` (default 100).

Corrections:
- **plus:** `corr = Σ_{c=k}^{SC+1} ( clen(x,c−1) − min(min(O, clen(x,c)), clen(x,c−1)) )`
- **minus:** `corr = len_full(x) − Σ_{c=k}^{SC} ( clen(x,c) − min(min(O, clen(x,c)), clen(x,c−1)) )`

Consequences:
- The plus offset is 0 in the first chunk holding a query.
- The minus offset is 0 in the last chunk holding it.
- A query whose previous-chunk part lies wholly in the overlap gets plus and minus offset 0.

### 1.4 `blast_hits.c:2150-2247 Blast_HitListMerge(old = chunk list, combined = global list)`
- A NULL chunk list: return. A NULL global list: **move** the chunk list as it is (no heap).
- Otherwise:
  - qsort both lists by OID ascending;
  - `query_is_split` = any `split_points[k] > 0` (`:2186-2192`);
  - **`new_hitlist = Blast_HitListNew(chunk_list->hsplist_max)`**, i.e. `prelim_hitlist_size`.
- **OID walk.** A unique OID gets `Blast_HitListUpdate(new_hitlist, list)`. A shared OID gets `Blast_HSPListsMerge` if `query_is_split`, else `Blast_HSPListAppend`, then `Blast_HitListUpdate`.
- **So the merged per-query result goes through a fresh hit-list heap** (`:3274-3330`, = `engine::HitHeap`):
  - insertion is OID-ascending, max `prelim_hitlist_size`;
  - once full, every list is sorted by e-value and the heap is built;
  - ties and best e-values use the HSPs' **stored prelim e-values**.

  Lists that fall out are freed. This is the only place a split batch loses whole subjects relative to a chunk's own heap. For culling, it also bounds lists that are unbounded without a split.

### 1.5 `blast_hits.c:2888-3065 Blast_HSPListsMerge`, query-split branch
- `hsp_num_max` is `INT4_MAX` for blastn, so nothing is truncated.
- **Candidates** (`:2954-2985`: swap-to-front, not stable). `combined` = old (global), `hsp_list` = new (chunk), `sp = split_points[context % 2]`; contexts with `sp < 0` are skipped.
  - old plus HSPs with `q.end > sp`;
  - old minus HSPs with `q.offset < sp + O`;
  - new plus HSPs with `q.offset < sp + O`;
  - new minus HSPs with `q.end > sp`.
- **Pairs** (`:2990-3029`): each old candidate (outer loop) against each live new candidate (inner loop) of the same context.
  - Diagonals:
    - plus: `end_diag(old) = q.end − s.end` vs `start_diag(new) = q.off − s.off`;
    - minus: `end_diag(new)` vs `start_diag(old)`.
  - If `|Δ| < 10` (`OVERLAP_DIAG_CLOSE`, `:1537`) and `s_BlastMergeTwoHSPs(old, new)` succeeds, the new HSP is freed. Then `Blast_HSPListPurgeNullHSPs(new)`.
- **`s_BlastMergeTwoHSPs`** (`:1488-1530`, = `gapped::merge_two`):
  - requires the same subject frame;
  - requires the new HSP's start or end inside the old HSP's box (`CONTAINED_IN_HSP`);
  - takes the union of the bounds;
  - takes gapped starts and score from the new HSP if its score is higher;
  - sets `score = max((int)(density·new_qlen), score)`.
  - **The e-value is untouched: the merged HSP keeps the old HSP's prelim e-value.**
- **Combine.** `s_BlastHSPListsCombineByScore` (`:2780-2838`, all-saved path): surviving new HSPs are appended after the old, then a score sort if unsorted. `Blast_HSPListAppend` (`:2840-2886`) is the same without partition or merging.

### 1.6 Traceback (unchanged machinery)
- `BlastHSPStreamClose` (`blast_hspstream.c:133-206`) skips the writer. It concatenates every query's lists in array order, stable-qsorts by OID descending, and reads from the end: **OID ascending, then query descending** (as engine.rs already does).
- Each list is traced once, on the **full** query: full masked buffer plus nomask copy, full score block, full `query_info`.
- Full statistics throughout: e-values, eff_searchsp, hit cutoffs, `x_dropoff_final`, bit scores. Chunks are never traced separately.
- The rest as without a split: second heap (`hitlist_size`), pipes, `s_FilterBlastResults`, final sort, prune.
- **Batch sizing:** the chunks' diagnostics never reach the full one, so the next batch is sized with hits = 0 (already `batcher.next(0)`).

### 1.7 Statistics by stage
| Stage | KA | eff_searchsp | Cutoffs |
|---|---|---|---|
| chunk seeds, ungapped, prelim gapped | chunk's | `searchsp_eff[chunk ctx idx]` from the full vector | chunk's |
| prelim e-value, reap, writer heap | chunk gapped KA | same | — |
| merge heap (`Blast_HitListMerge`) | stale prelim e-values; merged HSPs keep the old one | — | — |
| traceback, final heap, output | full query | full, recomputed | full |

## 2. blast-rs: what is done and what is missing

**Done:**
- the query layer: `plan_chunks`, `stored_masks`, `chunk_masks` (both wart modes), `build_chunk`;
- per-chunk lookup, ungapped and prelim gapped (gate `sp_*`, `ql_*`);
- `derive_batch_searchsp`;
- the batcher's hits = 0 after a split batch;
- `HitHeap` (exact `Blast_HitListUpdate`);
- `gapped::merge_two` and `merge_subject_chunk` (subject-split branch, swap partition, combine by score);
- the writers, `tback_pipe`, traceback order.

**Missing** (in `engine.rs` `run`):
1. Offsets and context map: no `x_ComputeContextOffsets` port. `ChunkPart` has `from`/`to`, but not the absolute contexts, the corrections, or `INT4_MAX` for invalid contexts.
2. A per-chunk writer. Today there is one `Writer` per batch, fed chunk-local contexts (`context/2` is a chunk-local query index, which is wrong under a split).
3. `BlastHSPStreamMerge` / `Blast_HitListMerge`: the remap, split points and `query_is_split`, the OID sort and walk with a fresh `HitHeap(prelim_hitlist_size)`, and the score re-sort of all lists after each chunk.
4. The query-split branch of `Blast_HSPListsMerge` (per-context split points, strand rules, minus diagonals swapped) and `Blast_HSPListAppend`. Both must work on `PHsp` so the old e-value is carried.
5. The traceback on the full setup. Today it uses the **last chunk's** `bp` and query (`batch_bp`). It must use the full `QueryBatch` (`full`, already built) and `params::derive_batch(full)`.
6. Skipping a failed chunk. Today `derive_batch_searchsp(...)?` aborts; a chunk with no valid context must be skipped.
7. Removing the refusal and the module doc line.
8. Digests: nothing on our side prints engine `T` lines (`src/bin/ungapped.rs` does it for the old `search.rs` path), and nothing pins the merge.

## 3. Implementation plan
0. **Gate first, all SKIP.**
   - `e2e_gate.py`: a per-case env dict (6th tuple element), passed to both runs.
   - Add the split grid below.
   - Add fixtures to `seed_scan_gate.py`'s generator:
     - `r3000@100000`: reverse complement of `c3000@100000` (minus self-hit across the overlap);
     - `mixlen`: the 26 short reads, then sars2 (chunks after the first start mid-batch, with a different query 0);
     - `nrun`: 6 kb chr21 + 5 kb N + 6 kb chr21 (a chunk with every context KA-invalid);
     - `inovl`: 60–150 bp queries around chunk boundaries.
1. **`query_layer::chunk_contexts(chunks, qlens, strand) -> Vec<Vec<Option<(abs_ctx, corr)>>>`.** A verbatim port of `x_ComputeQueryContextsForChunks` + `x_ComputeContextOffsets_NonTranslatedQueries`.
   - Unit tests: T=3000, C=1200 gives chunk 1 plus corr 1451 and minus 0, chunk 0 minus 1449.
   - Also a 3-chunk case, the query-inside-overlap case (corr 0), and `-strand plus/minus`.
2. **One merge for both splits** (`gapped.rs`). Generalise `merge_subject_chunk` into `merge_hsp_lists<T: HspCarrier>(combined, new, Split::{Subject{split, overlap}, Query{sp: [i32;2], overlap}}, allow_gap)` and add `append_hsp_lists`.
   - `HspCarrier` gives `&Hsp` / `&mut Hsp`, so `PHsp` keeps its e-value. The subject path uses the same function.
   - Unit tests on the strand candidate rules and the swap order; `pbound*` must stay green.
3. **Per-chunk writer.** `Writer::new(o, chunk query count, …)` inside the setup loop, `finish` at its end. An unsplit batch uses `finish` output as is, so the existing e2e must stay green.
4. **`hitlist_merge` + stream merge** (engine.rs, next to `HitHeap`).
   - Data: `global: Vec<Option<Vec<List<PHsp>>>>`.
   - Per chunk, per chunk query:
     - remap contexts and offsets;
     - set split points;
     - move into an empty slot, or OID-sort both and walk with `HitHeap::new(phl)` using merge/append.
   - Then the stable score sort of every list.
   - `Observer::merged(chunk, query, &lists)`.
5. **Traceback on the full setup:** keep `(full_bp, full)` for split batches and drop the refusal. Gate: the split grid with `-warts-and-all`.
6. **Chunk failure:** skip a chunk whose `BatchParams` has no valid context (no lookup, merge or digest lines). Other errors still fail. Gate: `nrun`.
7. **Localization tooling** (§4): a full-run `seedscan` mode (`SEEDSCAN_STAGE=tb`) printing `T` lines (hash recipe as in `src/bin/ungapped.rs`) and the new `H` line.
8. **Warts** (§5): measure default vs warts on the grid, register the decided ones, implement the defaults behind `r.warts_and_all`.
9. **Docs:** query_layer.md §5 merge text (minus split point, stale e-value, merge heap), traceback_output.md §2 (split path), plan.md status.

### Gate cases (blast-rs always `-warts-and-all`)
- **Single long query** (default batching):
  - `e9000`/bact, `CHUNK_SIZE` 3300 and 5000, × 4 tasks;
  - `c3000`/chr21 and `r3000`/`-subject c3000`, `CHUNK_SIZE` 1200, 2000, 2900, × `-strand both/plus/minus`;
  - gator `-subject` gator (79 rows; megablast, blastn), `CHUNK_SIZE` 20000 and 60000;
  - `c100k`/chr21 megablast, `CHUNK_SIZE` 20000 and 30000;
  - `pbound`/`pbound20k`/bact, `CHUNK_SIZE` 5000 and 8000 (query split × subject split).
- **Multi-query split batches** (`BATCH_SIZE=100000`): trN/chr21, `CHUNK_SIZE` 5000, 2500, 1200, × {none, `-dust no`, `-lcase_masking`, `-soft_masking false`, `-strand plus`, `-strand minus`, `-query_loc 1001-5200`, `-evalue 1e-20`} × {blastn, dc-megablast, megablast}.
- **Merge heap:** 16S/16S-db, `CHUNK_SIZE` 1200 and 2000, × `-max_target_seqs` 1, 5, 100.
- **Short queries:** reads_short/viral, `CHUNK_SIZE` 300, 450, 700; `inovl`.
- **Mixed lengths:** `mixlen`/viral, `CHUNK_SIZE` 5000.
- **Overlap size:** `OVERLAP_CHUNK_SIZE` 50 and 300 on trN.
- **Filters under a split:** `-culling_limit` 1 and 2, `-best_hit_overhang 0.1`, `-best_hit_score_edge 0.1`, `-subject_besthit`, `-max_hsps 1`, `-qcov_hsp_perc 50` on trN/chr21 and 16S/16S.
- **Batch after a split batch** (no `BATCH_SIZE`): `e9000` + `16S_q` concatenated, `CHUNK_SIZE` 3300.
- **Chunk-count boundary:** n exactly 2 vs 1, at `T = 2(C−100)` ± 1.
- **`-ungapped` with `CHUNK_SIZE`:** never splits.
- **Slow tier** (natural splits at the default chunk size): ecoli.fa and paeru_6M.fa, blastn and dc-megablast, vs bact.

## 4. Digests that localize differences
- **Available now (no rebuild):** `T` lines from `blastn.digest`. Per (oid, global query), the tries pin the order and gapped starts of the prelim HSPs that reached traceback, and the list count pins the merge heap. The chunk `P`/`G` lines.
- **New hooks** (an `instrument_split.py` beside the other `$BLASTN_RS_TESTDATA/build/instrument_*.py`):
  - **`C chunk overlap nq (gq ctx_plus ctx_minus off_plus off_minus)…`** at `BlastHSPStreamMerge` entry. Pins step 1.
  - **`H chunk gq nlists hash`** after the final score-sort loop; the hash runs per list in array order over (oid, hspcnt, per HSP: context, score, q.off, q.end, s.off, s.end, q.gs, s.gs, e-value bits). Pins steps 2 and 4.
  - **`U` with e-value bits.** `instrument_traceback.py` documents a `U` line, but the built binary printed none: there is no `U` emitter in the current tree.
- **Our side:** `Observer::merged` → `H`, `Observer::traced` → `T`, printed by `seedscan` in BLAST's format.

## 5. Open questions and candidate BLAST defects (not decided)
- **D1. Wrong minus-strand split point ([run]).** The merge passes the new chunk's minus offset as the minus split point; it is 0 in the query's last chunk. The minus overlap actually lies at `corr_new + clen_new − O`.
  - Effect: minus-strand alignments crossing a chunk boundary are not merged. With `-strand minus` and 2 chunks, `query_is_split` is false and the lists are only appended.
  - Evidence: c3000 vs its reverse complement at `CHUNK_SIZE=1200` gives `T 0 0 1 … 2 tries` (two prelim pieces); the plus self-hit gives 1 try. The final row is identical (the traceback marks the second piece as contained).
  - Correct default: split point `corr_new + clen_new − overlap`, and the query counts as split when an earlier chunk held it.
- **D2.** A merged HSP keeps the old HSP's prelim e-value even when its score rises. This skews the merge-heap ranking (`-max_target_seqs`).
- **D3.** The eff search space is read by chunk context index (`blast_setup.c:726`). A chunk whose first query is not query 0 uses another query's search space for cutoffs and prelim e-values. `derive_batch_searchsp` reproduces this in both modes (not yet in the warts register). A reads + sars2 probe showed no output change; `mixlen` should measure it.
- **D4. DUST is rerun per chunk with a fresh `CRandom`**, unioned with the stored masks, so masks depend on the chunk layout.
  - trN/chr21 with `BATCH_SIZE=100000 CHUNK_SIZE=5000` **loses a strong row** ([run]): `trN5 … 2832 2937 46598 46490 3.73e-36 148`; T for OID 0 drops from 40 to 39 HSPs.
  - Still lost with `-searchsp` fixed (so not D3); it comes back with `-dust no`.
- **D5.** A query whose earlier-chunk part lies inside the overlap gets offsets 0, so its lists are appended and the same HSPs appear twice. Probably output-neutral (contained at traceback); `inovl` should confirm.
- **D6. Culling under a split:** the merge heap caps each query's culled lists at `prelim_hitlist_size`; without a split they are unbounded.
- **Top-level question:** splitting makes the output depend on `CHUNK_SIZE` at all ([run]):
  - 16S, mts 100: 210 of 400 rows differ at `CHUNK_SIZE=1200`, 26 at 2000;
  - 16S, mts 5: 2 of 20 differ at 1200;
  - trN `-dust no`: one row's `gapopen` goes 3→4 (the merged gapped start changes).

  Should the default (non-warts) mode split at all, or treat splitting as a memory-only device and correct D1–D4?
- **Other unknowns:** glibc qsort stability is assumed (msort). The behaviour when the full setup itself fails KA (`BlastSetupPreliminarySearchEx` returns early, `:179-183`) is untested. Which digest the `U` line lives in.
