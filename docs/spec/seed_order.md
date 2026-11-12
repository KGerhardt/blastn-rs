# Seed order in BLAST 2.17 blastn (all tasks)

Read from `algo/blast/core` (RMBlast 2.17.1 tree) and checked with
`blastn.digest` on 2026-11-09. This is the contract an index-based seeder
(M1 step 5, M4) has to reproduce: the downstream diagonal / `last_hit`
bookkeeping depends on the order hits arrive in.

## The order
For each query chunk → each subject in OID order → each subject chunk
(5 Mb) → each seq_range (subject masking) → scan positions `p = r0, r0+step,
…, r_end`: emit the cell's chain in chain order. Each hit then goes
through the extender (which may drop it or move it left), then to the
diagonal routine, in that order.
- Hits are ordered by **scan position**, not by the reported `s_off`.
- Batching into `offset_pairs` never changes the order: a position is
  never split.
- **Closed form from the reported offsets** (contiguous seeds; checked on
  53 blastn.digest cases, docs/research/seed_fm_findings.md): an extender moves a
  hit left by at most `word_size - lut = step - 1`, and never right, so
  `p = ⌈s_off / step⌉ · step` (chunk-relative) and the chain entry is
  `q_off + (p - s_off)`. Within one `p` that is the diagonal order. The
  order is therefore `(OID, chunk, ⌈s_off/step⌉, diagonal q_off - s_off)`,
  with the diagonal **descending** for MB tables and **ascending** for
  SmallNa / Na. Sorting by `s_off` alone (the "subject start position"
  order) is right only when `step = 1` and the chain direction is used
  as the tie-break.
- No two hits of one chunk report the same `(q_off, s_off)`.

## 1. Table choice (`BlastChooseNaLookupTable`)
**Inputs:**
- `approx` = Σ (right − left) over `lookup_segments`;
- `max_q_off` = the largest right end, in concatenated-query coordinates.

The segments are the valid contexts minus dust / lowercase / filter masks,
in ascending order.
```
mb_template_length>0: discontiguous MB, lut = word_size (11|12)
ws 4,5,6: SmallNa lut=ws
ws 7    : SmallNa lut = approx<250 ? 6 : 7
ws 8    : SmallNa lut = approx<8500 ? 7 : 8
ws 9    : <1250 SmallNa7 | <21000 SmallNa8 | else MB9
ws 10   : <1250 SmallNa7 | <8500 SmallNa8 | <18000 MB9 | else MB10
ws 11   : <12000 SmallNa8 | <180000 MB10 | else MB11
ws 12   : <8500 SmallNa8 | <18000 MB9 | <60000 MB10 | <900000 MB11 | else MB12
ws >=13 : <8500 SmallNa8 | <300000 MB11 | else MB12
SmallNa && (approx>=32767 || max_q_off>=32768): Na (standard), same lut
```
Two more fallbacks to Na with the same lut:
- `BlastSmallNaLookupTableNew` fails;
- `2 + Σ_{cells with n>1}(n+1) >= 32768`.

**Query splitting:** the concatenated query is split into chunks of about
1,000,000 (blastn, blastn-short, rmblastn) or 5,000,000 (megablast,
dc-megablast), overlapping by 100. Each chunk gets its own table choice,
lookup table and diagonal state.

## 2. Table construction
- **Contiguous:** `scan_step = ws - lut + 1`.
- **Discontiguous:** step 1, word length = `template_length`.
- **SmallNa / Na / contiguous MB words:**
  - per segment, skip the segment if `ws > right-left+1` (full word
    size, per segment);
  - otherwise add every lut-word starting in `[left, right-lut+1]` that
    has no ambiguous base (`code & 0xfc`).
- **Discontiguous MB words:** no segment-length test. A word is added
  wherever the whole template window (don't-care positions included) is
  unambiguous.
- **Order within a cell:**
  - SmallNa and Na: insertion order, so q_off **ascends**;
  - MB, contiguous and discontiguous: `hashtable` / `next_pos` chains
    newest first, so q_off **descends**;
  - the MB PV array is lossy; a false positive only finds an empty cell.
- **Templates** (left to right, 1 = used base):
  ```
  coding : 11/16 1101101101101101  12/16 1111101101101101
           11/18 101101100101101101  12/18 101101101101101101
           11/21 100101100101100101101  12/21 100101101101100101101
  optimal: 11/16 1110010110110111  12/16 1110110110110111
           11/18 111010010110010111  12/18 111010110010110111
           11/21 111010010100010010111  12/21 111010010110010010111
  ```
  - The key is the selected bases concatenated left to right (2-bit,
    first base high).
  - Type 0 = coding, 1 = optimal, 2 = both: template 1 coding, template 2
    the optimal of the same weight and length.
  - `-template_*` also works with `-task megablast -word_size 11|12`,
    giving a discontiguous table in one-hit mode.
- **`masked_locations`** (inverse of the segments):
  - SmallNa: always when `ws > lut`;
  - Na / MB: when `ws > lut` and mask_at_hash is on (the default, even
    with `-dust no`).

  `-soft_masking false` instead writes N over the masked query bases.

## 3. Scanners
- **Every contiguous scanner** is an unrolled version of the same loop:
  probe `p = r0 + k*step` while `p <= r_end`, and append the chain with
  `s_off = p`.
- **Range, unmasked:** `r0 = 0`, `r_end = len_chunk - lut`.
- **Range, subject-masked** (`-db_soft_mask` / `-db_hard_mask`):
  - per seq_range, `r0 = left + (word_length - lut)` and
    `r_end = right - lut`;
  - the scanner is forced to `*_Any`, and the extender to
    `s_BlastSmallNaExtend` / `s_BlastNaExtend`.
- **Discontiguous scanners:** step 1, template chain (q descending).
  With two templates: template 1's chain, then template 2's, at each
  position.
- **Batches:** `max_hits = 4096 + longest_chain`. A batch resumes at the
  first position it didn't take, so the order is unaffected.
- **Subject chunks** (`s_GetNextSubjectChunk`, 5,000,000, overlap 100):
  - chunk k starts at `k*4,999,900` (rounded down to a multiple of 4);
  - the scan grid and the offsets are chunk-relative, and the overlap is
    scanned twice;
  - extensions and `s_range` stop at the chunk end.
- Every subject of length ≥ 1 goes through `BlastNaWordFinder`, even one
  shorter than the lut word.

## 4. Extenders (`BlastChooseNaExtend`)
- **`lut == ws` or discontiguous:** Direct.
- **MB / Na with `lut%4==0 && step%4==0`:** Aligned. Otherwise
  `s_BlastNaExtend`. Both:
  - count exact matches left (up to `min(ext_to, s_off)`), then right;
  - reject if `s_off + lut + need > s_range`;
  - report `(q-left, s-left)`.
- **SmallNa:** AlignedOneByte when `lut%4==0 && step%4==0 && ws-lut<=4`,
  otherwise SmallNaExtend. Both compare against the compressed query,
  where an ambiguous base reads as `code & 3`, so N reads as G. The
  extension bases may be ambiguous; only the lookup window is clean.
  - Both are bounded by the hit's context (`q_start`, `q_range`), and by
    `s_off` / `s_range` in the subject.
  - **AlignedOneByte skips the right check** when
    `q_off + lut >= query->length`, i.e. for the lookup word that ends the
    last context (the minus strand's end). Such a hit is accepted after
    the left check alone, **without a full word**. It changes the seeds in
    every OneByte case of the gate (docs/research/seed_fm_findings.md).
- **Every other seed is backed by an exact `word_size` match** inside the
  chunk containing its lookup window (blastna query for Direct / MB / Na,
  compressed query for SmallNa). Conversely, every such match yields a
  seed at the one scan position among its first `step` bases (several
  matches on one diagonal can yield the same seed).
- `s_range = scan_range[2] + lut`.
- **Diagonal entry:**
  1. reject if `s_off_pos < last_hit` (the digest's seed count is taken
     here);
  2. `s_TypeOfWord` with `masked_locations`. The words must be in the
     query table; the hit can move right. Returning 0 drops the hit
     without touching any state.

## 5. Two-hit mode (window > 0; dc-megablast's default is 40)
- **Per-diagonal state:** `last_hit` (31 bits), `flag`, and `hit_len`
  (Uint1 in the array, so modulo 256; Int4 in the hash).
- **For each hit:**
  - **First hit** (`hit_saved` set, or `s_end_pos > last_hit + window`):
    `s_TypeOfWord(check_double)`, where a result of 2 means extend now.
    Otherwise search off-diagonals `δ = 1..Delta` with
    `Delta = min(off_diagonal_range, window - word_length)`, +δ before −δ.
    If nothing is found, store `last_hit`, `flag = 0` and `hit_len`.
  - **Second hit** within the window: extend. Afterwards, if the
    extension was saved or `off_found`: `last_hit` = extension end,
    `flag = 1`, `hit_len = 0`. Otherwise `last_hit` = word end, `flag = 0`.
- **Container:**
  - the hash when the concatenated query is longer than 8000, otherwise
    the array;
  - the array's length is a power of two ≥ `qlen + window`, and diagonals
    alias modulo that length.
- **Offsets:**
  - the initial offset is `window`;
  - after each chunk, `offset += chunk_len + window`;
  - tables are cleared at `INT4_MAX/4`;
  - hash stale window: `window + Delta + 1`.
- `s_NuclUngappedExtendExact` is used when `word_length < 11` (for
  example blastn-short).

## 6. Other order effects
- **The diagonal state resets per subject and per chunk** through the
  offset jump.
- **DiagHash cell reuse carries across subjects:**
  `s_BlastDiagHashInsert` overwrites the first stale cell on the chain.
  Single-thread output therefore needs the exact global call order; with
  threads, the assignment of subjects to threads changes the history.
- **Offsets:** q_off is in concatenated coordinates (with sentinels). For
  discontiguous words, the reported offsets are the template start.

## Reachable combinations
- `Na-fb` means the Na fallback (approx ≥ 32767, max_q_off ≥ 32768, or
  SmallNa overflow).
- In the scanner column, a bare `_7_2` means `s_BlastSmallNaScanSubject_7_2`
  (SmallNa scanners); MB and Na scanners are named as such.
- **Na-fb for ws 11 and ws ≥ 13 needs `max_q_off ≥ 32768`** (seed scan
  track, 2026-11-09): with approx < 12000 (< 8500) neither approx ≥ 32767
  nor the overflow can happen (`2 + Σ(n+1) ≤ 2 + 2·approx`). It takes
  thousands of short queries in one batch (e.g. a 3 kb query plus 8000
  one-base queries with `BATCH_SIZE` set). For ws 7–8 the overflow is
  reachable on its own: a 1 kb unit repeated 16 times (approx 31998) gives
  Na 8/1 for ws 8.
- **ws 9, MB 9/1 scans with MB_Any**, not `s_MBScanSubject_9_1`:
  `s_MBChooseScanSubject` lacks an `else` (`if (step==1) …_9_1; if
  (step==2) …_9_2; else …_Any`). Same hits either way.

| ws | approx | table lut/step | scanner | extender |
|---|---|---|---|---|
| 4–6 | any (Na-fb) | SmallNa ws/1 (Na) | `_4_1/_5_1/_6_1` (Na_Any) | Direct |
| 7 | <250 / ≥250 / Na-fb | SmallNa 6/2 / SmallNa 7/1 / Na 7/1 | `_6_2` / `_7_1` / Na_Any | SmallNaExtend / Direct / Direct |
| 8 | <8500 / else / Na-fb | SmallNa 7/2 / 8/1 / Na | `_7_2` / `_8_1Mod4` / Na_Any | SmallNaExtend / Direct / Direct |
| 9 | <1250 / <21000 / else | SmallNa 7/3 / 8/2 / MB 9/1 | `_7_3` / `_8_2Mod4` / MB_Any | SmallNaExtend / SmallNaExtend / Direct |
| 10 | <1250 / <8500 / <18000 / else | SmallNa 7/4 / 8/3 / MB 9/2 / MB 10/1 | SmallNa_Any / `_8_3Mod4` / MB `_9_2` / MB `_10_1` | SmallNaExtend ×2, NaExtend, Direct |
| 11 | <12000 / Na-fb / <180000 / else | SmallNa 8/4 / Na 8/4 / MB 10/2 / MB 11/1 | `_8_4` / Na `_8_4` / MB `_10_2` / MB `_11_1Mod4` | AlignedOneByte / Aligned / NaExtend / Direct |
| 12 | <8500 / <18000 / <60000 / <900000 / else | SmallNa 8/5 / MB 9/4 / 10/3 / 11/2 / 12/1 | `_8_1Mod4` / MB_Any / MB `_10_3` / MB `_11_2Mod4` / MB_Any | SmallNaExtend / NaExtend ×3 / Direct |
| ≥13 | <8500 / Na-fb / <300000 / else | SmallNa 8/(ws-7) / Na 8/(ws-7) / MB 11/(ws-10) / MB 12/(ws-11) | step%4: 0 → `_Any`, else `_8_kMod4` / Na_Any / MB `_11_kMod4` or MB_Any / MB_Any | SmallNaExtend / Aligned or NaExtend / NaExtend / Aligned or NaExtend |
| dc 11/12 | any | discontiguous MB, step 1 | `_11_18_1`, `_11_21_1`, TwoTemplates, `_1` | Direct, window 40 |

Megablast at ws 28 uses SmallNa 8/21 for small queries, then MB 11/18, then
MB 12/17.

## Verified by the seed scan port (src/scan.rs, 2026-11-09)
`tests/blastn/seed_scan_gate.py`, 115 cases, seeds and order hash identical
per word-finder call (docs/research/seed_scan_findings.md):
- every row above (44 table / width / stride / scanner / extender
  combinations, incl. both Na fallbacks and the overflow);
- all 12 discontiguous templates and the three two-template pairs, with
  dc-megablast and with `-task megablast -template_*`;
- subject chunks (a 6.26 Mb subject from a database and from `-subject`);
- query lower-case masks (lookup segments, incl. fully masked contexts and
  masks at either end), `-strand plus|minus`;
- `-subject -lcase_masking` subject soft masking (per-range grid
  `left + ws - lut … right - lut`, generic extenders, `s_range = right`),
  also across chunk ends;
- NCBI's 16S database (27,618 subjects) for blastn, megablast, dc-megablast.

Notes:
- The digest's seed count is taken before `s_TypeOfWord`, so this gate
  says nothing about `masked_locations`; the extension digest does.
- The digest writes one line per **word-finder call**, i.e. per chunk; a
  subject's second chunk has the same OID, so it starts a new digest
  "batch" (and repeats the `P`/`M` lines).
- The discontiguous "no segment-length test" has no effect: a segment that
  holds a template window (16–21) is longer than the word size (11–12).

## Covered by seed.rs / ungapped.rs (670 RMBlast calls) vs missing
**Covered:**
- table choice (all widths, both fallbacks);
- chain order;
- the step grid, unmasked;
- all extenders;
- one-hit diagonal logic (DiagHash cell reuse, array aliasing, 31-bit
  fields, per-subject offset);
- `s_TypeOfWord` for SmallNa.

**Missing** (items 1, 3, 5 and part of 7 are now covered by src/scan.rs for
the seeding stage, see above):
1. **Query masking:**
   - DUST (`-lcase_masking` and `-strand`: done in scan.rs);
   - their effect on segments, approx and max_q_off (done for lower case);
   - `-soft_masking false`.
2. **`s_TypeOfWord` with real masks** for Na / MB tables.
3. **Discontiguous MB:** templates, the window ambiguity rule, keying by
   template bits, the two-template order. An FM-index over contiguous text
   fits spaced seeds badly; a sorted index keyed by template bits (as in
   seed.rs's merge) fits.
4. **Two-hit diagonal logic** (§5).
5. **Subject chunks over 5 Mb:** chunk-relative grid, duplicated overlap,
   per-chunk ranges and offsets. (Seeds now reproduced by src/seed_fm.rs,
   branch seed-fm. With the whole subject's grid instead of the chunk's,
   seeds differ whenever `step` doesn't divide 4,999,900: steps 3, 6, 18.)
6. **Query splitting** above 1 / 5 Mb.
7. **Subject masking** (`-db_soft_mask` / `-db_hard_mask`).
8. Lower priority: `-use_index`, and thread count (DiagHash history).

## Digest notes
- `blastn.digest` writes one subject line per `BlastNaWordFinder` call
  with seeds, so one per chunk.
- Its batch counter goes up whenever the OID does not increase, so a
  subject's second chunk gets the **next batch number** (and fresh `P` /
  `M` lines). Compare chunk lines in file order, not by batch.
