# M5: the preliminary gapped stage for blastn (all tasks)

Read from the RMBlast 2.17 tree
(`$BLASTN_RS_TESTDATA/build/rmblast-instr/c++/src/algo/blast/core`) and checked on
2026-11-09 against `blastn.digest` G lines (stock `blastn` gives the same
`-outfmt 6` output as `blastn.digest` on every task tested). Paths are under
`algo/blast/core` unless stated.

Markers:
- **[verified]**: checked by experiment. Either a G line reproduced bit for
  bit (try hash and out hash) by an emulator built from BLAST's own C
  functions (§7), or a direct experiment.
- **[source]**: read from the code, not tested.

The stage is `BLAST_GetGappedScore` (`blast_gapalign.c`), called once per
(query chunk, subject, subject chunk) that has saved ungapped extensions
(`blast_engine.c:s_BlastSearchEngineOneContext`). Its input is the init-HSP
list from the ungapped stage. Its output is a gapped HSP list, which the
engine then purges (`Blast_HSPListPurgeHSPsWithCommonEndpoints`, purge=TRUE)
and sorts by score. Both of those are already ported in
`gapped::finish_prelim`. With `-ungapped` there is no gapped stage:
`BLAST_GetUngappedHSPList` is used instead.

## 0. Per-task parameters [verified, G line]

| task | algorithm | reward/penalty | gap open/extend | x_dropoff (bits → raw) | min_diag_sep | G line (`xdrop go ge sep greedy cut`) |
|---|---|---|---|---|---|---|
| megablast | greedy, non-affine | 1/-2 | 0/0 | 25 → 13 | 6 | `13 0 0 6 1 17` |
| megablast `-gapopen 2 -gapextend 1` | greedy, affine | 1/-2 | 2/1 | 25 → 13 | 6 | `13 2 1 6 1 17` |
| megablast `-no_greedy` | — | — | — | — | — | refused: "Greedy extension must be used if gap existence and extension options are zero" |
| megablast `-no_greedy -gapopen 2 -gapextend 1` | DP | 1/-2 | 2/1 | 25 → 13 | 6 | `13 2 1 6 0 17` |
| megablast `-reward 2 -penalty -3` | greedy, non-affine (even reward) | 2/-3 | 0/0 | 25 → 31 | 6 | `31 0 0 6 1 38` |
| megablast `-reward 1 -penalty -1` | — | — | — | — | — | refused by the KA table check (0/0 is not supported for 1/-1) |
| dc-megablast | DP | 2/-3 | 5/2 | 30 → 33 | **6** | `33 5 2 6 0 35` |
| blastn | DP | 2/-3 | 5/2 | 30 → 33 | 50 | `33 5 2 50 0 35` |
| blastn-short | DP | 1/-3 | 5/2 | 30 → 15 | 50 | `15 5 2 50 0 13` |

- **Algorithm choice.** `ePrelimGapExt` is `eGreedyScoreOnly` for megablast
  (`blast_nucl_options.cpp:SetMBGappedExtensionDefaults`) and
  `eDynProgScoreOnly` otherwise. dc-megablast overrides it back to DP
  (`disc_nucl_options.cpp`). `-no_greedy` sets DP for both the prelim and
  traceback stages (`blast_args.cpp:CNuclArgs::ExtractAlgorithmOptions`),
  but leaves the greedy X-drop (25 bits) in place. **[verified]**
- **min_diag_separation.** `SetMBHitSavingOptionsDefaults` gives 6 (dc
  inherits it); `SetHitSavingOptionsDefaults` gives 50.
- **X-drop in raw units.** `blast_parameters.c:BlastExtensionParametersNew`
  computes `(Int4)(bits * NCBIMATH_LN2 / min_lambda)`, where `min_lambda` is
  the smallest valid **gapped** Lambda over the contexts. Examples:
  - 1/-2 linear: λ = 1.28, so 25 bits → 13;
  - 1/-2 with 2/1 gaps: λ = 1.29, also 13.

  rmblastn (`matrix_only_scoring`) is the only mode that takes the value raw.
  The stage reads `ext_params->gap_x_dropoff`, which the G line records; the
  Karlin–Altschul derivation belongs to the scoring milestone.
- **Cutoff.** `hit_params->cutoffs[context].cutoff_score` is per context.
  It comes from hit-saving parameters (not this stage); G records its
  min/max/hash.
- **Inactive for blastn** [source]:
  - chaining (protein only);
  - `restricted_align` (blastp only, `BlastHitSavingParametersUpdate`);
  - `low_score` (`low_score_perc` is not a blastn CLI option);
  - RPS and OOF;
  - the `ungapped_data == NULL` branch (`ungapped_extension` is TRUE for
    blastn, `BlastInitialWordParametersNew`);
  - the `hsp_num_max` heap (INT4_MAX unless set through the API;
    `-max_hsps` is a different, later filter).

## 1. `BLAST_GetGappedScore`: control flow and order

```
init_hitlist sorted (Blast_InitHitListSortByScore, done at the end of the word finder)
tree = Blast_IntervalTreeInit(0, query->length+1, 0, subject->length+1)    // chunk lengths
for index in 0..total:                                  // sorted order
    copy init_hsp; s_AdjustHspOffsetsAndGetQueryData → context = BSearchContextInfo(q_off),
        q_off and ungapped q_start made context-relative; query_tmp = that context
    tmp_hsp = {score = ungapped score, context, query [q_start, q_start+len),
               subject [s_start, s_start+len), subject.frame}
    if BlastIntervalTreeContainsHSP(tree, tmp_hsp, query_info, min_diag_sep): skip
    cutoff = cutoffs[context]
    greedy: q_off = q_start + len/2; s_off = s_start + len/2      (integer /)
            BLAST_GreedyGappedAlignment(query_tmp, subject->sequence (packed),
                 qlen_ctx, subject->length, ..., q_off, s_off, compressed=TRUE, traceback=FALSE)
            q_off, s_off ← gap_align->greedy_{query,subject}_seed_start
    DP:     if s_end >= s_off + 8 { s_off += 3; q_off += 3 }          // s_end = s_start+len
            s_BlastDynProgNtGappedAlignment(query_tmp, subject, ...)
    if score >= cutoff:
        Blast_HSPInit(q_start, q_stop, s_start, s_stop, gapped_start = (q_off, s_off), context, score)
        Blast_HSPListSaveHSP (append); BlastIntervalTreeAddHSP(new_hsp, eQueryAndSubject)
```

- **Sort** (`blast_extend.c:score_compare_match`): score descending, then
  s_start ascending, length descending, q_start ascending. A fifth key
  repeats length, so it is a no-op. The sort is `qsort`. glibc 2.35
  (installed) uses a merge sort, which is stable, so ties keep save order.
  This matches `gapped::compare_init` with `sort_by`.
  - Full ties need the same diagonal, start and length from two different
    seeds, which is rare. **On glibc ≥ 2.37, qsort is no longer guaranteed
    stable.** Record the oracle's glibc.
- **Containment** (`blast_itree.c:s_HSPIsContained`), against every tree
  HSP whose interval can contain the input. The input is contained by a
  tree HSP if all of these hold:
  - same strand offset (`s_GetQueryStrandOffset`; for blastn this is
    always the context's own `query_offset`, because contexts alternate
    strand);
  - `in.score <= tree.score` (ungapped score against gapped score);
  - same subject frame sign;
  - both endpoints of the input inside the tree HSP's query and subject
    ranges, inclusive (`CONTAINED_IN_HSP`);
  - `min_diag_sep == 0`, or `MB_HSP_CLOSE`: `|(q-s)_tree - (q-s)_in| < sep`
    at the start **or** at the end.

  The tree code is the same for every task: only `sep` changes. It is
  already ported node for node (`gapped::Tree`, including the endpoint
  unlinking quirk in `BlastIntervalTreeAddHSP`). With sep 6, a second
  alignment parallel to an existing one, ≥ 6 diagonals away inside its box,
  gets extended; with 50, it is skipped. **[verified]**: the full replay for
  sars2 vs viral oid 1 (13 inits, 10 tries, 10 HSPs) matches the try and
  out hashes. That case does not separate 6 from 50.
- **Order dependence.**
  - Whether an init is extended depends on the HSPs saved before it, so the
    loop must run in sorted order.
  - The extension result depends only on (start point, sequences,
    parameters). There is no state across calls: the greedy `max_dist`
    growth persists, but it has no effect (§2.6, [verified]).

  So, as with the existing DP lanes (`run_subjects_simd`), every greedy
  extension can be computed speculatively, then replayed through the tree.
- **Saving.** The rule is `score >= cutoff`. The saved HSP's
  `query/subject.gapped_start` is the start point after adjustment:
  - DP: after the +3 move, before the 4-rounding [verified];
  - greedy: the seed estimate [verified].

  HSPs below the cutoff are dropped. Nothing else is filtered here.
- **Coordinates.**
  - Query positions are context-relative; subject positions are relative
    to the chunk.
  - The tree's query axis is the concatenated chunk (`query->length + 1`);
    its subject axis is the chunk length + 1.
  - Ends are exclusive: `query_stop = q_off + q_ext_r`.

### Start point for traceback: `BlastGetStartForGappedAlignmentNucl` (M6, not this stage)

Its only caller is `blast_traceback.c` (for blastn, when the HSP has a
nonzero gapped_start; otherwise `BlastGetOffsetsForGappedAlignment` with
`HSP_MAX_WINDOW` = 11). It reads uncompressed sequences and starts from the
prelim `gapped_start`:

1. **Keep the current start if it sits in an exact run.** Count matches
   forward from (q, s) while `q < hsp.query.end`, then backward from the
   same (q, s), which counts the start base twice. `score` starts at -1;
   return as soon as it exceeds 10.
2. **Otherwise look for a long run.** Set `hspMaxIdentRun = 15` (10 × 1.5,
   truncated) and move the start back by
   `offset = min(s_gs - s.offset, q_gs - q.offset)`. Scan
   `min(s.end - s_start, q.end - q_start)` positions for runs of matches.
   - The first run longer than 15 sets the start to
     `index - 15/2 = index - 7` immediately.
   - Otherwise the start is the middle of the longest run,
     `index - run/2`; ties keep the first run.
   - If no match is found, the start does not change.

The greedy prelim's seed estimate exists to feed this function. A seed
estimate of exactly (0, 0) sends traceback down the other path.

## 2. Greedy extension (megablast)

### 2.1 Setup: memory and `max_d` (`BLAST_GapAlignStructNew`, `s_BlastGreedyAlignMemAlloc`)

- `max_d = MIN(GREEDY_MAX_COST = 1000, MIN(maxlen, MAX_DBSEQ_LEN = 5e6) / GREEDY_MAX_COST_FRACTION(2) + 1)`.
  `maxlen = BlastSeqSrcGetMaxSeqLen` is the database maximum (seqdb §6).
- The allocation uses `Xdrop = MAX(x, x_final)`, doubled if the reward is
  odd. It only sizes `max_score`, through `d_diff`.
- **Non-affine** (`gap_open == gap_extend == 0`):
  - `last_seq2_off`: (max_d+2) row pointers, but only 2 physical rows of
    `2*max_d + 6` Int4 (uninitialised malloc). Rows alternate:
    `row[d+1] = row[d-1]`.
- **Affine:**
  - `GE = ge' + r'/2` and `Mis = r' + p'` (primes: doubled if the reward
    is odd);
  - `max_cost = MAX(Mis, go' + GE)`;
  - `diag_bounds` holds `2*(max_d*GE + 1 + max_cost)` Int4;
  - `last_seq2_off_affine` holds max_cost+1 physical rows of `2*max_d + 6`
    `SGreedyOffset {insert_off, match_off, delete_off}` (calloc), and row
    `d` reuses row `d - max_penalty - 1`.
- **Growth.** If an extension returns < 0 (not converged within
  `max_dist`), `BLAST_GreedyGappedAlignment` frees the memory, reallocates
  with `max_dist * 2` and the same xdrop, and retries the same side. The
  larger size persists for later calls on that thread.

### 2.2 Wrapper: `BLAST_GreedyGappedAlignment` (prelim: compressed=TRUE, do_traceback=FALSE)

```
X = gap_align->gap_x_dropoff                        // raw; NOT min'd with the ungapped score (DP does that)
right: BLAST_AffineGreedyAlign(query+q_off, qlen-q_off, subject+s_off/4, slen-s_off, reverse=F,
                               X, reward, -penalty, go, ge, &q_ext_r, &s_ext_r, mem, NULL,
                               rem = s_off%4, &fwd_seed)      // retry with 2*max_dist while < 0
left:  BLAST_AffineGreedyAlign(query, q_off, subject, s_off, reverse=T, ..., rem = 0, &rev_seed)
       score += left                                         // retry likewise
if go==0 && ge==0:  score = (q_ext_r+s_ext_r+q_ext_l+s_ext_l)*reward/2 - score*(reward-penalty)
                    // score was the summed distance; C order: ((sum*reward)/2), penalty < 0
elif reward odd:    score /= 2                               // sum of both doubled scores, truncated
```

- **The right side starts at (q_off, s_off) inclusive. The left side covers
  `[0, q_off)` × `[0, s_off)`, walking backwards.**
- **Packed subject access.**
  - Right: base `j` is `UNPACK(subject[(s_off/4) + (j+rem)/4], 3-(j+rem)%4)`.
  - Left (`len2 = s_off`): base `len2-1-j`.
  - The base order is MSB first. A packed N is the database's random
    substitute.
- **Equality** (`s_FindFirstMismatch`, compressed branch): `query_code ==
  subject_base`. A query ambiguity code (≥ 4) never matches, so it is a
  full mismatch. The uncompressed branch (traceback only) also requires
  `seq1 < 4` and checks `FENCE_SENTRY`. The prelim never sets `fence_hit`.
- **Output:**
  - box: `query_start = q_off - q_ext_l`, `query_stop = q_off + q_ext_r`,
    and the same for the subject;
  - `score`;
  - the seed estimate (below).
- **Seed estimate (prelim only)** [verified]:
  ```
  box = [q_off-q_ext_l, q_off+q_ext_r) × [s_off-s_ext_l, s_off+s_ext_r)
  r_q = q_off + fwd.start_q;  r_s = s_off + fwd.start_s
  l_q = q_off - rev.start_q;  l_s = s_off - rev.start_s
  vr = (r_q < q_box_r && r_s < s_box_r) ? MIN(MIN(q_box_r-r_q, s_box_r-r_s), fwd.match_length)/2 : (r := q_off,s_off; 0)
  vl = (l_q > q_box_l && l_s > s_box_l) ? MIN(MIN(l_q-q_box_l, l_s-s_box_l), rev.match_length)/2 : (l := q_off,s_off; 0)
  seed = vr > vl ? (r_q+vr, r_s+vr) : (l_q-vl, l_s-vl)          // ties go left
  ```
  Here `start_q`/`start_s` are offsets inside each side's own coordinate
  frame (for the left side, counted backwards from q_off), and
  `match_length` is the longest exact run that side found (§2.5).
- **No traceback is kept** [source]. Prelim passes `edit_block = NULL`,
  so there is no edit script. The `GapEditScriptDelete` call for unsaved
  greedy HSPs has nothing to free. Traceback (`blast_traceback.c`,
  `kGreedyTraceback`) re-runs `BLAST_GreedyGappedAlignment` with
  `compressed=FALSE, do_traceback=TRUE`:
  - on the uncompressed subject, so a subject N is now a mismatch;
  - from `BlastGetStartForGappedAlignmentNucl`'s start;
  - then runs `s_ReduceGaps`.

  So the only thing the prelim passes on is (score, box, seed estimate).
  The plan's "prelim traceback kept for greedy" item does not exist; it is
  M6's re-run.

### 2.3 Non-affine: `BLAST_GreedyAlign` (called when go == ge == 0 after doubling)

In `BLAST_AffineGreedyAlign`, an odd `match_score` first doubles match,
mismatch, X and the gap costs. Then, with 0/0 gaps, it delegates with
`match_cost = r'` and `mismatch_cost = p'` (both positive). The result
counts **distance d** = mismatches + gap columns. The score of a point
(i, j) at distance d is `(i+j)*r'/2 - d*(r'+p')`.

```
xdrop_offset = (X' + r'/2) / (r'+p') + 1
index = FindFirstMismatch(0,0); *len1=*len2=index; seed={0,0,index}; longest=index
if index == len1 || index == len2: return 0
max_score = mem->max_score + xdrop_offset;  max_score[-xdrop_offset..-1] = 0
origin = max_dist + 2
row0[origin] = index; max_score[0] = index*r'
lo = origin-1; hi = origin+1; end1 = end2 = FALSE; best_dist = 0
for d in 1..=max_dist:
    // SENTINELS: these four writes go into row d-1 and may overwrite computed values (see quirk)
    row[d-1][lo-1] = row[d-1][lo] = row[d-1][hi] = row[d-1][hi+1] = -2      // kInvalidOffset
    xs = max_score[d - xdrop_offset] + (r'+p')*d - X'
    xs = (Int4)ceil((double)xs / (r'/2))                                    // no clamp at 0
    ext=0; tlo=lo; thi=hi
    for k in tlo..=thi:
        j = MAX(row[d-1][k+1], row[d-1][k]) + 1; j = MAX(j, row[d-1][k-1])
        i = j + k - origin
        if j < 0 || i + j < xs:
            if k == lo: lo++            // compares against lo as updated in THIS loop
            else row[d][k] = -2
            continue
        hi = k
        m = FindFirstMismatch(i, j); if m > longest: seed = {i, j, m}; longest = m
        i += m; j += m; row[d][k] = j
        if i + j > ext: ext = i+j; ext_j = j; ext_k = k          // strict: lowest k wins
        if j == len2: lo = k+1; end2 = TRUE
        if i == len1: hi = k-1; end1 = TRUE
    cur = ext*(r'/2) - d*(r'+p')
    if cur >= max_score[d-1]:          // >= : ties move to the LARGER distance
        max_score[d] = cur; best_dist = d; *len2 = ext_j; *len1 = ext_j + ext_k - origin
    else max_score[d] = max_score[d-1]
    if lo > hi: converged; break
    if !end2: lo--;  if !end1: hi++
    row[d+1] = row[d-1]                // ping-pong (prelim)
if !converged return -1
return best_dist
```

- **Sentinel quirk** [verified]. When `end2`/`end1` stops `lo`/`hi`
  from widening, the writes to `row[d-1][lo]` / `row[d-1][hi]` overwrite
  diagonals that were computed in row d-1.
  - Experiment: a variant that only invalidates uncomputed cells gave the
    same score and extents in all 184,500 random cases.
  - But it gave a **different `SGreedySeed` in 4–5% of short cases that
    reach a sequence end** (866–1063 per 20,000). That changes
    `gapped_start`, and so traceback.
  - So port the four writes literally.

  Stale ping-pong contents are never read otherwise: unwritten lower-edge
  cells always fall under the next row's sentinels. Any row storage works
  if the four writes are reproduced.
- **Bounds.** `lo` advances only through consecutive failures at the low
  edge. `hi` becomes the last valid k. Both are modified inside the k loop,
  which iterates over the saved `tlo..thi`.

### 2.4 Affine: `BLAST_AffineGreedyAlign` (go or ge nonzero)

After the odd-reward doubling:
- `half = r'/2`;
- `op = r' + p'`;
- `go = go'`;
- `ge = ge' + half`;
- `g = BLAST_Gdb3(&op, &go, &ge)` divides all three by their gcd
  (`ncbi_math.c`; if go == 0, by gcd(op, ge));
- `goe = go + ge`;
- `max_penalty = MAX(op, goe)`;
- `scaled_max = max_dist * ge`.

```
xdrop_offset = (X' + half) / g + 1
index = FindFirstMismatch(0,0); (same early exit, but returns index*r')
max_score[-xdrop_offset..-1] = 0
diag_lower[-max_penalty..-1] = 1e8, diag_upper[...] = -1e8          // empty
row0[origin] = {match=index, insert=-2, delete=-2}; max_score[0] = index*r'
diag_lower[0] = diag_upper[0] = origin
clo = origin-1; chi = origin+1; end1_diag = end2_diag = 0; nonempty = 1; d = 1
while d <= scaled_max:
    xs = max_score[d - xdrop_offset] + g*d - X'; xs = (Int4)ceil((double)xs / half); xs = MAX(xs, 0)
    ext = 0; tlo = clo; thi = chi
    for k in tlo..=thi:
        in(k±1, e) := diag_lower[e] <= k±1 <= diag_upper[e]
        j = -2; if in(k+1, d-goe): j = row[d-goe][k+1].match
        if in(k+1, d-ge) && j < row[d-ge][k+1].delete: j = row[d-ge][k+1].delete
        row[d][k].delete = (j == -2) ? -2 : j + 1
        j = -2; if in(k-1, d-goe): j = row[d-goe][k-1].match
        if in(k-1, d-ge) && j < row[d-ge][k-1].insert: j = row[d-ge][k-1].insert
        row[d][k].insert = j
        j = MAX(row[d][k].insert, row[d][k].delete)
        if in(k, d-op): j = MAX(j, row[d-op][k].match + 1)
        i = j + k - origin
        if j < 0 || i + j < xs:
            if k == clo: clo++ else row[d][k].match = -2
            continue
        chi = k
        m = FindFirstMismatch(i, j); if m > longest: seed = {i, j, m}
        i += m; j += m; row[d][k].match = j
        if i + j > ext: (ext, ext_j, ext_k) = (i+j, j, k)
        if i == len1: chi = k; end1_diag = k - 1
        if j == len2: clo = k; end2_diag = k + 1
    cur = ext*half - d*g
    if cur > max_score[d-1]: (max_score[d], best_dist, *len2, *len1) = (cur, d, ext_j, ext_j+ext_k-origin)   // strict >
    else max_score[d] = max_score[d-1]
    (diag_lower[d], diag_upper[d]) = clo <= chi ? (clo, chi) : (1e8, -1e8); if clo <= chi: nonempty++
    if diag_lower[d-max_penalty] <= diag_upper[d-max_penalty]: nonempty--
    if nonempty == 0: converged; break
    d++
    clo = MIN(MIN(diag_lower[d-goe], diag_lower[d-ge]) - 1, diag_lower[d-op]); if end2_diag > 0: clo = MAX(clo, end2_diag)
    chi = MAX(MAX(diag_upper[d-goe], diag_upper[d-ge]) + 1, diag_upper[d-op]); if end1_diag > 0: chi = MIN(chi, end1_diag)
    if d > max_penalty: row[d] = row[d - max_penalty - 1]       // ring
if !converged return -1
return max_score[best_dist]            // doubled units if reward odd; wrapper halves the sum of both sides
```

- **Differences from the non-affine version that a port must keep:**
  - the improvement test is `>` here, `>=` there;
  - `xs` is clamped at 0 here, not there;
  - the end-of-sequence clamps differ (`chi = k`, not `k-1`; the `*_diag`
    limits apply only when > 0);
  - there are no sentinel writes: every read is guarded by the stored
    per-distance bounds, so the ring reuse is invisible [source].
- `ceil` runs on a double (exact for these magnitudes). Mirror it with
  f64, or use an integer ceiling division that rounds toward +∞ for
  negative values too.

### 2.5 Ties and selection rules (all of them)

| rule | where | effect |
|---|---|---|
| init sort | `score_compare_match` + stable qsort | save order on full ties |
| best distance | non-affine `>=`, affine `>` | non-affine prefers the longer extension at equal score |
| best diagonal per d | `i+j > ext` (strict) | lowest k with the maximum extent |
| longest run | `m > longest` (strict) | first run found (d ascending, k ascending); the initial run counts |
| seed side | `vr > vl` | ties take the left side |
| saving | `score >= cutoff` | — |
| containment | `in.score <= tree.score` | — |
| DP best | `score > best_score` (strict) | first (a, b) in row-major order |

### 2.6 `max_d` has no effect on output [verified]

- Reaching `max_dist` without converging returns -1, and the wrapper
  retries with double the size.
- The loop is otherwise independent of `max_dist`: the origin is only an
  index bias, and the X-drop lookback uses `max_score` with its own
  zero prefix. So the result is the converged result.
- Checked by running random pairs with max_d = 4 (or 2), growing to
  64…4096 through retries, against max_d = 1000. There were 0 differences
  in score, box or seeds:
  - 4,500 long pairs: non-affine 1/-2, 2/-3, 1/-3; affine 1/-2 2/1 and
    2/-3 5/2;
  - 180,000 short, end-reaching pairs: non-affine 1/-2, 2/-3, 1/-1.
- Port: grow rows on demand, no cap, no retry. Never truncate at `max_d`.
  It matters only for BLAST's memory.

## 3. DP for reward/penalty scoring

### 3.1 The same code as rmblastn

`s_BlastDynProgNtGappedAlignment` + `s_BlastAlignPackedNucl` are already
ported exactly: `gapped::dyn_prog`, `align`, `align_asm`, and the
`gapped_simd` lanes. The start rule and the rounding are the same for
blastn. **[verified]**: the C functions, compiled standalone, reproduce:
- the G try and out hashes for megablast `-no_greedy -gapopen 2
  -gapextend 1` (1/-2, x 13, oid 3);
- dc-megablast (2/-3, 5/2, x 33, oid 0).

Recap of the semantics:
- **Start point.** `x = MIN(gap_x_dropoff, ungapped_score)`.
  `adj = 4 - s_off%4`, which is 1..4, never 0. `(ql, sl) = (q_off+adj,
  s_off+adj)`; step back by 4 if that passes either end.
- **Left side.** `s_BlastAlignPackedNucl(query, subject, ql, sl, reverse)`
  over B = the query backwards and A = the packed subject backwards.
  Column N reads the query sentinel (`INT4_MIN/2`), as `gapped.rs`
  already models with b(i) for i in 0..=n.
- **Right side.** Only if `ql < qlen && sl < slen`, from `query+ql-1` /
  `subject + (sl+3)/4 - 1`.
- **Score and box.** The score is left + right. The box is `(ql -
  b_left, sl - a_left)` to `(ql + b_right, sl + a_right)`.
- **X-drop floor.** `x < go+ge` becomes `go+ge`. With `gap_extend == 0`,
  `num_extra_cells = N + 3`, which only affects allocation.
- **Recurrence.** As documented in `gapped.rs`: `matrix[subject_base][query_code]`, strict
  `> best`, `best - score > x` fails, and the band rules.

### 3.2 What changes from the RMBlast port

| item | rmblastn (ported) | blastn |
|---|---|---|
| matrix | file matrix (`NuclMatrix`), `dp[s][q]` | `BlastScoreBlkNuclMatrixCreate` (`blast_stat.c`), see below |
| x_dropoff | `-xdrop_gap` raw | `(Int4)(bits*ln2/min_gapped_λ)` |
| min_diag_separation | 50 hard-coded in `GappedParams::new` | 6 (megablast, dc) or 50 |
| cutoff | `min_raw_gapped_score` in every context | `hit_params->cutoffs[ctx]` (e-value derived; per context) |
| algorithm | DP only | DP or greedy, by task / `-no_greedy` |
| i16 SIMD gate | `fits_i16` on file matrices | trivially true (small scores) |

- **The reward/penalty matrix** is 16×16 over BLASTNA. Built with
  `matrix[i][j]` for `i <= j`, then mirrored:
  - if the codes intersect (`BLASTNA_TO_NCBI4NA[i] & ...[j]`):
    `BLAST_Nint(((deg[j]-1)*penalty + reward) / deg[j])`, where `deg` is
    the number of ACGT bases the code covers (1 for ACGT; rounding is
    half away from zero);
  - otherwise `penalty`;
  - row and column 15 (gap / sentinel) are `INT4_MIN/2`.

  Query N against a base gives:
  - 2/-3 → Nint(-1.75) = **-2**;
  - 1/-2 → Nint(-1.25) = **-1**;
  - 1/-3 → **-2**.

  The matrix is symmetric, so the `dp[s][q]` transposition is harmless.
  The same matrix serves the ungapped exact extension.
- **Ambiguity handling.** The subject is always 0..3 (a random substitute
  for N in the `.nsq` / in-memory packing). Query ambiguity codes score
  through the matrix row: partial in DP, but a **full mismatch in greedy**
  (§2.2). With `-soft_masking false`, masked query bases are N in the
  sequence both stages read.
- **Compressed vs uncompressed subject.** Prelim DP and prelim greedy both
  read the packed subject. The Rust port reads unpacked 0..3 bytes, which
  is the same thing. What packing leaves behind is semantic and must be
  kept:
  - DP: the start is rounded to a byte boundary (`adj`);
  - greedy: the `rem`/byte arithmetic only locates bases.
- **X-drop units.** Both algorithms use raw score units.
  - DP: per-cell `best - score > x`.
  - Greedy: compares extents against `max_score[d - xdrop_offset]` (the
    best score at an earlier distance, not the running best), with X
    doubled when the reward is odd.

### 3.3 `s_BlastDynProgNtGappedAlignment` vs `ALIGN_EX`

- `ALIGN_EX` (`blast_gapalign.c`) is the **traceback** DP
  (`BLAST_GappedAlignmentWithTraceback`, `eDynProgTbck`): uncompressed
  subject, start taken as given (no 4-rounding), x = `gap_x_dropoff_final`,
  and per-cell script bytes with their own tie order.
- It is already ported (`traceback.rs`, `gapped_simd::run_tb`) and belongs
  to M6. For DP tasks the prelim hands over (box, score, gapped_start =
  pre-rounding start). `Blast_SemiGappedAlign` is the protein path and is
  not used for blastn.

## 4. What the other modes change

- **megablast `-no_greedy`.**
  - The DP of §3 replaces greedy, with x = 13 (25 bits), sep 6, and the
    +3 / 4-rounding start instead of the midpoint.
  - `gapped_start` = DP start, with no seed estimate. Traceback uses
    `ALIGN_EX`.
  - It needs nonzero gap costs; 0/0 is refused at option validation
    (`s_BlastExtensionScoringOptionsValidate`). [verified]
- **dc-megablast.**
  - DP, 2/-3, 5/2, x 33, **sep 6** [verified].
  - The inits come from two-hit discontiguous seeds (seed_order.md §5);
    the gapped stage itself is unchanged.
- **blastn-short.**
  - DP, 1/-3, 5/2, x 15, sep 50, word 7.
  - The ungapped stage is the exact extension (`word_length < 11`). The
    e-value is 1000, so the cutoff is lower (13), and there are many inits
    per subject (127–263 on sars2/viral).
- **Greedy affine** (`-task megablast -gapopen G -gapextend E`, both set):
  §2.4. [verified]
- **Even reward** (`-reward 2 -penalty -3|-5` with megablast): no doubling.
  The wrapper's non-affine formula is `(ext)*2/2`. [verified]

## 5. Instrumentation

### What the G line pins (`instrument_gapalign.py`)

`G oid inits in_hash tries try_hash hsps out_hash xdrop go ge sep greedy cut_lo cut_hi cut_hash`, one line per `BLAST_GetGappedScore` call
(one per subject chunk; a > 5 Mb subject gives several lines with the
same oid).
- `in_hash`: the sorted inits (q_off, s_off, q_start, s_start, length,
  score), in concatenated coordinates. This pins the sort.
- `try_hash`, per extension performed: index, context, q_off and s_off
  **after the override**, score, box, saved.
  - For greedy, this pins the **seed estimate**.
  - For DP, it pins the post-+3 start.
  - Together with the indices, it pins the containment decisions.
- `out_hash`: the saved HSPs with `gapped_start`, before the purge.
- Parameters: X (raw), gap costs, sep, greedy flag, cutoffs.

That is a sufficient gate for M5 on every task and mode. Nothing about
greedy is invisible to it, except internals that don't reach the output:
- the per-side distance;
- `max_dist` growth;
- the per-side seeds when the other side wins.

### To add, for localizing a greedy mismatch (under `RMB_DUMP_OID`, like the ungapped dump)

1. **Per try, a binary `GT` record:**
   - index, context;
   - the start (midpoint);
   - for each side: raw return (distance or doubled score), q_ext, s_ext,
     seed (start_q, start_s, match_length);
   - final score, seed estimate;
   - `max_dist` before and after.
2. **Per skipped init:** index and the tree HSP that contained it.
3. **Add `length` to the ungapped dump's saved-extension record.** Today
   it is missing; for these checks it was recovered by brute force against
   `in_hash`.

### A C oracle for unit fuzzing

`greedy_align.c`, `gapinfo.c` and `ncbi_math.c` compile standalone, with a
`__sfree` shim, `-I c++/include -I c++/ReleaseMT/inc`. Add:
- a copy of `s_BlastGreedyAlignMemAlloc`;
- the wrapper of §2.2;
- `s_BlastDynProgNtGappedAlignment` / `s_BlastAlignPackedNucl`, extracted
  from `blast_gapalign.c` with a hand-built `BlastScoreBlk`.

That gives a per-extension oracle, which is how the [verified] items above
were checked (`$BLASTN_RS_TESTDATA/build/greedy_harness/`: `harness.c`, `wrap.c`, `dp.c`;
throwaway). Keep one in `$BLASTN_RS_TESTDATA/build` to fuzz the Rust greedy
against before any G-line runs.

## 6. Coverage, gaps, order, edge cases

### What the existing code covers
- `gapped.rs`:
  - init sort, interval tree (node for node, `sep` is a parameter), and
    replay;
  - the DP (reference, asm, SIMD lanes; reward/penalty values fit
    unchanged);
  - try/HSP structs with `gapped_start`;
  - the common-endpoint purge and score sort.
- `search.rs`: the per-subject driver and an observer that already sees
  (inits, tries, hsps).

### What's missing
1. **Params:**
   - the reward/penalty matrix with ambiguity codes (§3.2);
   - X from bits;
   - per-task `sep`;
   - per-context cutoffs from the hit-saving params;
   - `ePrelimGapExt` dispatch (task defaults + `-no_greedy`).

   `GappedParams::new` hard-codes rmblastn's choices.
2. **All of greedy:**
   - `BLAST_GreedyAlign`, `BLAST_AffineGreedyAlign` (with `Gdb3`),
     `s_FindFirstMismatch` on the packed subject;
   - the wrapper with the score conversion and seed estimate;
   - the midpoint start in the replay.
3. **The replay closure takes the algorithm.** The greedy start point
   comes from the result (`replay` currently computes `q_off/s_off` before
   the call).
4. **Digest observer:** emit G-equivalent hashes for the blastn harness.
5. `finish_prelim`'s raw-score reap is rmblastn-specific. Check blastn's
   prelim reaping in M6.

### Proposed order
1. **Params.** Gate: the G line's parameter fields (xdrop, go, ge, sep,
   greedy, cut_*) on all four tasks and the §0 variants.
2. **DP tasks** (blastn, blastn-short, dc-megablast, megablast
   `-no_greedy`) on the existing DP. Gate: G hashes on the corpus.
   dc-megablast needs M4's two-hit inits; blastn and blastn-short can go
   first.
3. **Greedy, scalar, literal.** Non-affine first (the default), then
   affine. Fuzz each against the C oracle (random pairs, short end-hitting
   cases, odd/even reward, query N), then gate on G hashes:
   - megablast default;
   - `-gapopen/-gapextend`;
   - `-reward 2 -penalty -3`;
   - long divergent subjects (bact, chr21) to force `max_dist` growth.
4. **Speculative greedy + replay** (order-independent; §1) and parallel
   lanes, only if the profile asks.

### Edge cases
- **Long gaps.**
  - Greedy non-affine charges r'/2 + p' per gap column. Greedy affine
    widens the diagonal range from three earlier distances and needs
    `max_penalty` empty distances before stopping.
  - In both, a long extension only grows `max_dist` (output unchanged).
  - DP: the band grows, and `dp_mem` reallocation is invisible.
- **Ns.**
  - Subject N is a random base in both prelim algorithms. In traceback
    (uncompressed), greedy treats it as a mismatch, so the prelim and final
    greedy scores can differ.
  - Query N: a full mismatch in greedy, `Nint` partial in DP.
  - Sentinels: greedy never reads them, because the lengths bound every
    access. DP reads the query sentinel in column N, which scores
    `INT4_MIN/2` and is already ported.
- **5 Mb subject chunks.**
  - Each chunk is its own stage call (its own tree, sized to the chunk;
    its own G line). The subject pointer is the chunk start: the chunk's
    `offset` is a multiple of 4, so `rem`/`adj` are chunk-relative and
    consistent.
  - Extensions stop at chunk ends (`s_avail = chunk_len - s_off`; left at
    0).
  - An alignment crossing a boundary is found as two truncated HSPs (one
    per chunk). They are joined only afterwards, by
    `Blast_HSPListAdjustOffsets` + `Blast_HSPListsMerge` (overlap 100,
    `s_BlastMergeTwoHSPs`), which is M6.
  - Query chunks (1 Mb / 5 Mb split) work the same way on the query axis.
- **`max_d`.**
  - It is computed from the database's maximum length, which alias filters
    don't lower.
  - It is irrelevant to output [verified]. Don't replicate the cap; do
    make memory growth safe for ~10⁴–10⁵ distances on genomic subjects.
- **Ties:** see §2.5.
  - Non-affine `>=` versus affine `>` is the most likely port slip.
  - Also the strict `>` on the longest run, the left-preferring seed tie,
    and the qsort stability caveat.
- **Small things.**
  - `len/2` and `(ext*r)/2` truncate.
  - An odd-reward affine score is halved after summing the two sides.
  - A zero-length side (q_off or s_off = 0 on the left; q_off = qlen on
    the right) returns 0 immediately (`index == len`).
  - DP's `adj` is never 0.
  - A seed estimate of (0, 0) changes the traceback start path.
  - The context is picked by the seed's q_off (`BSearchContextInfo`), not
    by q_start. Both lie in the same context because ungapped extensions
    stop at sentinels.
