# M3: scoring and statistics for reward/penalty blastn (BLAST 2.17)

Spec for the numbers every later stage reads: the scoring matrix, the
Karlin-Altschul (KA) blocks, effective lengths, cutoffs, X-drops, and the
per-HSP e-value and bit score. All four tasks, reward/penalty scoring only
(RMBlast matrix scoring keeps its own path; see §7).

Written 2026-11-09 from the RMBlast 2.17.1 source tree
(`~/rmfast-work/build/rmblast-instr/c++/src/algo/blast/core`; every `-RMH-`
change in these functions is gated on `read_in_matrix` / `matrix_only_scoring`,
so reward/penalty runs take the stock 2.17 code). **[verified]** means checked
on the binaries:
- stock `ncbi-blast-2.17.0+/bin/blastn`;
- `blastn.digest` (byte-identical output to stock on every run below);
- a C harness linking the instrumented build's `libblast-static.a`:
  `~/rmfast-work/build/ka_harness/ka.c`. It calls `BlastSetup_ScoreBlkInit` and
  `BLAST_CalcEffLengths` on one FASTA query and prints the matrix, the
  ideal/ungapped/gapped KA blocks, alpha/beta, the length adjustment and the
  search space, all with `%.17g`. It reproduced the digest's E lines bit for
  bit, so it can serve as a unit-test oracle (§6).

Defaults per task, from the O lines and E lines **[verified]**:

| task | reward/penalty | gap open/extend | gapped KA source | round_down |
|---|---|---|---|---|
| megablast | 1/-2 | 0/0 | non-affine row: λ 1.28, K 0.46, H 0.85, α 1.5, β -2 | no |
| dc-megablast | 2/-3 | 5/2 | table row: λ 0.625, K 0.41, H 0.78, α 0.8, β -2 | yes |
| blastn | 2/-3 | 5/2 | same | yes |
| blastn-short | 1/-3 | 5/2 | **infinite domain**: the context's own ungapped block; α = λu/Hu, β 0 | no |

X-drops in bits: ungapped 20, except megablast where it is 0 and so equals
the cutoff (§4.2). Gapped: 30 for DP, 25 for greedy (megablast). Final: 100.
Gap trigger: 27 bits. Hit-saving e-value: 10, or 1000 for blastn-short.

---

## 1. The scoring matrix

### 1.1 `BlastScoreBlkNuclMatrixCreate` (blast_stat.c)
The matrix is 16×16 over blastna codes: A C G T R Y M K W S B D H V N, then
code 15 for the gap, which is also the strand sentinel.
- `degeneracy[i]` is 1 for codes 0–3. For codes 4–15 it is the number of
  A/C/G/T codes j with `BLASTNA_TO_NCBI4NA[i] & BLASTNA_TO_NCBI4NA[j]`: 2 for
  R–S, 3 for B–V, 4 for N, 0 for the gap.
- The loop runs over `i` and then `j >= i` (upper triangle) and mirrors each
  value:
  - if the codes share a base: `m[i][j] = m[j][i] =
    BLAST_Nint(((degeneracy[j]-1)*penalty + reward) / (double)degeneracy[j])`.
    **The degeneracy of the higher code `j` is used, not the lower one's**:
    R/R uses 2 and R/N uses 4.
  - otherwise `m[i][j] = m[j][i] = penalty`.
- `BLAST_Nint(x)` (ncbi_math.c) is `(long)(x + (x >= 0 ? 0.5 : -0.5))`, so
  halves round away from zero: -0.5 → -1, 0.5 → 1.
- Row 15 and column 15 are then set to `INT4_MIN/2`.

Resulting rows (query code down, subject code across) **[verified]**. For
1/-2 the harness matrix is identical to the digest's `M` line.
- 1/-2: identity 1; A vs R/M/W = -1; A vs D/H/V/N = -1; R/R = -1;
  everything ambiguous vs N = -1.
- 2/-3: A vs R = -1; A vs D (3 bases) = -1; any code vs N = -2.
- 1/-3: A vs R = -1; A vs D/H/V/N = -2.
- 4/-5: A vs R = -1; 3-base codes = -2; N = -3.
- 1/-1: A vs R = 0; A vs D/N = 0 and -1. **Ambiguous entries can be 0 or
  positive.** For example 3/-2 or 5/-4 with R/R gives `nint(0.5)` = 1.

The matrix is symmetric by construction. `BlastScoreBlkMaxScoreSet` sets
`loscore`/`hiscore` from all 16×16 entries strictly between
`BLAST_SCORE_MIN` and `BLAST_SCORE_MAX` (±32767/-32768), which excludes row
and column 15. For 1/-2 that gives lo = -2, hi = 1.

`BlastInitialWordParametersNew` also builds `nucl_score_table[256]`: the sum
over the four 2-bit groups of a byte of `reward` (group == 0) or `penalty`
(group != 0). The approximate ungapped extension uses it (M4).

### 1.2 How this differs from RMBlast matrix scoring (`src/matrix.rs`)
| | reward/penalty | RMBlast `-matrix` |
|---|---|---|
| unset entries | none (all computed) | `BLAST_SCORE_MIN` |
| ambiguity rows | derived (§1.1) | taken from the file; letters missing from the file stay at -32768 |
| loscore | true minimum (e.g. -3) | minimum over entries > -32768 |
| ungapped stage | `nucl_score_table` (approximate) plus exact matrix | matrix only (`matrix_only_scoring`) |
| X-drops, cutoffs | converted from bits with λ (§4) | raw scores |
| gapped KA | `blastn_values_*` (§2.4) | RMBlast table / -matrix_lambda... / none |
| reward=penalty=0 | stock: `BLAST_Gcd(0,0)` → SIGFPE (departure 5) | means "matrix only" |

---

## 2. Karlin-Altschul blocks

Setup order in `BLAST_MainSetUp` (blast_setup.c):
1. Filtering. With `mask_at_hash` off (`-soft_masking false`), the query
   buffer is masked first: masked residues become N (code 14,
   `Blast_MaskTheResidues`).
2. `BlastSetup_ScoreBlkInit`:
   - frees `sbp->gbp` for blastn, so **Spouge FSC is never used** (§5.3);
   - `Blast_ScoreBlkMatrixInit` registers N and `-` as ambiguous
     (`BLAST_ScoreSetAmbigRes`) and builds the matrix;
   - `Blast_ScoreBlkKbpUngappedCalc`;
   - if gapped, `Blast_ScoreBlkKbpGappedCalc`.
3. `BlastSetup_Validate`: if no context in the batch is valid, setup returns 1.

The statistics therefore see the **hard-masked** query, but not soft or
lower-case masks. **[verified]**
- A poly-A query under `-task blastn -soft_masking false` is fully DUST
  masked: stock prints the KA warning (§2.2) and exits 0 with no hits.
- With soft masking on, it searches normally.

### 2.1 Score frequencies (`BlastScoreFreqCalc`, `Blast_ResFreqString`)
Per valid context, on the context's own strand residues:
- **Query side:** `comp[c & 0x0f]++` over the context. Then
  `comp[14] = comp[15] = 0` (N and gap). Then `sum = Σ comp` as a double in
  code order 0..15 (an int-to-double sum), and `p1[c] = comp[c] / sum`. If
  `sum == 0`, all `p1` are 0.
- **Subject side:** the standard composition (`Blast_ResFreqStdComp`): codes
  0–3 at 25.0, normalised by the sum 100, so exactly 0.25. Everything else
  is 0.
- **Accumulation:** `sprob[s]` over `[loscore, hiscore]` starts at 0. For
  `i` in 0..16, then `j` in 0..16, with `s = m[i][j] >= loscore`:
  `sprob[s] += p1[i] * p2[j]`.
- **Observed range:** `obs_min` and `obs_max` are the lowest and highest
  `s` with `sprob[s] > 0`, and `score_sum` is the ascending sum of the
  positive `sprob`.
- **Normalisation:** if `|score_sum| > 1e-4`, then for `s` from `obs_min` to
  `obs_max`: `sprob[s] /= score_sum; avg += s * sprob[s]`. **The division
  comes first, then the product.** Otherwise `avg = 0`.

For an A/C/G/T-only context, P(match) = Σp1·¼ = ¼ exactly in real
arithmetic, so the ungapped block equals the ideal one mathematically. In
floating point the sums depend on the composition and its order, and λ, K
and H differ **in the last bits per context and per strand**. **[verified]**
- sars1 with 1/-2: λ = 1.332705762823817, ideal 1.3327057628238175.
- `ACGTA` with 1/-3: plus λ = 1.3740631224600919, minus …914.

So this must be a literal port: same loops, same operation order, glibc
`exp`/`log`. IUPAC codes in the query change the block materially: a query
with R/Y/S/W… under 1/-2 gives λ = 1.94 instead of 1.33 **[verified]**.

### 2.2 Ungapped KA (`Blast_KarlinBlkUngappedCalc`)
1. **λ** (`Blast_KarlinLambdaNR`):
   - returns -1 if `avg >= 0` or if `BlastScoreChk(obs_min, obs_max)` fails,
     i.e. `lo >= 0 || hi <= 0`;
   - `d` = the gcd of `-low` and every `i` in `1..=high-low` with
     `sprob[low+i] != 0` (`BLAST_Gcd`), stopping once `d == 1`;
   - `NlmKarlinLambdaNR(sprob, d, low, high, λ0 = 0.5, tolx = 1e-5,
     itmax = 20, maxNewton = 37)` (37 = 20 + 17). It is a safeguarded
     Newton/bisection on `x = e^-λ` in (0,1), evaluating the polynomial by
     Horner's rule in steps of `d` (`f` starts at `probs[low]`, and
     `probs[0] - 1` is added at 0). It returns `-log(x)/d`.
2. **H** (`BlastKarlinLtoH`):
   - `etonlam = exp(-λ)`;
   - `sum = low*p[low]`, then `sum = s*p[s] + etonlam*sum` for s = low+1..high;
   - `scale = BLAST_Powi(etonlam, high)` (binary powering);
   - `H = λ*sum/scale`, or `λ*exp(λ*high + log(sum))` if `scale` underflows
     to 0.
3. **K** (`BlastKarlinLHtoK`):
   - returns -1 unless λ > 0, H > 0 and avg < 0;
   - recomputes the gcd `divisor` the same way, then `high /= divisor`,
     `low /= divisor`, `λ *= divisor`;
   - closed forms:
     - `low == -1 && high == 1`: `K = (p[low*div] - p[high*div])² / p[low*div]`;
     - `low == -1 || high == 1`: `K = (H/λ)·(1 - e^-λ)`, where for
       `high != 1` the first term is `(avg/div)² / (H/λ)`;
   - otherwise the dynamic programme over `iterlimit = 100` iterations with
     `sumlimit = 1e-4`, then `K = -exp(-2·outerSum) / ((H/λ) · BLAST_Expm1(-λ))`.
     `BLAST_Expm1` is ncbi_math.c's own series for |x| ≤ 0.33, not libm.
   - **Quirk to copy:** when `divisor > 1`, the DP indexes the *unscaled*
     `sprob` array (`probArrayStartLow = &sprob[low_original]`) with scaled
     offsets. So K for a gcd > 1 pair is not the reduced pair's K. With
     4/-6, ungapped K is 1.1667 against 0.4081 for 2/-3 **[verified]**.
     2/-2 hits the closed form and matches 1/-1's K.
4. `logK = log(K)`. On any failure: `λ = H = K = -1`, `logK = HUGE_VAL`.

`Blast_ScoreBlkKbpUngappedCalc`:
- `sfp[c]` and `kbp_std[c]` are computed for each `is_valid` context.
- **On failure:** the context becomes invalid (`is_valid = FALSE`), its
  `sfp` and `kbp` are freed, and a warning is written for that context.
  The C++ layer prints it once per query **[verified]**:
  `Warning: [blastn] Query_1 nn: Could not calculate ungapped Karlin-Altschul parameters due to an invalid query sequence or its translation. Please verify the query sequence(s) and/or filtering options ` (with a trailing space).
  The query yields no hits, the other queries are searched, and the exit
  status is 0. With `-outfmt 7`, the invalid query prints no "# 0 hits found" line.
- `kbp_psi` is computed too, but blastn doesn't use it.

When a context is invalid **[verified]**:
- all N, or empty after hard masking (`sum == 0`, `avg = 0`);
- only 2-base IUPAC codes where every ambiguous score ≤ 0 (e.g. `SSSWWW`
  under 1/-2 or 1/-1: hi ≤ 0);
- any pair with avg ≥ 0, i.e. reward + 3·penalty ≥ 0 on A/C/G/T. For an
  exact 0 (3/-1, 6/-2), FP noise decides each strand separately
  (blastn_plan.md §"Why stock crashes"). blast-rs refuses these pairs up
  front (departure 5, `frontend.rs`).

The **ideal block** (`Blast_ScoreBlkKbpIdealCalc`: standard composition on
both sides) is always computed but **unused by blastn**. Only translated
searches, PSI and kappa read `kbp_ideal`.

### 2.3 Ungapped block users
- the ungapped X-drop (§4.2);
- the gap trigger (§4.2);
- the infinite-domain gapped block (§2.4);
- alpha (§3) when the gap costs aren't in the table, or with `-ungapped`;
- with `-ungapped`: everything, i.e. cutoffs, effective lengths, e-values
  and bit scores (§5.2).

### 2.4 Gapped KA (`Blast_KarlinBlkNuclGappedCalc`, `s_GetNuclValuesArray`)
Per valid context, a fresh block, in this order:
1. `divisor = BLAST_Gcd(reward, penalty)`. If it isn't 1, reward and
   penalty are divided by it.
2. The reduced pair selects a table. Supported pairs: 1/-5, 1/-4, 2/-7,
   1/-3, 2/-5, 1/-2, 2/-3, 3/-4, 1/-1, 3/-2, 4/-5, 5/-4. Any other pair is
   the error "Substitution scores %d and %d are not supported" (printed with
   the reduced values).
3. `round_down` is TRUE for the reduced pairs 2/-7, 2/-5, 2/-3 and 3/-4
   (3/-4 even though its reward is odd). It is set from the reduced pair, so
   4/-6 → TRUE and 2/-4 → FALSE **[verified]** (EP line).
4. `s_SplitArrayOf8`: a first row of (0,0) is the **non-affine** entry. It
   comes off the normal list, and `array_size` drops by 1.
5. `s_AdjustGapParametersByGcd` (only when `divisor != 1`) multiplies the
   rows' gap open/extend and `gap_open_max`/`gap_extend_max` by `divisor`
   and divides **λ (col 2) and α (col 5)** by `divisor`. K, H, β and θ are
   unchanged. Example: 2/-4 at 4/4 gives λ 0.665, K 0.62, H 1.1 (not 0.55),
   α 0.6 **[verified]**.
6. Lookup:
   - gap costs (0,0) and a non-affine row exist: use it;
   - otherwise use the first normal row whose open/extend equal the gap
     costs exactly (compared as doubles);
   - otherwise, if `gap_open >= gap_open_max && gap_extend >= gap_extend_max`,
     the **infinite domain**: `Blast_KarlinBlkCopy` of this context's
     ungapped block (λ, K, logK, H bit-identical to it). This is the default
     for blastn-short (1/-3 at 5/2) **[verified]**. The gapped λ then varies
     in the last bits per context, and `gap_x_dropoff` uses the batch minimum (§4.4);
   - otherwise the error "Gap existence and extension values … are not
     supported …", listing the supported rows and the max pair.
   `check_gapped_scoring` in frontend.rs already reproduces this accept and
   refuse rule.
7. `logK = log(K_table)`.

Error plumbing (setup_factory.cpp): an error aborts the search only if it is
the **first** message in the list. Valid queries plus a supported pair can't
reach the error, and blast-rs refuses the rest up front.

### 2.5 α and β (`Blast_GetNuclAlphaBeta`, called per context from `BLAST_CalcEffLengths`)
- **Gapped**, gap costs in the table (non-affine row for 0/0, or an exact
  row): α and β from that row (α already gcd-divided).
- **Otherwise** (the infinite domain, or `-ungapped`): `α = kbp_std[c].λ /
  kbp_std[c].H` from the **ungapped** block, and
  `β = s_GetUngappedBeta(reward, penalty)`: -2 for **unreduced** 1/-1 or
  2/-3, else 0. So 2/-2 and 4/-6 under `-ungapped` get β = 0 **[verified]**
  (4/-6: adj 22, search space 888332249, matching the harness).
- **Unsupported pair under `-ungapped`** (e.g. 3/-5, accepted by stock and by
  the front end): `s_GetNuclValuesArray` fails and `alpha`/`beta` keep the
  function's initial 0. The length adjustment is then 0
  (`ell_bar = 0·… + 0`) **[verified]**: 3/-5 gives adj 0 and a search space
  of exactly 29903 × 29751.

---

## 3. Effective lengths (`BLAST_CalcEffLengths`, blast_setup.c)

Called from `BLAST_GapAlignSetUp` (once for the preliminary search, again
for traceback, with the same result).

Inputs:
- **Database length:** `-dbsize` (`eff_len_options->db_length` > 0) if
  given, else `real_db_length` = `BLAST_GetSubjectTotals`. That is the stats
  total if > 0, else `TotLen` (seqdb_semantics.md §7).
- **Number of sequences:** `dbseq_num` (no blastn option sets it) if > 0,
  else the real count (stats count if > 0, else `NumSeqs`). **`-dbsize`
  does not change the sequence count.**
- **`-subject`:** the subjects form one database: `TotLen` = Σ lengths
  (range-cut), `NumSeqs` includes empty records (subject_mode.md).
  `BLAST_OneSubjectUpdateParameters` (per-subject statistics) runs only when
  `db_length == 0`, and in 2.17 that happens only under `BL2SEQ_LEGACY`.
- **Early exit:** if `db_length == 0` and no search space is set, the
  function returns early. This is unreachable for blastn.

Per context, with `kbp = kbp_gap_std[c]` if gapped, else `kbp_std[c]`.
Only valid contexts with `query_length > 0` are computed; the others keep
`eff_searchsp = (-searchsp or 0)` and `length_adjustment = 0`:
1. α and β as in §2.5.
2. `BLAST_ComputeLengthAdjustment(K, logK, α/λ, β, m = qlen, n = db_length,
   N = num_seqs)`. `params.rs::length_adjustment_for` is already a literal
   port of it: the `c < 0` early 0, the quadratic `ell_max`, 20 iterations,
   and the `ceil(ell_min)` check.
3. Search space:
   - if a search space is set, `eff_searchsp = -searchsp`;
   - otherwise `eff_db = db_length - (Int8)num_seqs·adj`, set to 1 if ≤ 0,
     and `eff_searchsp = eff_db · (qlen - adj)`, an **Int8 multiply that
     can overflow** (below).

   The length adjustment is computed in both cases. With `-searchsp` it is
   reported but unused by tabular blastn: only link_hsps reads it, and
   there are no sum statistics (§5.2).

**[verified]** sars1 vs sars2: megablast adj 21, space 888391860; blastn
adj 23, 888272640. 16S vs the viral database (40 seqs, 1649333 bases):
contexts of 892/1488/1379/428 bases give adj 23/24/24/22, all matching
`(n - N·adj)(m - adj)`. `-dbsize 1000000` with `-subject`: adj 25, space
(1000000 - 25)(29751 - 25).

**`-searchsp` details:**
- `-searchsp 0` is "not set" (`IsSearchSpaceSet` tests ≠ 0): the output
  equals the default **[verified]**.
- The one value is used for every context and query. The C core writes a
  "One search space is being used for multiple sequences" warning for
  context ≠ 0, but it never reaches stderr **[verified]**.

**`OLD_FSC`:** blast_args.cpp sets the environment variable `OLD_FSC=true`
when `-searchsp` is given. The only reader is `BlastScoreBlkNew`, which then
skips allocating `sbp->gbp` (Spouge FSC). blastn frees `gbp` in
`BlastSetup_ScoreBlkInit` regardless. **It changes nothing for blastn.**
**[verified]** `OLD_FSC=true` in the environment gives identical output,
and EP's `gbp` is 0 with and without it. blast-rs can ignore
`Resolved::old_fsc` for blastn.

**Overflow (copy it):** `eff_db·(qlen - adj)` wraps (two's complement in
practice; strictly C undefined behaviour). **[verified]**
- `-dbsize 1e15` against a 29751-base query gives E-line search spaces of
  -7191488147420558630.
- A negative search space makes `log()` NaN in `BLAST_Cutoffs`, so the
  cutoff stays 1 (§4.1). Ungapped cutoff and megablast X-drop become 1;
  e-values come out negative and print as `0.0`.
- Stock output = digest output: 4 hits.
- This is reachable in real use: nt-sized `-db` (over 10^12 bases) × a
  multi-megabase whole-query length (split queries use the whole length).

Rust: `wrapping_mul`, and keep `searchsp` as an `i64` that may be negative.

---

## 4. Cutoffs and X-drops

### 4.1 `BLAST_Cutoffs(S*, E*, kbp, searchsp, dodecay, decay)` (blast_stat.c)
- If λ, K or H == -1, return 1 (S untouched).
- `es = 1`. If `E > 0`:
  - with `dodecay` and 0 < decay < 1: `E *= BLAST_GapDecayDivisor(decay, 1)`
    = `(1-decay)·decay^0`;
  - `es = BlastKarlinEtoS_simple(E)` = `(Int4)ceil(log(K·(double)searchsp/E) / λ)`,
    with E floored at 1e-297 and `BLAST_SCORE_MIN` if any parameter < 0.
    Evaluation order: `(K*searchsp)/E`.
- If `es > *S`: `*S = es` (callers pass S = 1, so the **minimum cutoff is 1**).
  Otherwise *E is recomputed from S, which blastn ignores.
- `(Int4)` of NaN or an out-of-range double is `INT_MIN` on x86-64
  (`cvttsd2si`). Rust's `as i32` saturates (NaN → 0). Either way the
  result ≤ 1 keeps S = 1, but use an explicit x86 conversion wherever the
  value can be out of range.

### 4.2 Ungapped stage (`BlastInitialWordParametersNew` / `…Update`, blast_parameters.c)
Called from `BLAST_PreliminarySearchEngine` (blast_engine.c) with
`subject_length = BlastSeqSrcGetAvgSeqLen` (`Uint4`, total/count, non-stats
values). This runs after the hit-saving parameters exist, because it reads
`cutoff_score_max`.

Per **valid** context `c` (invalid contexts get `cutoff_score = INT4_MAX`,
X-drop 0):
- **`x_dropoff_init`** = `(Int4)(scale_factor · ceil(xdrop_ungap_bits · LN2 / kbp_std[c].λ))`.
  `scale_factor` is 1, and `LN2 = 0.69314718055994530941723212145818`.
  **[verified]** 2/-3 → 22, 1/-3 → 11, 4/-6 → 44.
- **`gap_trigger`** = `(Int4)((27·LN2 + kbp_std[c].logK) / kbp_std[c].λ)`.
  This truncates; it does not round up.
- **Cutoff:**
  - **Gapped search:** `new_cutoff = gap_trigger`. Average subject length
    and query length are unused.
  - **`-ungapped`:** `BLAST_Cutoffs(&new, E = CUTOFF_E_BLASTN = 0.05,
    kbp = kbp_std[c], searchsp = MIN(avg, 2·qlen_c) · avg, dodecay = TRUE,
    decay = 0)`. Here `2·qlen_c` counts both strands, even with `-strand`.
    Blastn has no link parameters, so decay is 0 and **no** decay
    adjustment applies **[verified]**: `-ungapped -evalue 1e-10` gives 36,
    where a 0.5 decay would give 37. Blastn alone skips the `MIN(…, gap_trigger)`.
  - Then `new_cutoff = MIN(new_cutoff·1, hit_params->cutoffs[c].cutoff_score_max)`.
- **`x_dropoff`** = `x_dropoff_init`, or `new_cutoff` when `x_dropoff_init ==
  0`. That covers megablast's default `word.x_dropoff = 0` **[verified]**:
  P line 13/13.
- **`reduced_nucl_cutoff_score`** = `(Int4)(0.8 · new_cutoff)`. Not pinned
  by any digest yet.
- **Batch values:** `cutoff_score_min` = the minimum over contexts and
  `x_dropoff_max` = the maximum. These only feed diagnostics and link
  parameters, so blastn's output doesn't depend on them.

**[verified]** P lines:
- megablast 1/-2: 13 = trunc((18.715 - 0.476)/1.3327);
- blastn 2/-3 at e-value 1000: min(28, 21) = 21;
- `-min_raw_gapped_score 5`: 5;
- `-min_raw_gapped_score 50`: min(28, 50) = 28;
- `-ungapped`: min(36, 28) = 28.

### 4.3 Hit saving (`BlastHitSavingParametersNew` / `…Update`)
Called from `BLAST_GapAlignSetUp` after `BLAST_CalcEffLengths`. `kbp_array`
is `kbp_gap` when gapped, else `sbp->kbp` (ungapped).
- **`-min_raw_gapped_score` (`options->cutoff_score > 0`):** `cutoff_score =
  cutoff_score_max = value` for **every** context (invalid ones too), and
  `cutoff_score_min = value`.
- **Otherwise:**
  - per valid context: `BLAST_Cutoffs(&s, E = -evalue, kbp_array[c],
    eff_searchsp[c], FALSE, 0)`, then `cutoff_score = cutoff_score_max = s`;
  - invalid contexts get `INT4_MAX`;
  - the sum-statistics refinement (`link_hsp_params && gapped`) never
    applies to blastn (§5.2);
  - so **`cutoff_score == cutoff_score_max` for every blastn context**;
  - `cutoff_score_min` = the minimum over valid contexts.
- `avg_subj_length` (`min_subject_length = (Int4)(total/num_seqs)` in
  `BLAST_GapAlignSetUp`, real totals, not `-dbsize`) is used only by
  Spouge or sum statistics, so not by blastn. When ≤ 0 it is still the
  error `BLASTERR_SUBJECT_LENGTH_INVALID`.
- `prelim_evalue = evalue` (no composition-based statistics).

### 4.4 Gapped X-drops (`BlastExtensionParametersNew`; only when `kbp_gap`, i.e. gapped)
- `min_λ` = the smallest `kbp_gap[c].λ` over valid contexts of the **batch**
  (`s_BlastFindSmallestLambda`: strict `<` in context order).
- `gap_x_dropoff = (Int4)(xdrop_gap_bits · LN2 / min_λ)`. This truncates.
- `gap_x_dropoff_final = (Int4)MAX(xdrop_final_bits · LN2 / min_λ, gap_x_dropoff)`.
- **[verified]** megablast G xdrop 13 (25 bits), EP final 54; blastn EP 110;
  4/-6 EP 221; 1/-2 at 3/3 (infinite domain) EP 52.
- Table and non-affine λ are the same for every context. In the infinite
  domain (blastn-short default) λ varies at the ULP level, so the X-drop
  depends on the batch's contexts. This is safe in practice, but compute it
  over the same batch.
- `-ungapped`: both stay 0 (EP shows 0).
- Downstream (M5, noted here because it changes the effective value):
  - DP raises X-drop to at least `gap_open + gap_extend`
    (`ALIGN_EX` / `s_BlastDynProgNtGappedAlignment`);
  - greedy receives `gap_x_dropoff` in score units (`BLAST_GreedyGappedAlignment`);
  - the greedy memory sizing doubles it, and the scores, when the reward is odd;
  - traceback uses `gap_x_dropoff_final`
    (`s_SThreadLocalDataArraySetGapXDropoffFinal`).

---

## 5. E-values and bit scores

### 5.1 Gapped (`Blast_HSPListGetEvalues`, `Blast_HSPListGetBitScores`, blast_hits.c)
- `kbp = kbp_gap[hsp->context]`. Blastn passes `gap_decay_rate = 0`, so the
  divisor is 1, and scaling is 1.0.
- **e-value:** `score_e = hsp->score & ~1` if `round_down` (gapped only);
  `evalue = (double)eff_searchsp[c] · exp((-λ·score_e) + logK)`
  (`BLAST_KarlinStoE_simple`, same operation order).
- **bit score** uses the **unrounded** score:
  `(score·λ - logK) / LN2`.
- **Raw score** is also unrounded. `Blast_HSPListAdjustOddBlastnScores` is
  `#if 0` in blast_engine.c and blast_traceback.c, and called with FALSE in
  blast_hits.c.

**[verified]** blastn (2/-3) raw 33 gives e-value 0.75 (= score 32) and 31.0
bits (= score 33); raw 31 gives 2.6 and 29.2.

- Called in the preliminary search (per subject, for the prelim e-value
  reap) and again after traceback (`s_BlastHSPListPostTraceback`, then
  `Blast_HSPListReapByEvalue`, then bit scores).
- Stock has only an `ASSERT` against a NULL `kbp` (the 3/-1 crash). RMBlast
  adds a NULL / λ ≤ 0 → e-value 1.0 guard, so the digest binary does not
  crash where stock does. Use stock as the oracle there.

### 5.2 `-ungapped`
- `gapped_calculation = FALSE`, so `kbp_gap` is NULL and every user reads
  `sbp->kbp` (ungapped, per context):
  - effective lengths: α = λu/Hu, β from §2.5;
  - hit-saving cutoff;
  - e-value: **no `round_down`** (gapped only);
  - bit score.
- **No sum statistics in stock blastn.** `do_sum_stats` comes from
  `BlastHitSavingOptionsNew` while the options are still gapped (FALSE).
  `-ungapped` flips only `gapped_calculation`, and blastn has no
  `-sum_stats` (only rmblastn has). The O line shows `hit.do_sum_stats=0`,
  so `link_hsp_params` stays NULL. `BLAST_LinkHsps`, `CalculateLinkHSPCutoffs`
  and the gap-decay divisor are never used.
- **[verified]** `-task blastn -ungapped`: raw 28 gives 7.1 / 26.9, raw 29
  gives 3.8 / 27.8. These equal `searchsp·exp(-λu·S + logKu)` with no
  decay divisor and no rounding.
- **This corrects blastn_plan.md M3 item 3:** sum statistics are not on for
  ungapped blastn. They matter only for blast-rs's rmblastn mode
  (`-sum_stats`), where `link_hsps.c` applies:
  - `s_BlastEvenGapLinkHSPs`, since blastn's `longest_intron` is 0;
  - `cutoff_small_gap = word cutoff_score_min`, `cutoff_big_gap = 0`;
  - gap_prob = decay = 0.5, window 40 + 9 + 1;
  - `BLAST_SmallGapSumE` / `BLAST_LargeGapSumE` against each context's
    search space and lengths reduced by the length adjustment.
  That port belongs to the rmblastn side, not M3.

### 5.3 Spouge FSC
Never used by blastn: `gbp` is freed in `BlastSetup_ScoreBlkInit` for
`eBlastTypeBlastn` (§3, `OLD_FSC`). `BLAST_SpougeStoE` / `EtoS` are not needed.

---

## 6. Instrumentation

| Value | Pinned by | Notes |
|---|---|---|
| resolved options (reward, penalty, gaps, X-drop bits, gap trigger, e-value, `cutoff_score`, `db_length`, `searchsp_eff0`, `do_sum_stats`) | **O** (last line) | instrument_options.py |
| database totals and the two used for statistics | **D** | printed at each `BLAST_GapAlignSetUp`, so twice |
| the 16×16 matrix | **M** (per batch) | the full blastna matrix as the extension reads it |
| per context: ungapped cutoff, ungapped X-drop | **P** (per batch) | `x_dropoff` only, not `x_dropoff_init` |
| prelim gapped X-drop; hit-saving cutoff min/max/hash | **G** (per subject with extensions) | instrument_gapalign.py |
| final gapped X-drop, e-value, `gbp`, `round_down` | **EP** (per traceback call) | gap_x_dropoff = final at that point |
| per context: offset, length, search space, length adjustment, valid, hit-saving cutoff, gapped λ K logK H | **E** | printed even with 0 hits; gapped KA all 0 under `-ungapped` |
| per HSP: score, e-value and bit score as bit patterns | **T** hash | the end-to-end check |

**Gaps.** The ungapped block per context (λ, K, logK, H) is pinned only
indirectly, through P's rounded X-drop and gap trigger. It decides
everything under `-ungapped` and in the infinite domain. Also unpinned:
- `sfp` (avg, obs_min, obs_max);
- α and β;
- `x_dropoff_init`;
- `reduced_nucl_cutoff_score`;
- `cutoff_score_max`;
- the KA warning per context.

Proposed additions:
1. **`instrument_stats.py` → a `K` line per context** at the end of
   `BLAST_GapAlignSetUp`, where `sbp`, `query_info`, `hit_params` and
   `ext_params` are all live:
   ```
   K  ctx  valid  sfp_avg obs_min obs_max  uλ uK ulogK uH  gλ gK glogK gH
      alpha beta  adj  searchsp  cutoff cutoff_max
   ```
   All doubles `%.17g`. Get α/β by calling `Blast_GetNuclAlphaBeta` again
   with the same arguments; it is pure. Add one `KS` line with
   `kbp_ideal`, `loscore`, `hiscore`, `round_down`, `gap_x_dropoff`,
   `gap_x_dropoff_final`, `min_subject_length`.
2. **Extend P** (instrument_na_ungapped.py) with
   `cutoffs[c].x_dropoff_init` and `reduced_nucl_cutoff_score`.
3. **A `ka` oracle for unit tests:** the harness above (~80 lines of C
   against `libblast-static.a`, built with `gcc -O2 -fopenmp -I$R/include -I$R/ReleaseMT/inc ka.c` plus
   `libblast-static.a libcomposition_adjustment-static.a libtables-static.a
   libconnect-static.a -lm -lpthread` from `$R/ReleaseMT/lib`). It
   answers "matrix + KA + α/β + adj + search space for this sequence,
   pair, gap costs, totals, -dbsize / -searchsp" in milliseconds, with no
   search. It is the best gate for §2 over random and adversarial
   compositions. Suggest moving it to `tests/blastn/ka_oracle.c`.

**Gate:** the K/KS/P/E/EP lines and the T hashes, on the existing 449-case
search matrix plus the edge cases in §8, single-threaded.

---

## 7. What blast-rs has, what's missing

**Has (rmblastn era):**
- `params.rs`:
  - `length_adjustment_for`: an exact port, reusable as is;
  - `context_valid_counts`: a validity *approximation*, no λ/K/H. It also
    computes `avg = Σ s·p/total` as `(s·p)/total`, where BLAST computes
    `s·(p/total)` after dividing first. That can differ in the last bit,
    which matters only for zero-mean scoring;
  - `derive` / `derive_traceback`: matrix-mode cutoffs and α = λ/H, β = 0
    (RMBlast Mode 1/3). Keep them for rmblastn.
- `rmblast_ka.rs` / `table_ka`: RMBlast matrices only.
- `nucl_ka.rs` (generated by `tools/gen_nucl_ka.py`): every
  `blastn_values_*` row (open, extend, λ, K, H, α, β, θ) with
  `gap_open_max`, `gap_extend_max` and `round_down`. The table data is
  complete.
- `frontend.rs`:
  - `check_gapped_scoring`: the accept and refuse rule of §2.4;
  - the zero-mean refusal;
  - `old_fsc`, which can be ignored (§3).
- `traceback.rs`: the e-value formula (no `round_down`) and the bit-score
  formula, both in the right operation order. `Karlin {λ, k, log_k, h}`.
- `matrix.rs`: the RMBlast matrix reader; `SCORE_MIN`, `SENTINEL_SCORE`.

**Missing for reward/penalty blastn:**
1. `NuclMatrix::reward_penalty(r, p)` (§1.1) with `BLAST_Nint`,
   `loscore`/`hiscore`, and `nucl_score_table`.
2. Score frequencies and ungapped KA: a literal port of `BlastScoreFreqCalc`,
   `Blast_KarlinLambdaNR` / `NlmKarlinLambdaNR`, `BlastKarlinLtoH`,
   `BlastKarlinLHtoK` (with the divisor quirk), `BLAST_Powi`, `BLAST_Expm1`,
   `BLAST_Gcd`. Context validity then comes from the real calculation, not
   the approximation.
3. The gapped block lookup (§2.4: gcd scaling, non-affine, infinite domain)
   and `Blast_GetNuclAlphaBeta` (§2.5, including the unsupported-pair
   `-ungapped` zeros).
4. `BLAST_CalcEffLengths` for blastn: the kbp choice, `-dbsize`, `-searchsp`,
   wrapping Int8.
5. `BLAST_Cutoffs` and `BlastKarlinEtoS_simple` (with the x86 `(Int4)`
   conversion); the hit-saving, word and extension parameters (§4).
6. E-values with `round_down`, bit scores from the raw score, and the
   `-ungapped` kbp switch (§5).
7. The invalid-context path: the warning text, no hits for that query, the
   other queries continue, a batch with no valid context.
8. One `Stats` struct per query batch (per context: valid, ungapped and
   gapped KA, α, β, adj, searchsp, cutoffs, X-drops; per batch: gapped
   X-drops and `round_down`) that M4–M7 read. Recompute it at traceback
   from the same inputs.

**Proposed order:**
1. Matrix builder; unit test against the M line for all 12 pairs, gcd
   multiples (2/-4, 4/-6, 3/-3, 10/-15) and odd ones (3/-5, 7/-11 under
   `-ungapped`).
2. Score frequencies and ungapped KA; unit test against the `ka` oracle
   on random compositions (with IUPAC), every pair, both strands, and
   lengths 1..10⁷. Require bit equality.
3. Gapped lookup plus α/β; test against the oracle and the E lines.
4. Effective lengths; E lines over the database corpus, `-dbsize`,
   `-searchsp`, `-subject`, multi-query batches, the overflow case.
5. Cutoffs and X-drops; P, G, EP and the new K/P fields.
6. E-value and bit score; T hashes once M6 exists. Before that, check the
   formula on the oracle's numbers.

---

## 8. Edge cases worth a test

**Query composition**
- all-N query; N-only on one strand (impossible: strands are complements);
  a fully DUST-masked query with `-soft_masking false` (verified warning);
  the same query soft-masked (searches).
- ambiguity-only queries:
  - `SSWW…` under 1/-2 (invalid);
  - under 3/-2 or 5/-4 (R/R and S/C are +1, so valid);
  - with blastn-short, where IUPAC codes move the *gapped* λ (infinite domain).
- a mix of valid and invalid queries in one batch: the other queries' output
  must not change, and the batch's min-λ X-drop counts valid contexts only.

**Query length**
- 1 and 5 bases (verified: adj 0 / 3);
- `-query_loc` slivers;
- `-strand plus` / `minus` (not run: the unused strand's context is
  invalid with length 0; `2·qlen` is still used in the `-ungapped`
  cutoff, from the source);
- split queries over 1 / 5 Mb, which use whole-query statistics.

**Pairs and gap costs**
- every table pair at every row, including 0/0 (non-affine where it exists;
  the error for 3/-4, 1/-1, 3/-2, 5/-4);
- the infinite domain at exactly `(gap_open_max, gap_extend_max)` and just
  inside it (error);
- gcd multiples (2/-4, 4/-6 with round_down, 3/-3, 4/-4);
- 3/-4 (odd reward, round_down);
- unsupported pairs under `-ungapped` (adj 0);
- zero-mean pairs (refused, departure 5).

**Totals**
- `-dbsize` smaller than the database (`eff_db` ≤ 0 → 1) and huge (overflow,
  verified);
- `-searchsp 0` (= default) and huge;
- `-subject` with empty records (counted in NumSeqs) and `-subject_loc`;
- alias STATS_* overrides (seqdb_semantics.md §7);
- a length adjustment with `c < 0` (tiny database, small K).

**Cutoffs**
- `-min_raw_gapped_score` below and above the gap trigger;
- `-evalue` large enough that `es ≤ 1` (cutoff 1);
- `-evalue 1e-300` (the 1e-297 clamp);
- megablast with an explicit `-xdrop_ungap` (X-drop no longer equals the cutoff).

**Scores**
- odd raw scores under round_down pairs (e-value from S&~1, bits from S);
- the same under `-ungapped` (no rounding).

**Platform**
- the stock binary is x86-64 `-O2` with no FMA and glibc libm. Rust must not
  use `mul_add` and must link the same libm (`f64::exp` / `ln` call glibc on
  Linux). A musl or aarch64 build (GCC fuses with `-ffp-contract=fast`) may
  differ in the last bits. Record this, don't hide it.
