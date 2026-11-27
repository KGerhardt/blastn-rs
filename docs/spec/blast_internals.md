# BLAST 2.17.0 internals relevant to rmblastn

Read from `ncbi-blast-2.17.0+-src` (extracted core files in
`$BLASTN_RS_TESTDATA/ref/blastsrc/`). Paths below are under
`c++/src/algo/blast/core/` or `c++/include/algo/blast/core/`. The code is
public domain, so excerpts are quoted directly. **The exact loop is the
specification**: X-drop variants differ in details that change results.

## The pipeline per call

RepeatMasker runs `rmblastn -db <library> -query - ...` with the ~60 kb
genome batch on stdin. **Query = genome batch, subject/database = repeat
library consensi** (EDTA: 8,301 sequences, a few MB). The command line is
built in MaskerAide's `src/driver/ncbi.rs`:

```
-num_alignments 9999999 -gapopen G -gapextend E [-mask_level L] [-complexity_adjust]
-word_size W(minmatch, default 14) -xdrop_ungap 2*minscore -xdrop_gap_final ...
-xdrop_gap minscore/2 -min_raw_gapped_score minscore -dust no
-outfmt "6 score perc_sub ... [qseq sseq]" -num_threads 1 (4 when -pa 1) -matrix M
```

1. **Seeding.** A lookup table of the query's short words; each library
   sequence is scanned. Candidates are verified to an exact match of the full
   `-word_size`.
2. **Ungapped X-drop extension** of each accepted word hit.
3. **Gapped score-only extension** (`BLAST_GetGappedScore`) of hits over the
   ungapped cutoff.
4. **Traceback** (`ALIGN_EX`) for hits over the final cutoff, then HSP
   culling, RMBlast's complexity adjustment and mask_level, and output.

## Seeding is one-hit for nucleotides

`blast_options.h:57-61`:

```c
#define BLAST_WINDOW_SIZE_PROT 40      /* all protein searches */
#define BLAST_WINDOW_SIZE_NUCL 0       /* default window size (blastn) */
#define BLAST_WINDOW_SIZE_MEGABLAST 0
#define BLAST_WINDOW_SIZE_DISC 40      /* discontiguous megablast */
```

A window of 0 means one-hit, and RepeatMasker doesn't pass `-window_size`. So
**every single exact word match triggers an ungapped extension**, unless the
diagonal bookkeeping skips it. Two-hit is protein/discontiguous-megablast
only. On repetitive sequence this is why 98% of extensions are discarded.

## Which ungapped extender: always the exact one

`na_ungapped.c:743-756` (RMBlast change, marked `-RMH-`):

```c
if ( word_params->options->program_number == eBlastTypeBlastn &&
     (word_params->matrix_only_scoring || word_length < 11))
   s_NuclUngappedExtendExact(query, subject, matrix, q_off, s_off,
                             -(cutoffs->x_dropoff), ungapped_data);
else
   s_NuclUngappedExtend(... nucl_score_table, reduced_nucl_cutoff_score);
```

Stock blastn's `s_NuclUngappedExtend` scores **4 bases per step** (XOR of
packed query/subject bytes into a precomputed table), which only works for
plain match/mismatch scoring. It redoes the extension exactly only if the
rough score is high. rmblastn sets `matrix_only_scoring`, so it always uses the
**one-base-at-a-time, full-matrix** `s_NuclUngappedExtendExact`.

## X-drop is raw and fixed

`blast_parameters.c:208-217, 385-393`: with `matrix_only_scoring`,
`x_dropoff_init = word_options->x_dropoff` (**no bits-to-raw conversion**),
and `x_dropoff` is held at that value and never adjusted per subject. So
`-xdrop_ungap 450` means a raw drop of 450.

## `s_NuclUngappedExtendExact` (`na_ungapped.c:148-259`)

**Inputs:**
- **Query:** one byte per base (BLASTNA, ambiguity codes allowed), with a
  sentinel **before** the first base that scores hugely negative.
- **Subject:** 2-bit packed, 4 bases per byte, unpacked per step with
  `NCBI2NA_UNPACK_BASE(ch, base)`.
  - **Ambiguous subject bases (N etc.) are stored as random A/C/G/T** in the
    packed sequence. Any reimplementation must score those same substituted
    bases.
- **X:** negative (`-(x_dropoff)`).

**State:**
- `score`: the best total so far, relative to the seed position.
- `sum`: the change since the last improvement, ≤ 0 between improvements.

**Left pass**, from the seed start walking left:

```c
while ((s > start) || (s == start && base < remainder)) {
    /* step subject back one base */ ...
    if ((sum += matrix[*--q][NCBI2NA_UNPACK_BASE(ch, base)]) > 0) {
        q_beg = q; score += sum; sum = 0;
    } else if (sum < X) {
        break;
    }
}
```

**Right pass**, from the seed start (the seed's own bases are scored here,
not specially) walking right:

```c
Int4 X_current = X;
while (s < sf || (s == sf && base > remainder)) {
    if ((sum += matrix[*q++][NCBI2NA_UNPACK_BASE(ch, base)]) > 0) {
        q_end = q; score += sum;
        X_current = (-score > X) ? -score : X;
        sum = 0;
    } else if (sum < X_current)
        break;
    /* step subject forward one base */ ...
}
```

**Output:** `q_start = q_beg`, `s_start` follows from the diagonal,
`length = q_end - q_beg`, `score`.

**Semantics a reimplementation must copy exactly:**
1. **Improvement is strictly `> 0`.** On ties (`sum == 0`) the endpoint does
   not move, so the shortest extension reaching the best score wins.
2. **Stopping is strictly `< X`.** A drop of exactly X continues.
3. **The passes are asymmetric.** On the right, after each improvement the
   stop threshold becomes `max(X, -score)`: while the total is below |X|, the
   extension stops as soon as the running total would go below zero, not X
   below the best. The left pass has no such rule.
4. **Order:** left pass first, then right; `score` carries across.
5. **Boundaries:** the query sentinel on the left, and the ends of the query
   and subject (`q_avail` / `s_avail`) on the right.

## Diagonal bookkeeping (`s_BlastnDiagTableExtendInitialHit`, `na_ungapped.c:630-796`)

Per diagonal, `hit_level_array[diag].last_hit` (subject position plus an
offset):

```c
if (s_off_pos < last_hit) return 0;          /* inside explored area: skip */
... extend ...
if (off_found || ungapped_data->score >= cutoffs->cutoff_score) {
    save initial hit;
    s_end_pos = ungapped_data->length + ungapped_data->s_start + offset;  /* HSP end */
} else hit_ready = 0;                         /* s_end_pos stays the WORD end */
hit_level_array[real_diag].last_hit = s_end_pos;
```

- **Success:** `last_hit` becomes the end of the extension, so later seeds
  inside the HSP are skipped.
- **Failure:** `last_hit` becomes only the end of the seed word (plus any
  exact-match extension from `s_TypeOfWord`). The **next seed further along
  the same diagonal triggers a fresh extension that re-walks mostly the same
  bases.** In diverged repeat copies (14-mers separated by mismatches) this
  repeats. Likely a large share of the 98% discarded extensions; unmeasured.
- Whether a seed is extended depends on the order seeds arrive. The
  extension result itself depends only on `(q_off, s_off)`.

## Gapped stage (not yet read in detail)

`BLAST_GetGappedScore` / `Blast_SemiGappedAlign` (`blast_gapalign.c`): affine
DP with **per-row X-drop band pruning**. BLAST also picks a start point inside
the HSP rather than using the seed. Traceback (`ALIGN_EX`) has its own
tie-breaks among equally scored paths, which affect the alignment text and
percent identity. **To do:** read these with the same care as the ungapped code.

## Other fidelity details for a full port (not yet examined)

- the lookup-table variant chosen per word size (`BlastChooseNaExtend`,
  `na_ungapped.c:1791`);
- `s_TypeOfWord` masking and exact-match extension;
- the ungapped `cutoff_score` computation for matrix-only scoring
  (`blast_parameters.c` ~340-383; it uses `BLAST_Cutoffs`);
- both strands of the query;
- HSP containment, culling and merging; hit-list limits;
- RMBlast's `-complexity_adjust` and `-mask_level`;
- output order and formatting of the custom `-outfmt 6` fields (`kdiv`,
  `cpg_kdiv`, `transi`, `transv`, `cpg_sites`, `perc_sub`, ...).
