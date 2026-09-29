# Design

## Architecture: a pipeline of swappable stages

Don't write another monolith. Build one pipeline with a trait per stage,
where **exact rmblastn is one configuration**:

| Stage | Exact-mode implementation | Research-mode options |
|---|---|---|
| **Seeder** | BLAST's exact word lookup (one-hit, `word_size`, masking) | multiple k-mer sizes, spaced seeds, minimizers, strobemers, FastGA-style adaptive seeds |
| **Chainer** | none (per-seed extension, in BLAST's order) | diagonal clustering, colinear chaining (minimap2/strobealign style), two-hit rule |
| **Ungapped extender** | BLAST's exact X-drop (`blast_internals.md`), vectorized | the same kernels; optional skipping of lone seeds |
| **Gapped extender** | BLAST's semi-gapped per-row X-drop | ksw2/dozeu-style SIMD DP, z-drop |
| **Scoring / statistics** | any substitution matrix + affine gaps; RMBlast complexity adjustment; raw cutoffs | alternative matrices, Karlin-Altschul for arbitrary matrices |
| **Driver** | in-process, library indexed once, work-stealing over batches | the same |

- **Exact mode** is judged byte for byte against the captured calls
  (`~/rmfast-work/oracle/blastprof/replay.py`).
- **Research modes** are judged by sensitivity: recall of stock
  RepeatMasker's annotations on the alligator genome, with speed and cost.

## Exact-mode techniques (none changes output)

### 1. SIMD across seed hits, exact serial semantics in each lane (from DIAMOND)
Put different seed hits in different SIMD lanes, not positions of one
sequence. Each lane runs the exact serial loop:
- the `> 0` improvement rule and `< X` stop rule;
- the right pass's `max(X, −score)` threshold;
- the query sentinel and subject-end boundaries.

Lanes that stop early are masked off; refill them with new seeds.
- One rmblastn call has millions of seed hits, so there's plenty to fill lanes.
- The per-base score is a gather, `matrix[q][s]`. For A/C/G/T that's 16
  pair codes, which fit one byte-shuffle table (`pshufb`/`vpshufb`).
  Ambiguous query bases need a second table or a masked scalar fallback.

### 2. Speculation plus a serial commit, for BLAST's order dependence (Sundram 2026)
Whether a seed is extended depends on earlier extensions (`last_hit`); the
result of an extension does not. So:
1. gather the call's word hits;
2. extend them all, speculatively, in SIMD lanes;
3. replay BLAST's per-diagonal `last_hit` logic serially, in BLAST's seed
   order, keeping the results BLAST would have computed and dropping the rest.

The replay costs almost nothing, and the output is identical by
construction. The wasted work is the seeds BLAST would have skipped inside
successful HSPs, which should be small with 98% of extensions failing.

### 3. Jump exact-match runs; walk only the mismatch stretches (user's idea)
Along a diagonal, every base of an exact-match run scores positive (the
same-base matrix scores are all > 0), so inside a run every step is an
improvement and no stop can occur. A whole run can be applied in O(1) from
prefix sums of same-base scores along the query. `score`, the endpoints and the
right pass's `X_current` come out the same. Per-base work is needed only in
the stretches containing mismatches and in the flanks.
- **Caveat:** a chain does not define one extension. BLAST extends from each
  triggering seed's own start, and different starts can give different HSPs.
  Emulate BLAST's per-seed sequence; use the chain for geometry, not
  decisions.
- **Reuse:** several failed seeds on one diagonal re-walk the same mismatch
  stretches from different starts. Summarise each stretch once (net score,
  best rise, deepest dip) and decide X-drop crossings from the summaries.
  This fixes the re-walk waste in BLAST's failure bookkeeping.
- Run detection must use the **2-bit packed subject bases** (random
  replacements for N), exactly as BLAST scores them.
- A SIMD compare (XOR of packed bytes) finds runs cheaply; this combines with
  technique 1.

### 4. In-process engine
Load and index the library once per worker, not once per call. Per the
profile, spawn/DB-load overhead is only ~1.7%, so this is for architecture
and parallelism, not a speedup in itself.

## Research-mode ideas

### Two-hit or chaining filter (the biggest single lever)
Require a second seed on the same diagonal within a window before extending,
as protein BLAST does. This removes most doomed extensions, but it changes
output, because BLAST extends lone seeds and some of them pass. Measure the
cost first (PLAN phase 0).

### MEM seeds
A maximal exact match starts extension with the exact part already known,
and one MEM replaces a pile of overlapping 14-mer seeds.

### FastGA-style adaptive seeding (Myers)
FastGA finds seeds by cache-local **merges of sorted k-mer tables**, not
random hash lookups, with a frequency cap. For RepeatMasker:
- **Index the library** (a few MB, cache-resident); **stream the genome**.
- **Cap frequency on the library side.** A genome k-mer from one Alu copy
  occurs only a few times in the library (Alu consensi), so the cap keeps
  family-specific seeds and drops words shared across many families and
  low-complexity words: the likely source of the wasted extensions. The
  genome side's high copy number costs nothing, because each genome position
  is read once.
- Chain by diagonal, then matrix-scored SIMD extension.
- An uncapped fixed-k merge finds exactly BLAST's seed set, but in a
  different order, and extension dominates, so this is of little value in
  exact mode. The capped, adaptive version is the research-mode seeder.
- FastGA's own wave/edit-distance aligner does **not** apply: it is unit-cost,
  and RepeatMasker needs matrix-scored affine extension (this also rules out
  Myers' bit-vector algorithm and BitPAl-style bit-parallel DP, which allow
  only one mismatch score).

### Strobemers and multiple k-mer sizes
Better seed specificity at the same sensitivity. Pairs naturally with a
chainer.

## Incremental route (how exact mode gets built)

Rather than writing the whole engine first, replace BLAST's hot routines
**inside rmblastn** with Rust through a C ABI (a static library linked into
the BLAST build). BLAST keeps its fidelity-heavy parts until each is proven:
1. the ungapped X-drop kernel (54%): techniques 1 and 3;
2. the gapped score-only DP (28%);
3. the diagonal/seed loop with speculation (technique 2);
4. further stages only where they pay.

Each replaced routine must be byte-identical on the captured calls. These
kernels are the future engine's extender stage, so none of the work is lost.
