# Prior art

A survey from 2026-09-28, from abstracts and summaries; the ungapped and
order-dependence sections were checked against the sources on 2026-09-29. GPU and FPGA work is listed only
for its algorithmic ideas: this project targets CPUs (`decisions.md`).

## Ungapped X-drop

Read from the source code and papers on 2026-09-29 (DIAMOND at ef05efd,
SegAlign/KegAlign CUDA, LASTZ `seed_search.c`, NCBI `na_ungapped.c`, the
SegAlign paper; the Sundram and KegAlign papers via summaries). **None of
them is exact in the sense we need.**

- **DIAMOND** (`src/dp/ungapped_simd.cpp`, `score_vector_int8.h`): its SIMD
  stage is a fixed ±48-letter window, local max-subarray (score floored at 0)
  over one query window against up to 32 subjects (int8 lanes, subjects
  transposed 32×32, scores by `pshufb` on a broadcast matrix row). No X-drop,
  no lane divergence. The exact X-drop is scalar (`xdrop_ungapped`). Useful
  only for the transpose + `pshufb` pattern.
  https://www.nature.com/articles/s41592-021-01101-x
- **SegAlign / KegAlign** (`src/seed_filter.cu`, `find_hsps`): one warp per
  seed, 32-base tiles; prefix sum and prefix max (ties to the earlier
  position) by `__shfl_up`, drop test, prefix-OR, carry to the next tile.
  The same formulation as our block kernel. **Not LASTZ-exact**: every seed
  is extended and contained HSPs are removed afterwards (SC20 §V-A says so).
  https://public.gi.ucsc.edu/~yatisht/files/segalign-sc20.pdf
  https://pmc.ncbi.nlm.nih.gov/articles/PMC12621372/
- **Mercury BLAST** (FPGA, 2005): not read; its streaming filter is believed
  to be approximate. https://www.cs.wustl.edu/~roger/papers/lbc05.pdf
- **BLAST's own `s_NuclUngappedExtend`**: 4 bases per step via
  `score_table[q_byte ^ s_byte]`, approximate, re-run exactly only above a
  reduced cutoff. RMBlast never uses it (`matrix_only_scoring`).

## Order dependence between seeds

- **Dependencies and Dataflow in Seed-Filter-Extend Pipelines** (Sundram,
  arXiv 2606.06811, 2026): speculates on LASTZ's **gapped** (Y-drop) stage:
  a serial scan gathers a batch (K = 48, found empirically) of unmasked seeds,
  extends them in parallel, and commits serially. Claims to preserve LASTZ's
  "biological accuracy" but not byte identity; waste isn't quantified. 2.5×
  over LASTZ at 32 cores. The batch / parallel / in-order-commit skeleton is
  the useful part. https://arxiv.org/html/2606.06811
- **For BLAST specifically** (our reading of `na_ungapped.c`): ~98% of
  extensions fail the cutoff, and after a failure a diagonal's `last_hit` is
  the word end, known before extending. So speculating "in-flight
  extensions fail" is nearly always right; a serial commit that replays
  BLAST's logic exactly (and extends anything the speculation missed) keeps
  identity. Caveats: a kept HSP can end before its word end if a same-base
  score is not positive (`identity.matrix` has T:T = −3), and reported seed
  offsets are not monotone within a scan.

## Gapped X-drop / SIMD DP

- **dozeu** (ocxtal / vgteam): SIMD (SSE4.1) **BLAST-style X-drop DP** with
  affine gaps. The closest existing code to BLAST's semi-gapped algorithm;
  the reference for the gapped stage. To check: its pruning rule against
  BLAST's per-row X-drop. https://github.com/vgteam/dozeu
- **ksw2** (Li, minimap2): SIMD extension based on Suzuki–Kasahara difference
  recurrences; prunes with z-drop, not BLAST's X-drop.
  https://pmc.ncbi.nlm.nih.gov/articles/PMC5836832/ (difference recurrences)
- **Block aligner** (Liu & Steinegger, Bioinformatics 2023): **Rust**, SIMD,
  adaptive blocks. Approximate (<3% error), so research mode only; its SIMD
  code is useful reading.
  https://www.biorxiv.org/content/10.1101/2021.11.08.467651v1.full
- **LOGAN** (Zeni et al., IPDPS 2020): GPU X-drop, 2.3× over ksw2. Ideas only.
  https://arxiv.org/pdf/2002.05200
- Farrar's striped Smith-Waterman / SSW, parasail: arbitrary matrices in SIMD
  lanes (the striped layout).

## Seeding and chaining

- **FastGA** (Myers et al.): adaptive seeds by merging sorted k-mer tables,
  cache-local, with a frequency cap; wave-based unit-cost alignment (not
  applicable here). See design.md.
- **LAST** (Kiełbasa et al.): adaptive seeds (grow until ≤ m occurrences).
- **minimap2**: minimizers + colinear chaining + ksw2.
- **strobealign** (Sahlin): strobemer seeds + chaining.
- **MMseqs2**, **DIAMOND**: prefilter-then-align designs; DIAMOND also uses
  spaced seeds and double indexing.
- **BWA-MEM**: SMEM seeds.

## Not applicable (unit-cost or single-mismatch-score only)

- Myers' bit-vector edit distance; **BitPAl** (Loving, Hernandez & Benson
  2014, integer match/mismatch/indel weights). RepeatMasker's matrices score
  each base pair separately (transitions ≠ transversions), with affine gaps.
