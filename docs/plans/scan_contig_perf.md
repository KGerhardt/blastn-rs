# Contiguous scan and lookup build: single-thread performance (2026-11-14)

Branch `perf/scan-contig` (agent scan-contig), from develop 8ff8fa7. Goal of
the push: blast-rs 2-2.5x stock BLAST 2.17 single-threaded. Diagnosis:
scratchpad report `diag_mb_zf/report.md` (te-mb-zf: 99.998% of scan work is
rejecting candidates; each probe waits out a serial PV -> rank -> head ->
chain -> query miss chain).

All output byte-identical: every commit passed `assess_agent.sh` (unit
tests, 26 targeted cmps vs 8ff8fa7, alu callmany md5, 646 rmblastn
replays), and the timed cases' outputs were cmp'd against stock.

## Commits

| commit | change | zfsub (paired medians) |
|---|---|---|
| 9813fc0 | block-pipelined contiguous scan with prefetch (T1) | 7.78 -> 3.73 s |
| c298131 | word-wise exact extender over a packed query copy (T3) | 3.73 -> 3.41 s |
| 5458a80 | transparent huge pages for tables + packed query (T2) | 3.41 -> 3.19 s |
| f45cd8e | O(n) word collection: rolling keys, radix sort (T5) | 3.19 -> 2.99 s |
| ad06db5 | branch-free PV compaction, bounds-check-free block codes (step 4) | 2.92 -> 2.78 s |

zfsub = `libs/edta_gator.fa` vs `agents/mb-zf-data/zfsub` (7 zf
chromosomes), megablast, `-num_threads 1`; stock 8.9 s.

## All cases at ad06db5 (paired medians of 5, `-num_threads 1`)

| case | stock | base 8ff8fa7 | ad06db5 | vs stock |
|---|---|---|---|---|
| te-mb-zf (edta_gator vs zf 2.16 Gb, megablast) | 72.17 | 70.85 | 19.66 | 3.67x |
| te-mb-zf subset (zfsub) | 8.93 | 8.81 / 7.78 | 2.78 | ~3.2x |
| 16S-mb (q16s vs 16S, megablast) | 24.08 | 19.97 | 20.82 | 1.16x (noise; not scan-bound) |
| te-bn-edta (qte10 vs edta, blastn) | 24.40 | 9.25 | 7.84 | 3.11x |
| 16S-bn (q16s vs 16S, blastn) | 79.2 (step-1 run) | 37.19 | 36.69 | 2.16x |

Every output cmp-identical to stock. 16S-mb: its tables (0.86-0.96 MB +
query) fit the 1.25 MB L2, so it keeps the plain loop; forcing the
pipeline there measured 18.33 vs 17.95 s (plain vs blocked, base 18.48) -
within noise, the case is bound by greedy/traceback (agent greedy's part).

## Design notes

- **Blocking choice** (`wants_blocks`): by input property only. The table's
  footprint (PV + rank + heads + offsets) plus the query bytes the extender
  reads, against this core's L2 size read at run time (sysfs
  `cpu0/cache/index*/` level 2, else CPUID 0x80000006; unknown -> blocked,
  which is never wrong, only possibly slower on tiny tables). Tiny mixer
  batches (SmallNa tables, PV in L1) keep the plain loop.
- **Order**: the pipeline stages only read the table and prefetch; the
  extensions and `emit` run last per block in scan order, so the diagonal
  state sees the hits exactly as before. `emit(q_off, s_off, s_range)`
  unchanged (agreed with scan-disc).
- **Extender hoisted**: `scan_contiguous` matches the extender once and
  monomorphises the probe loop per extender (closures), so there is no
  `match` per chain entry.
- **PackedQuery** (`seed/lookup.rs`): blastna buffer 2-bit packed + a
  never-match bitmap. Left side: XOR + trailing zeros, capped at the highest
  never-match bit; right side: XOR == 0 and no never bit. Up to 29 bases per
  side (one u64 read); longer extensions and windows touching a sequence
  start fall back to `extend_exact`. A variant with a 2-bit never *mask*
  (OR into the XOR, fewer instructions) measured 3% slower (second
  prefetch stream, 2x the bytes) and was dropped.
- **Huge pages** (`sparse::huge_vec`): one huge page of capacity slack so an
  aligned run lies inside, `madvise(MADV_HUGEPAGE)` before first touch; only
  for vectors spanning >= 2 huge pages; no-op off Linux or with THP "never".
- **Word collection**: the window bases roll into an accumulator (last base
  lowest); the disc key is the template's (mask, shift) runs over it, as the
  disc scan computes keys. Serial path: stable LSD radix on the key (starts
  arrive ascending, checked, else `sort_unstable`). Parallel path unchanged
  (`par_sort_unstable`). Keys are unique, so the table is identical.

## Measured and not landed

- **AVX2 PV test** (gather 8 PV words, shift each code's bit to the top,
  movemask, walk set bits; scalar fallback): zfsub t7 3.27 vs 3.21 s
  medians of 9 under heavy host load (spread 2.8-4.6 s) - no gain
  resolvable. The probe stage is not the bottleneck once the misses
  overlap; not landed (kept out for simplicity). An AVX2 code computation
  (gather 8 subject words) would save even less.
- **Const-generic lut / step mod 4**: with the block code computation
  bounds-check free, specialising the width saves ~1 instruction per probe;
  not worth the code.
- **Radix digit width** 8 vs 11 vs 12 bits: same within noise.
- **Bucketed O(n) Chains build** straight from start-ordered words (stable
  scatter on the key's high half, per-bucket count or sort on the low
  half, no separate sort): 0.15 s per 10 M words vs radix 0.11 + new 0.05;
  zfsub lookup 0.69 -> 0.64 s. Not landed: no real gain over radix + new
  for more code. The scatter itself is memory-bound.

## What is left

- Lookup build is still ~0.8 s of 3 s on zfsub (sort ~0.3, Chains::new
  ~0.2, windows ~0.15, PackedQuery 0.03): a fused count/scatter straight
  into Chains, or an MSD pass whose buckets sort in cache, could halve it.
  On full zf it is ~2-4% of wall.
- `SimdQuery::new` (xdrop_simd, 0.7 G instr on zfsub over 9 setups) is
  built eagerly per batch though big batches run only thousands of
  ungapped extensions; lazy construction belongs to the ungapped owner.
- DUST (~3.5 G instr on zfsub) is parity with stock and outside this part.
