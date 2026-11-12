# Track B: BLAST's seeds from an FM-index (findings, 2026-11-09)

Branch `seed-fm`. Code: `src/sais.rs` (SA-IS), `src/fmindex.rs`
(FM-index), `src/seed_fm.rs` (seeder), `src/bin/seed_fm.rs` (checker),
`src/bin/spaced_probe.rs` (spaced-seed measurement). Gate:
`attic/seed_fm/seed_fm_gate.sh` with `seed_fm_cases.tsv` and
`seed_fm_query.py`.

## Answer
**The start-position hypothesis fails as stated, but it is close.** The
correct order can be computed from the reported seeds alone. Here `chain`
means the lookup chain direction: descending for MB tables, ascending for
SmallNa / Na.

```
key = (OID, subject chunk, ⌈s_off / step⌉, chain(q_off − s_off))
```

- `s_off` is chunk-relative.
- `step = word_size − lut + 1`.

This is start-position order with two changes:
1. positions are bucketed into scan cells `step` wide on the
   **chunk's** grid;
2. inside a cell, hits are ordered by diagonal in the lookup chain's
   direction.

Filters needed, beyond "exact `word_size` match":
- **Chunks.** For subjects over 5 Mb, seed per chunk, chunk-relative, and
  seed the 100-base overlap twice.
- **Lookup window.** It must be unambiguous in the query. For SmallNa
  tables, the rest of the word compares against `code & 3` (N reads as G).
  For MB / Na tables, the whole word must be unambiguous.
- **Contexts.** Contexts shorter than `word_size` give no words.
- **AlignedOneByte end-of-query rule.** The lookup word ending the last
  context is accepted without a full word, so it is searched on its own.

With these, the FM-index seeder matches `blastn.digest` (seed count and
seed hash) on **53 of 53 cases**:
- 90,488 word-finder calls and 26.3 M seeds;
- every reachable contiguous table / extender combination;
- the 6.26 Mb two-chunk subject;
- 27,618-subject 16S and an 8,301-sequence repeat library.

### Order hypotheses tested
Each row counts the gate cases where every call matched BLAST.

| Order | step = 1 (13 cases) | step > 1 (40 cases) |
|---|---|---|
| subject, global start, q asc (no chunks) | 8 | 6 |
| chunk, `s_off`, q asc | 9 | 7 |
| chunk, `s_off`, chain-direction q | **13** | 7 |
| chunk, `s_off`, diagonal | 9 | 7 |
| chunk, scan cell `p`, chain on *reported* q | 13 | 34 (MB fails) |
| **chunk, `⌈s_off/step⌉`, chain(diagonal)** | **13** | **40** |
| chunk, `p`, chain on lookup `q` (what the seeder sorts by) | 13 | 40 |

- **When `step = 1`** (`lut == word_size`, Direct), start-position order
  plus a chain-direction tie-break is exact.
- **When `step > 1`**, the extender moves each hit left by 0 to `step − 1`
  bases, and by a different amount per hit. Two hits at one scan position
  then come out in `s_off` order that is not BLAST's. Hits at different
  scan positions never swap, since `left < step`.
- **Chain on reported `q_off`** fails for MB with large steps. The chain
  is ordered by the lookup hit's query offset, which is the reported one
  plus `left`.

## How the index finds BLAST's seeds
- **What is searched.** Not the lookup words: a `lut`-mer of 8 occurs
  about every 65 kb, so locating them costs far more than BLAST's scan.
  The index searches `word_size`-long query words instead.
- **One cell per match.** An exact word match `(a, s)` contains exactly
  one scan position `p = ⌈s/step⌉·step`, with `qo = a + p − s`. A
  `word_size` window holds `step` lookup windows, one per grid residue.
- **Matches cover every seed.** Every seed BLAST reports is backed by such
  a match inside the chunk (proof sketch in seed_order.md §4). The one
  exception is the AlignedOneByte rule above.
- **No false candidates.** Every distinct `(chunk, p, qo)` from a match is
  a seed. In all 53 cases, **candidates = seeds**: the extender never
  rejects one. It is run only to get the reported offsets (`left`).
- **Pipeline:** query words, then backward search, locate, map to
  `(chunk, p, qo)`, sort and dedupe in BLAST's order, run the extender
  from seed.rs, report.

## Discrepancies found, and their causes
The first full run was identical. The causes below come from ablations
(`SEED_FM_NO_TAIL`, `SEED_FM_GLOBAL_GRID`) and the order variants. Each
is necessary.

1. **AlignedOneByte end-of-query rule.** Without it, **5 of 5** OneByte
   cases differ by one to two seeds per subject.
   - In `s_BlastSmallNaExtendAlignedOneByte`,
     `if (ext_left < ext_to && q_off + lut < query->length)` skips the
     right check for the lookup word ending at `query->length`.
   - That word is the 3′ end of the last minus-strand context. Grid hits
     of it are accepted after the left check alone.
   - These seeds have no `word_size` match. seed.rs knew this, but
     seed_order.md didn't state it (now corrected).
2. **Chunk-relative grid.** With the whole subject's grid, the chunked
   cases with steps 3, 6 and 18 differ (b_ws12, b_ws16, b_mb28,
   b_ws10s); steps 1, 2 and 4 pass, because 4,999,900 is divisible by
   them.
3. **Overlap seeded twice.** Merging a subject's chunks (one start-ordered
   list per subject) fails for the 6.26 Mb subject in every bact case
   with seeds in its second chunk.
4. **Chain direction.** MB is descending and SmallNa / Na ascending. A
   uniform ascending tie-break fails on 4 of 13 `step = 1` cases (all MB
   Direct).
5. **Batching** (not an order issue). viral_q.fa (2 × 29.9 kb, megablast)
   runs as 2 query batches in BLAST. The gate keeps to single-batch
   queries; the checker's `qlen` test catches the others. Multi-batch
   needs `BatchSizeMixer`, as in `src/bin/seeds.rs`.
6. **Digest quirk** (harness, not seeds). `blastn.digest` raises its
   batch counter when the OID doesn't increase, so a subject's second
   chunk is labelled as the next batch. Lines are compared in file order.

## Corrections to seed_order.md (made in this branch)
- §"The order": the closed-form key above. Sorting by `s_off` is right
  only for `step = 1` with the chain-direction tie-break. No duplicate
  `(q, s)` within a chunk.
- §4: the AlignedOneByte end-of-query rule.
  - Both SmallNa extenders are context-bounded.
  - SmallNa words may carry ambiguous bases outside the lookup window.
  - Every other seed is backed by an exact word match, and vice versa.
- Missing item 5 (chunks): now reproduced. Also notes the grid-shift
  failure mode.
- New "Digest notes" section (chunk lines, batch counter).
- **Reachability.** The table's "Na-fb" rows with a non-Direct extender
  (ws 11 Na 8/4 Aligned; ws ≥ 13 Na) need `approx < 12000` (or `< 8500`)
  together with `max_q_off ≥ 32768`.
  - Without masking, that takes a batch of thousands of near-empty
    queries: each context adds sentinels but no table entries.
  - Without that, Na appears only as Direct (ws 4–8, `approx ≥ 32767`),
    which the gate covers (v_ws7na, v_ws8na).
  - The non-Direct Na rows are not gated.

## Gate
- **Command:** `attic/seed_fm/seed_fm_gate.sh`, 53 cases, all identical.
- **Settings:** `-dust no`, `-num_threads 1`, both strands, single batch.
- **Coverage, viral (37 cases):**
  - ws 4–8 Direct, SmallNa 6/2 7/2 7/3 7/4 8/2 8/3 8/5 8/8 8/9 8/21,
    OneByte 8/4;
  - Na 7/1, 8/1;
  - MB 9/1 9/2 9/4 10/1 10/2 10/3 11/1 11/2 11/6 11/18 12/1 12/4 12/5
    12/17;
  - IUPAC-salted queries (every 41st base) for SmallNa, OneByte and MB;
  - 9 short queries; 26 reads.
- **Coverage, bact (10 cases):** queries straddling the P. aeruginosa
  chunk boundary at 4,999,900 for steps 1, 2, 3, 4, 6, 17, 18 and
  SmallNa / MB, plus a 200 kb E. coli query and reads.
- **Coverage, other databases:**
  - 16S (27,618 subjects): megablast, blastn, ws 20;
  - EDTA repeat library: megablast, blastn;
  - chr21 (Alu-rich).

## Measurements
- **Setup:** WSL2, nice. Builds use 4 rayon threads; seeding is
  single-threaded. Index sample rate 32 unless stated.
- **BLAST times** are whole `blastn.digest` runs (≈0.5 s floor, all
  stages), so they only bound seeding from above.

### SA-IS and index layout (user direction)
- **SA-IS crate:** written in-house (`src/sais.rs`, safe Rust, u32,
  tested against a naive sort).
  - The pure-Rust crates available are `sais` 0.0.2, `sais-rs` 0.0.1 and
    `libsais-rs`.
  - The first two are early releases; `libsais-rs` is an `unsafe`-heavy
    mechanical translation of the C library.
  - `libsais` itself is C bindings.
  - The algorithm is about 150 lines.
- **Index:** 2-bit BWT in 64-row rank blocks (32 B per 64 rows), plus SA
  samples and a rank bitvector.
  - Separators and the sentinel are stored as A and corrected from a short
    list.
  - Segment starts are always sampled, so locate never crosses a
    separator.
- **Units:** one FM-index per subject chunk (`seqdb::chunks`, 5 Mb, 100
  overlap), or per sequence if shorter. Positions come out chunk-relative,
  which is exactly BLAST's grid coordinate system, and the overlap is
  indexed twice.
- **Layouts compared:**
  - `chunk`: one index per chunk;
  - `pack`: whole chunks packed into indexes of ≥ 5 Mb, still with
    chunk-relative coordinates through a segment table;
  - `volume`: one index.

| DB | bases | seqs / chunks | index bytes (B/base) | build: pack (blocks) | build: volume | build: chunk |
|---|---|---|---|---|---|---|
| viral | 1.65 M | 40 / 40 | 1.34 MB (0.81) | 0.10 s (1) | 0.10 s | 0.03 s (40) |
| chr21_sub | 0.40 M | 2 / 2 | 0.33 MB (0.81) | 0.02 s | 0.02 s | 0.01 s |
| bact | 19.98 M | 4 / 5 | 16.2 MB (0.81) | 1.1 s (3) | 2.5 s | 0.59 s (5) |
| EDTA | 16.85 M | 8,301 | 14.0 MB (0.83) | 0.57 s (4) | 2.2 s | 0.22 s (8,301) |
| 16S | 40.0 M | 27,618 | 33.4 MB (0.84) | 1.2 s (8) | 5.3 s | not run |

- **Size.** The `.nsq` itself is 0.25 B/base. seed.rs's sorted index is
  8 B/base.
- **Sample rate:** 8 gives 1.19 B/base, 32 gives 0.81, 128 gives 0.72.
- **SA-IS speed:** about 8 Mbp/s per thread (single-index bact).
  - Chunked builds run in parallel: 34 Mbp/s on 4 threads.
  - Extrapolated, nt-scale (~1.5 Tbp) at 4 threads is about 12 h; it is
    embarrassingly parallel per chunk.

**Per-chunk vs one index per volume, seeding (ms):**

| case | volume | pack | chunk | note |
|---|---|---|---|---|
| v_ws11b (viral, 40 seqs) | 32 | 32 | 280 | chunk: 40× the backward searches |
| v_ws7na (4.6 M seeds) | 541 | 535 | 496 | locate-bound |
| b_bn11 (628 k seeds) | 488 | 304 | 279 | 5 Mb indexes locate faster (cache) |
| b_ws7 (900 k seeds) | 591 | 315 | 285 | same |
| b_mb28 (1.1 k seeds) | 34 | 40 | 53 | search-bound: more indexes, more searches |
| e_mb (EDTA, 394 seeds) | 166 | 415 | **303,000** | 8,301 indexes |
| e_bn (EDTA, 805 k seeds) | 642 | 448 | **67,800** | |
| c_bn | 33 | 32 | 50 | |

- **The two costs.** Seeding cost is (number of indexes) × (query words ×
  about 12 LF steps until the interval empties), plus (occurrences ×
  sample/2 LF steps to locate).
- **Locating favours small indexes.** In a 5 Mb index an LF step costs
  about 19 ns; in a 20 Mb one, about 40 ns, from cache misses.
- **Searching favours few indexes.**
- **One index per chunk** is right for long subjects and disastrous for
  databases of many short sequences: 400–1800× slower on EDTA.
- **Packing chunks into ~5 Mb indexes** gets the best of both, keeps
  chunk-relative coordinates through a segment table, and still builds in
  parallel. It is the default.

### Seeding time per case (pack layout, sample 32)

| case | qlen | table | BLAST total ms | seeding | occurrences | seeds |
|---|---|---|---|---|---|---|
| v_ws4 | 121 | SmallNa 4/1 | 688 | 152 ms | 472 k | 834 k |
| v_ws7na | 40,001 | Na 7/1 | 896 | 535 ms | 1.17 M | 4.56 M |
| v_ws8na | 40,001 | Na 8/1 | 767 | 226 ms | 673 k | 1.21 M |
| v_ws11b | 59,807 | MB 10/2 | 617 | 31 ms | 67 k | 49 k |
| v_ws12e | 920,001 | MB 12/1 | 763 | 222 ms | 120 k | 245 k |
| v_mb28b | 59,807 | MB 11/18 | 544 | 28 ms | 31 k | 1.8 k |
| b_bn11 | 40,001 | MB 10/2 | 1,189 | 296 ms | 695 k | 628 k |
| b_ws9 | 4,001 | SmallNa 8/2 | 795 | 295 ms | 757 k | 681 k |
| b_mb28e | 400,001 | MB 12/17 | 646 | 415 ms | 212 k | 13 k |
| s_mb (16S) | 8,381 | SmallNa 8/21 | 1,577 | 380 ms | 1.33 M | 200 k |
| s_bn (16S) | 8,381 | OneByte 8/4 | 8,006 | 2.70 s | 9.57 M | 4.35 M |
| s_ws20 (16S) | 8,381 | SmallNa 8/13 | 2,789 | 902 ms | 3.30 M | 696 k |
| e_bn (EDTA) | 100,001 | MB 10/2 | 1,131 | 440 ms | 862 k | 805 k |
| c_bn | 100,001 | MB 10/2 | 1,336 | 32 ms | 43 k | 114 k |

The other 39 cases each take 1–150 ms. Every case's output is in
`~/rmfast-work/seed-fm-gate/res/<id>.txt`.

### High-copy words: locate cost
- **Locate dominates whenever seeds are many.** Each occurrence costs
  sample/2 LF steps on average:

  | case | sample 8 | sample 32 | sample 128 |
  |---|---|---|---|
  | b_ws7 | 103 ms | 323 ms | 1.22 s |
  | e_bn | 231 ms | 452 ms | 1.27 s |
  | v_ws7na | 327 ms | 527 ms | 1.32 s |
  | s_bn | 1.36 s | 2.74 s | 8.82 s |

  At sample 8 the index is 1.2 B/base and locate stops dominating.
- **Search cost is independent of copy number.** One backward search
  serves all copies, and the high-copy keys (max 11,004 occurrences in
  b_ws7) cost nothing extra to search.
- **Redundant occurrences: the biggest lever.** On a long exact run,
  consecutive word matches `(a, s)`, `(a+1, s+1)`, … map to the same scan
  cell, so occurrences per seed approach `step`:
  - 16S megablast (step 21): 6.6 occurrences per seed;
  - 16S ws 20 (step 13): 4.7;
  - 16S blastn (step 4): 2.2.
  - BLAST pays once per cell. Locating only the first match of each run
    would cut locates by up to `step`×. Ways to do it: skip rows whose
    BWT character continues the match to the left (`q[a−1]`); or a
    bidirectional index; or locate once per maximal exact match and
    enumerate cells arithmetically.
- **Query-side multiplicity is free.** One located occurrence pairs with
  every query offset of its key: v_ws7na has 4.56 M seeds from 1.17 M
  locates.

## Spaced seeds (dc-megablast): FM vs sorted template index
- **Probe:** `spaced_probe` counts all (query window, subject position)
  template matches both ways, and asserts they agree.
- **FM method:** backward search with backtracking (4-way branch at each
  don't-care, pruned on empty intervals).
- **Sorted method:** `(template key, position)` sorted per chunk, plus a
  binary search per distinct query key.

| DB / query | template | FM search | LF steps | sorted lookup | sorted build |
|---|---|---|---|---|---|
| viral / sars2 | 11/16 coding | 586 ms | 34 M | 4.2 ms | 35 ms |
| viral / sars2 | 11/18 coding | 1.7 s | 103 M | 4.5 ms | 35 ms |
| viral / sars2 | 12/21 optimal | 3.3 s | 193 M | 4.3 ms | 35 ms |
| bact / 20 kb | 11/16 coding | 1.8 s | 107 M | 16 ms | 0.5 s |
| bact / 20 kb | 11/18 coding | 5.7 s | 349 M | 16 ms | 0.5 s |
| bact / 20 kb | 12/21 optimal | 12.5 s | 759 M | 16 ms | 0.5 s |

- **FM fill-in is 140–780× slower** than a sorted template index, and it
  grows with the number of don't-care positions on the right of the
  template. Branching happens while intervals are still large.
- **The sorted index costs memory:**
  - 8 B/base per template as built here;
  - 4 B/base plus a 4^w offset table (16–64 MB) as a bucketed array;
  - one per template (six templates in BLAST).
- **Order is trivial for spaced seeds.** They scan at step 1, so BLAST's
  order is `(chunk, s, chain)` straight from the sort. With two
  templates, template 1's chain comes before template 2's.

## Recommendations for the revised database format
1. **Keep the 2-bit sequence as the source of truth.** Use `.nsq`-style
   packing with makeblastdb's random substitutes. It is what BLAST scans
   and extends; the FM text must be exactly these bases.
2. **Contiguous seeds: FM-index per ~5 Mb pack of whole chunks.**
   - Coordinates are chunk-relative through a segment table, chunks
     follow `seqdb::chunks`, and the overlap is stored twice (0.002%
     extra).
   - Build each pack independently and in parallel (SA-IS); memory-map.
   - About 0.8 B/base at sample 32. Sample 8–16 (1.0–1.2 B/base) is
     preferable for seed-heavy work (repeat libraries, small word sizes);
     choose per database.
   - Never one index per short sequence.
3. **Searchable unit = word_size words, not lookup words.** With the order
   key above, the order correction is a sort; no scan emulation is
   needed.
   - Keep seed.rs's extenders: they compute the reported offsets.
   - Keep the one AlignedOneByte tail search.
4. **Locate de-duplication** is the main remaining speed lever: up to
   `step`× fewer locates on conserved data. Do it before tuning sample
   rates.
5. **Spaced seeds need their own structure.** Use a sorted / bucketed
   position array keyed by template bases, one per template in use,
   optional and built on demand. The FM-index should not serve
   dc-megablast.
   - For nt-scale databases this is 4 B/base per template.
   - So keep it per-volume and opt-in, or keep BLAST's scan for
     dc-megablast.
6. **Small databases** (repeat libraries, < ~50 Mb): the FM pack is
   already faster than BLAST's whole run. seed.rs's sorted 16-mer merge
   (8 B/base) remains an option; both are exact by the same order key.

## Reproducing
```
CARGO_TARGET_DIR=~/rmfast-work/build/target-seed-fm nice cargo build -j 4 --release
attic/seed_fm/seed_fm_gate.sh                 # 53 cases; digests cached in ~/rmfast-work/seed-fm-gate/dg
SEED_FM_ARGS="--layout chunk" FILTER='^b_' attic/seed_fm/seed_fm_gate.sh
SEED_FM_NO_TAIL=1 / SEED_FM_GLOBAL_GRID=1    # the ablations above
seed_fm <db> <q.fa> <ws> [digest] [--layout chunk|pack|volume] [--sample N] [--repeat N]
spaced_probe <db> <q.fa> 101101100101101101
```
