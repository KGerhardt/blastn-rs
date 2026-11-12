# Seeding track A: BLAST's own scan, ported (findings, 2026-11-09)

Track A of the two seeding experiments (track B: an FM-index seeder). Goal:
the word hits BLAST 2.17 blastn passes to its diagonal routine, in BLAST's
order, for every blastn task, by porting BLAST's own algorithm: a query
lookup table, an ordered scan of each subject, and the extenders.

Branch `seed-scan`. Code: `src/scan.rs` (the port), `src/bin/seedscan.rs`
(a blastn command line in, the digest's seed columns out),
`Query::from_seqs_strands` in `src/query.rs` (`-strand` layout), and the
`seed.rs` extenders and helpers made public (unchanged). Gate:
`tests/blastn/seed_scan_gate.py`.

## Result
**Every case identical, first time, for the whole of phase 1 and phase 2.**
The first full run of the phase-1 cases (55) matched on seed count and
order hash for every (batch, OID) line. The discontiguous cases (24) and
the masking / strand cases added after them (33) also matched on their
first runs. The final gate has 115 cases, all identical:

| group | cases | covers |
|---|---|---|
| contiguous, unmasked | 55 | all 38 contiguous rows of seed_order.md's reachable table (table kind, lut, stride, scanner, extender), incl. Na fallback by approx, by max_q_off (8000 one-base queries) and by SmallNa overflow; ambiguous query bases (IUPAC codes and N runs, which SmallNa extenders read as G); multi-query batches; several `-subject` sequences; subjects of length 1–40 (shorter than lut / ws); subjects over 5 Mb from a database and from `-subject` (2 chunks, overlap scanned twice) |
| discontiguous | 24 | weights 11 and 12 × lengths 16/18/21 × coding / optimal / coding_and_optimal (all 12 templates, all 6 pairs); the four scanners (`_11_18_1`, `_11_21_1`, `_1`, `TwoTemplates_1`); dc-megablast and `-task megablast -template_*`; chunks; short subjects |
| masking and strand | 33 | query lower-case masks as lookup segments (fully masked context, masks at either end, segments shorter than ws) for SmallNa, Na-fb, MB 10/11, megablast, dc-megablast with one and two templates; `-strand plus` / `minus` with every table kind and multi-query batches (checks the `qlen` of the empty-context layout too); `-subject -lcase_masking` subject soft masking for every table kind incl. discontiguous, and across a chunk boundary of a masked 6.26 Mb subject |
| scale | 3 | NCBI 16S database (27,618 subjects): blastn, megablast, dc-megablast |

Coverage check in the gate: 44 of 44 expected (table, lut, step, scanner,
extender) combinations seen (38 contiguous + 6 discontiguous). The gate
reports which scanner and extender BLAST *chooses*; with a masked subject
BLAST then swaps in the generic scanner and extender, and those runs pass
too.

How the gate runs: blastn.digest with `-num_threads 1`, `-out /dev/null`
and `BATCH_SIZE=100000000`, so the query file is one batch. seedscan reads
the same command line through blast-rs's front end
(`frontend::resolve`), so task defaults, `-word_size` and `-template_*`
resolve as in blastn. Lines compared: `batch qlen oid seeds seed_hash`.

## How the port works (src/scan.rs)
- **Lookup segments:** `BLAST_ComplementMaskLocations` from per-query masks
  (plus-strand coordinates, applied to both strands; the minus list is
  reversed and mirrored). A fully masked context gives the inverted
  segment `[e+1, e]`, which still counts −1 in approx.
- **Table choice:** `seed::choose_lookup` on the segments' approx and
  max_q_off. Then the SmallNa overflow count (`2 + Σ(n+1)`) over the words
  actually added, and `BlastChooseNaExtend`.
- **Words:**
  - contiguous: every unambiguous lut-window in a segment at least `ws`
    long;
  - discontiguous: every unambiguous template window (don't-care positions
    included), keyed by the used bases left to right.
- **Table layout:** CSR over all 4^lut codes. SmallNa / Na chains run in
  ascending q_off, MB chains descending (newest first). An exact
  one-bit-per-code PV bitset sits in front, so most probes stay in cache.
- **Scan:** per chunk (`seqdb::chunks`), per scan range:
  - unmasked: `0 … len − w`;
  - masked: `left + (ws − lut) … right − lut`, with `s_range = right` and
    the generic extenders (SmallNa → `s_BlastSmallNaExtend`, else
    `s_BlastNaExtend`; Direct stays Direct).
  
  Contiguous scans read the lut-word at each stride position from 4
  packed bytes. Discontiguous scans keep BLAST's rolling accumulator and
  compute the key with `ComputeDiscontiguousIndex`'s mask/shift runs,
  derived from the template strings (unit-tested against plain
  concatenation). With two templates, template 1's chain comes before
  template 2's at each position.
- **Extenders:** seed.rs's, unchanged (already proven on 670 rmblastn
  calls); `s_range` is passed explicitly.

No sorting and no order correction: hits come out in scan order by
construction.

## Discrepancies found and their causes
None in the seed digest. Problems on the way, all in the harness or in
speed:
1. **Gate typo:** `-template_type both` is not a blastn value; the value is
   `coding_and_optimal`. blast-rs's front end refuses `both` as BLAST does
   (`args.rs` value set), so seedscan refused it too.
2. **Weak cases:** two megablast lower-case cases first hit no seeds,
   because the query slice wasn't in chr21_sub. They were moved to the
   regions the database holds (chr21_1p2M offsets 300,000 and 900,000).
3. **Speed:** the first discontiguous scan built each key from 11–12
   `base_at` calls (2.6 s for 20 Mb × two templates); the rolling
   accumulator fixed that. Without the PV bitset, contiguous scans were
   bound by cache misses on the 16–64 MB CSR heads (963 ms → 174 ms on the
   same case).

## Corrections and additions to seed_order.md (applied in this branch)
- **Na-fb for ws 11 and ws ≥ 13 is reachable only through
  `max_q_off ≥ 32768`.** With approx < 12000 (or < 8500), the overflow
  bound `2 + Σ(n+1) ≤ 2 + 2·approx` can't reach 32768. The gate gets
  there with 8000 one-base queries in one batch. The overflow fallback
  does occur for ws 7–8 (a 1 kb unit × 16, approx 31,998 → Na 8/1).
- **ws 9 MB 9/1 scans with MB_Any:** `s_MBChooseScanSubject` lacks an
  `else`, so `_9_1` is never used. The table already said MB_Any; now the
  reason is written down.
- **The seed digest is upstream of `s_TypeOfWord`.** It cannot see
  `masked_locations`; the extension digest can.
- **The digest writes one line per word-finder call**, so a chunked
  subject's second chunk (same OID) starts a new digest "batch" and repeats
  the `P`/`M` lines. Any comparison has to number batches the same way
  (seedscan does).
- **The discontiguous "no segment-length test" never matters:** a segment
  that holds a 16–21 base template window is longer than ws (11–12).
- A "Verified by the seed scan port" section lists what is now proven.

## Timing
blastn.digest's wall time for the whole search (single thread; about 0.5 s
of every run is start-up) against seedscan's seeding time (table build +
scan, which includes the extenders). The BLAST binary has no symbols, so
its seeding share can't be profiled out. These are totals, not like for
like.

| case | query → target | seeds | BLAST total (s) | ours build + scan (s) |
|---|---|---|---|---|
| ws11 (blastn default, SmallNa 8/4) | 3 kb → viral 1.6 Mb | 3,617 | 0.56 | 0.003 |
| ws8 (SmallNa 8/1) | 8 kb → viral | 498,471 | 0.59 | 0.013 |
| ws11_mb11 (MB 11/1) | 100 kb → bact 20 Mb | 2.02 M | 0.86 | 0.024 + 0.132 |
| ws12_mb12 (MB 12/1) | 460 kb → bact | 2.92 M | 1.19 | 0.104 + 0.285 |
| mb28_11 (megablast, MB 11/18) | 30 kb → bact | 1,732 | 0.57 | 0.026 |
| mb28_12 (megablast, MB 12/17) | 160 kb → bact | 10,599 | 0.65 | 0.078 + 0.017 |
| dc_default (11/18 coding) | 5 kb → bact | 66,522 | 0.63 | 0.017 + 0.098 |
| dc 12/18 two templates | 6 kb → viral | 16,352 | 0.58 | 0.132 + 0.025 |
| db16S_bn | 4.2 kb → 16S (27,618 seqs) | 4.35 M | 8.05 | 0.17–0.32 |
| db16S_mb | same | 0.20 M | 1.54 | 0.17 |
| db16S_dc | same | 10.4 M | 7.44 | 0.60 |
| all 112 non-16S cases | | | 74.1 total | 4.8 total |

Observations:
- **The scan is linear in the database length over the stride**, plus one
  extender call per lookup hit. It does not depend on the hits, except
  through the extenders.
  - megablast's stride 17–21 makes 20 Mb cost about 7–25 ms;
  - stride 1 (dc-megablast, ws ≤ 8) costs about 5 ns per position per
    template.
- **Table build dominates for lut 12 and for two discontiguous
  templates:** dense CSR heads of 4^12 × 4 bytes = 64 MB per table, plus
  the prefix sum, about 50–65 ms each. BLAST pays `calloc` for the same
  size but touches only the cells it uses. A sparse layout would fix this
  for small queries: sorted words plus the PV bitset with a rank index, or
  a hash. That is the cheapest remaining speed-up.
- Memory: 4^lut × 4 bytes of heads per table (4 MB at lut 10, 64 MB at lut
  12), 4 bytes per query word, and 4^lut/8 bytes of PV.
- **No threads yet.** Per-subject scans are independent and the order is
  per subject, so OID-range parallelism with an ordered merge is direct for
  seeding. The DiagHash history issue (seed_order.md §6) lives downstream,
  in the diagonal stage.

## What remains
1. **DUST** (M2): `lookup_segments` already takes per-query masks;
   symdust's intervals (merged with lower case, `fMerge_All`, then
   `BlastSeqLocCombine`) feed straight in. Spec in query_layer.md §3.1–3.2,
   oracle `-outfmt 11`. Not done here.
2. **`-soft_masking false`:** N written over masked query bases. That
   changes the table (words with N drop out, already handled by the
   ambiguity rule) and the extenders' compressed query (N reads as G). It
   needs the masked copy of the query buffer; small.
3. **`-query_loc`:** restrict and shift the masks, and the context lengths.
4. **Query batching and query splitting:**
   - batching: several batches, with batch sizes that depend on saved
     ungapped extensions, so the extension stage has to exist first;
   - splitting: queries over 1 Mb (blastn) or 5 Mb (megablast,
     dc-megablast) get per-chunk tables. Each chunk is just another
     `Lookup`; the work is in the chunk/context/mask mapping
     (query_layer.md §5).
5. **Database masking** (`-db_soft_mask` / `-db_hard_mask`): the scan side
   is done, since the `ranges` path is the one `-subject -lcase_masking`
   exercises. It still needs the mask data read per OID and the front end
   to stop refusing the options.
6. **Downstream of seeding** (not this stage's digest): `s_TypeOfWord`
   with real masks, two-hit diagonal logic (dc-megablast window 40), the
   ungapped extension on reward/penalty matrices. Gate: the `exts` /
   `ext_hash` columns of the same digest lines.
7. **Speed:** a sparse table for small queries (above); a rolling word
   instead of a 4-byte reload in the contiguous scan; threads per OID
   range.

## Notes for comparing with track B
- **The order contract holds by construction here.** Track B's order
  correction should agree with seedscan line for line. seedscan can serve
  as a fast, BLAST-free oracle for any case in this scope: 4.8 s for 112
  cases against 74 s for blastn.digest.
- **Cost model:**
  - Track A: about `len(db)/step` probes per query batch, plus the
    extender calls, plus a table of up to 64 MB per lut-12 table.
  - An index-based seeder pays per query word and per occurrence instead,
    so it wins for small queries against large databases. It needs the
    same extender calls, and it must reproduce scan positions (the stride
    grid per range, the doubled chunk overlaps, the masked-range starts at
    `left + ws − lut`).
