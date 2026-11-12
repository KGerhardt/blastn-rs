# DiagHash speculation: measured (2026-11-12)

Decision 4 in README.md: settle how speculative units are validated on the
diagonal hash (queries over 8,000 bases: every RepeatMasker call, most
megablast batches) before the reorganisation.

## Method

`BLAST_RS_HASHSTAT=<unit bases>` (engine `hashstat` module; 0 = one unit per
subject chunk) runs a shadow word finder next to the real one. At each unit
start the shadow's hash is reset to the speculative model: every bucket an
unlimited supply of stale cells left by earlier units, taken in order, never
a push. Both see every seed; per unit (consecutive subject chunks):

- **count rule fails**: some bucket took more old cells than the real chain
  held (blastn_plan.md M9 per-bucket leftover-cell counts);
- **raw reads differ**: any hash lookup returned different raw values;
- **results differ**: the unit's ungapped extensions differ (a recompute is
  really needed: ground truth).

Only units after the first of a setup count (the first starts from a known
empty table and never speculates). Output is unchanged with the counters on.

## Results (later units)

| Workload | Unit | Units | Count rule fails | Raw reads differ | Results differ |
|---|---|---|---|---|---|
| RM alu_chr21_1M (216 calls) | chunk | 44,788 | 23.7% | 83% | 0.27% |
| | 100 kb | 360 | 88% | 99% | 0.6% |
| RM contigs_chr21_400x5k (324) | chunk | 136,786 | 25.4% | 79% | 0.23% |
| | 100 kb | 1,080 | 85% | 99.7% | 1.0% |
| RM gator_slice (106) | chunk | 448,640 | 4.1% | 91% | 0.01% |
| | 100 kb | 8,910 | 47% | 100% | 0.4% |
| | 1 Mb | 864 | 82% | 100% | 2.3% |
| megablast gator_200k vs edta | chunk | 8,300 | 1.0% | 0.01% | 0 |
| blastn corona vs viral | chunk | 78 | 19% | 65% | 0 |
| dc-megablast viral_q vs viral | chunk | 78 | 59% | 78% | 0 |
| blastn chr21_1p2M vs edta | chunk | 8,300 | 6.0% | 46% | 0.01% |
| | 100 kb | 165 | 75% | 100% | 0 |
| megablast reads_long vs bact | any | 8 | 25% | 0 | 0 |

## Conclusions

1. **The per-bucket count rule is unusable**: it rejects 4–25% of per-chunk
   units and 47–100% of 100 kb–1 Mb units, against a real need of 0–2.3%.
2. **Replay must compare decisions, not raw values.** An old cell from an
   earlier subject often shares a diagonal key with a new lookup and returns
   different raw values while every decision is the same as a miss (stale
   cell ≡ miss). A replay comparing raw results fails on 46–100%.
3. **Speculation is viable**: units whose results change are rare
   (0–0.3% per chunk, 0.4–2.3% for 100 kb–1 Mb units), measured with the
   simplest speculative model (no own-cell pushes). The serial-hash fallback
   (decision 2) should rarely trigger; larger units raise the rate, so unit
   size trades scheduling overhead against recompute.
4. Next for M9: the decision-level replay validator (subject_axis.md §2.2
   with "stale ≡ miss" made explicit), measured against these rates; the
   counters stay as the regression check.
