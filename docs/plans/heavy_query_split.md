# Heavy single queries: a prelim split across subject chunks (NOTE, known solution, not scheduled)

Status: parked (user, 2026-11-18). A tail-solving fallback only, never the
primary parallel axis: partitions (parts of queries) stay king. Come back to it
only if real workloads need it.

## The case

Anvil w10 (10k gator HiFi reads vs the gator genome, megablast,
`-max_target_seqs 5 -max_hsps 5`) idled 45% of T x wall at T=64. All of the idle
time was a tail: parts in flight = T until the last heavy parts
(`anvil/part_timeline.py`). The heaviest part held read SRR30180804.231877
(24.5 kb), a centromeric tandem satellite (~20 bp unit, higher-order spacing
61/81 bp; 9% distinct 12-mers vs 99% for a typical read). Alone, on 1 thread,
it ran for more than 264 s, against 1-4 s for its neighbours.

- DUST masks 5% of it (a 64 bp triplet window can't see a 20 bp unit in time);
  longdust masks 99.9% (one interval). So `-mask-algo dust,longdust` already
  removes it, outside stock-identical mode.
- The genome has 81 unplaced contigs (100-170 kb, in the 179 contigs under
  20 Mb) that are nearly pure satellite. The read's cost is **prelim** on those
  contigs, not traceback.

## The measurement (`~/rmfast-work/w10split`, laptop, 1 thread per search, `-dbsize` = whole genome)

| target | prelim | traceback | largest piece |
|---|---|---|---|
| 16 chromosome dbs (36-487 Mb) | 97 s total | 106 s* | 51 s |
| small contigs as 1 db (15.7 Mb) | 288 s | 9 s | 298 s |
| small contigs as 16 base-balanced dbs | 317 s (+10%) | 295 s* | 85 s |

\* inflated by the experiment: each separate db applies its own
`-max_target_seqs 5`, so it traces up to 5 subjects per db instead of 5 in
total.

## The known solution

For one query whose prelim is heavy, split prelim across subject chunks
(base-balanced, the same rule for every input; no satellite detection), run
the pieces on threads that would otherwise idle, merge the pieces' prelim HSP
lists, then apply the global hit list (`-max_target_seqs`) before traceback, so
traceback stays at the global top N (~9 s for this read) and output stays
identical to stock. Expected for this read: about the largest prelim piece
(~35 s) + traceback (~10 s), so ~45-50 s instead of ~550 s on one thread, for
~10% more prelim work.

Open when it comes back: the merge must reproduce BLAST's prelim hit-list
order and ties exactly (identity first); how a part offers its subject chunks
to idle threads without becoming a tail-balancing scheduler
(memory: no tail chasing; caller-local).

## Testing set

The read is excluded from the Anvil threads tests: `bench/datasets/exclude_reads.tsv`
→ `q/gator_hifi.10k.nosat.fa` = workload **w11** (w10 retired; its runs.tsv rows
are history). w10i (first 100 reads) does not contain the read and is unchanged.
