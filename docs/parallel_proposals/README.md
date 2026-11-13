# M9 threading proposals

Three independent designs (agent-written, 2026-11-12): `subject_axis.md`,
`query_region_axis.md`, `pipeline_taskgraph.md`. To be merged into one plan.

## Decisions (user, 2026-11-12)

1. `rmblastn::call` gets an optional variant that takes the caller's thread
   pool (MaskerAide's idle workers help inside calls without oversubscribing;
   with every core busy a call still costs one thread). `call` is unchanged.
2. DiagHash fallback, if speculative subjects often need recomputing:
   parallel scan, serial hash step in subject order, everything after it
   parallel. Exact, no wasted work.
3. Perf-mode memory fix (footprint ledger vs dev/optimistic-groups vs
   dev/speculative-footprints): decided after measuring memory and rerun
   rates on whole chromosomes in M9.
4. The single-thread measurement that settles the DiagHash validation
   scheme (per-bucket leftover-cell counts vs read-log replay: how often
   each would force a recompute, on RepeatMasker, 16S and megablast
   workloads) happens now, before the reorganisation.

## Decision (user, 2026-11-13): no hash speculation

"Realistically the parallelism in real tasks is still going to likely be
per-query, even on long queries." A diagonal-hash setup's preliminary stage
runs on one thread in subject order; there is no speculation, op log,
count validation or replay (removed in the commit after 38d4e0d), and the
fallback of decision 2 is not built either. Parallelism comes from calls
(`rmblastn::call_many`, `call_in`), queries, and the stages that need no
validation (array/exact units, traceback groups, formatting, masks). The
default-mode multi-batch blastn chain stays serial at the preliminary
stage: a small tail, addressed by single-thread speed. hash_measurement.md,
replay_cost.md and the hash parts of scheduling.md and unit_sizing.md are
kept as history.
