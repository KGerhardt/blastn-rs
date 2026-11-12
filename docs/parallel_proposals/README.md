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
