# blast-rs documentation

Current documents are at the top and in `spec/`, `research/` and
`parallel_proposals/`. `history/` holds plans and audits that are done or
superseded; their statements describe the code as it was when written.

## Top level

| Document | What it is |
|---|---|
| [plan.md](plan.md) | The blastn generalisation plan: milestones M0–M9, deliberate departures, design rules |
| [decisions.md](decisions.md) | Every user decision and its reason: identical output, warts-and-all, kernel selection, performance mode, open topics |
| [architecture.md](architecture.md) | The module map, layer order, public API, programs and features, and where a search goes |
| [parallel_proposals/](parallel_proposals/README.md) | M9 threading: three proposals, the user's decisions, the DiagHash measurement |
| [plans/output_db.md](plans/output_db.md) | Result databases (Parquet, Arrow IPC, SQLite): research, schema v1, `blastres`, `blast_rs::results`, the Python package; Progress in §8 |

## spec/: how BLAST does it (read before changing the matching stage)

| Document | Stage |
|---|---|
| [blast_internals.md](spec/blast_internals.md) | X-drop loop semantics, with BLAST source lines |
| [seqdb_semantics.md](spec/seqdb_semantics.md) | `-db`, alias files, volumes, OID order, totals |
| [subject_mode.md](spec/subject_mode.md) | `-subject`: the in-memory database |
| [query_layer.md](spec/query_layer.md) | Query reading, masking, batching, splitting |
| [query_split_plan.md](spec/query_split_plan.md) | Query splitting and the chunk merge (D1–D6 open) |
| [scoring_stats.md](spec/scoring_stats.md) | Karlin–Altschul, effective lengths, cutoffs, e-values |
| [seed_order.md](spec/seed_order.md) | The seed order contract for every task |
| [gapped_extension.md](spec/gapped_extension.md) | Preliminary gapped stage: DP and greedy |
| [traceback_output.md](spec/traceback_output.md) | Traceback, hit saving, output |
| [mask_ultra_windowmasker.md](spec/mask_ultra_windowmasker.md) | ULTRA and WindowMasker masking |
| [alignment_formats.md](spec/alignment_formats.md) | CIGAR, PAF, SAM conversion (`alnconvert`) |

## research/: investigations and findings

| Document | Topic |
|---|---|
| [research.md](research/research.md) | Early research directions |
| [lowcomplexity_research.md](research/lowcomplexity_research.md) | DUST and the other low-complexity maskers |
| [masking_accuracy_research.md](research/masking_accuracy_research.md) | Masking accuracy |
| [grlbwt_research.md](research/grlbwt_research.md) | grlBWT and FM-index options (lead for the FM revisit) |
| [blast_threading_research.md](research/blast_threading_research.md) | How BLAST threads, measured |
| [seed_fm_findings.md](research/seed_fm_findings.md) | The FM-index seeder (now in `attic/seed_fm/`) |
| [seed_scan_findings.md](research/seed_scan_findings.md) | The scan seeder (the one in use) |

## history/: done or superseded

[PLAN.md](history/PLAN.md) (the original rmblastn plan), [design.md](history/design.md),
[profile.md](history/profile.md), [performance_mode.md](history/performance_mode.md),
[ungapped_plan.md](history/ungapped_plan.md), [dust_compat_plan.md](history/dust_compat_plan.md),
[completion_audit.md](history/completion_audit.md), [architecture_audit.md](history/architecture_audit.md),
[db_filters_plan.md](history/db_filters_plan.md), [tabular_plan.md](history/tabular_plan.md), [reorg_moves.md](history/reorg_moves.md) (the reorganisation, done 2026-11-12)
(still the reference for warts W1–W4).
