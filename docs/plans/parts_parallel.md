# In-memory query parts: blast-rs's general parallel mode (design, 2026-11-14)

User decision (2026-11-13): "In-mem by parts is clearly the general mode for
parallelism." Users split the query file into P parts and run P one-thread
processes against a database built once; blast-rs threading becomes the
in-memory version of that, and better: one process, one database mapping,
one masking pass, output streamed in order, no rescans where the database
dominates, and output that does not depend on P or the thread count.

Status: design only. Code citations at 8ff8fa7.

## 0. Summary

| Item | Decision proposed |
|---|---|
| What a part is | a contiguous run of queries searched together (its own lookup table per seed class, committed together): the in-memory counterpart of a part file. Under per-query semantics a part is only scheduling: it never changes output |
| Default-mode semantics | **per-query = stock with each query alone**: a query's result depends on that query, the database and the options only. Exact per-query diagonal state, seed parameters from the query alone, long queries split on their own. Parts and threads are then pure scheduling, and the stock reference is "each query alone" (= stock partitioned at P = N) |
| `-warts-and-all` | BLAST's whole-file serial batches, as today (identity gate vs stock whole file T=1) |
| Work item | (part g, subject unit u). Subject units are exact under per-query diagonals (as array mode already is, plan.md M9 T0) |
| Axis choice | G = ⌈window·T / U_max⌉ parts (U_max = subject units the database cuts into at the existing minimum unit size); G = 1 when the database alone gives enough units (no rescans). No fitted constants |
| Output | parts committed in query order through `seq::sched::caller_first` (exists) |
| Memory | tables per (part, seed class), built when a part starts, dropped when it commits; at most `window` parts in flight; table bytes counted against 2 GB/thread |
| rmblastn::call | API unchanged. Per-query semantics on RepeatMasker's calls: perf mode (the same semantics) is identical on 646/646 captured calls. 1 thread per call stays the serial loop; the only new cost is the exact-diagonal lookup per hit (measured in step 1) |
| M9 machinery | kept: `caller_first`, `fill`, `seq::pool`, `Threads`, `run_unit`/`commit`, `units`, wave bytes, chaos, `call_in`/`call_many`. Deleted: nothing new (hash speculation is already gone); the default-mode serial mixer chain goes, it stays in warts mode |

## 1. Identity semantics

### 1.1 What a partition changes (BLAST's couplings, plan.md "Where BLAST couples queries")

| # | Coupling | Changes with partitioning? | Held fixed for free in memory? | Proposed default | Warts mode |
|---|---|---|---|---|---|
| C1 | Batch boundaries (`BatchSizeMixer`, `query/batch.rs`): batch k+1's size from batch k's saved extensions | yes: each part restarts the chain, and the first size (≥ 5000 bases) cuts differently | no: the chain is result-dependent and serial | irrelevant once C2–C6 are per query: boundaries become scheduling | BLAST's chain, serial |
| C2 | Seed parameters per batch: table type (SmallNa/Na/Mb), `lut`, scan step, extender, `masked_locations` check (`seed::choose_lookup(word_size, approx, max_q_off)`, `approx` = unmasked bases of the batch, `seed/scan.rs:226`) | yes (approx and max_q_off are batch sums) | **yes**: the parameters are an input to the table build, so any rule that does not look at the part works; the physical table may be shared, the semantics (which (q_off, s_off) a probe reports, the extender, the re-check) may not | each query's own (`choose_lookup` on its own `approx`, `max_q_off`); queries with equal parameters share one physical table (a "seed class"), whose probes report per query exactly what its own table would, in the same order. Fallback rule if that is too slow (step 3): BLAST's choice for a batch of min(total query bases, mixer maximum) | per BLAST batch |
| C3 | Diagonal container: array (concatenated length ≤ 8000) with aliasing modulo a power of two sized by the batch, or DiagHash | yes (8000 threshold and array size are batch properties) | no (the container is the semantics) | exact per-query state (`Diags2::Exact`, keyed per query) | BLAST's containers |
| C4 | DiagHash stale-cell reuse across subjects (seed_order.md §6) | yes (cell layout depends on everything scanned before) | no | gone with C3 | serial subject order (the reason hash setups run on one thread today) |
| C5 | Two-hit pairing across a context boundary: diagonals are in batch-concatenated coordinates, so a hit in query A's last `window` bases can pair with query B's first hit | yes | no | per-query keys (query id, diagonal in the query's own concatenation): A and B never share a diagonal. Plus/minus of one query still do, as BLAST does for a query alone | BLAST's |
| C6 | Query splitting: `plan_chunks` cuts the batch's concatenation, so a long query's chunks shift with the short queries before it in its batch | yes | partly | split each long query on its own (`plan_chunks` on its own length; = BLAST's chunks for that query alone). Chunking itself stays BLAST's (decisions.md 2026-11-11) | BLAST's |
| C7 | Prelim gapped stage per subject over all queries' initial HSPs (score sort, containment) | no if the sort's per-query projection is a total order (containment is per context, `extend/gapped/tree.rs:is_contained`) | yes | proof obligation P2 (§4 step 1). Likely holds: `gapped::compare_init` orders by score, s_start, length, q_start (a query's offsets all shift by the same base) and `sort_by` is stable; greedy's per-subject handling still to check | — |
| C8 | Hit lists, culling, best-hit, statistics | no (per query, total order) | — | — | — |

With C2–C6 per query (C2 alternatively per run), a query's output no longer depends on
which other queries share its part, so G, part boundaries, unit cuts and
T are all invisible. That is what makes parts "the general mode" instead
of a user-visible knob.

### 1.2 Evidence hunt (stock blastn 2.17.0, 2026-11-14)

Script and raw output: scratchpad `hunt/` (`hunt.py`, `mkq.py`,
`hunt.tsv`). Each case: stock T=1 on the whole file vs contiguous parts
balanced by bases (P = 4, 16, 64) vs every query alone (P = N); cells are
differing output lines / queries with a difference, against the whole-file
run. Cases were built to trigger the couplings: repetitive TE queries under
megablast and blastn (C2–C4), 40/100-base fragments of TE consensuses cut
with a one-base gap so consecutive queries share their parent's diagonals
across the context boundary under `-strand plus` (C5), batches over and
under 8000 bases (C3: P = 64 and alone are array batches where the whole
file is a hash batch).

| Case | Task | Queries | Database | Rows (whole) | P=4 | P=16 | P=64 | alone |
|---|---|---|---|---|---|---|---|---|
| frag40-short-plus | blastn-short, `-strand plus` | 1038 × 40 b fragments | EDTA lib (17 Mb) | 578,452 | 0/0 | 0/0 | 0/0 | 0/0 |
| frag100-bn-plus | blastn, plus | 418 × 100 b fragments | EDTA lib | 4,228 | 0/0 | 0/0 | 0/0 | 0/0 |
| frag100-bn-both | blastn | 418 × 100 b fragments | EDTA lib | 8,123 | 0/0 | 0/0 | 0/0 | 0/0 |
| frag100-mb-plus | megablast, plus | 418 × 100 b fragments | EDTA lib | 434 | 0/0 | 0/0 | 0/0 | 0/0 |
| frag100-dc-plus | dc-megablast, plus | 418 × 100 b fragments | EDTA lib | 577 | 0/0 | 0/0 | 0/0 | **37/2** |
| te-bn-edta | blastn | 400 EDTA TEs (812 kb) | EDTA lib | 52,472 | 0/0 | 0/0 | 0/0 | 0/0 |
| 16S-mb | megablast | 32 16S (46 kb) | 16S db (39 Mb) | 16,270 | 0/0 | 0/0 | – | 0/0 |
| te-mb-zfsub | megablast | 400 EDTA TEs | zf subset (190 Mb) | 10 | 0/0 | 0/0 | 0/0 | 0/0 |
| reads-mb-zfsub | megablast | 300 × 250 b simulated reads, 5% subst. | zf subset | 74,300 | 0/0 | 0/0 | 0/0 | 0/0 |
| reads-bn-zfsub | blastn | the same reads | zf subset | 140,280 | 0/0 | 0/0 | 0/0 | 0/0 |
| te-dc-zf | dc-megablast | 52 TEs (107 kb, part/qte160.fa) | zebra finch genome (whole `zf` db) | 494 | 0/0 | 0/0 | – | 0/0 |

blast-rs at 8ff8fa7 (T=1) on five of these (frag100-dc-plus,
frag100-mb-plus, te-bn-edta, 16S-mb, reads-mb-zfsub): default and
`-warts-and-all` equal stock whole on all five; **`-perf-mode` (one query
per batch, exact diagonals) equals stock alone on all five**, including
the 37 lines where stock alone differs from stock whole.

Reading: the couplings are real but practically invisible on natural
inputs: 0 differing lines in 10 of 11 cases at every P, including all-alone
runs (where every query gets a different table type, `lut`, container and
array size than in the whole file, so C1–C5 all change at once). The one
hit is the construct built for C5: two 100-base fragments of one TE
under dc-megablast (two-hit, window 40) gain 35 and 2 genuine hits
(e-values to 3e-14) in the whole file by pairing their first seed with the
previous fragment's last one on the shared diagonal; alone they need two
seeds of their own. Partitions (P ≤ 64) never cut at those two places.
So: per-query semantics changes output only where a query borrows a seed
from its neighbour, and it is reproducible with stock (each query alone),
which blast-rs perf mode already matches.

### 1.3 Modes

| Mode | Output equals | Invariant to | Gate |
|---|---|---|---|
| default | stock on each query alone (P = N). Exact diagonals instead of the containers inside one query: perf mode already does this and matched stock alone on every hunt case and on 646/646 RepeatMasker calls | T, parts, unit sizes | self-consistency at every (T, G, unit size); identity vs stock alone on sampled queries; differences vs stock whole T=1 counted as wart effects (anvil_tests.md §0) |
| `-warts-and-all` | stock whole file T=1 | T | byte identity vs stock (as today) |
| `-perf-mode` | default without query splitting (C6 off); becomes "default + no split" | T | as today |

The default-mode change is a wart decision for the user (§6 Q1):
decisions.md says algorithmic choices stay BLAST's by default, and C1–C6
are BLAST's design; the case for calling them defects is that a query's
hits depend on unrelated queries in the same file (and, in stock, on
`-num_threads`).

## 2. Database-heavy inputs: sharing the subject pass

The four-way test's loss (te-dc-zf: stock P=8 18.4 s vs its 8 threads
4.6 s; blast-rs P=8 252.9 CPU-s vs 29.1 at T=1) is the cost of every part
rescanning the genome. In memory the scan is shared instead:

| Shape | How | Cost | When |
|---|---|---|---|
| Subject axis (G = 1) | one table per seed class over all queries; subject units (`prelim::units`) run in parallel through the existing array/exact path of `run_setup` (`caller_first` + `run_unit` + in-order `commit`) | database scanned once; table larger (more misses per probe) | U_max ≥ window·T |
| Query axis (G parts) | each part its own table, scanning every subject | (G − 1) extra database scans | small databases (few units) with many queries |
| Hybrid (G × U) | parts × subject units, committed per part in unit order | in between | the scheduler's general case |

Why the subject axis is exact in default mode: with exact diagonals the
word finder clears its state per subject (`subject_done_len`) and a unit
starts from `reset_unit`; nothing crosses a unit (the M9 T0 argument for
array/exact). Only `hash_mode()` setups run serially today
(`engine/prelim.rs` run_setup: `units(tgt, oids, if hash { 1 } ...)`);
under per-query exact state no default-mode setup is a hash setup.

"One table with per-part diagonal state" is the G = 1 row: the table is
shared, the diagonal state is per query, so a part is only a commit order.

**Axis rule (input properties, then in-run measurement):**
1. U_max = ⌈database bases / MIN_UNIT_BASES⌉ (the existing 256 kb floor,
   which keeps SIMD waves full; `prelim.rs`).
2. G = max(1, ⌈window·T / U_max⌉), window = the scheduler's existing
   look-ahead factor (4). Parts balanced by unmasked bases, contiguous.
3. Memory cap: G·(table bytes) + T·(per-thread scratch) ≤ 2 GB·T; if not,
   raise G's part count but keep at most `window` parts in flight (tables
   are built when a part starts and dropped when it commits).
4. Measurement (optional, after 1–3 work): the first part's units record
   scan time vs hit time per subject base (the existing timing slots);
   if the scan share is small (hits dominate: query-heavy), extra parts
   cost little and G may grow up to T to shorten the commit chain; if it
   is large, G stays at the minimum. The rule compares two measured times,
   no constant.

## 3. Partitioning rule and interactions

| Topic | Rule |
|---|---|
| Balance | contiguous records, balanced by unmasked bases (the masks are computed once per record before parting: `query_layer::stored_masks`, already parallel). Measured-work balancing is not needed: units inside a part absorb imbalance, and the user rejects tail balancing (no-tail-chasing) |
| Output order | parts are items of `caller_first`; the caller commits part k after k−1 and hands its hit lists to the sink (`engine::run_on_inner` fixed-boundary branch, already used by `-perf-mode` and `$BATCH_SIZE`) |
| Memory | lookup table per part in flight (Mb lut 12: 64 MB backbone + PV; lut 11: 16 MB); shared database mapping; per-thread unpacked-chunk bound (`wave_bytes`, 4 MB) unchanged. Disk partitioning holds P full processes (four-way: blast-rs P=8 peak PSS 1013 MB vs 715 MB at T=1 on te-mb-zf) |
| Long queries | split on their own (C6); a split query is its own part; its chunk setups already run in parallel and merge in chunk order (`search_batch`, `stream_merge`) |
| Batch-size mixer | default mode: not used (batching is scheduling; parts replace batches). Warts mode: unchanged, serial |
| Perf mode | = default without splitting; its one-query batches become ordinary parts (G = N), so it inherits subject units and the axis rule instead of always rescanning per query |
| `rmblastn::call` / `call_hits` | unchanged API. A call's query (RepeatMasker: ≤ 60 kb fragments) is usually one part; at 1 thread (MaskerAide's pool, every worker busy) `caller_first` runs the serial loop: no new threads, no speculation |
| `call_many` / `call_in` | unchanged: new calls first, idle workers help inside calls through subject units (now also for what used to be hash setups) |
| Digest observer | runs the serial order (G = 1, units in order), as today |

## 4. Implementation plan

Each step: lib tests, randomized tests of the changed code against its
reference, old vs new binary on the inputs the step touches, and the
646 rmblastn replays where rmblastn is reached (assess_agent.sh). No e2e.

| # | Step | Localized check |
|---|---|---|
| 1 | Per-query exact diagonal key in `WordFinder` (query id + diagonal in the query's own concatenation; a per-offset query index array); default mode uses `Diags2::Exact`, warts mode keeps array/hash. Prove P2 (C7): the per-query projection of the prelim score sort and greedy merge order is independent of other queries' HSPs (or make it so) | blast-rs default vs `-perf-mode` on single-query inputs: identical; default vs stock alone (hunt cases): diff counts reported; replays (single-query calls must stay identical); 1-thread timing of the replays and te-bn-edta default before/after (the exact-diagonal hash per hit) |
| 2 | Hash setups disappear from default mode, so `run_setup` takes the parallel unit path for every default-mode setup | unit-size grid (`BLAST_RS_UNIT_BASES`) and chaos schedule at 1 thread: identical; threads 1/4/8 identical; wall at T=8 on te-dc-zf and te-mb-zf (the cases where threads gave nothing) |
| 3 | Per-query seed parameters (C2): `SeedParams` per query from its own `approx`/`max_q_off`; queries grouped into seed classes; one physical table per (part, class); a table type that BLAST would switch for size (SmallNa → Na at 32768 offsets) keeps its probe semantics | identical to `-perf-mode` on unsplit inputs; per-class probe lists equal the per-query tables' (randomized test); 1-thread wall on te-mb-zf (8301 TEs, many short ones in the lut-8 class) vs the run rule: if the class tables lose clearly, fall back to the run rule (Q2) |
| 4 | Parts replace batches in default mode: boundaries from the axis rule, `caller_first` over parts (reuse the fixed-boundary branch of `run_on_inner`), per-query splitting (C6) | identical across G ∈ {1, 2, 7, N} and T ∈ {1, 4, 8}; split cases (paeru, CHUNK_SIZE small) vs stock per query alone |
| 5 | Memory cap and in-flight window for tables | peak RSS at T=8 on te-mb-zf (whole EDTA) ≤ 2 GB·T and ≤ disk-partitioned PSS |
| 6 | Perf mode folded into default (+ no split) | `-perf-mode` outputs unchanged on the 646 replays and 16S |
| 7 | Optional: the measured axis refinement (§2 item 4) | wall at T=4/8 on the five four-way cases vs step 5 |

Benchmark after steps 2, 4, 5: the local four-way (scratchpad
part/fourway.py) with a fifth way, blast-rs default threads after the
change. Target: blast-rs threads ≤ the better of blast-rs partitioned and
stock threads on all five cases.

### Anvil four-way test (replaces anvil_tests.md §2a's runs)

| Way | Configs |
|---|---|
| 1. stock, own threads | `-num_threads` T ∈ {1, 4, 16, 64} |
| 2. stock, disk parts | P ∈ {4, 16, 64}, 1-thread processes, outputs concatenated |
| 3. blast-rs, threads (default = in-memory parts) | T ∈ {1, 4, 16, 64} |
| 4. blast-rs, disk parts | P ∈ {4, 16, 64} (shows what in-memory parts save) |
| 5. blast-rs `-warts-and-all`, threads | T ∈ {1, 64} (identity vs way 1 T=1; the serial chain's cost at scale) |

Identity: ways 1–2 vs stock whole T=1 (diff lines); way 3 identical at
every T (self-consistency) and vs way 3 T=1, plus diff lines vs stock whole
T=1 and vs stock alone on a sample of queries (wart effects); way 5
identical to stock T=1. Workloads: §2a's many-query list, with at least
one database-heavy case (EDTA subset vs zebra finch, dc-megablast) and one
query-heavy case (16S records vs 16S). Reported: wall, CPU-s, E(T), peak
summed PSS, the axis choice (G, U) per run.

## 5. What of M9 to keep or delete

| Piece | Fate |
|---|---|
| `seq::sched::caller_first`, `fill`, `chaos` | keep: parts and units both run through it |
| `seq::pool` (one pool per process, `Threads`, `join_ok`, pinned global pool) | keep |
| `prelim::units`, `run_unit`, `commit`, `wave_bytes` | keep; units now serve every default-mode setup |
| Fixed-boundary batch branch in `run_on_inner` | keep, becomes the default-mode loop over parts |
| Serial batch loop with the mixer | keep for `-warts-and-all` and the digest observer only |
| Array/hash containers | warts mode only |
| `rmblastn::call_in`, `call_many`, `call_each` | keep |
| Batch pipelining (plan.md M9 T4, not built) | drop: no chain in default mode |
| Hash speculation (removed 2026-11-13) | stays removed |

## 6. Open questions for the user

1. **Default semantics.** Make the default per-query (= stock with each
   query alone; C2–C6 as in §1.1), with BLAST's whole-file batches only
   under `-warts-and-all`? Hunt (§1.2): 0 differing lines on 10 natural
   cases (up to 140k rows); 37 lines on 2 queries of a construct where a
   fragment borrows its neighbour's seed (two-hit, dc-megablast). That is
   the price: a query no longer gains hits from an unrelated neighbour.
   If no, default mode keeps BLAST's batches and parallelism is limited to what warts mode has
   (serial hash setups, the mixer chain).
2. **Seed parameters (C2).** Each query's own (= stock alone, checkable
   per query; but short megablast queries land in a `lut` 8 class whose
   shared probes return many more candidate words on a genome than
   BLAST's batch `lut` 12) or a run rule "BLAST's choice for a batch of
   min(total, mixer maximum)" (BLAST's fast tables; = stock for one-batch
   inputs, e.g. every rmblastn call; not checkable per query otherwise)? The hunt saw no output effect of the table choice on any
   natural case (all-alone runs change it for every query), so this is a
   speed choice. Proposed: own parameters, run rule only if step 3 shows
   a clear loss.
3. **Long queries (C6).** Split each long query on its own (= stock with
   that query alone) in default mode? Warts mode keeps the batch split.
