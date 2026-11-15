# In-memory query parts: blast-rs's general parallel mode (design, 2026-11-14)

User decision (2026-11-13): "In-mem by parts is clearly the general mode for
parallelism." Users split the query file into P parts and run P one-thread
processes against a database built once; blast-rs threading becomes the
in-memory version of that, and better: one process, one database mapping,
one masking pass, output streamed in order, no rescans where the database
dominates, and output that does not depend on P or the thread count.

Status: steps 1–4 and 6 implemented on `feat/parts` (2026-11-14, see "Progress" at the end); steps 5 (beyond the part cap) and 7 open. Code citations at 8ff8fa7.

## 0. Summary

| Item | Decision proposed |
|---|---|
| What a part is | a contiguous run of queries searched together (its own lookup table per seed class, committed together): the in-memory counterpart of a part file. Under per-query semantics a part is only scheduling: it never changes output |
| Default-mode semantics | **per-query = stock with each query alone**: a query's result depends on that query, the database and the options only. Exact per-query diagonal state, seed parameters from the query alone, long queries split on their own. Parts and threads are then pure scheduling, and the stock reference is "each query alone" (= stock partitioned at P = N) |
| `-warts-and-all` | BLAST's whole-file serial batches per query part: P = `-query-parts`, else the thread count; P parts = stock on P partition files (see "Warts mode in query parts" below; P = 1 = the identity gate vs stock whole file T=1) |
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
| `-warts-and-all` | stock T=1 on the P partition files (P = `-query-parts`, else the thread count; P = 1: stock whole file T=1) | T at fixed P | byte identity vs stock (P = 1: whole file; P > 1: partition files) |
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

## Progress (2026-11-14, branch `feat/parts`)

User decisions (2026-11-14): (1) default = each query as if run alone, BLAST's
whole-file batches only under `-warts-and-all` (registered in decisions.md);
(2) seed parameters per query with seed classes, falling back to the run rule
on a clear 1-thread loss; (3) long queries split on their own.

Commits (each with its checks in the message):

| Commit | What | Default output |
|---|---|---|
| 1 `2e927b9` | exact per-query diagonal state; per-query frames for the trees (C7), the approximate ungapped extension and the small-table extenders; parts (`engine::run_parts`) with the axis rule; interim part-independent split and seed rules | = stock alone on the hunt cases |
| 2 `d256e7f` | seed classes (`prelim::seed_classes`), per-query rule opt-in (`BLAST_RS_SEED_RULE=query`); default keeps the run rule (measured loss) | unchanged |
| 3 `15b6100` | each long query split on its own | = stock alone, split queries included (modulo the chunk-mask wart) |
| 4 `14c94e6` | `-perf-mode` = default without splitting, through the parts path | unchanged |

### Couplings found beyond §1.1

The hunt's list (C1–C8) missed three batch reads across query boundaries,
found by the randomized as-if-alone tests; all are per query now (default
and `-perf-mode`), BLAST's under `-warts-and-all`:

- C7 holds only per query: `s_MidpointTreeHasHSPEndpoint`'s list walk
  unlinks depending on which other entries share a midpoint list, and the
  tree's shape depends on the batch's length and the query's offset. Trees
  (prelim gapped, traceback) are per query in the query's own frame
  (`Query::query_frame`).
- The approximate ungapped extension (`s_NuclUngappedExtend`) is bounded by
  the buffer only and reads through sentinels into neighbouring queries:
  bounded by the query's frame.
- The small-table extenders read the compressed query, where the sentinel
  before a context reads as a base (3) instead of the 0 past the buffer
  that a query alone sees, and `s_BlastSmallNaExtendAlignedOneByte` skips
  its right check only for a word ending at the buffer's end (the batch's
  last query): `CompressedQuery::per_query` reads each query's own frame.
  On qte10 vs edta (830 TEs, blastn) 3 lines of 2 queries change vs stock
  whole; both queries then equal stock alone.

### Exact state cost

Exact per-query state in a chained table laid out as BLAST's hash (cells in
insertion order) with full (query, diagonal) keys; a cell is reused only
when its entry is provably dead (last hit more than window + 2·word_length
before the current hit). Tried and dropped: open addressing (scattered
probes), a per-offset query-index table (a cache miss per hit), a binary
search over the query starts (mispredicts); the query index comes from a
block table (one count per 512 offsets) plus a short scan.

| Case (1 thread) | develop `bee02d8` | default (exact) |
|---|---|---|
| te-bn-edta (qte10 vs edta, blastn) | 7.56 s | 8.04 s (+6%) |
| 646 rmblastn replays, `-num_threads 1` | 116.6 s | 119.7 s (paired reps: +1–3%) |
| 646 rmblastn replays as RepeatMasker calls them (`-num_threads 4`) | 113.4 s | 46.8 s (no serial hash setups) |
| te-dc-zf (qte160 vs zf, dc-megablast) | 7.56 s | 6.70 s |
| te-mb-zf (EDTA 8301 TEs vs zf, megablast) | 19.5 s | 17.9 s |

### Threads (T = 8, 20-thread hybrid laptop CPU; medians of 5)

| Case | develop T1 | develop T8 | default T1 | default T8 | E(8) |
|---|---|---|---|---|---|
| te-dc-zf | 7.56 s | 7.53 s | 6.70 s | 1.40 s | 60% |
| te-mb-zf | 19.5 s | 17.6 s | 17.9 s | 7.11 s (4.1–7.7, bimodal) | 31–55% |

te-mb-zf at T=8: 4 parts (5 Mb mixer cap), each a full table build
(summed lookup 2.5–3.6 s) and a genome scan cut into units; the bimodal wall
follows the scheduler/core placement (summed unit time 6.5 vs 10.2 s). Peak
RSS 1.07–1.15 GB at T=8 (budget 16 GB).

### Decision 2 measurement (seed classes)

te-mb-zf at 1 thread, run rule vs per-query classes: zf subset (190 Mb)
2.53 s vs 409.6 s (162x, identical output); whole zf 22.0 s vs killed after
13 min. Short megablast TEs choose SmallNa lut 8 alone; their class table
holds nearly every 8-mer, so each probe walks long chains. te400 vs edta
(blastn): 4.4 vs 10.3 s. Default: run rule (BLAST's choice for the whole
input as one batch). Per-query classes stay opt-in and equal stock alone
(te400, q16s; identical at 1, 7 and 1000 parts).

### Decision 3 measurement (splitting)

Per query vs commit 1's virtual-batch rule (paired, 5 reps): lq_bn (3 chr21
pieces of 1.3–2.2 Mb among 250 TEs) vs edta blastn T1 13.04 vs 13.30 s, T8
3.83 vs 4.12 s; lq_mb (6 and 7.5 Mb pieces among 600 TEs) vs edta megablast
T1 1.84 vs 1.87 s, T8 1.30 vs 1.31 s. Per query kept, batch rule dropped.

### Checks (`~/rmfast-work/agents/parts-bench/check.py`)

- `-warts-and-all` vs base-8ff8fa7 `-warts-and-all`, 25 targeted cases × T=1,4: 50/50
- default self-consistency: 13 cases × 12 configs (T 4/8, `BLAST_RS_UNIT_BASES`,
  `BLAST_RS_SCHED` chaos, `BLAST_RS_PARTS` 1/2/3/5/7/N): 156/156
- default vs stock each query alone: frag100-dc-plus (stock whole differs by
  37 lines/2 queries), frag100-mb-plus, te-bn-edta, 16S-mb, reads-mb-zfsub,
  split cases with `-dust no` (CHUNK_SIZE 20000 blastn and dc-megablast;
  lq_bn at the default chunk size): all 0/0. With DUST, split queries differ
  from stock alone by the registered chunk-mask wart (2 lines/1 query on
  splitq and lq_bn); the same query under `-warts-and-all` equals stock alone.
- 646/646 rmblastn replays and the alu callmany md5 identical in default
  mode and with `-perf-mode`.
- randomized unit tests: `setup_queries_as_if_alone`,
  `small_extenders_per_query_as_alone`, `seed_class_probes_match_own_tables`.

### Open

- Step 5 (memory): parts are capped at the mixer maximum and at most
  `4T` are in flight (the scheduler window); no explicit table-byte budget.
- Step 7 (measured axis refinement): not done.
- te-mb-zf T=8 efficiency: per-part table builds and the part/unit balance
  (four 5 Mb parts) limit it.
- The digest gates (tests/gates seed_scan etc.) compare against BLAST's
  batches: run their blast-rs side with `-warts-and-all`.

## Warts mode in query parts (2026-11-14, branch `feat/warts-parts`)

User decision (2026-11-14): "Warts should scale … with the partitioning
approach … some will choose to run it for continuity reasons." Registered
in decisions.md, "Warts mode in query parts".

| Item | Decision |
|---|---|
| Semantics | with P > 1, `-warts-and-all` cuts the query file into P contiguous parts in memory and searches each as if it were the whole query file (its own mixer chain, batches, containers, splitting); output = stock blastn T=1 on the P partition files, concatenated |
| P | `-query-parts N` (warts only), else the thread count as given (`-threads`, else `-num_threads`; uncapped, no `BLAST_RS_THREADS`): options only. `-num_threads 1` = whole file = the stock T=1 identity gate; `-query-parts 1` = whole file at any T |
| Split | `query::batch::query_parts` = `bench/datasets/derive.py partition` exactly: record i → part `min(P−1, ⌊(2·cum_i + len_i)·P / (2·tot)⌋)` on raw record lengths (no masks, empty records count as 0, `tot` = 1 if 0); empty parts dropped. The bench needs no change: its partitions are the same files |
| Engine | the one parts framework below: `warts_plan` (P rule) + `Runner::Chain` (`warts_chain` = the serial warts batch loop over one part, fresh `Batcher`); `$BATCH_SIZE`: each part's fixed batches as `Runner::Batch { split: true }` parts |
| Diagnostics | `BLAST_RS_TIMING`: `timing parts G <P> parts <n> split 0 threads <T> window <4T> warts 1`, then per-part lines and the summary as in default mode (bt.py parses both) |
| Framing | file-level framing (outfmt 0 header/footer, outfmt 7 final line, XML/JSON) is written once per run and `Query_<n>` numbering continues over the file; hit rows equal the concatenation |

### One parts framework (user direction 2026-11-14)

"A single parallel partitioning architecture into which specific engine
runners slot … blastn vs megablast vs rmblastn all fit that general model."
Every mode, task and entry point goes through it (`src/engine/mod.rs`):

| Piece | What |
|---|---|
| `run_on_inner` | the one entry: CLI `blastn`/`rmblastn` (`run_with`), the rmblastn library (`run_on`, `run_on_in`: `rmblastn::call`, `call_in`, `call_many`, `call_hits`). Builds `Run`, picks the plan, builds the shared `BatchEnv`, calls `run_plan` |
| `Plan { parts: Vec<Part>, target, warts }`, `Part { range, runner }` | how the input is cut: contiguous record ranges in query order, each with its runner |
| `default_plan` | default mode and `-perf-mode`: masks once, the run's seed rule, the axis rule (`part_count`, `plan_parts`; forced parts for queries split alone); parts are `Runner::Batch { split }`. Output never depends on the cut |
| `warts_plan` | `-warts-and-all`: the P rule (`query::batch::query_parts`), parts are `Runner::Chain`; under `$BATCH_SIZE` each part's fixed batches are `Runner::Batch { split: true }` parts |
| `enum Runner { Batch { split }, Chain }`, `run_part` | what happens inside a part: `Batch` = one setup batch (`search_batch`: setups, chunks, prelim per setup with subject units, traceback); `Chain` = BLAST's batch-size mixer chain over the part (`warts_chain`, a `search_batch` per batch). Tasks (blastn, megablast, dc-megablast, blastn-short, rmblastn) are parameters of `search_batch`/`Run`, not paths |
| `run_plan` | scheduling and commit for every plan: `caller_first` over parts (window 4T in flight; chaos schedule under `BLAST_RS_SCHED`), the caller's parts stream batch by batch to the sink, a helper's part holds its batches' hit lists until its commit; digest observers run the plan serially on the caller; `BLAST_RS_TIMING` per-part diagnostics (`timing parts G … warts 0/1`) for both modes |

No mode keeps its own loop: the old serial warts loop is `Runner::Chain`
on a one-part plan (`-num_threads 1`), the old `$BATCH_SIZE` branch is a
`warts_plan` of `Batch` parts, `-perf-mode` is `default_plan` without
splitting. Memory: no explicit table-byte budget yet (step 5): the window
bounds parts in flight, each batch's tables are dropped when the batch
ends.

### Warts parts: checks and timings (commit `fc7d21b`)

Checks (`~/rmfast-work/agents/parts-bench/check.py` v2, PASS): warts T=1 and
T=4 `-query-parts 1` vs base-8ff8fa7 (whole file) and T=4 (P=4) vs stock on
4 partition files, 25 cases: 75/75; warts `-num_threads P` vs stock T=1 on
the derive.py partition files, 12 cases × P ∈ {2, 4, 7, 16}: 48/48 (incl.
te-dc-zf vs whole zf, lq_bn whose P=7 output differs from the whole file by
80 lines and equals the partitions, 2 records at P up to 16, one 200 kb
record); fixed P across T 1/3/4/8, chaos schedules and unit sizes: 48/48;
`$BATCH_SIZE` 20000, P 1/4/7 vs stock partitions: 9/9; 646 rmblastn
replays identical in warts mode (RepeatMasker's `-num_threads 4` = P = 4
on its multi-query calls) and default mode; alu callmany md5 identical
(default, warts T=1, warts T=4).

Timings (20-thread laptop, paired, interleaved, medians of 5, `-outfmt 6`;
base = 43e3955 warts whole file; disk = blast-rs warts T=1 on the P
partition files, P processes at once):

| Case | base T1 | new T1 | new T4 (P4) | new T8 (P8) | disk P4 | disk P8 | E(4) / E(8) | disk E(4) / E(8) |
|---|---|---|---|---|---|---|---|---|
| te-mb-zf (EDTA 8301 TEs vs zf, megablast) | 22.82 s | 21.84 s | 8.58 s | 7.83 s | 8.39 s | 7.35 s | 64% / 35% | 65% / 37% |
| te-dc-zf (qte160 vs zf, dc-megablast) | 8.36 s | 7.95 s | 5.48 s | 6.60 s | 5.54 s | 6.55 s | 36% / 15% | 36% / 15% |
| 16S-bn (q16s vs 16S, blastn) | 42.59 s | 42.89 s | 11.94 s | 8.49 s | 12.52 s | 8.27 s | 90% / 63% | 86% / 65% |

Warts T=1 is unchanged (0.95–1.01 of base, within noise). In-memory parts
match disk partitions at equal P on all three cases, as they must: each
part rescans the whole database, so database-heavy cases (te-dc-zf: 52
queries vs a 1 Gb genome) stop gaining past P≈4 in either form. That cost
is the warts semantics (stock partitions pay it too); the default mode's
shared subject pass avoids it.

## Held results, commit order, part rule (2026-11-15, after the Anvil grid)

The Anvil grid's default-mode runs (`bt`) ran out of memory where stock
and the disk partitions did not (w04 at 16 and 32 threads, w10 at all;
w04 at 64 peaked at 92 GB; w05 grew 13.5 → 22.6 GB from 16 to 64 threads).
Cause: a helper's finished part holds its hit lists until the caller
commits it in query order, and one slow part (w04: 1526 s of a 1546 s
run) leaves the others waiting with their results. User direction:
database outputs may be written out of order (identity is checked on a
sorted extract against stock); text output spills to disk.

- **Spill** (`engine::spill`): a held part whose hit lists reach 64 MiB
  (`BLAST_RS_SPILL_BYTES`) goes to a file beside the output
  (`.blast-rs-spill.<pid>.<n>`; working directory for stdout) and is
  replayed at its commit, then removed. The blastn binary spills for every
  output; library callers (`run_with`, `run_on_in`, rmblastn) hold in
  memory as before (`OutOptions::default()`).
- **Unordered commit** (`OutOptions::unordered`,
  `seq::sched::caller_first_unordered`): Parquet/Arrow/SQLite output from
  the default mode commits each helper's part as soon as the caller is
  between pieces or parked, and helpers claim anywhere ahead (no window).
  Each query's rows stay together and in BLAST's order; `results::view`
  sorts by query index (stable), the Parquet file no longer declares
  `sorting_columns`, and `subject_summary` breaks ties by first appearance
  in BLAST's order. `-warts-and-all` commits in order regardless.
- **`-part-rule measure`** (the default since 2026-11-15; docs/plans/subject_pieces.md
  step 2): a small first part measures the database floor and the hits'
  memory, and the other parts are sized from them. `axis` and `load` remain
  options.
- **`-part-rule load`** (optional, on trial): G = max(axis
  rule, min(4T, unmasked query bases / 256 kb)) (`BLAST_RS_PART_MIN_BASES`).
  Each part still splits its subjects into units for the threads, so parts
  < T is not undersubscription (w01: 17 parts at T = 64 took 521 s; the 64
  one-thread disk partitions took 2455 s); the rule is for a costly
  stretch of queries on a small database (w04). `BLAST_RS_TIMING` prints
  `timing parts spilled N bytes B unordered U`.

### The OOM runs: what held the memory (2026-11-15)

The OOM-killed blast-rs runs were not near the limit: each grew until the
cgroup killed it at its allocation (w10 bt: 31 / 62 / 124 GB at T = 16 /
32 / 64; w04 bt16/32: 31 / 62 GB with no output yet). Parts in flight never
exceeded T (`in_flight_peak`), so the growth was per part. Local
measurement (`~/rmfast-work/memtest`):

- **w10 (HiFi reads vs gator, `-max_hsps 5`).** 60 synthetic 15-30 kb
  reads from gator at T = 4: prelim lists 1.87 M HSPs (134 MB); traced
  lists held until the batch ends 1.14 M HSPs with 56.7 M edit-script ops
  (~550 MB, ~9 MB per read), of which the output keeps 25 per read; each
  thread's traceback arena (decoded subject windows, margin 2 x query
  length each side) 350-650 MB. A 227-read part held ~2 GB of traced lists.
  Fix: `hits::trim_for_max_hsps` drops, when a list is traced, the HSPs
  `filter_list`'s `-max_hsps` truncation can never keep (the first m in
  traced order and the first m of the stable e-value sort are kept; either
  is what the truncation keeps, depending on whether the hit-list heap
  fills); not with culling or best-hit. Same slice: 1,500 HSPs held, peak
  2.0 -> 1.45 GB at T = 1, 3.49 -> 3.0 GB at T = 4, output identical. The
  arenas (~0.5 GB per thread here) remain.
- **w04 (16S records vs the 16S db).** Every query hits most subjects;
  a part's units run ahead of its caller within a window of 4T units
  (256 at T = 64, more than the database's 153), each holding its unculled
  lists until the caller commits them in order into the per-query heaps:
  about the whole database's prelim lists per part, times the parts in
  flight. Fix: a collector writer's heaps keep each query's best lists
  under a total order (`cmp_lists`: e-value, score, OID; a subject lies in
  one unit), so units commit as they finish
  (`caller_first_unordered`); culling, best-hit and digest runs stay in
  order. 200 records at T = 4, 4 parts: 1.29 -> 1.16 GB, identical (the
  local window is only 16 units).
- **Held finished parts** (w01, w04 text output): the spill above.

Stock's own OOMs (w01 st16/32, w06 st16, w03 sp16/32/64: stock's memory
grows with its threads, and one stock process on the probes takes 7.6 GB)
are stock's; the grid reports them as they are.
