# Diagonal-hash speculation without the replay: proofs and a trimmed scheme

Agent-written, 2026-11-12, at HEAD 3202fb5 (M9 T3). Design only: no source,
test or build changes, no new measurements (the numbers quoted are from
hash_measurement.md and small_calls.md). Code references are to
`src/extend/ungapped.rs` (`DiagHash2`, `HashOp`, `WordFinder::hit`,
`begin_spec_unit`, `replay`) and `src/engine/prelim.rs` (`run_setup`, hash arm).

## 0. Summary

1. **An old cell decides exactly like a miss** for every decision in
   `WordFinder::hit` (skip, two-hit enter, both off-diagonal verdicts), in
   both modes, provided every pre-unit level is ≤ the unit's smallest seed
   position (one-hit), or ≤ that position + `wl − w − 1` (two-hit). Both
   follow from `Blast_ExtendWordExit`'s offsets **when no chunk has a
   negative length**. Negative lengths come only from hard masks that
   overlap. The bound is exact, so no logged op depends on an old cell's
   *contents*. (§2–§3)
2. **What does depend on history is the bucket layout**, and only through
   how many cells each bucket holds:
   - **One-hit** (`window = 0`): every rmblastn/RepeatMasker call and
     default megablast/blastn. Every old cell is stale for takeover at every
     insert. The whole cross-unit state is therefore **512 per-bucket cell
     counts `L_b`**. A unit run against "`L_b` interchangeable stale
     placeholders, then pushes at the head" is *exactly* the real run
     (Theorem C). The current model ("unlimited placeholders, appended") is
     the special case `L_b = ∞`. It is exact iff no bucket takes more cells
     than it really holds. When it does, layout really does change
     decisions: a counterexample is in §4.2. That is why unit 0 always fails
     today.
   - **Two-hit** (`window > 0`: dc-megablast, any `-window_size`): a cell
     that is stale for takeover also decides like a miss for every later
     lookup. So decisions do not depend on layout or history at all
     (Theorem D, given a bounded seed-position regress). Two-hit hash setups
     can run like array/exact setups (T0): a fresh table per unit, with no
     log, no replay and no commit-side table.
3. **Trimmed scheme (one-hit).** A worker runs its unit with a per-bucket
   supply hypothesis `s_b` = the last committed `L_b` (a lower bound,
   re-read when the supply runs out). It logs nothing for a bucket until
   the bucket goes past `s_b`. It returns per-bucket counts, plus a snapshot
   and a tail log only for buckets that ran out. The commit runs O(512)
   compares and count updates. A **bucket-local tail replay** happens only
   in buckets that ran out under a stale hypothesis. The commit thread's
   "real table" becomes `[u32; 512]`. A recompute is a run with the true
   counts. (§5)
4. **Expected costs.** The serial replay (10–20% of prelim on big calls)
   becomes O(512) per unit, plus rare bucket-tail replays that can run in
   parallel per bucket. Logging (+12% per unit) becomes a per-bucket flag
   test. The op-log memory (7→90 MB alu, 53→300 MB gator) shrinks to the
   tails of buckets that ran out, mostly in the first window of units.
   These are estimates: §8 lists what to measure first.
5. **Gate mode** `BLAST_RS_HASHCHECK`. Every unit is also full-log
   replayed on a clone of a real `DiagHash2` and recomputed serially. It
   asserts fast verdict ⇒ full replay OK ⇒ same output and same end state,
   and counts conservative rejects. There is also a chaos mode with random
   supply hypotheses. (§7)

## 1. Notation and the facts the proofs use

- `w` = `wp.window`; one-hit iff `w = 0` (`two_hits = window > 0`).
  `wl` = `word_length`, `lut` = `lut_word_length`, `δ` = `delta_raw =
  min(scan_range, w − wl)`. The takeover threshold passed to
  `insert` is `W = w + δ + 1`. One-hit has `scan_range = 0` (the front end
  rejects `-off_diagonal_range` without two-hit), so `δ = −wl` and `W = 1 −
  wl`. Two-hit dc-megablast defaults are `w = 40`, `wl = 11`, `δ = 0`,
  `W = 41`.
- `p` = `s_off_pos` = `s_off + offset` of a seed, taken *before*
  `type_of_word` moves `s_off`. Main lookups, Off lookups (through `s_a`) and
  the insert (its `s_off` argument) all use this same `p`.
- A cell is **stale at p** iff `p − level > W` (the takeover test in
  `DiagHash2::insert`).
- Chunk `c` of the setup has offset `O_c` and length `L_c`. Its seeds have
  `p ∈ [O_c, O_c + L_c)`, and `O_{c+1} = O_c + L_c + w` (no wrap). The
  first offset after a start or a wrap is `w`.

**F1 (level bound).** Every level written while chunk `c` runs is
`≤ O_c + L_c`. The level is `s_end_pos`:
- Without an extension it is `s_end + O_c` with `s_end ≤ s_range`. The scan
  ranges are clipped to the chunk (`seqdb::chunks`, `mask::hard_chunks`),
  so `s_range ≤ L_c`, and `type_of_word` only extends up to `s_range − s_end`.
- With an extension it is `s_start + length + O_c`. `extend_exact` (and the
  profile and SIMD kernels, which are bound to give the same result) stops
  at `end ≤ s_len`. `extend_approx_score` gives `s_start + length =
  max(s_match_end, s_ext + 4·k)` with `4·k ≤ s_len − s_ext`, or
  `s_ext + 1 ≤ s_off + 4 ≤ s_end` when `k = 0` (wl ≥ 4).

`bits31` is the identity on these levels: they are `< INT4_MAX/4 + 5 Mb
< 2^30`.

**F2 (inter-chunk gap).** If every `L_c ≥ 0` since the last wrap, offsets
never decrease. Every level written before chunk `c` is then
`≤ O_{c−1} + L_{c−1} = O_c − w`, and every seed of chunk `c` or later has
`p ≥ O_c`. The only negative `L_c` come from hard masking with overlapping
mask intervals (`hard_chunks`: a range `(a, b)` with `b < a`).
**(risk R2)**

**F3 (seed regress).** Within a chunk, seeds arrive in scan order. A seed's
`p` can be below an earlier seed's `p` by at most `R`. `R ≤ wl − lut` for
the contiguous extenders (`seed::extend_exact` returns `s_off − left`,
`left ≤ wl − lut`), and `R = 0` for discontiguous and `Direct`, provided
the scan ranges are sorted. Unsorted or overlapping db mask ranges can
break this. Across chunks, F2 gives a jump of `≥ w ≥ 0`. **(risk R6;
two-hit only)**

**F4 (levels grow along a diagonal).** An insert happens only after its
Main lookup said "don't skip", so `p ≥` the found level. Its new level is
`≥ p`: `s_end_pos ≥ s_off_pos` without extension, and `s_start + length ≥
s_off_moved ≥ s_off` with exact extension or `≥ s_match_end` with
approximate extension. So successive writes of one diagonal have
non-decreasing levels.

**F5 (first match is the newest write).** An insert takes the *first* cell
in walk order that matches its diagonal or is stale. Any earlier write of
the same diagonal at or before that position would itself have matched. So
the newest write of a diagonal is always that diagonal's first match in
walk order, in any layout. Older duplicates can only sit behind it.

## 2. Theorem A: an old cell decides like a miss

Take a cell written before the unit (level `l`, any `len`, any `saved`), and
a lookup in the unit at position `p` (the Main lookup or an Off half). A
miss reads as `(0, 0, false)` for Main and as `None` for Off.

| Decision | Miss gives | Old cell gives the same iff |
|---|---|---|
| skip: `p < l` | false (`p ≥ 0`) | `l ≤ p` |
| enter (two-hit): `saved ∨ p + wl > l + w` | true, since `p ≥ w` (first offset `w`) | `l < p + wl − w` (sufficient, whatever `saved` is) |
| Off plus: `len ≠ 0 ∧ e − d ≥ s_a ∧ e − len ≤ s_b`, `s_a = p + wl − w` | false | `l − d < p + wl − w`: implied by the enter row (`d ≥ 1`) |
| Off minus: `len ≠ 0 ∧ e ≥ s_a ∧ e − len + d ≤ s_b` | false | `l < p + wl − w`: the enter row |

Let `H` be the largest level of any cell in the real table at the unit's
start, and `P` the smallest `p` of any seed in the unit.

- **One-hit:** A holds if `H ≤ P` (only the skip row applies).
- **Two-hit:** A holds if `H ≤ P` and `H < P + wl − w`.

With F1 and F2 (no negative chunk lengths since the last wrap), `H ≤ O_u −
w` and `P ≥ O_u`. One-hit needs `O_u ≤ O_u`. Two-hit needs `O_u − w < O_u +
wl − w`, i.e. `wl ≥ 1`. Both hold. **Old cells never change a decision.**
This makes hash_measurement.md's "stale cell ≡ miss" exact, with the
conditions stated. The raw read differences it measured (46–100%) are old
cells with matching keys whose values differ but whose decisions cannot.

The wrap at `INT4_MAX/4` clears the table, so `H` and the offsets restart.
A is per wrap epoch.

## 3. Theorem B: old cells are stale for takeover (layout, not contents)

Every old cell is stale at every insert of the unit iff `H < P_ins − W`,
where `P_ins` is the smallest insert position.

- **One-hit:** `W = 1 − wl`, so the condition is `H ≤ P_ins + wl − 2`.
  `H ≤ P` from A gives it whenever `wl ≥ 2`, which always holds. **Every old
  cell is stale for every insert of the unit.**
- **Two-hit:** `W = w + δ + 1` and `H ≤ O_u − w`. B can fail for inserts at
  `p ∈ [O_u, H + w + δ + 1] ⊆ [O_u, O_u + δ + 1]`: the unit's first `δ + 2`
  bases, when the previous chunk's last extension ended within `δ + 1`
  bases of its end. There the real walk skips a non-stale old cell, while
  the speculative model takes a placeholder. This is a genuine layout
  difference. It is harmless only because of Theorem D.

## 4. One-hit: layout matters, but only through `L_b`

### 4.1 Theorem C (finite-supply simulation)

One-hit, A holds. Give the worker's table, per bucket, a supply `s_b` of
interchangeable placeholders that never match a diagonal and are always
stale:
- An insert walks the head pushes (newest first), then the taken
  placeholders (in take order).
- If no cell qualifies, it takes the next placeholder while fewer than
  `s_b` are taken. Otherwise it pushes at the head and marks the bucket
  **ran out**.
- Lookups walk the same cells.

Let `t_b` be the placeholders taken. The worker's run makes exactly the
real run's decisions, and ends in the real layout, iff for every bucket
`L_b ≥ t_b` and (`ran out ⇒ L_b = s_b`).

*Proof sketch.* The invariant: the real chain = [this unit's head pushes] ++
[c_1 … c_L, the chain at unit start, in walk order]. The worker = [the same
pushes] ++ [taken_1 … taken_t], with `c_i = taken_i` for `i ≤ t`, and
`c_{t+1} …` untouched old cells.
- An insert walks the identical prefix. If nothing qualifies, the real walk
  reaches `c_{t+1}`. That cell is stale by Theorem B, so the real run takes
  it. The worker takes a placeholder if `t < s_b`. If `t = s_b`, the worker
  pushes; the real run pushes too iff `L_b = t`.
- A lookup's first match is in the identical prefix, or is an old cell.
  By Theorem A an old cell decides like a miss, which is what the worker
  sees.

Equal decisions ⇒ equal inserted values ⇒ an equal unit output. That is
the argument the existing `replay` already rests on. ∎

**Corollaries.**
- An old cell's *contents* never matter (A and B). The real table needed
  for validation and for a recompute is just the counts `L_b`. A recompute
  is the unit run with `s_b = L_b`, which is exact by C.
- Today's speculative model is `s_b = ∞`. It is exact iff `t_b ≤ L_b`
  everywhere: plan.md's per-bucket count rule, which is *sufficient but not
  necessary* for equal decisions.
- Unit 0 (`L = 0`) is exact under `s_b = 0`, so it can never fail (fixes
  small_calls §2.1 without special-casing).
- After a unit: `L_b' = L_b + pushes_b`.

### 4.2 Counterexample: layout changes a decision (one-hit, `wl = 11`, `W = −10`)

Bucket `b`, real `L_b = 0` (the `s_b = ∞` model assumes many placeholders):

1. A seed at `p = 89` on diagonal `dA` extends to level 100. The real run
   pushes `[A]`; the model gives `[A]`.
2. A seed at `p = 89` on diagonal `dB` extends to level 100. A is not stale
   (`89 − 100 = −11 ≤ −10`). The real run pushes at the head: `[B, A]`. The
   model appends: `[A, B]`.
3. A seed at `p = 91` on diagonal `dC`. Both cells are stale (`−9 > −10`).
   The real run takes the head, B: `[C, A]`. The model takes A: `[C, B]`.
4. A seed at `p = 92` on `dA`, inside A's extension. In the real run A is
   found at 100 > 92: **skip**. In the model `dA` is gone: **no skip**, an
   extension and an insert.

A stale-for-takeover cell still decides a later lookup in one-hit mode
(`p' ∈ [l + 2 − wl, l)`). That is plan.md's "taken over while still
informative". So layout must be simulated exactly, and C says the count is
all it needs.

## 5. Two-hit: Theorem D (layout-free)

Two-hit, A holds, and the in-unit regress satisfies `R ≤ min(w + δ + 2,
wl + δ + 1)`. Then every decision equals the decision on an exact
per-diagonal map holding the newest write of each diagonal, with pre-unit
cells treated as misses. It is independent of the bucket layout and of the
history.

*Proof sketch.* A cell overwritten at `p` (other diagonal) was stale:
`l ≤ p − w − δ − 2`. For any later lookup at `p' ≥ p − R`:
- skip needs `l ≤ p'` (`R ≤ w + δ + 2`);
- enter needs `p' + wl > l + w` (`R < wl + δ + 2`);
- Off plus needs `l − d < p' + wl − w` (`R ≤ wl + δ + d + 1`, implied by
  the next bound);
- Off minus needs `l < p' + wl − w` (`R ≤ wl + δ + 1`).

All hold, so the cell decides like a miss. Every lookup then returns:
- the newest write of its diagonal (F5);
- or, if that write was overwritten, an older duplicate. By F4 the
  duplicate's level is ≤ the overwritten one's, so it is stale too and
  decides like a miss;
- or an old cell, which decides like a miss (A);
- or a miss.

Non-stale cells are never taken by another diagonal in any layout. Which
stale cell a walk takes therefore never changes a decision. ∎

For dc-megablast defaults the bound is `R ≤ 12` and the actual `R` is 0
(discontiguous emits `pos`). For megablast with `-window_size 40` it is
`R ≤ 29` against an actual `R ≤ wl − lut ≤ 17`. A small `-window_size`
below `wl` can tighten the bound to `R ≤ 1`. **(risk R6: check
statically, or assert)**

**Consequence.** Two-hit hash setups go through the array/exact arm: each
unit starts from a cleared table (`reset_unit`, at the unit's precomputed
offset), with no speculation, no log, no replay and no commit-side
`DiagHash2`. A setup is admitted when its chunks have non-negative lengths,
sorted ranges and the R bound holds (all known when `run_setup` computes
the offsets). Otherwise it stays on the current hash arm.

## 6. The trimmed scheme (one-hit hash setups)

### 6.1 Worker

`begin_spec_unit(offset, supply)` replaces `spec_reset`. The worker table
per bucket:
- `taken: Vec<Cell>`: the existing `spec_old`;
- `front: Vec<Cell>`: head pushes, walked newest-first, before `taken`;
- `s_b`, a `ran_out` flag, and a `logging` flag.

`s_b` comes from the latest committed counts. It is published as
`[AtomicU32; 512]` plus an epoch, after each commit. When `taken.len()`
reaches `s_b` and a placeholder is needed, the worker re-reads the
published count. If it grew and is in the same epoch, it raises `s_b` and
continues. Committed `L_b` only grows within an epoch, so the value is
still a lower bound. Use `s_b = 0` when the published epoch is older than
the unit's. Epochs are known ahead from `next_offset`'s wrap.
**(risk R4)**

Logging, per bucket, starts at the first point where the hypothesis could
be wrong: the moment `taken.len() == s_b` and another cell is needed
(before the first push). At that moment the worker:
- copies `taken` (`s_b` cells, the bucket's exact real prefix) as the
  bucket's **snapshot**;
- from then on appends that bucket's ops to a **bucket tail log**:
  - `Main{diag: i32, p_and_skip: u32}`: 8 B, skip in the top bit (levels
    and `p < 2^30`);
  - `Ins{diag: i32, level: i32, p: i32}`: 12 B. `len` and `saved` are
    never read in one-hit; keep them (+8 B) if the gate compares full
    cells.

There are no `Off` ops (one-hit) and no `window`/`two_hits` fields: they
are per-setup constants. Today `HashOp` is 24 B per op for every op of the
unit.

A **Clear** inside a unit cannot occur if `units()` cuts units at wrap
points. The wraps are known from the precomputed offsets, and output never
depends on cuts. The unit after a wrap then has `L = 0` exactly. Recommend
cutting there and keeping today's recompute-on-Clear as the unreachable
fallback.

The worker returns `UnitHash { t: [u32;512], s: [u32;512], pushes:
[u32;512], tails: Vec<(bucket, snapshot, ops)> }` with its outputs.
- Untouched buckets cost nothing.
- Hot path: one byte test (`logging[b]`) per lookup and insert, plus the
  supply branch on a placeholder take. This replaces `log.push` of every
  op, which is the +12%.

### 6.2 Validation (commit, or pipelined on the worker)

The input is the real counts `L` after unit k−1, which is only 2 KB.

```
for b in 0..512:
    if !ran_out[b]:        ok (t_b ≤ s_b ≤ L_b)            L'_b = L_b
    elif L_b == s_b:       ok (C, exact)                    L'_b = L_b + pushes_b
    else:                  tail replay of bucket b          L'_b = L_b + replay pushes
unit valid iff every tail replay matched; else recompute with s = L (exact)
```

**Tail replay.** The starting state is `[snapshot] ++ (L_b − s_b)
placeholders`, which is real by C's invariant at the logging point. It
replays the bucket's tail with real insert semantics (placeholders are
stale misses, pushes go to the head), compares each `Main`'s skip, and
counts pushes.

- **Buckets are independent.** A bucket's state evolves only through its
  own `Ins` ops, whose values are fixed by the log, and each `Main`
  decision reads only its own bucket. Two-hit `Off` ops, which read
  `diag ± d` in other buckets, never occur here: two-hit uses §5. If the
  current full replay is ever kept for two-hit, split each `Off` op into
  its plus half and its minus half, one per bucket. Each half compares
  separately.
- Tail replays can run in parallel, one task per bucket (rayon `par_iter`
  over the tails). Nothing is installed until all of them pass, so there
  is no undo log.
- **Pipelining.** The predecessor's end state is 2 KB of counts. The
  worker that ran unit k can wait for `L^(k−1)` to be published, validate
  itself, and publish `L^(k)`. `sched::ordered`'s drain only applies
  outputs. The dependency chain is O(512) per unit plus rare tails.
- **Recompute.** When a tail mismatches, run the unit again with `s = L`.
  This is exact by C, needs no real `DiagHash2`, and can run on any
  thread, as long as the result is published in order.

### 6.3 What is left of the log, and memory

- **After warm-up.** `L_b` converges to each bucket's peak demand.
  hash_measurement.md's count rule (`t_b > L_b` under `s = ∞`) fails on
  4–25% of chunk units, but only in a few buckets each. With a current
  hypothesis such a bucket simply runs out with `L_b = s_b`: valid, no
  replay. A tail replay happens only when the bucket also grew in an
  in-flight predecessor (lag up to `4·T` units). The lazy re-read narrows
  that further.
- **Warm-up.** The first window of units starts with `s = 0` before
  unit 0 commits. They log from their first take in every bucket, so the
  tails are near-full logs, but at 8–12 B instead of 24 B and only for
  those units. small_calls §3.2 (the caller runs the front units for real)
  shrinks this window. Units the caller runs need no log at all.
- **Bound.** Cap the tail ops per unit (for example 2^20, about 12 MB).
  Past the cap, drop the tails and mark the unit "recompute if any ran-out
  bucket has `L_b ≠ s_b`". Memory is then O(cap × units in flight), not
  O(ops).
- **Commit work.** 512 compares per unit, plus the tails. Today it is the
  whole log: 2.28 M ops for one mirslib unit, 24.5 M on gator's heaviest
  call.

## 7. Assertion mode and identity gates

### 7.1 `BLAST_RS_HASHCHECK=1` (gate-only; output unchanged)

The serial commit path keeps a real `DiagHash2`, as today. Per unit:

1. The worker runs the trimmed scheme and also keeps today's full
   `HashOp` log (same run, same supply hypothesis).
2. Fast verdict `V_f` and the counts `L'_f` (§6.2).
3. Full replay of the full log on a clone of the real table gives `V_r`.
   Today's `replay` re-makes every decision under real semantics, so it is
   valid for any speculative model.
4. Ground truth: a serial `run_unit` on the real table gives outputs `O_t`
   and end table `T_t`.

**Assert:**
- `V_f ⇒ V_r`;
- `V_r ⇒` spec outputs `== O_t`;
- `V_f ⇒` `L'_f ==` chain lengths of `T_t`;
- per bucket, the walk-order `(diag, level)` of `T_t` equals
  `front ++ taken ++ untouched old cells`.
- Theorem A's conditions as cheap checks: `H_prev ≤ P` (one-hit), or the
  two-hit pair with the `R` bound.

**Count:**
- units, `V_f`;
- `V_r ∧ ¬V_f` (conservative rejects);
- ran-out buckets with `L = s` vs tail-replayed;
- tail ops;
- recomputes.

For two-hit setups on the fresh-table path, assert `O_fresh == O_t` per
unit (Theorem D), plus the regress and H checks.

### 7.2 Chaos for hash setups

`BLAST_RS_SCHED=chaos:<seed>` is extended to hash setups, on one thread:
- run each unit with a random supply hypothesis: `s_b` uniform in `[0,
  L_b]`, `∞`, or `0`;
- re-read events at random;
- validate, tail-replay or recompute.

Output must be identical. This exercises every branch of §6.2 without
timing luck. A `lag=<n>` variant takes `s` from n units back. It mimics
`4·T` in flight at one thread.

### 7.3 Gates (all byte-identical)

- `tests/gates/run_gates.py` (full set).
- `check_cli.sh` 646 at `BLAST_RS_THREADS` = 1, 2, 3, 8, and at 8 with
  `BLAST_RS_UNIT_BASES=20000` (many units, so many ran-out buckets and
  tails).
- The same with `BLAST_RS_HASHCHECK=1` at 1 and 8 threads: zero assertion
  failures, counters reported.
- `BLAST_RS_HASHSTAT` (hashstat.rs) on the hash_measurement workloads:
  its counters are the regression check on recompute need. Extend it per
  §8.
- Two-hit coverage, which check_cli lacks (RM is one-hit), in the gate
  matrix:
  - dc-megablast over 8000 bases;
  - megablast and blastn with `-window_size 40`, and with
    `-window_size 5` (wl > w);
  - `-off_diagonal_range 4` (Off ops);
  - each at threads 1/3/8 and with small units.
- Edge cases:
  - db hard masks with overlapping intervals (negative chunk lengths, R2):
    must take the fallback;
  - an offset wrap: a unit test drives `set_offset` near `INT4_MAX/4`;
  - unit tests in `ungapped.rs` on random op streams: the finite-supply
    table vs a linked-list `DiagHash2` with `L_b` random old cells
    (levels ≤ P), and tail replay vs full replay.

## 8. Measure before building (single-thread, hashstat extension)

hashstat already runs a shadow next to the real table with real `L`. Add:

1. a shadow with `s = L` (Theorem C says zero result differences: an
   end-to-end test of the proof);
2. shadows with `s = L` from `n` units back, for `n` in {8, 32, 256}.
   Report the ran-out buckets per unit, how many have `L ≠ s`, tail ops
   as a fraction of all ops, and tail replays that fail;
3. Σ`t_b` per unit (the expected install/supply work);
4. for two-hit workloads, a fresh-table shadow per unit (Theorem D:
   results must not differ), and the maximum observed `R`.

## 9. Risks

| # | Risk | Where | Mitigation |
|---|---|---|---|
| R1 | F1 level bound (extension ends inside the chunk) is argued from code, not tested | A, C, D | HASHCHECK asserts `H ≤ O_u − w` per unit; a unit test on the kernels' `s_start + length ≤ s_len` |
| R2 | Negative chunk lengths (overlapping db hard masks) make offsets go backward, so A fails | A | static precheck in `run_setup` (offsets computed there already): such setups run serially (one-hit) or on the current full-replay arm |
| R3 | One-hit B needs `wl ≥ 2` | B | always true (word_size ≥ 4); `debug_assert` |
| R4 | `s_b` must be a lower bound: a count from before a wrap is not | C | epoch per published count vector; `s = 0` across epochs; cut units at wraps |
| R5 | Hypothesis choice is timing-dependent | §6 | the verdict is exact for any `s`, so only the work varies, never the output; chaos with random `s` (§7.2) |
| R6 | Two-hit D needs the regress bound and sorted ranges | D | static admission test; HASHCHECK asserts the max `R`; otherwise the current arm |
| R7 | The real table becomes counts: the recompute and every later unit rely on C for all of history | C | HASHCHECK keeps the real `DiagHash2` and compares end states every unit; drop it only after the corpus and gate matrix pass |
| R8 | Tail-log cap reached: more recomputes | §6.3 | counted; the cap is tunable by measurement (§8) |
| R9 | Warm-up units log near-fully | §6.3 | combine with small_calls §3.2 (caller runs front units); measured in §8 |
| R10 | One-hit cells' `len`/`saved` are dropped from the logs | §6.1 | unread in one-hit (only `level` feeds skip; `two_hits` is false); keep them if the gate compares full cells |

## 10. Order

1. hashstat extensions (§8): confirm Theorems C and D on the corpus, and
   size the lag effect.
2. Two-hit setups to the fresh-table arm (§5), behind the static admission
   test.
3. Finite-supply worker table, counts-only commit, recompute with `s = L`;
   HASHCHECK and hash chaos first, then the gates.
4. Bucket tail logs and tail replay (parallel per bucket), the cap,
   pipelined validation on the worker.
5. Remove the full `HashOp` log from the default path; keep it only under
   HASHCHECK.
