# Unit sizing: work-measured, shrinking, below subject granularity

Agent-written, 2026-11-12, at HEAD 3202fb5 (M9 T3). The repo was not changed
except for this file. Read with array_review.md (tail imbalance, item 2),
small_calls.md (§3.1-3.3) and hash_measurement.md.

## Summary

- **Boundaries cannot change output** in any mode. The reasons are argued
  from the code in §1, and the claim is backed by the T0 counters, by the
  md5 sweeps, and by a new long-subject hash measurement (§1.4). Unit size
  is therefore purely a cost question, and the cut may be chosen **at claim
  time, from in-run measurements**. It does not have to be a function of
  (target, threads).
- **The per-unit fixed cost is mostly gapped-wave rounds**, not worker
  state. Measured on 16S blastn at 1 thread, each extra wave round a split
  creates costs about 51 µs. A unit carries about 8-10 rounds (the depth
  of its deepest chunk's extension chain, roughly independent of unit
  size), so F ≈ 0.45 ms per unit. F can be measured in-run from counters
  and timers the wave scheduler can keep cheaply (§2).
- **Sizing rule: factoring/guided self-scheduling over a flat list of
  subject chunks.**
  - Each claim takes s = clamp(R / (c·P_eff), m, cap) bases, where R is
    the unclaimed bases.
  - c = max(2, ρ̂), where ρ̂ is the measured spread between the slowest and
    fastest worker's rate.
  - The floor is m = F̂ / r̂ (measured fixed cost over measured ns per
    base).
  - The caps come from memory and, for the hash, from the measured
    recompute rate.
  - No dataset constant enters (§2-§3).
- **Units below subject granularity** (runs of a long subject's chunks,
  §4) need one structural change. A unit returns unmerged chunk lists for
  any subject it does not hold whole. The commit then folds
  `merge_subject_chunk` per subject in chunk order and runs the subject
  finalize (prelim e-values, reap, ungapped re-evaluation, writer) after
  the last chunk. That finalize is the code that is now at the end of
  `run_unit`, moved into one shared function.
- **Hash**: chunk boundaries inside a subject behave like subject
  boundaries for the diagonal state. Measured on zf with a 6 kb query
  (hash mode): 482 speculative chunk units, 0 with changed results.
  Smaller units cut recompute (expected recompute ∝ Σ s²), and larger
  units cut F. That gives a square-root cap that uses the measured failure
  rate (§5).
- Staged plan with gates in §7. Expected gains: zf units phase tail
  207 → ~20 ms (≈ -8% units wall at 8 threads); 16S util 0.90 → ~0.97
  (+6-10% wall at 8). Small RepeatMasker libraries get units at all
  (small_calls §3.3).

## 0. What I measured (minimal, `nice -n 10`, ext4, release binary)

**(a) Unit-size sweep, 16S_2.fa vs db16S, `-task blastn`, 1 thread,
`BLAST_RS_COUNTS=1`.** md5 was identical (8e0873e5) at every size.

| `BLAST_RS_UNIT_BASES` | units ≈ | units phase | wave rounds (on lanes) | exts on lanes / scalar |
|---|---|---|---|---|
| default (1 unit) | 1 | 1.887 s | 84 (77) | 163,199 / 19 |
| 316,000 | 128 | 1.903 s (+0.8%) | 1,367 (1,194) | 162,676 / 542 |
| 80,000 | 506 | 2.138 s (+13%) | 4,943 (3,956) | 160,072 / 3,146 |
| 20,000 | 2,025 | 2.765 s (+47%) | 17,258 (11,160) | 142,629 / 20,589 |

The extra time per extra round is 0.251 s / 4,859 = 52 µs at 80 kb, and
0.878 s / 17,174 = 51 µs at 20 kb. The extra time per unit is 0.50 and
0.43 ms. So F ≈ (rounds per unit, about 8.5-10) × (cost of a thin
round). The scan, the state reset and the commit are minor by
comparison.

**(b) The array review's unit logs**
(`~/rmfast-work/array-review-src`, logs in the session scratchpad):

- zf (3 kb query, whole-chromosome units) at 2 threads: 2.6-3.4 ns/base
  across chromosomes (±13%). Per-base work is homogeneous there.
- zf at 8 threads: 3.1-5.9 ns/base. 16S at 80 kb units and 8 threads:
  50-127 ns/base, with the same unit sizes and content.

**The spread comes from cores, not content, and which workers are slow
changes during a run.** Prediction cannot remove it; only late small
units can.

**(c) Hash speculation with chunk units on long subjects.** g6k.fa (6 kb
of gator_200k, 12 kb concatenated, so the hash) vs db_big/zf, blastn,
`BLAST_RS_HASHSTAT=0` (one unit per 5 Mb chunk), 1 thread, 15 s:

- later units 482;
- count-fail 7, read-diff 5, **out-diff 0**.

Roughly 400 of those boundaries are mid-subject. hash_measurement.md had
no multi-chunk subjects in hash mode, so this is the first data point for
them.

## 1. Unit boundaries never change results: the argument per mode

A boundary is "unit k ends after chunk j, unit k+1 starts at chunk j+1".
Four things could see it: the diagonal state, the gapped waves, the
per-subject merge and finalize, and the commit.

### 1.1 Array and exact tables

- `subject_done_len` runs **per chunk** (prelim.rs, after each chunk's
  scan), and so does the offset jump `offset += len + window`. To the
  word finder, a chunk boundary inside a subject is the same event as a
  subject boundary. A unit start (`reset_unit`: zero tables,
  offset = window) has to equal the carried state at *any* chunk start.
- Take a carried entry from earlier chunks: `last_hit ≤ prev_offset +
  prev_len`. Every seed of the new chunk has `s_off_pos ≥ new_offset =
  prev_offset + prev_len + window`. Then, in `WordFinder::hit`:
  - **skip** (`s_off_pos < last_hit`): false, as for a zero entry.
  - **enter** (`hit_saved || s_end_pos > last_hit + window`): true both
    ways. A stale `flag` can only force true, and `s_end_pos ≥
    new_offset + word_length > last_hit + window` already holds. With a
    zero entry it is also true, since `s_end_pos > window`.
  - **off-diagonal** (`off_s_end - delta ≥ s_a` with `s_a = s_off_pos +
    wl - window ≥ prev_offset + prev_len + wl`): false for every stale
    entry. A zero entry also gives false, because `off_s_l = 0`.
  - What is stored and returned is in chunk coordinates. The offset only
    enters comparisons and `last_hit`, so shifting all positions of a
    chunk by a constant changes nothing. The wrap at `i32::MAX / 4`
    clears to exactly the fresh state.
- Exact tables are cleared per chunk.
- Measured (T0, c22d8dd): 0 differences over 27,618 + 8,301 units.
- **Gap to close:** T0 ran at chunk granularity, but its corpus had few
  multi-chunk subjects. Re-run T0 (`BLAST_RS_HASHSTAT=0`) on bact (the
  ~5-6 Mb genomes, 2 chunks each), dm_multi with `-db_hard_mask`
  (hard-mask chunking makes many chunks) and zf with g3k.fa (array).

### 1.2 Gapped SIMD waves grouped per unit

`run_subjects_waves` keeps one `Replay` per chunk. Each round takes each
chunk's next non-contained initial HSP and records that DP's result
**only into its own chunk's Replay**. Lanes and scalar DP give identical
per-task results (gapped_random and xdrop_simd_random tests). Which other
chunks share a round therefore changes only the path (lanes or scalar)
and the fill. The md5 sweep in §0(a) and the array review's 5 sizes
confirm this. Grouping is free for output and costs time only (§2).

### 1.3 Diagonal hash

- **Real units** (the caller's, or a recompute) carry the exact state, so
  boundaries are invisible.
- **Speculative units** are accepted only if replaying their logged
  operations against the real table reproduces every **decision** (Main:
  skip/enter; Off: plus/minus). The inserts are applied to the real
  table, so its post-unit state is real. The extension itself reads the
  subject, not the table, so equal decisions give equal output.
  Otherwise the unit is recomputed from real state. A `Clear` (offset
  wrap) forces a recompute.
- None of this refers to where the unit started, so boundaries change
  only the **recompute rate**, never output. This holds for unit starts
  inside a subject too: the cross-chunk state is the same bucket-chain
  layout as cross-subject state (same offset jump).
- One caveat holds for both chunk and subject boundaries. Cells from the
  previous chunk's last `window + delta + 1` positions can still be
  ineligible for takeover at the start of the next chunk. The speculative
  model treats them as stale, so they cost read-diffs (5 of 482 on zf),
  never wrong output.

### 1.4 Per-subject merge and finalize, and the commit

- The commit's digest numbering loops **per chunk** (`if so.oid <=
  last_oid`). It sees the same (oid, chunk) sequence however chunks are
  grouped into `SubjOut`s. A subject split over two units yields the same
  increments as a subject held in one.
- `saved_total` is a sum.
- The chunk merge is a **left fold** `combined = merge(combined, chunk_j)`
  (plus early best-hit after each merge under `-warts-and-all`), followed
  by prelim e-values, the reap and the ungapped re-evaluation on the whole
  subject. The fold is not associative: merging a pre-folded run of
  chunks into an earlier prefix is not the same fold. So a split subject
  has to be folded in chunk order from its first chunk (§4).

**Conclusion.** Sizes, and therefore boundaries, may depend on timing.
Recompute counts and the unit count then vary from run to run; output
does not. For reproducible runs (gates, profiling), keep a fixed plan
(§7: `BLAST_RS_UNIT_BASES`, `BLAST_RS_UNIT_PLAN=fixed`). This revises
array_review's "boundaries must stay a function of (target, threads)":
that is a reproducibility convenience, not an identity requirement.

## 2. What to measure, in-run

All per unit, on the worker that ran it, recorded into the unit's output
and folded into run-level estimators at commit (which is ordered, so the
estimators are deterministic given the timings).

| quantity | how | used for |
|---|---|---|
| `busy_u`, `bases_u`, `chunks_u` | `Instant` at unit start/end; counts | r̂ (ns/base) |
| `setup_u` | start → first scan (state pop, `reset_unit`, `begin_spec_unit`) | F̂ |
| wave waste `W_u` | per round: tasks, lanes, time `t_r` (one `Instant` per round, about 20 ns against DPs of µs). ĉ = the worker's time per task over full rounds (tasks ≥ 2·lanes) in this or earlier units; `W_u = Σ_r max(0, t_r - tasks_r·ĉ)`. Scalar rounds count as rounds with tasks < lanes. | F̂ |
| `rounds_u` | counter (exists globally as `WAVE_COUNTS[0]`) | sanity: F ≈ rounds × thin-round cost |
| hash: ops logged, replay ns, recomputed (bool) | log length; caller-side timer; `SPEC_COUNTS` | λ̂, memory, replay share |
| seeds, saved exts per chunk | `nseeds`, `saved` (cheap to count always) | work map across setups (§6, optional) |

Estimators:

- **r̂**: ns per base. Use Σ(busy_u - F_u) / Σ bases_u over committed
  units, with real units and speculative units kept apart (logging costs
  about +12%, small_calls §2.2). Core-speed noise averages out over
  units.
- **F̂**: the mean of `setup_u + W_u` over committed units. Both terms are
  measured on the same core as the work they are compared with, so F̂/r̂
  is roughly core-independent.
- **ρ̂**: max/min over workers of the per-worker rate busy/bases, once
  every worker has done ≥ 2 units. Measured here: 1.75 (16S at 8
  threads, 60-105 ms), 2.4 (80 kb units), 1.9 (zf at 8 threads).
- **P_eff**: 1 + the number of helpers that claimed during the last
  claim round, an atomic counter. Under caller-first scheduling in a busy
  pool (MaskerAide), helpers may never come.

Fixed per-unit costs to amortise or remove, listed so they stay out of F:

- Gapped wave rounds: dominant (§0a). Amortised by the size floor.
- `begin_spec_unit` allocates 512 `Vec`s per unit. Reuse them (clear the
  inner vectors instead). Removable.
- Worker state stack: a Mutex pop/push and the array `reset_unit` fill
  (≤ 3 × 2^14 entries): µs. Keep the stack across setups (array_review
  3b).
- Per-setup `units()` split (0.54 ms) and hash offsets: computed once
  per run (§3.1).
- Traceback `lanes::Engine::default()` per group: belongs to the worker
  state (array_review §5). Not a prelim unit cost.
- Commit: per unit about the reorder-buffer insert and the loop. The
  heavy part (writer heap updates, about 1 ms per 16S megablast unit) is
  per subject, not per unit, so more units do not add to it.

Bootstrap: before any unit has completed, m = one item and c = 2. The
first claims are the large ones (R / (cP)), so nothing depends on the
estimates until the shrinking phase. By then ≥ P units have committed.
Under caller-first, the caller's first real unit is the first sample.

## 3. Shrinking units toward the end

### 3.1 The work list

Once per run (it depends on the target only), build a flat list of
**items**: one per subject chunk, `(oid, chunk index, nchunks, bases)`,
in OID then chunk order. Chunk ranges are recomputed in the unit from
`subject_chunks(oid)`, so that masks' range vectors are not held for
every subject.

Per setup (window-dependent), compute the hash start offset of every
item with `WordFinder::next_offset`, a prefix chain in signed chunk
lengths, so the wrap is included. That is O(items) per setup, against the
current per-unit chunk loop in `run_setup`.

A unit is a contiguous item range `[a, b)`.

### 3.2 The rule (factoring / guided self-scheduling, claim-time)

One cursor (Mutex or atomic plus a short critical section). A worker
claims when it becomes free, and the unit index is the claim order. The
order of claims is the order of items, so commit order equals item order
whatever the sizes.

```
claim():                            // under the cursor lock
  R      = unclaimed bases
  s      = R / (c · P_eff)          // c = max(2, ρ̂)
  s      = max(s, m)                // m = F̂ / r̂ (bases)
  s      = min(s, cap)              // memory, hash (§5)
  take items from the cursor until their bases reach s (≥ 1 item;
       at most UNIT_SUBJECTS whole subjects, as now)
```

Why these values:

- **c = max(2, ρ̂).** The first P claims take R/c. The remaining
  (1 - 1/c)·R must absorb the slowest worker's lag on its first unit,
  (ρ - 1)·R/(cP) per worker. That holds when c ≥ ρ. c = 2 is factoring's
  standard batch ratio and is safe until ρ̂ is known.
- **m = F̂/r̂.** GSS makes N ≈ cP·(1 + ln(R₀/(cP·m))) units. Wall overhead
  is about N·F/P and the tail about ρ·m·r. Setting the derivative to
  zero gives m* = c·F/(ρ·r) = F/r when c = ρ: the smallest unit's work
  equals its fixed cost. Only the last ~cP units are that small.
- **P = 1:** one unit, apart from the memory cap (today's behaviour).
  **Caller with no helpers** (P_eff = 1): it claims R/c at a time, which
  halves geometrically, about log₂(R/m) units at total cost
  ~log₂(R/m)·F, negligible. Helpers that arrive find work at once.

Worked numbers:

- **16S blastn at 8 threads:** F ≈ 0.45 ms, r ≈ 47 ns/b, m ≈ 10 kb (about
  5 subjects). Units: about 16·(1 + ln(40.5M/160k)) ≈ 105, against 32
  now. Overhead 105 × 0.45 ms ≈ 47 ms of CPU, ≈ 6 ms of wall. Tail
  57 ms → a few ms. Net about 0.376 → ~0.345 s.
- **zf:** F is small (5 Mb chunks rarely fill lanes anyway: at most one
  pending DP per chunk per round). Units are 1-a few chunks at the end,
  and the tail is about one chunk (15-30 ms) instead of 207 ms.

### 3.3 The window

`sched::ordered`'s fixed n and `4 × threads` window become: claims
happen when a worker starts, and in-flight work is bounded by
claimed-but-uncommitted **bytes**, not by a unit count:

- unpacked chunks: 1 B/base, held until phase B ends;
- hash op logs: 24 B/op × measured ops/base;
- the reorder buffer's lists.

The bound comes from a memory budget, which is an input: MaskerAide
passes 2 GB/thread, and the CLI derives a default from the thread count
and available memory. The same quantities give the per-unit **memory
cap** on s. This replaces the fixed `UNIT_BASES = 64 Mb`.

Without this bound, guided sizing makes the first claims large and the
in-flight state with them. The gator heaviest call already showed op
logs at 300 MB with 4T units in flight (small_calls §2.2).

## 4. Units below subject granularity: runs of chunks

### 4.1 State across chunks

- **Array/exact:** none (§1.1). A unit may start at any chunk.
- **Hash:** the bucket-chain layout only, the same as across subjects
  (§1.3). Measured with 0 out-diff on 482 zf chunk units (§0c). Chunk
  boundaries are not the "mid-subject cut" small_calls §3.8 warns about.
  That warning concerns cuts **inside** a chunk, where the offset does
  not jump and same-subject cells are live. T6 sub-chunk regions remain
  out of scope here.

### 4.2 What a unit returns

```rust
enum SubjPiece {
    /// every chunk of the subject is in this unit: as now, finalized in
    /// the worker (merge fold, prelim e-values, reap, re-evaluation)
    Whole(SubjOut),
    /// some chunks only: per chunk the ChunkOut plus the chunk's list
    /// (purged, score-sorted, shifted to subject coordinates, with its
    /// offset and overlap); `prefix` = the fold over chunks 0..=j when
    /// this unit holds the subject's first chunk (a true prefix of the
    /// left fold, so it may be folded here)
    Part { oid: usize, first: usize, last: usize, nchunks: usize,
           prefix: Option<Option<Vec<Hsp>>>,
           chunks: Vec<(ChunkOut, Option<ChunkList>)> },
}
```

A unit has at most two `Part`s, its first subject and its last.

### 4.3 The commit folds per subject in chunk order

- The commit keeps one **open subject**: `Open { oid, combined:
  Option<Vec<Hsp>>, next_chunk }`. At most one exists at a time, because
  items are consecutive.
- For each piece, in item order:
  1. The per-chunk digest numbering, `saved_total` and the
     chunk/gapped observer events: the existing loop, unchanged.
  2. For a `Part`, assert `first == next_chunk`. Then install `prefix`,
     or `merge_subject_chunk` each chunk list in order, applying the
     `-warts-and-all` early best-hit after each merge exactly as in
     `run_unit`. Set `next_chunk = last + 1`.
  3. When `next_chunk == nchunks`, run `finalize_subject(ctx, oid,
     combined) -> SubjOut`, then the prelim event and `writer.write`.
- `finalize_subject` is the block at the end of today's `run_unit`
  (prelim e-values with round-down, reap, ungapped re-evaluation on
  `blastna_search`, query-coverage reap), moved out **unchanged** and
  called from both places. Whole subjects keep finalizing in the worker.

Commit order is item order, so chunks always reach the fold in order,
however units finish. The reorder buffer already guarantees this; the
assertion guards it.

### 4.4 Risk points

1. **Fold order and completeness.** Guarded by the `next_chunk`
   assertion and by `nchunks` from the run's item list (the same
   `subject_chunks` call as the unit's).
2. **Early best-hit (`-warts-and-all`, `-subject_besthit`).** Per chunk,
   inside the fold. e2e runs everything under `-warts-and-all`, and it has
   sbh cases on bact (multi-chunk), so the gate covers it.
3. **Ungapped re-evaluation** decodes the whole subject. For split
   subjects it moves to the commit thread, which is serial: about 0.2 s
   per 150 Mb chromosome (array_review §1).
   - Stage 1: accept it, count it under `BLAST_RS_TIMING`.
   - If it matters: a finalize task on the pool with a second ordered
     stream for `prelim` and `writer.write`. Its order is subject order;
     the observer path stays inline (gates only).
   - array_review §1's ranged decode makes the issue moot.
4. **Observer event interleaving.** With finalize inline, events keep
   today's order: chunk events of subject k, then prelim k, then k+1's.
   Any deferred-finalize variant must keep it, or run inline when
   `ctx.events`.
5. **Masked databases.** Hard-mask chunks can have zero or negative
   length (`c.length.max(0)`, a signed `next_offset`). The item list
   must keep the signed length for offsets and the clamped length for
   bases.
6. **Memory.** An open subject's lists live in the commit until its last
   chunk, bounded by that subject's HSPs.
7. **Subjects ≤ 5 Mb stay atomic** (one chunk). A 5 Mb bacterial genome
   searched alone is still one unit. That is T6 (sub-chunk regions,
   array/exact only), not this proposal.

## 5. Interaction with hash speculation and caller-first scheduling

Assumed: the caller claims from the cursor and runs units for real (no
log, no replay); idle helpers claim later items and run them
speculatively. Claims share the one cursor, so the caller's next unit is
always the commit head. It is either already done by a helper (replay
it), running on a helper (wait; under guided sizing that is at most one
shrinking unit), or unclaimed (claim and run it).

- **More boundaries are not worse for recompute.** A failure needs a
  stale-cell decision near the unit start, and the cost of a failure is a
  serial rerun of the whole unit on the caller. hash_measurement: about
  0.27% of chunk units against 2.3% of 1 Mb units (gator), with 0 at
  5 Mb on zf. So p(s) grows with s, and the expected recompute work
  ≈ Σ p(s_u)·s_u ∝ Σ s_u²: smaller units recompute *less*. The cost of
  small units is F, plus replay setup per unit (replay itself is per op,
  not per unit).
- **Cap for speculative claims.** Per base, the cost is F/s + P·λ·s·r:
  serial recompute time is weighted by P because it idles the other
  cores. Minimising gives **s_hash = √(F / (P·λ̂·r))**, with p(s) ≈ λ·s.
  - λ̂ = (recomputes + 1) / (bases committed), counting both
    speculative and real units. The +1 is a one-failure prior until
    evidence arrives, so the cap starts conservative after the caller's
    first unit and relaxes as √(bases) while nothing fails.
  - Example: m = F/r ≈ 10 kb, B = 2.5 Mb, P = 8 gives s_hash ≈ √(m·B/P)
    ≈ 56 kb at first, growing as the run proceeds.
  - zf-like runs (no failures) end up bounded by GSS. Dense RM calls
    settle where measured recomputes balance F.
  - Real (caller) claims are not hash-capped.
- **The serial fraction is now visible.** Recompute bases plus replay ns
  over total work is measured per run. If it passes the Amdahl point
  where adding helpers stops paying, (1 - E)/(E·(P-1)) for a target
  efficiency E, helpers stop speculating and the user's fallback
  (decision 2: parallel scan, serial hash step, parallel rest) takes
  over. E is a policy input, the same knob as the overhead budget, not a
  data constant.
- **Small calls (RM libraries, 8 kb-800 kb).** With caller-first and no
  256 kb floor, a single-unit library costs its 1-thread time. Multi-unit
  libraries get R/(c·P_eff) claims, and m comes from their own F/r.
  Atomic hot subjects (31 of 146 ms in alu mirslib) stay the cap, as
  small_calls §3.3 found.
- **Speculation memory** is in the byte window (§3.3): ops/base is
  measured, so the log bytes of a claim are known before it is taken.

## 6. Optional: a work map across setups (only if measured worthwhile)

Multi-batch runs (megablast batches, perf mode's per-query setups,
RepeatMasker calls with several setups) search the same target
repeatedly. Per-item work from setup k (seeds, saved extensions or ns,
recorded per chunk) can predict setup k+1. GSS can then run in estimated
work instead of bases, with units cut by predicted ns and a hot subject
claimed alone and early in its batch.

This is in-run measurement, not a constant. Build it only if the
per-subject work correlation between consecutive setups is high on
gator, RM and megablast batch runs. Measure that first, with the
per-chunk counters from stage U0. On single-setup runs it does nothing.

## 7. Staged implementation and gates

Every stage runs `tests/gates/run_gates.py full`, plus the thread grid
`BLAST_RS_THREADS=1,2,3,8` on e2e and on check_cli
alu_chr21_1M/contigs_chr21_400x5k/gator_slice, plus `BLAST_RS_SCHED=chaos`
with 3 seeds at 1 thread. Timings: ≥ 5 interleaved repetitions, medians
with min/max, md5 checked on every run (array_review's methodology
notes). Workloads: 16S bn/mb/dc, zf with g3k (array) and g6k (hash),
perf mode with reads_short, an RM sample (small_calls), gator_slice.

| # | Work | Extra gate |
|---|---|---|
| U0 | Measurement only. Per-unit log under devtools (`BLAST_RS_UNITLOG`: busy, setup, rounds, per-round tasks/time, ĉ, W_u, bases, chunks, seeds, saved, ops, replay ns, recompute). The estimators r̂, F̂, ρ̂ and m printed under `BLAST_RS_TIMING`. Reuse the `begin_spec_unit` buffers. | Output unchanged. F̂ (counter model) predicts the §0(a) sweep within ±25% on 16S bn/mb/dc and gator_slice. If it does not, revise the model before U3. |
| U1 | The run-level item list and per-setup offset table. Units are still cut on subject boundaries, but by the same fixed rule from the item list. The split happens once per run. | Identical outputs. Per-setup `units()` time gone in perf mode (array_review 3a). |
| U2 | Chunk units: `SubjPiece`, the commit-side fold and `finalize_subject` (§4). `BLAST_RS_UNIT_BASES` may now cut inside subjects. Chaos gets **random cut points** at item granularity (seeded) as well as random order; for the hash, units run speculatively in random order and are replayed in order. | `BLAST_RS_UNIT_BASES` ∈ {1, 100k, 3M, 7M} on e2e cases with multi-chunk subjects (bact incl. e9000 = hash; dm_multi/dm_chr db masks; sbh and `-ungapped` cases) and on zf. T0 rerun (`BLAST_RS_HASHSTAT=0`) on bact, dm_multi and zf+g3k: out-diff 0. Hash: zf+g6k and bact+e9000 recompute counters reported. Chaos with random cuts: identical. |
| U3 | Guided claims (§3.2): cursor-time sizing, c from ρ̂, m from F̂/r̂, P_eff, the byte window (§3.3) replacing `4 × threads` and `UNIT_BASES`. `BLAST_RS_UNIT_PLAN=fixed` keeps a deterministic plan (fixed bases or GSS on bases with m given) for profiling. | Grid + chaos. Unit log: units-phase util ≥ 0.95 at 8 threads on 16S and zf. T=1 timing unchanged (one unit). Peak RSS no higher than today at 8 threads. |
| U4 | The hash cap (§5) and the Amdahl stop for helpers, with caller-first (the other proposal) in place. | check_cli grid. Recompute fraction and replay share reported per run. Single-unit RM calls cost their 1-thread time ±5% at 8 threads. |
| U5 | Optional work map (§6), only after U0 data shows cross-setup correlation. | Grid; per-setup util. |

Rule check (decisions.md "Kernel selection"): unit size, c, m, the caps
and the helper stop come from in-run measurements (F̂, r̂, ρ̂, λ̂,
ops/base, P_eff) or from inputs (the target's item list, thread count,
memory budget, a target efficiency). The only fixed numbers are
structural: factoring's c ≥ 2, the +1 prior, and BLAST's 5 Mb chunks.
None is fitted to a dataset. The 256 kb floor and the 64 Mb unit cap
go.

## 8. Open points

- Whether F also depends on the setup's query length (DP length per
  round) strongly enough that m should be estimated per setup. Perf mode
  (many setups, different queries) would show it in U0. Default: an
  estimator per setup, seeded from the previous setup.
- The commit thread doing finalize, replay and the caller's real units at
  once under caller-first: watch its busy share in the U0 log (array_review
  §4 measured 32% for 16S megablast before any of this).
- Determinism of the estimators: they are folded at commit, which is
  ordered, but their *inputs* are timings. Sizes, and so recompute counts,
  vary run to run. That is acceptable for output (§1). The fixed plan
  exists for reproducible profiles.
