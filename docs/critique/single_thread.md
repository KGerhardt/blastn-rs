# Single-thread performance: a critique (HEAD efe6eb3, 2026-11-13)

Scope: one thread, the performance-relevant regions (seed scan and lookup,
ungapped stage and diagonal state, gapped DP and lanes, greedy, traceback,
finalize, DUST, tabular output, database decode). The question asked: where
does one core's time go, and what would make it faster without changing a
single output byte?

Short version: on the RepeatMasker calls (the workload that matters most)
about 45% of the time is the ungapped stage: 47 M exact X-drop extensions,
97% of them thrown away. About 30% is the gapped SIMD lane engine, which
spends as much time on per-row bookkeeping as in its cell loop, and runs
half-empty. On megabase queries the scan stalls on cache misses in the
lookup table: a prefetch experiment cut chr21's prelim by 21% with identical
output. On genome subjects (zf) a quarter of the time goes to unpacking
every subject chunk to one byte per base, just to run a few DPs.

## How this was measured

- Baseline: the release binaries in `~/rmfast-work/build/blast_rs-target/release`
  at HEAD, with `BLAST_RS_TIMING=1 BLAST_RS_COUNTS=1`, `nice -n 10`, one run
  at a time, inputs on ext4.
- An instrumented copy: worktree `~/rmfast-work/critique-st` (detached at
  efe6eb3), built into `~/rmfast-work/build/critique-st-target` with
  `--features devtools,kstats`. The patch is
  `~/rmfast-work/critique-st/instrumentation.patch` and the raw stderr logs
  are in `~/rmfast-work/critique-st/data/`. With `BLAST_RS_PROF=1` it adds:
  - rdtsc cycle counters (TSC 2.688 GHz) around `wf.hit`, the ungapped
    kernels, the gapped wave rounds (lanes, scalar, replay), the lane
    engine's sweep sections, traceback waves and greedy;
  - Instant timers around the scan loop, unpack, `run_dps` and `finish_group`;
  - counters: seeds, extensions, probes, table hits, diagonal-hash chain
    steps, lane cells, idle lanes;
  - `BLAST_RS_PROF_SCANONLY=1`: an extra pass of `Lookup::scan` per chunk
    with an empty callback, timed separately (the pure scan cost);
  - `BLAST_RS_NOLANES=1`: forces the scalar gapped DP;
  - `BLAST_RS_PREFETCH=d`: the scan prefetch experiment (finding 3).

  Every instrumented run was compared with `cmp` against the uninstrumented
  output and was identical, including the prefetch and no-lanes variants.
- Two microbenchmarks in `~/rmfast-work/critique-st/data/microbench/`: the
  scan probe loop in isolation and the unpack loop.
- **Caveats.**
  - Three other review agents were running (load average 5-13 on 20
    hardware threads, among them an 8-thread `callcheck`). Absolute times
    vary by up to 1.5× between runs, so every comparison below is between
    adjacent paired runs.
  - Per-seed rdtsc adds roughly 50-75 cycles per seed, so instrumented runs
    are 1.3-1.7× slower than the baseline. The shares quoted below come
    from cycle counts inside one run. Where a share includes that overhead,
    it is marked "(instr.)".
  - There is no perf or valgrind here, so there are no hardware counters
    (cache misses, branch mispredictions). Those are inferred from timing.
  - The i7-12700H has P-cores and E-cores, and runs were not pinned (pinning
    was tried: it collided with the other agents' threads).

## Baseline (T=1, uninstrumented)

| workload | wall | units (prelim) | traceback | output | lookup + setup | notes |
|---|---|---|---|---|---|---|
| alu calls (216 RM calls, `callmany`) | 11.79 s | 8.63 | 2.03 | 0.63 | 0.38 | 87k rows, 29 MB |
| contigs calls (324, `callmany`) | 22.82 s | 17.03 | 3.44 | 1.24 | 0.88 | |
| gator heaviest call | 2.07 s | 1.88 | 0.135 | 0.047 | 0.003 | 332k gapped exts on lanes |
| chr21 1.2 Mb blastn vs edta (hash) | 3.72 s | 3.54 | 0.007 | 0.003 | 0.16 | |
| paeru 6 Mb blastn vs edta (hash) | 6.86 s | 6.27 | 0.002 | 0 | 0.53 | |
| zf-bn (3 kb vs 2.16 Gb) | 6.27 s | 6.20 | 0.029 | 0.015 | 0 | 150k gapped rounds, **all scalar** |
| g200k megablast vs zf | 1.19 s | 1.15 | 0.017 | 0 | 0.011 | scan-bound |
| 16S-bn / -mb / -dc | 2.03 / 0.65 / 1.99 s | 1.77 / 0.55 / 1.77 | 0.21 / 0.07 / 0.21 | | | |

The traceback and output decode fixes since array_review.md have landed:
zf traceback plus output is now 0.04 s, down from 4 s.

## Where the prelim time goes (instrumented shares)

| workload | scan only | ungapped (`wf.hit`) of which kernel | gapped DPs (lanes / scalar / replay) | unpack |
|---|---|---|---|---|
| alu calls | 0.52 s | 7.1 s (instr.) / 3.96 s for 46.6 M exts | 4.56 s (3.86 / 0.52 / 0.12) | 0.04 |
| gator heavy | 0.22 s | 1.43 s (instr.) / 0.68 s for 10.1 M exts | 0.89 s (0.82 / 0.01 / 0.04) | 0.02 |
| chr21 | 0.78 s | 2.53 s (instr.) / 1.48 s for 14.9 M exts | 1.13 s | 0.02 |
| paeru | 2.37 s | 5.49 s (instr.) / 3.27 s for 29.7 M exts (25.1 M approx only) | 1.94 s (1.72 / 0.09 / 0.07) | 0.12 |
| 16S-bn | 0.13 s | 0.29 s | 1.76 s (1.67 lanes) | 0.04 |
| 16S-mb | 0.05 s | 0.05 s | 0.41 s (greedy, scalar) | 0.03 |
| zf-bn | 2.3-3.9 s | 0.8-1.1 s | 0.4-0.8 s (all scalar) | 1.6-2.3 s |

Counts behind them:
- **alu:** 68 M seeds, 46.6 M exact extensions, 1.22 M saved (2.6%).
- **gator heavy:** 14.1 M seeds, 10.1 M extensions, 338 k saved.
- **paeru:** 39.8 M seeds, 29.7 M extensions, 854 k saved.
- **Diagonal hash (hash mode):** 1.8-2.0 chain steps per lookup, at most
  1,119-1,956 cells. **Not a lever.**

## Ranked findings

Gains are for the workload named, single thread. Each says how output
identity could be lost, if at all, and how it would be gated.

### 1. Exact ungapped extensions: 47 M per alu run, 97% discarded (RM calls, every rmblastn call)

- **Where.** `WordFinder::hit` → `extend_exact_any` → `SimdQuery::extend`
  (src/extend/ungapped.rs:745-760, src/extend/xdrop_simd.rs:159).
- **Evidence.**
  - alu: 46.6 M extensions at about 180 cycles each (excluding rdtsc), about
    3 s of the 11.8 s run (25%); 2.6% are saved. The same holds for the
    gator heavy call (10.1 M extensions, 3.3% saved, about 0.5 s of 2.07 s).
  - Outside the kernel, a seed costs about 50 cycles (diagonal lookup and
    insert, view). That is small.
  - The kernel is already SIMD *within* one extension, but "most extensions
    end in their first block or two" (xdrop_simd.rs header). So a call is
    dominated by fixed set-up and the two-pass structure, not by the 16-wide
    arithmetic.
- **What to do.** Vectorise *across* extensions:
  - Take the next K seeds of a chunk (K = 8-16) and run the pure part (word
    check, then the X-drop extension, a pure function of (q_off, s_off)) one
    extension per lane.
  - Then apply them in order through the diagonal logic, which stays
    sequential.
  - A speculatively computed extension whose seed turns out to be skipped
    (`s_off_pos < last_hit`, about 31% of seeds on alu) is wasted work, never
    a wrong result.
  - The only cross-seed dependency is `last_hit`. Assume each extension is
    not saved (97%) when deciding the batch's skips. When an extension in
    the batch *is* saved, re-run the decisions after it for seeds on the same
    diagonal: the same hash key, or the same array slot modulo `len`.
- **Gain (estimate, not built).** The kernel 2-3× cheaper per extension
  even after the 1.3-1.5× waste, which is 10-15% of every RM call
  (alu ≈ −1.2 to −1.8 s).
- **Identity.** Safe by construction: the extension function is pure, and
  `last_hit`, `flag` and saved order are applied in seed order. Gate:
  - `callcheck` / `tests/oracle/check_cli.sh` on alu, contigs and gator;
  - the e2e corpus;
  - the chunk digests (`ext_hash` is unchanged, since the same extensions
    are reported);
  - a debug mode that recomputes each committed extension with the scalar
    kernel and asserts equality.
- **Effort.** High (a new kernel, the speculation/commit loop, the array
  aliasing case). Kernel selection could use the in-run skip rate (rule-conformant).

### 2. The gapped lane engine: per-row bookkeeping ≈ the cell loop; lanes half empty; round barriers

- **Where.** `lanes::run_lanes` (src/extend/gapped/lanes.rs:395-833), fed by
  `run_subjects_waves` (src/extend/gapped/prelim.rs:174-253).
- **Evidence** (rdtsc per sweep section; one sweep = one row of every lane):

  | | lane cycles | inner cell loop | refill + imin/imax | row ends (i32) | fin / stray / stream top-up | lane fill | idle lanes at wave tails |
  |---|---|---|---|---|---|---|---|
  | 16S-bn | 5.75e9 | 47% | 7% | 14% | 17% | 62% | 0.8% |
  | gator heavy | 3.03e9 | 43% | 15% | 14% | 14% | 57% | — |
  | alu calls | 10.4e9 | 42% | 10% | 15% | 15% | 50% | **21%** |
  | paeru | 4.63e9 | 41% | — | — | — | 60% | — |

  - Lanes vs forced scalar (`BLAST_RS_NOLANES`) on the gator heavy call:
    dps 0.94 s vs 1.82 s, only **1.9×** for 16 i16 lanes.
  - A sweep averages 30-36 vector steps. The fixed per-row work (the lane
    fold and imin/imax over 16 lanes, the i32 row ends on two registers,
    `each_bit` loops, scalar `fill` of four planes per column per lane every
    `AHEAD` = 16 columns) adds up to roughly 500-700 cycles per sweep, as
    much as the cells themselves.
  - Fill (useful cells / (steps × lanes)) is 50-62%. On 16S the loss is
    almost all band-union waste: lanes' bands average 22.6 cells while the
    union averages 36.
  - On alu, 21% of lane-sweeps are idle lanes at the end of a wave round:
    the round barrier in `run_subjects_waves`.
- **What to do.**
  - (a) Cheaper sweeps:
    - a horizontal min/max of `lo_a`/`hi_a` and active bits as two vector
      ops instead of 16-lane scalar loops;
    - the row ends in i16 when narrow;
    - the query score planes precomputed once per setup (four i16 arrays
      over the query), so a top-up is a copy, not 4 scalar stores per
      column per lane;
    - a larger `AHEAD`.
  - (b) No round barrier: let the engine pull tasks from a feeder. When both
    halves of a subject's extension finish, record it (`Replay::record`),
    ask that subject's `Replay::next`, and refill the lane right away. Each
    subject's replay sequence is unchanged; only interleaving across
    subjects changes.
  - (c) Tighter band grouping: re-centre at a smaller `RECENTER`, or group
    lanes by band width.
- **Gain (estimate).** Lane time −30-40%:
  - 16S-bn and 16S-dc: −20-25% of the run;
  - alu and contigs: −8-12%;
  - gator heavy: −15%.
- **Identity.** None by design: every lane still runs the literal
  recurrence, and DPs are independent. Gate: the existing lanes-vs-scalar
  equality tests, the e2e corpus, the RM calls, and
  `BLAST_RS_NOLANES`-style A/B digests.
- **Effort.** (a) medium; (b) medium-high, because the traceback engine
  (`run_tb`) shares the code.

### 3. Scan on megabase queries is memory-latency bound; prefetching works (measured)

- **Where.** `Lookup::scan_contiguous` (src/seed/scan.rs:369-393) and
  `Chains::chain` (src/seed/sparse.rs:56-61): pv, then rank, then heads,
  then offs, four dependent loads per table hit.
- **Evidence.**
  - Pure scan cost: chr21 0.78 s for 16.8 M probes (46 ns/probe); paeru
    2.37 s for 101 M probes (23 ns/probe), with nearly every code present
    in a 4^11 table. The same loop on an L1-resident table costs 1.1-2.4 ns
    per probe (microbenchmark).
  - Experiment: prefetch `heads[i]` for the probe 2d steps ahead and
    `offs[heads[i]]` for the probe d steps ahead (d = 8). Output identical.

    | | d=0 | d=8 | d=16 |
    |---|---|---|---|
    | chr21 units (two paired runs) | 3.80 / 5.67 s | 3.01 / 4.38 s (−21% / −23%) | 3.18 / 4.60 |
    | paeru units | 6.38 / 7.10 s | 5.85 / 6.47 s (−8 / −9%) | |
    | gator heavy units (×3) | 2.18 / 2.01 / 2.01 | 2.30 / 2.12 / 2.13 (+5%) | |
    | alu calls units | 8.31 | 8.52 (+2.5%) | |
- **What to do.** Prefetch only when the table is larger than the cache:
  choose by the table's footprint (heads + offs bytes; a property of the
  input) against the machine's L2/L3 size, or by in-run measurement (time a
  chunk both ways). For Mb tables whose present-code fraction is high
  (paeru: almost all codes), a dense `heads` array indexed by code (16 MB
  at lut 11) removes the pv/rank step, one dependent load fewer. Choose it
  by fill ratio.
- **Gain.** Measured −21% (chr21) and −8% (paeru) end to end with the
  crude version; more with the dense table (not built).
- **Identity.** None (the same hits in the same order). Gate: the seed_scan
  gate digests and e2e.
- **Effort.** Low.

### 4. Genome subjects: every chunk unpacked to bytes for a few DPs; all gapped DPs scalar

- **Where.** `run_unit` → `unpack_padded` (src/engine/prelim.rs:25-31,
  195-200), `wave_bytes` (prelim.rs:121).
- **Evidence (zf-bn).**
  - 155 k gapped extensions over 483 chunks, so every 5 Mb chunk is
    unpacked: 2.16 GB at 0.8-1 ns/base, 1.6-2.3 s (instr.), about 25% of
    the run. `unpack_padded` calls `base_at` per base into a fresh
    allocation (new pages every chunk).
  - Microbenchmark, per-base vs a 256-entry LUT of 4 bytes: 0.80-0.87 vs
    0.36-0.40 ns/base (2.2×, page faults included).
  - The 4 MB wave budget holds less than one unpacked 5 MB chunk, so every
    wave has one chunk: 150,233 rounds, **0 on lanes**, all 154,968
    extensions scalar.
- **What to do.**
  - (a) LUT unpack into a reused buffer. Trivial, zero risk.
  - (b) Unpack only windows around each chunk's initial HSPs. The DP's
    subject reach is bounded by the query context length plus the longest
    gap run the X-drop allows. That is the same argument as the traceback
    windows (decode_ranges.md §2.2), applied to the prelim X-drop. Use a
    zero-page buffer as `blastna_search_windows` does. Then many chunks fit
    in one wave and the DPs run on lanes.
- **Gain.**
  - (a) about −1 s on zf-bn (−15%);
  - (b) about −1.5-2 s (−25-30%), plus whatever lanes save on the 0.4-0.8 s
    of scalar DP.
  - Nothing for RM calls or 16S (small subjects).
- **Identity.** (a) none. (b) yes if the window is too narrow: gate with a
  `BLAST_RS_WINDOW_CHECK`-style mode (DPs on whole and windowed subjects
  must agree), with whole-subject fallback when the bound cannot be shown.
- **Effort.** (a) low; (b) medium.

### 5. Scan probe and extender overhead on small tables (blastn word 11, megablast over big databases)

- **Where.** `scan_contiguous`, `word_at`, and `seed::extend_small_one_byte` /
  `extend_small` / `extend_exact` (src/seed/lookup.rs:105-214).
- **Evidence.**
  - zf-bn (SmallNa 8/4) does 540 M probes per pass, 13% present. The scan
    with the extender takes 3.9 s (instr.); forcing `Direct` takes 2.3-3.0 s.
  - So: about 4-5 ns per probe, and the extender about 12-20 ns per table
    hit. The isolated probe loop runs at 1.1-2.4 ns, and BLAST's aligned
    8/4 form (read two packed bytes) at 0.73 ns.
  - The extenders rebuild compressed query bytes per call: `cq.byte()` is
    4 `base()` calls with bounds tests. They also binary-search the context
    on every hit (`context_of`).
  - g200k megablast spends nearly all of its 1.15 s in the scan (0.53 ns/base).
- **What to do.**
  - Specialised scan loops per (lut, step) class, as BLAST's
    `s_BlastSmallNaScanSubject_8_4` etc. do (aligned byte reads when
    step % 4 == 0, no per-probe bounds tests: check once per chunk).
  - A precomputed compressed-query byte array (BLAST's
    `compressed_nuc_seq`).
  - A per-offset context table, or a context range carried with the chain.
- **Gain (estimate).** Scan 1.5-2× → zf-bn −20-30%, g200k −30-40%.
- **Identity.** None (same hits, same order). Gate: seed_scan gate (44
  table/scanner/extender combinations) and e2e.
- **Effort.** Medium.

### 6. Traceback: 4% of alignments on the scalar path take 42% of traceback

- **Where.** `traceback_waves` (src/traceback/list.rs:420-486).
- **Evidence (alu).**
  - Traceback is 2.03 s, 17% of the run.
  - Instrumented: lanes 3.51e9 cycles for 87,344 alignments (15 µs each);
    the scalar rounds 2.56e9 cycles for **4,021** alignments (236 µs each).
  - Scalar rounds are the wave tails (fewer pending than lanes): a few long
    lists with long alignments, one HSP per list per round.
- **What to do.** First find out which alignments these are: long L1/ERV
  alignments, lane evictions, or ambiguity rows (not verified). Options:
  - run tail rounds on the lanes when the tasks are long, since a
    partly-filled lane engine beats scalar for long DPs. Choose by task
    size, a property;
  - speculatively trace the next HSPs of a long list in parallel lanes and
    discard those found contained.
- **Gain (estimate).** Traceback −25-35% → alu and contigs −4-6%.
- **Identity.** None: lanes and scalar are proven identical, and speculation
  only discards. Gate: RM calls and e2e.
- **Effort.** Medium.

### 7. Approximate ungapped extension rebuilds query bytes every step (blastn hash setups)

- **Where.** `extend_approx_score` (src/extend/ungapped.rs:239-292): `pack(qb(..)×4)`
  per 4-base step.
- **Evidence.** paeru: 25.1 M approx-only calls of 29.7 M; the kernel total
  is 3.27 s (instr.), the largest single item in paeru. chr21: 12.3 M of
  14.9 M.
- **What to do.** One packed byte per query offset, computed once per setup
  with exactly this `pack` (so ambiguity codes alias identically). That is
  BLAST's own `compressed_nuc_seq` design.
- **Gain (estimate).** Approx cost −30-50% → paeru and chr21 −8-15%. No
  effect on rmblastn (exact extensions only).
- **Identity.** None if the precomputed byte equals `pack(qb(k),...,qb(k+3))`
  bit for bit; assert it in tests. Gate: e2e.
- **Effort.** Low.

### 8. Megablast greedy on short subjects

- **Where.** `greedy_gapped_alignment` / `greedy_align` (src/extend/gapped/greedy.rs:222-330, 673).
- **Evidence.** 16S-mb: greedy is 1.08e9 cycles (0.40 s), 67% of prelim.
  That is 137,616 sides at about 7.9k cycles each. Per-side allocation and
  zeroing (`Cyclic::new` 2 × 2,006 i32 and `max_score`) is 8% of it.
- **What to do.** Reuse a greedy workspace in `Scratch` (clear only the band
  used), worth 8%. The rest needs a closer profile (not done): the
  diagonal loop's per-d work, bounds checks in `Rows::get`/`set`.
- **Gain.** −5% (megablast on short subjects) for reuse; unknown beyond.
- **Identity.** Reuse: none if every read cell is re-blanked as now. Gate:
  e2e megablast cases.
- **Effort.** Low for reuse.

### 9. Tabular output: a String per cell

- **Where.** src/output/tabular.rs:1035 onwards (`let v: String = match c {...}`,
  `.clone()` of ids, `to_string()` of numbers).
- **Evidence.** alu: 0.63 s for 87k rows and 29 MB (7.2 µs per row,
  22 ns/byte), 5% of the run. contigs: 1.24 s (5%).
- **Also.** `stats` is a closure (`|| rmblast_stats(&row.qa, &row.sa)`,
  tabular.rs:1040), called once per statistics column
  (tabular.rs:1108-1116). RepeatMasker's `-outfmt` asks for 8 of them
  (score perc_sub perc_query_gap perc_db_gap ... kdiv cpg_kdiv transi
  transv cpg_sites), so each row's alignment is scanned 8 times.
- **What to do.**
  - Compute the statistics once per row (a `OnceCell` or an eager `let`
    when any statistics column is asked for).
  - Write each column straight into the output buffer (an itoa-style
    integer writer, `extend_from_slice` for ids).
  - Keep `output::text` for the floats, since their formatting is the
    identity risk.
- **Gain.** About −3% on RM calls (most of it probably from the 8× stats; not
  measured separately).
- **Identity.** Low risk, only if float formatting is touched (don't).
  Gate: output byte compare on the corpus and RM calls.
- **Effort.** Low.

### 10. Smaller items

- **Lookup build per RM call.** 1.7 ms (alu) / 2.6 ms (contigs) per call,
  3-4% of RM call time. Not profiled further.
- **`lanes::run` per call.**
  - It clears and resizes about 70 KB of ring buffers and allocates about
    20 small Vecs per call (src/extend/gapped/lanes.rs:410-455).
  - 1,228-5,692 lane rounds per run makes that tens of ms. Small, but free
    to remove (keep them in `Engine`).
- **DUST and setup.** 36-74 ns per query base (paeru 0.22 s / 6 Mb, chr21
  0.09 s / 1.2 Mb), 2-3% of those runs. Not a lever, consistent with the
  sdust-style implementation.
- **Diagonal hash.** 1.8-2.0 chain steps per lookup. Not a lever.
- **Bug (measurement only).** On the rmblastn / `rmblastn::call` path the
  `total` phase is never recorded. `BLAST_RS_TIMING` then prints
  `total 0.000 s` and percentages like `188428705700.0%`. `timing::add(7, ..)`
  is only in `run_with` (src/engine/mod.rs:97).

## Summary ranking (realistic workloads)

| # | finding | RM calls | blastn hash (Mb queries) | genome DB (zf) | 16S-like | effort | identity risk |
|---|---|---|---|---|---|---|---|
| 1 | cross-extension SIMD ungapped | **−10-15%** | small (approx path) | — | small | high | none (speculate + ordered commit) |
| 2 | lane engine sweeps, barrier, fill | −8-12% | −5-10% | — | **−20-25%** | med/high | none |
| 3 | scan prefetch / dense heads | 0 (select off) | **−8-23%** (measured) | — | 0 | low | none |
| 4 | LUT + windowed unpack | — | — | **−15-30%** | — | low/med | windowed: gate with check mode |
| 5 | specialised scanners, extender tables | small | small | −20-30% | small | med | none |
| 6 | traceback scalar tail | −4-6% | — | — | — | med | none |
| 7 | precomputed packed query (approx) | — | −8-15% | small | — | low | none (assert equality) |
| 8 | greedy workspace reuse | — | — | — | mb −5% | low | none |
| 9 | tabular writer | −3% | — | — | — | low | low |

## Not verified

- No hardware counters: cache-miss and branch explanations (findings 3 and 5)
  are inferred from timing and the prefetch experiment.
- Gains for 1, 2, 4b, 5, 6, 7 are estimates from the measured shares; only
  finding 3 (prefetch) and the unpack LUT (microbenchmark) were built.
- The prefetch experiment is crude (a fixed distance, always on). Its
  selection rule and the dense-heads variant were not built.
- Which traceback alignments go scalar (finding 6), and why greedy costs
  7.9k cycles per side (finding 8), were not investigated.
- Lookup build, query reading, database open and the merge for split
  queries were not profiled beyond phase timings.
- Timings are noisy (other agents running). Every comparison is between
  adjacent paired runs; the instrumented shares carry rdtsc overhead.
