# Subject pieces, part sizing and a shared traceback view (plan, 2026-11-15)

Status: steps 1-5 implemented (2026-11-15; see "Implemented" at the end). Step 6 is open.

Sources:
- the w03 investigation (`~/rmfast-work/agent-w03/REPORT.md`);
- the db-layer study (`~/rmfast-work/agent-dbread/REPORT.md`, which includes `prototype.diff` with chunk pieces, identical in 7 of 7 checks).

Rule to meet: threaded mode is at least as fast as the disk-partition baseline (`bp`) at the same core count.

## What is wrong today
1. **Units never smaller than a subject.**
   - `prelim::units` (src/engine/prelim.rs:95-117) cuts only between subjects. Gator's oid 0 (487 Mb, 20.7% of the work) is one unit, so prelim speed-up is capped at about 4.8× at any T.
   - That is most of w03's slowdown. Measured: prelim wall = the oid-0 unit's time, 39.09 s vs 39.03 s.
   - `part_count` (src/engine/mod.rs:621-631) assumes ⌈db / 256 kb⌉ units (8,953 for gator, against 15 real ones), so it picks G = 1.
2. **One big lookup table costs 1.5–1.9× more per seed hit** past a few thousand short probes (cache, inferred). At 1,600 probes (52 kb of query) one table and 16 tables cost the same.
3. **One part holds the whole run's hits.** That is 300–400 bytes per output line, about 30 GB for w03's 94 M lines. The text is formatted into one `Vec` (src/bin/blastn.rs:162), and nothing is written until the end.
4. **Traceback decodes subject windows per group.**
   - 60 HiFi reads at T = 8 decode 65 GB (each chromosome about 49 times): 21% of CPU.
   - `max_bytes` (tback.rs:203) closes a group after one big subject, so that subject's lists trace on one thread.
5. **`Writer::write` walks all nq lists per subject** (src/hits/writers.rs:42): O(nq × subjects). This is negligible for w03, but it will show on many-subject dbs (w04's 16S).

The db read itself is not a problem: about 30 µs to open, about 100 ns per subject, and 0.03–0.15 s per pass over gator's 2-bit data. Of the native-layout ideas, only an 8-bit copy pays (step 6).

## Steps, in order
Each step is exact: output identical at every G, T and schedule.

### 1. Subject pieces: units cut at BLAST's 5 Mb chunk boundaries
- A unit becomes a list of pieces, each one subject's chunk range [c0, c1). When T > 1, a subject longer than the unit size is cut into pieces; shorter subjects are grouped as today, and T = 1 is unchanged.
- A piece covering part of a subject returns its chunks after the gapped DPs, unfinished. `commit` holds them by OID, and when all of a subject's chunks have arrived it sorts them by chunk index and runs `finish_group` once. It then does the chunk events, digest numbering and `writer.write` as for an uncut subject.
- In ordered commit the subject goes out at its last piece's position (BLAST's order); unordered commit is unaffected.
- **Why it is exact:**
  - default mode: `subject_done_len` clears the exact diagonal state per chunk, and each unit starts from `reset_unit`;
  - array mode: offsets grow by chunk length + window;
  - hash setups stay serial and uncut.
- **Fix `part_count`:** count the units that can actually be cut (Σ⌈len / min(unit, 5 Mb)⌉; 654 chunks for gator) instead of bases / 256 kb.
- **Measured (prototype, T = 8):**
  - 200 probes vs gator: 48.6 → 34.5 s (efficiency 42% → 59%); prelim 39.1 → 25.9 s against a 24 s ideal;
  - 60 reads vs gator: 16.7 → 15.0 s.
- **Risks:** that the array-mode offsets and the INT4_MAX/4 reset really are invisible; the chunk-order fold; wholly masked chunks under `-db_soft_mask`.
- **Gate:** a randomized unit test over unit sizes × chaos schedules × db masks against T = 1, plus local before/after on w03 slices, h60, r200 (16S), s01–s04, warts and culling.

### 2. Part size from the query side: cap a table's size
w03 needs G ≥ T even with step 1: for CPU (the per-hit inflation), for memory, and so output can stream. Both forms below follow the rule (input properties or in-run measurement); the choice is yours.
- **(a) Input property:** cap a part's unmasked query bases so the table plus the query kernels (~10 B per query base) fit the L2 size read from sysfs. That is a few hundred short probes on Anvil (512 kB L2) and about 1–2 k here.
- **(b) In-run:** the first part runs at size (a), measures ns per seed hit and held bytes per query, and later parts are sized from those.
- **Floor, in both forms:** keep each part's work ≥ 10 × the per-part db scan floor (db bases × scan ns/base, measured on the first unit). That stops megablast reads vs gator from being cut below about 8–10 reads per part. On libraries the floor is 2–14 ms, so it never binds.
- **Recommendation:** (b), with (a) as its starting size. (a) alone fixes w03; (b) keeps it right on machines and inputs we haven't measured.
- **Measured (bp-style G at T = 1):** 10,000 probes 1037 → 543 CPU-s, memory 10.9 → 0.54 GB; 5,000 probes 441 → 305 CPU-s.

### 3. Output streams per part, in query slices
A part's results are formatted and written per slice of queries as it commits (in order), not as one buffer. With step 2, memory is bounded by the parts in flight, and out.tsv grows during the run.

### 4. A shared decoded view for the traceback, and groups cut by lists
- Each subject the traceback touches is decoded once per run into a shared, read-only blastna buffer, under a memory bound; past the bound it falls back to today's windows.
- Traceback groups are then cut by (subject, query) lists rather than whole subjects, which removes the `max_bytes` one-big-subject group.
- Hard masks are applied inside the cache. `Subj::whole` is already the reference that `BLAST_RS_WINDOW_CHECK` compares against.
- **Measured (emulated, 60 reads, T = 8):** 98 → 76 CPU-s, 16.7 → 13.1 s wall with step 1, 4.6 → 3.2 GB peak.

### 5. `Writer::write` at O(list size) per subject
Small and local.

### 6. Optional: a native 8-bit side file (decide after step 4 runs on Anvil)
- Per subject `[15][blastna][15]` plus padding, with native-endian u64 offsets. A header ties it to the `.nsq` (size, mtime, offset hash).
- Built by blast-rs makeblastdb (about 0.27 ns/base extra) or an index step, and used only when it matches. Standard BLAST dbs are still read and written.
- Gain over step 4: no decode per run (about 0.6 s parallel on gator) and pages shared between processes (MaskerAide's pool, disk partitions).
- Cost: 4× the disk (gator 2.35 GB).
- Not used with `-db_hard_mask`.

Not doing: native-endian offsets, columnar headers, precomputed ambiguity or chunk tables, a single file, a 4-bit copy. Each measured ≤ 1 ms per part.

## Expected effect
| shape | steps 1–3 | step 4 |
|---|---|---|
| w03: short probes vs a few huge contigs | prelim cap gone; G ≥ T as in bp, with ~half the CPU of one part and flat memory; output streams | 0–3% |
| w10: long reads vs genome | prelim cap gone (one part is enough for reads) | about −21% CPU, −1.5 GB; the traceback parallelizes |
| w04: 16S, many short subjects | step 2's floor keeps parts sensible; step 5 removes O(nq × subjects) | — |
| repeat library vs slices | unchanged (parts cost 2 ms) | — |

## Validation
- **Locally:** the gates above per step, plus before/after timings on w03 slices (`~/rmfast-work/agent-w03/q/`), h60 and r200.
- **On Anvil:** rerun w03, w10 and w04 for `bt`/`bl` against `bp` at T = 16/32/64. The target is bt ≤ bp wall at equal cores.
- **To watch on Anvil:** scan and traceback CPU grew with T on the workstation (163 → 192 CPU-s; 47 → 61). That looks like hybrid cores or memory bandwidth, not our code, and needs checking on real nodes.

## Implemented (2026-11-15)
Steps 1-5 are in; step 6 is still to decide. Output was identical to develop 64f9a8d in every check below.

### What was built, and how it differs from the plan
- **Step 1:** `prelim::units` returns lists of `Piece`s; `UOut::Part` and the `Pending` map live in `commit`; `db_units` feeds `part_count`. Cuts happen only when T > 1 and the subject has more than one chunk.
- **Step 2:** `-part-rule measure` is the new default (`engine/sizing.rs`, `run_measured`); `axis` and `load` remain options.
  - **First part:** a quarter of the cache size, where the cache size is L2 / 10 B per unmasked query base (`BLAST_RS_PART_CACHE_BASES`).
  - **Floor:** a fitted model (scan ns against bases and seed hits) failed on w03-like input: seed hits track bases, so the fit read the whole cost as floor (233 CPU-s per scan against about 4 s). The floor is now measured directly. The first part probes each chunk a second time, presence tests only (`Lookup::probe_only`, no chains or extensions), and that time is taken out of the part's CPU.
  - **The rest:** cut at `min(memory cap, max(floor size, cache size))`, with at least the axis rule's count.
    - floor size: the scan at most 5% of a part's CPU;
    - memory cap: 512 MB per part for twice the first part's hit-list bytes per base (`BLAST_RS_PART_BYTES`).
  - `BLAST_RS_TIMING` prints a `timing sizing` line.
  - **Revised after the first Anvil grid (2026-11-15).** w05/w06 (76 bp RNA-seq reads vs gator) ran slower in default mode than in warts mode on one-thread partitions (w05 at P = 16: 367 s against 140 s).
    - **Reproduced** on 62.5k real reads at T = 1 with Anvil's cache size: 56.1 s and 54 parts, against 24.3 s for warts.
    - **Why:** the floor (presence tests alone, 0.24 s) missed the per-hit scan work, so the real fixed cost per part is about 0.6 s. Part A was also charged the run's one-time costs (the shared-subject decodes, and first touches of the database), which put the per-base cost about 10× too high.
    - **Now:** the database pages are touched before part A, and the shared-subject decodes are timed (`sizing::Once`) and left out of the measurement. A second part B, at the cache size, is measured alone, and the line through A and B gives the fixed cost and the per-base cost; the floor probe is gone. When at most one cache-sized part per thread is left after A, B is not measured and the rest is cut at the cache size, within A's memory cap.
    - **Measured:** 62.5k reads at T = 1, 56.1 → 24.2 s (4 parts); at T = 8, 6.0 s. h20 5.6 s, p200 29.8 s and p1600 274.3 s are unchanged. Output was identical in every check.
  - **Second Anvil grid (6a985e0), three more fixes:**
    - **CPU clocks.** w05 at 64 partitions: one process fitted a 0.08 s fixed cost and ran 72 parts (78 s against 43 s for warts). The one-time decodes were timed in wall time, and a decode that waited for a core was taken off part A's CPU. Parts are now measured with `CLOCK_PROCESS_CPUTIME_ID` and the decodes with `CLOCK_THREAD_CPUTIME_ID` (ns resolution, not /proc's 10 ms ticks). With 16 concurrent one-thread processes on 25k reads each, the fixed-cost estimates stayed between 0.63 and 1.36 s (3–7 parts); default and warts took the same time (mean 26.9 vs 27.7 s, max 29.4 s each) with identical output.
    - **Small inputs are one part.** w03 at 16 partitions (20 kb of probes each) ran as part A (13 kb, 463 s) plus the rest (7 kb, 320 s): 783 s against warts' 590 s. For blastn-short against gator a part's scan costs about 145 CPU-s. An input of at most two first parts now runs as one part.
    - **Look-ahead bounded by held bytes, not parts.** w10 threads (T = 16): the slowest parts took 416 s against a 9 s median, and with at most 4T = 64 parts ahead of the oldest uncommitted one, the helpers idled behind it (60% CPU use, 3,210 s of commit wait). With a spill directory, helpers may now run ahead over every part. Finished parts wait in memory up to the old bound (4T × the 64 MB per-part threshold), then on disk. Library callers without a spill directory keep 4T.
  - **Third grid (74de8de), w10 threads at T = 16:** 25.6 min (from 33.1; bp16 29.6), 76% CPU use, nothing spilled. Two findings:
    - **The caller's own parts stalled.** Part 0 (the caller's, 18 reads) took 1,295 s, against 288 s for the same reads in the previous run; comparable reads take 22 CPU-s at T = 1 locally. The caller is outside the pool. Each setup built its lookup table through `pool.install`, which from outside the pool queues the build on the injector and blocks until a busy worker takes it, and its nested streams' spawns went to the injector too, with the scope's end waiting for each. Inside a part both now run on the calling thread (the build is serial there anyway: `join_ok`). Locally (h300, T = 16, Anvil cache) the caller's part 0 went from 44.4 s, the whole run, to at most 8.3 s per caller part; output identical.
    - **Memory: 29 GB peak (12.5 GB in the previous run).** Not the held results (4 GB budget, tiny output, nothing spilled). Locally 16 concurrent 300 kb parts peak at 4.9 GB, and one malloc arena saves only 0.5 GB, so arena retention is not the main cause there; prelim lists are 25–45 MB per part. Anvil's slow parts (400 s) are probably repeat-heavy reads whose working sets now overlap, each part on one thread. Per-part lines now carry `prelim_mb` (the part's largest preliminary hit lists) and `heap_mb` (glibc's heap in use, against `rss_mb`); `diag.sh` lists the largest. A memory bound on parts in flight waits on those numbers.
  - **Still open from that grid:** default-mode scan cost on blastn-short probes is about 8% above warts' (p200, T = 1, one part: units 154.6 vs 142.7 s), and w03 at 32 and 64 partitions shows 11–23%; the cause is a scan-kernel question. System time per process on Anvil (8.2 s vs 2.2 s for warts at 64 partitions) is not reproduced locally.
- **Scheduler change** (`seq::sched::caller_first`): with no helper started yet, the caller used to merge its whole look-ahead window into one run. In a measured run, one part's units kept the pool busy, and the caller ran the other part's ~32 units serially (235 s against 53 s for the helper's part). It now merges one item and looks again.
- **Step 3:** the blastn CLI formats and writes each batch in query slices of about 64k rows.
- **Step 4:** `Run::subjects` (`SubjCache`) holds subjects of at least 1 Mb, decoded whole and shared by every traceback group and part of the run. The budget is 512 MB per thread (`BLAST_RS_TB_SUBJECT_BYTES`; 0 turns it off), first come first kept. A shared subject adds no decode bytes to a group, so its lists group by count. `BLAST_RS_WINDOW_CHECK` turns sharing off, so its window checks still run.
  - **Bounded (perf/tb-bounded, 2026-11-19):** `engine::subjcache::SubjCache` replaces first-come-first-kept with reference counting. The map holds weak references; a traced piece takes its subjects when it starts (not when the groups are built) and drops them when it ends, so a subject lives only while some group in flight reads it. Bytes held stay within a run-wide budget: 768 MB per thread (6 GiB at T = 8, 3/8 of the memory rule; since fed4473 never more than half of physical memory, `-subject-memory GB` sets it; since 2026-11-19 the default is 1.33 GiB per thread, 2/3 of the rule; since 2026-11-20 128 MB per thread, which measured no wall-time cost against 1.33 GiB in one-thread partition-shaped runs (gator HiFi 50 reads 57-60 s, probes 50 39-41 s, output identical; sys time 2.6 -> 4.8 s on HiFi; ~/rmfast-work/budget/run.log) while Anvil P=64 partition runs held up to 64 x 1.33 GiB; `BLAST_RS_TB_SUBJECT_BYTES` sets the total, 0 turns sharing off). Subjects of 1 Mb or more are shared whole. Subjects from 90 kb to 1 Mb are packed into partitions of consecutive OIDs (64 MB each), decoded and freed together. Shorter ones are decoded whole per group, as before. A subject no piece holds stays decoded while the budget has room and is dropped (least recently released first) only when an admission needs its bytes (`BLAST_RS_TB_SUBJECT_LINGER=0`: freed with its last holder; on gator HiFi that re-decoded the genome 18 times, 41 GB). A subject that does not fit when its piece starts is read in that piece's windows, never waited for; a worker's window arena keeps at most 64 MB between pieces (a fallback piece's windows took RSS from 3.7 to 7-8.5 GB at a 0.5-1 GB budget). `BLAST_RS_WINDOW_CHECK` keeps long subjects in windows and asserts that every shared subject or partition slice equals `blastna_search`. `BLAST_RS_TIMING` prints requests, fallbacks, decodes, and decoded and peak held bytes.
- **Step 5:** `Writer::write` (collector) does a stable sort of the list by query, then one heap update per query run.

### Identity: md5 of `-outfmt 6` against develop 64f9a8d
- **Settings:** T = 1, 4, 8; 5 Mb units (`BLAST_RS_UNIT_BASES`); the chaos schedule with 5 Mb units.
- **Cases:**
  - s01, s03, s04 (E. coli);
  - mh2 (`-max_hsps 2`), cull (`-culling_limit 2`);
  - dc (dc-megablast vs athal), dcw (the same with `-warts-and-all -query-parts 1`);
  - rm (rmblastn, 20 gator slices vs EDTA, RepeatMasker options);
  - r200 (16S);
  - h20 (20 HiFi reads vs gator, w10 options), p200 (200 w03 probes vs gator; at T = 8 and with 5 Mb units only).
- **Also identical:** `-outfmt 7` on p200 and the 1,600-probe run.
- `cargo test --lib`: 94 passed. Clippy count unchanged (148).

### Timings (workstation, T = 8, against develop 64f9a8d)
| case | old | new |
|---|---|---|
| p200: 200 probes vs gator | 45.3 s, 1.75 GB | 30.4 s, 3.5 GB (the shared subjects) |
| p1600: 1,600 probes vs gator | 408.6 s, 6.5 GB | 274.7 s, 5.8 GB |
| h20: 20 HiFi reads vs gator | 5.51 s, 4.3 GB | 5.68 s, 3.2 GB |

**p1600's sizing:**
- First part: 1,003 probes (32.8 kb), 1,160 CPU-s. Floor 3.5 s per scan. 880 MB of hit lists, so the rest were cut at 10 kb (2 parts).
- The first part runs alone, and with 1,600 probes it is most of the run. At w03's 10,000 probes the measured parts carry most of the work.

**h20:** the first part measured a 0.31 s floor. The rest were cut at the cache size, giving 3 parts. Before step 4 this case was 6.6 s, because each part decoded the chromosomes again.
