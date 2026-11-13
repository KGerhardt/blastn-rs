# Memory sharing structures: critique (2026-11-13, HEAD efe6eb3)

Scope: what is shared between threads and between calls, what gets
duplicated, copied or reallocated, how memory grows with threads and with
concurrent calls, and a ranked list of things to change. None of the
proposals change output; each one says what identity risk it has.

## 0. Method and measurements

* Release binaries in `~/rmfast-work/build/blast_rs-target/release` (built
  from efe6eb3). RSS was sampled every 10 ms from `/proc/<pid>/status`, so
  `RssAnon` (our allocations) and `RssFile` (the mmapped database) are
  measured separately. Everything ran under nice 10, one run at a time, with
  data on ext4. Three other review agents were running at the same time, so
  wall times are noisy. Memory figures repeated to within about 5%.
* Instrumented worktree: `~/rmfast-work/critique-mem`, with its patch in
  `~/rmfast-work/critique-mem/memtrack.patch` and its build in
  `~/rmfast-work/critique-mem-target`. It adds a feature-gated global
  allocator that tags every allocation with the region the allocating
  thread is in, and records live bytes per tag, each tag's own peak, the
  per-tag breakdown at the global peak, and the number of allocations of
  128 KB or more. Its output was byte-identical to production on every run.
  Note that "live" counts the *requested* bytes, so it includes Vec growth
  slack and untouched calloc pages, which RSS does not.
* Workloads:
  * RepeatMasker call sets through `callmany <run> -threads T` (run with
    `rmblastn::call_many`): `alu_chr21_1M` (216 calls), `contigs_chr21_400x5k`
    (324 calls) and `gator_slice` (106 calls). The `gator_slice` library
    (`edta_gator.fa`) has 8301 subjects and 16.9 Mb; queries are about 60 kb.
  * blastn: `zf-bn` (g3k.fa vs zf, 2.16 Gb, 84 subjects), `g200k-mb-zf`, and
    `paeru-bn-edta` (a 6 Mb query, split into 6 chunks).

| run | T | wall | peak RssAnon | RssFile | live peak (memtrack) |
|---|---|---|---|---|---|
| callmany alu | 1 / 8 | 13.8 / 2.3 s | 46 / 83 MB | 5.5 | 51 / 58 MB |
| callmany contigs | 1 / 8 | 23.6 / 4.8 s | 84 / 130 MB | 5.5 | 89 / 92 MB |
| callmany gator | 1 / 8 | 108 / 20.5 s | 86 / 231-241 MB | 9.3 | 84 / 149-151 MB |
| blastn zf-bn | 1 / 8 | 5.5 / 1.2 s | 11-19 / 166-169 MB | 520 | (1.9 GB / 0.76 GB virtual, see F7) |
| blastn g200k-mb-zf | 8 | 1.0 s | 20 MB | 520 | |
| blastn paeru-bn-edta | 1 / 8 | 7.1 / 2.1 s | 78 / 262 MB | 8.7 | 92 / 268 MB |

Breakdown of the callmany gator live peak at T=8 (149 MB), in MB:

| region | at global peak | own peak |
|---|---|---|
| call outputs held by call_many | 41 | 59 |
| gapped-stage tries (Replay) | 31 | 49 |
| scan inits / group bookkeeping | 27 | 46 |
| unpacked chunks | 22 | 32 |
| lookup | 8 | 15 |
| kernels + word finder | 6 | 6 |
| harness inputs | 6 | 6 |
| kept HSPs (Replay) | | 0.2 at T=1 |

## 1. What is shared, and what is not

| structure | sharing | lifetime | scales with |
|---|---|---|---|
| `Target` / `SeqDb` (`db/target.rs`, `db/seqdb.rs`) | `Arc` per `-db` in `Libraries` (rmblastn API); mmapped, file-backed | process (never evicted) | DB files: page cache, not anon |
| `Run` (`engine/setup.rs:30`): matrix, space, scratch stack | one per call | call | calls in flight |
| `Run::scratch` (`setup.rs:46`): DP `Workspace` and lane `Engine` | stack shared by the call's threads; high-water buffers kept until the call ends | call | threads of the call, times calls |
| `Lookup`, `QueryKernels`, `CompressedQuery`, `GapSetup` | built once per setup and borrowed by helpers (scoped spawns, `seq/sched.rs`) | setup | concurrent setups (split chunks, batches, calls) |
| `WordFinder` (diagonal state) | one per helper per setup (`prelim.rs:502` stack); rebuilt for every setup | setup | helpers times setups |
| unpacked subject chunks | per unit, bounded at 4 MB plus one chunk (`prelim.rs:121`); a fresh `Vec` per chunk | wave | threads |
| inits, tries, HSPs per chunk (`ChunkWork`) | per unit, until `finish_group` | **unit** (in hash mode, the whole DB) | unit size |
| traceback groups | built for all lists up front; subjects decoded by the worker | batch | lists in batch, threads in flight |
| `QueryRecord`s (residues, lcase) | whole query file read before searching (`engine/mod.rs:92`) | run | query file size |
| `QueryBatch` (buf, nomask, masks) | per setup; split batches build **all** chunk setups first (`mod.rs:237`) | batch | query size |
| `SubjectInfo` / `TaxCols` cache (`tabular.rs:851`) | per `TabularWriter`; never evicted | run (blastn) / call (rmblastn) | distinct hit subjects |
| call outputs | `call`: one `Vec<u8>`; `call_many`: **all** held until the last call ends (`rmblastn.rs:130`) | call set | total output |
| ULTRA handles (`ultra.rs:95`) | thread-local per (thread, params); never freed | thread (process) | threads that ever masked |
| worker pools (`seq/pool.rs`) | process pool per thread count, cached forever; caller pools for the library API | process | |

What already works well: the database is shared via `Arc` and mmap, and it
never shows up in anon memory. Read-only setup data (lookup, kernels, gap
parameters) is borrowed by every helper rather than copied. Scratch DP
buffers are reused across a call's units and groups. Traceback decodes
subjects only inside windows. The 4 MB wave budget bounds unpacked bases.
Pools are cached rather than created per call.

## 2. Findings, ranked by expected gain

### F1. Large short-lived buffers make glibc keep heap per thread (allocator retention)

Evidence:

* zf-bn at T=8 peaks at 166-169 MB RssAnon with production defaults, and at
  **26-33 MB** with `MALLOC_MMAP_THRESHOLD_=131072`. Output is identical and
  wall time is unchanged (1.17-1.22 s against 1.17-1.21 s).
* At T=1 the same comparison is 19 MB against 11 MB.
* callmany gator at T=8: 231-241 MB against 199 MB with the threshold fixed.
  `MALLOC_ARENA_MAX=1` gives 195 MB but is slower (30 s against 25 s).
* memtrack on zf-bn T=8 shows the cause. The unpack step made **474
  allocations of 128 KB or more, totalling 2.06 GB** (one `Vec` per subject
  chunk, about 4.4 MB each, `prelim.rs:25 unpack_padded`), against a live
  peak of only 37-45 MB.
* glibc's dynamic mmap threshold rises to the size of the first freed
  mmapped chunk. After that, every chunk buffer of a few MB comes from the
  allocating thread's arena, and the arena keeps the space after the buffer
  is freed. That costs about 17 MB of RSS per thread here: roughly 1.1 GB at
  64 threads, and about 11 MB per thread on the call workload.

Proposed changes:

1. **Recommended.** Reuse unpack storage: one growable byte arena in
   `Scratch`, holding the wave's chunks as ranges, sized by the budget plus
   the longest chunk and reused for every wave. This removes the churn
   itself, so the result no longer depends on the allocator. The same
   applies to `blastna_search(_windows)` buffers in traceback (F7).
2. Cheaper stopgap for the binaries: call `mallopt(M_MMAP_THRESHOLD,
   128 KiB)` once at start (libc FFI, next to `pin_global`). A library must
   not set this for its host, so document it for MaskerAide.

Identity risk: none (storage only). Effort: change 2 is trivial; change 1 is
low to medium.

### F2. Gapped-stage "tries" are recorded for every extension, but only the digest observer reads them

Evidence:

* `extend/gapped/prelim.rs:102` (`Replay::record`) pushes a 40-byte `Try`
  for every extension. `finish_group` uses them only under `want`
  (`engine/prelim.rs:278`).
* callmany gator at T=1: tries peak at **15.7 MB**, while the HSPs actually
  kept peak at 0.2 MB.
* At T=8: 49 MB own peak, of which 31 MB is live at the global peak (21% of
  the 149 MB live peak). This matches the RMBlast profile, where about 98%
  of extensions are discarded.
* Traceback has the same pattern with `TbTry`, which only feeds
  `obs.traced`.

Proposed change: give `Replay` / `run_subjects_waves` / `run_subject` a
`record_tries` flag (`ctx.events`, which is `O::DIGESTS`, false for `()`).
Do the same for traceback tries.

Identity risk: none. Tries never reach output, and the digest gates still
get them. Effort: low.

### F3. Hash-mode setups hold every chunk's inits and DP results for the whole database

Evidence:

* A query longer than 8000 bases (every RepeatMasker call, about 60 kb)
  puts the word finder in hash mode. `units(..., 1)` (`prelim.rs:489`) then
  cuts units of up to 64 MB (`UNIT_BASES`, `prelim.rs:85`). In practice the
  whole library is one unit.
* `run_unit` keeps `group` (`prelim.rs:144`) until `finish_group` at the end
  of the unit: every chunk's inits, tries and HSPs. Inits are kept even
  after `run_dps` has used them, only for an emptiness test and the
  observer.
* Measured on callmany gator at T=1: inits and bookkeeping peak at 10.5 MB,
  and tries (F2) at 15.7 MB. That is O(library) per call, against about
  0.2 MB of kept HSPs.

Proposed change: after each `run_dps`, run `finish_group` for the subjects
whose chunks are all done, push their `SubjOut`, and drop their inits,
tries and raw HSPs (keep a `had_inits` bool). The `SubjOut` list stays in
order, so `commit` is unchanged. Together with F2, a call's in-flight state
becomes O(wave) plus its prelim lists, instead of O(library).

Identity risk: none. `finish_group` is a pure per-subject function, and the
commit order is unchanged. Effort: low to medium.

### F4. `call_many` holds every call's output until the whole set ends

Evidence:

* `rmblastn.rs:130` keeps a `Mutex<Option<Result<Vec<u8>>>>` per call and
  returns all of them at the end.
* Outputs are 29 MB (alu), 49 MB (contigs) and 42 MB (gator), but their
  requested capacity reaches **67 MB** (contigs) and 59 MB (gator), because
  `out` grows by doubling and is never shrunk.
* This is 41-67 MB of live peaks that are 58-149 MB, i.e. 45-75% of all
  live memory on the call workloads. It grows with the call set's total
  output (qseq and sseq columns), not with threads. A genome-sized call set
  would hold gigabytes.
* MaskerAide today (`~/rmfast-work/rs/rmpr/src/rmfast.rs:801`) uses `call`
  per batch thread and parses each result straight away, so it is not
  affected yet. `call_many` is the intended path, though.

Proposed changes:

* Add `call_many_with(calls, libs, pool, sink: impl Fn(usize, Result<Vec<u8>, String>) + Sync)`,
  which delivers each result as it completes; the caller orders by index if
  it wants to. Keep `call_many` as a wrapper.
* Call `out.shrink_to_fit()` at the end of `call_with`.

Identity risk: none. Effort: low.

### F5. Split-query batches: all chunk setups are built up front, and each concurrent chunk job costs about 40 bytes per query base

Evidence:

* paeru-bn-edta (6 Mb, 6 × 1 Mb chunks): **78 MB at T=1, 262 MB at T=8**
  (3.4×). The live peak is 268 MB.
* memtrack own peaks at T=8, per region: lookup 142 MB, about 24 MB per
  chunk job. Of that, the `words: Vec<u64>` (8 B per position, both
  strands) is 16 MB grown by doubling (`scan.rs:186`), and the `offs` copy
  built while `words` is still live (`sparse.rs:24`) is 8 MB.
* Kernels plus word finder take 72 MB, about 12 MB per chunk. `SimdQuery`'s
  `self_sum: Vec<i32>` (`xdrop_simd.rs:134`) alone is 8 MB, 4 B per
  position; the largest per-setup query structure.
* Chunk `QueryBatch`es take 30-50 MB:
  * `mod.rs:237` builds every chunk's setup before any of them runs.
  * Each setup has a `nomask` copy of its buffer (`layer.rs:511`), 2 B per
    base. Only the ungapped re-evaluation reads it, and that never happens
    in a gapped search: traceback uses the full setup's copy.
* `run.map(&jobs, run_setup)` (`mod.rs:268`) collects every chunk's lists
  before merging them in order.
* Megablast's 5 Mb chunks put this at roughly 200 MB per concurrent chunk
  job.

Proposed changes:

1. Build each chunk's setup inside its job, so only the jobs in flight
   exist.
2. Skip `nomask` on chunk setups when `gapped_calculation` is set.
3. `words.reserve(estimate)` (Σ segment lengths is already computed by
   `estimate`), and write `offs` in place, or drop `words` before the
   `pv`/`heads` pass.
4. Merge lists in the commit step (`caller_first` with an ordered step) so
   at most a window's lists are held.
5. Consider computing `self_sum` per block, or on the fly. This touches the
   hot kernel, so measure it first.

Identity risk: none for changes 1-4. Change 5 is a kernel change and should
be verified with the gates. Effort: medium.

### F6. The whole query file is resident before searching starts

Evidence: `run_with` reads every record first (`engine/mod.rs:92`,
`read_for`), and `recs` lives for the whole run: residues at 1 B per base,
plus titles and lcase runs. paeru at T=1 has 24 MB in the untagged region,
mostly the 6 Mb of records plus reader buffers. A 3 Gb genome as a blastn
query would hold about 3 GB of residues alone, more than the 2 GB that one
Anvil thread gets. BLAST streams its query batches. RepeatMasker calls
(60 kb) are unaffected.

Proposed change: stream the records batch by batch. Fixed and perf-mode
batching need only `lens`. `QueryIds::all` (duplicate-id checks) needs ids,
not residues. Tabular output needs residues only for its own batch.

Identity risk: low, provided id numbering and warnings are kept. Effort:
medium to high.

### F7. Traceback decode buffers depend on calloc returning untouched pages

Evidence: `db/target.rs:84` (`vec![0u8; n + 2]`) allocates full-length
subject buffers and fills only the windows. On zf-bn that is 1.9 GB virtual
at T=1 and 0.76-1.1 GB at T=8 (54 allocations of 128 KB or more). RSS is
fine *only* because glibc serves buffers that large with a fresh mmap.

For subjects between 128 KB and the dynamic threshold (up to 32 MB), the
buffer can be carved from an arena, where calloc may memset it. That breaks
the "fresh pages cost no memory" premise, and freed buffers add to F1's
retention. A test with the threshold forced to 32 MB at T=1 did not show a
blow-up on zf-bn (19 MB), so this is a robustness issue that was not
observed here. Large virtual sizes also matter wherever `ulimit -v` or
strict overcommit applies.

Proposed change: back this buffer with `memmap2::MmapMut::map_anon`
(memmap2 is already a dependency). That guarantees zero pages that cost
nothing until touched, and returns them on drop. Alternatively, give
traceback a windowed subject view.

Identity risk: none. Effort: low.

### F8. The OID list is materialised per run or call as `Vec<usize>`

Evidence: `db/target.rs:16` returns 8 B per included OID, rebuilt on every
run, i.e. every rmblastn call. For RepeatMasker libraries this is small:
66 KB per call for the gator library. For a database of 10^8 OIDs it is
800 MB per run. This was not measured; no such database is in the corpus.

Proposed change: return ranges when no filter applies (the usual case), and
otherwise a `Vec<u32>`. BLAST OIDs are `int`. Cache the result in `Target`
so library callers share it.

Identity risk: none. Effort: low to medium.

### F9. The `SubjectInfo` / `TaxCols` cache is never evicted (blastn), and rebuilt per call (rmblastn)

Evidence:

* `tabular.rs:851-852` keeps one `SubjectInfo` per distinct hit subject for
  the whole run: 9 `String`s plus a `BTreeSet`, roughly 0.3-1 KB with
  titles. The cost is proportional to distinct hit subjects; for example,
  10^6 distinct subjects would take about 0.3-1 GB.
* In the rmblastn API every call starts with an empty cache and re-decodes
  the headers of the same library subjects. On these workloads it was
  small: at most 0.4 MB.

Proposed change:

* blastn: keep only the columns the run's `-outfmt` needs, and evict
  between batches, or bound the cache.
* rmblastn: move the per-OID id strings to the shared `Target` (a
  `OnceLock` per OID, or a sharded map). That bounds memory by library size
  and shares the work across calls.

Identity risk: none. Effort: low to medium.

### F10. `Libraries`: never evicted, stale entries kept, and a key that misses the filters

Evidence:

* `rmblastn.rs:28,44` keys by `(-db string, .nsq size and mtime)`.
* When a database is rebuilt at the same path, a new entry is added and the
  old `Arc<Target>` stays forever. Its mmaps keep the deleted files' disk
  space and page cache. MaskerAide holds the cache in a process-wide
  static.
* **Correctness, outside the memory scope but worth fixing:**
  `Target::open(r)` applies `-gilist`/`-seqidlist`/`-taxids`/`-db_*_mask`
  (`engine/target.rs`), but the key ignores them. Two calls with the same
  `-db` and different filters therefore share whichever target was opened
  first. RepeatMasker never passes these options. A general library caller
  could.

Proposed change:

* Cache the unfiltered `SeqDb` per path, and apply the per-call filters
  (`included` bitmaps, mask readers) outside the cache. Alternatively, add
  the filter options to the key.
* Replace, rather than add to, the entry for a path whose stamp changed.
* Expose `Libraries::clear()`.

Identity risk: none; the key fix *restores* identity in the filtered case.
Effort: low.

### F11. An idle second pool per thread count, created by `TabularWriter::new`

Evidence:

* `tabular.rs:881` always calls `Threads::process(r.threads)`, which builds
  and caches a process pool of `r.threads` workers, even when the caller
  then passes its own pool through `with_threads` (`rmblastn.rs:162`).
* callmany at `-threads 8` runs **17 threads**: main, 8 caller-pool
  workers, and 8 idle workers. At T=1 it runs 2.
* At 64-128 threads that means 64-128 idle threads: stacks (2 MB virtual
  each, a few KB resident), and glibc arenas if they ever allocate.

Proposed change: a `TabularWriter::with(r, db_arg, th)` constructor, so
`new` does not build a pool.

Identity risk: none. Effort: trivial.

### F12. ULTRA handles: one per thread that ever masked, never freed

Evidence:

* `ultra.rs:95` keeps one handle per (thread, params) in a thread-local,
  each 350-900 MB.
* Inside the engine, records are masked through `run.map`, so every pool
  worker that ever runs a record, plus a calling thread outside the pool,
  keeps a handle. That is up to T+1 handles where T would do.
* They are never freed, so a long-lived library caller (MaskerAide-like)
  keeps T+1 handles after the run.
* Since 38d4e0d this is bounded by pool size, but not by concurrency or
  lifetime.
* Not measured: the release binaries' `ultra` feature was not exercised.

Proposed change: a run-owned (or `Libraries`-owned) checkout pool of
handles keyed by params, capped at the run's thread count and dropped at
the end of the run. Optionally add an explicit `ultra::release_all()`.

Identity risk: none. ULTRA's per-window result does not depend on which
handle runs it, provided handles are reset per window as they are now.
Verify with the masker gate. Effort: low to medium.

### F13. Smaller items

* `tback.rs:179`: a merged caller run clones every HSP list of the groups
  it merges (`l.clone()`). Measured lists are 1.3 MB or less. Trace over
  borrowed slices of the groups instead. Identity: none. Effort: low.
* `Run::scratch` (`setup.rs:46`), `WordFinder` stacks (`prelim.rs:502`), the
  lookup, `NuclMatrix::read` (one file read per call) and
  `complexity_lambda` are rebuilt for every call or setup. This is
  allocation churn and CPU, not resident memory. A thread-local or
  `Libraries`-level scratch pool, and a matrix cache keyed by path, would
  remove the per-call churn on the call path, where thousands of calls each
  start from empty buffers. Identity: none. Effort: low.
* Unpacking every subject chunk with an initial HSP costs 2.06 GB of writes
  for a single 3 kb query against zf, since unpack is per chunk (F1). The
  prelim gapped DP only reads near its seeds. A windowed unpack, using the
  `decode_ranges.md` §2.2 style bound for the prelim stage, would cut both
  memory and time. This needs a proof like §2.2, so it is a design item,
  not a quick fix. Identity: none if the bound holds. Effort: medium.

## 3. How memory scales

* **With threads (blastn).** Per-thread anon is about 22 MB on zf-bn today
  ((167 − 11) / 7 helpers): 4 MB of wave budget plus allocator retention
  (F1). That is about 1.4 GB at 64 threads. With F1 fixed it is about 3 MB
  per thread, measured as 26-33 MB at T=8. Split-query batches add about
  40 B per query base per concurrent chunk job (F5).
* **With concurrent calls (rmblastn / MaskerAide).** On gator, a call in
  flight holds about 13 MB live ((149 − 41 output − 6 harness) / 8), plus
  about 11 MB of allocator retention per thread. That is about 1.5 GB at 64
  calls and 3 GB at 128, far inside 2 GB per thread. F2 and F3 remove most
  of the live part, which is O(library) per call. F4's output buffer grows
  with the call set and not with threads, so it is the only unbounded item
  on this path.
* **Steady state against peak.** Between calls, everything per-call is
  freed; memtrack shows end-live equal to the harness inputs only. What
  persists in the process: `Libraries` targets (file-backed), pools (one
  per thread count, plus F11's extra one), ULTRA handles (F12), and glibc
  arena retention (F1).

## 4. Not verified

* There is no heaptrack or valgrind. The tag attribution covers the
  instrumented regions only: helper-thread work outside a tagged region
  counts as "other".
* "Live" bytes include Vec capacity slack and untouched calloc pages, so
  live is not RSS.
* F6 (whole-genome query), F8 (10^8-OID database) and F9 (10^6 hit
  subjects) are computed, not measured; the corpus has no such inputs.
* F7's calloc-memset path was not reproduced. F12 was not run; ULTRA was
  not exercised.
* Runs used at most 8 threads; 64-128-thread figures are extrapolated from
  per-thread slopes.
* Wall-time comparisons for the allocator settings are within the noise
  caused by the three concurrent review agents. No slowdown was seen, but
  no speed-up was established either.
* The vendored blast-rs inside MaskerAide (`rs/rmpr/blast-rs`) is an older
  copy and was not measured.
