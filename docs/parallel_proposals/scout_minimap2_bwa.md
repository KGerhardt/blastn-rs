# Scout: how minimap2, BWA-MEM and bowtie2 parallelise, and what transfers

Agent-written, 2026-11-12, at blast-rs HEAD e1d6dec (M9 step 4). Read from
source only; nothing was built or run. Sources (shallow clones in
`~/rmfast-work/scout/`):

| Tool | Commit | Files read |
|---|---|---|
| minimap2 | 3c28777 (2026-05-19) | `kthread.c`, `map.c`, `index.c`, `options.c`, `kalloc.{c,h}`, `align.c` (one check) |
| bwa | d82444c (2026-08-07) | `kthread.c`, `bwamem.c`, `bwamem_pair.c`, `fastmap.c` |
| bowtie2 | 21747c7 (2026-11-07) | `bt2_search.cpp`, `outq.{h,cpp}`, `pat.{h,cpp}` |

Read with `scheduling.md` (caller-first), `batch_pipelining.md` (T4),
`small_calls.md` (RepeatMasker's many small calls) and `unit_sizing.md`.

## 0. Summary

- **All three tools get their parallelism from one fact BLAST does not
  have: reads are independent.** Each read is mapped by one thread, start
  to finish, against a read-only index. The only cross-read coupling in any
  of the three is BWA-MEM's paired-end insert-size estimate, which is a
  per-batch statistic. lh3 handles it by making the batch boundary depend
  on the input only (`-K`), not by changing the statistic.
- **The machinery is small.** In minimap2 and bwa (lh3's `kthread.c`):
  - `kt_for`: interleaved static assignment plus stealing from the slowest
    worker. It creates and joins fresh pthreads on every call.
  - `kt_pipeline`: a 3-step read → map → write pipeline. Each step runs in
    batch order and one batch at a time.

  Map steps of consecutive batches **never overlap**. There is a barrier and
  a straggler tail at the end of every batch. lh3 amortises it with very
  large batches: 500 M query bases by default in minimap2, 10 M × threads in
  bwa.
- **Output order** is input order in minimap2 and bwa, by construction: a
  serial write step that walks the batch array. bowtie2 is unordered by
  default. With `--reorder` it uses an *unbounded* reorder buffer keyed by
  read id, flushed in runs of ≥ 8.
- **Determinism across thread counts.**
  - minimap2: yes. Its outputs do not depend on `-t` or `-K`, except through
    the multi-part index (`-I`).
  - bwa: only when `-K` is given, because the default batch size is
    10 M × `-t`. Single-end output is independent of both.
  - bowtie2: yes, because each read's RNG seed is a hash of its own
    sequence, qualities and name (`genRandSeed`). BWA does the same with
    `hash_64(global read index)`.
- **Memory:** bounded per batch, with at most about 3 batches resident in
  the pipeline. minimap2 adds a per-thread arena (`kalloc`), dropped and
  rebuilt when it grows past `cap_kalloc` (500 MB) or holds a block over
  256 MB.
- **bowtie2's `--thread-ceiling`/`--thread-piddir`** lets concurrent
  *processes* on one node grow their worker count as siblings finish. It is
  the only one of the three that addresses "many jobs, idle cores in the
  tail".
- **For blast-rs**, the per-read model does not transfer (BLAST couples
  queries through the shared lookup, DiagHash, hit lists and the batch
  chain). The mechanics do. Ranked ideas are in §5. All but one are
  byte-identical by construction; the exception is flagged. Top four:
  1. Calls as the parallel items for RepeatMasker-type callers, with a
     jobserver for separate processes (bowtie2 thread stealing, done
     properly).
  2. Masking and encoding of every query record ahead of and outside the
     batch chain (bowtie2's light/full parse split, minimap2's step 0).
  3. Exact early resolution of the next batch boundary from partial
     extension counts (the BWA `-K` lesson applied to BLAST's chain).
  4. A cross-batch overlap is necessary, not optional. minimap2 and bwa show
     what a per-batch barrier costs, and they can enlarge batches to hide it;
     blast-rs cannot.

## 1. minimap2

### 1.1 Primitives (`kthread.c`)

- **`kt_for(n_threads, func, data, n)`** (`kthread.c:54-72`).
  - Worker `i` starts at index `i` and advances by `n_threads`
    (`__sync_fetch_and_add(&w->i, n_threads)`, `:45`), so the threads walk
    the index space interleaved.
  - When its own stripe is done, a worker steals from the worker with the
    smallest current index (`steal_work`, `:30-38`), by fetch-adding that
    worker's counter. The steal target is therefore the stripe furthest
    behind.
  - Effect: every thread stays within about one stripe of the others, so the
    in-flight index span is about `n_threads` wide. A reorder buffer behind
    it would be O(threads) with no explicit window.
  - Threads are `pthread_create`d and joined **on every call** (`:63-66`).
    There is no persistent pool.
  - `func` gets the worker id `tid`, which indexes per-thread buffers.
  - With one thread it is a plain loop (`:68-71`), with no thread created.
- **`kt_pipeline(n_threads, func, shared, n_steps)`** (`:97-159`).
  - Every worker runs steps 0..n_steps-1 on one batch. The batch index is
    assigned when the worker returns to step 0 (`:123`).
  - A worker may start step `s` only when no other worker with a smaller
    batch index is at a step ≤ `s` (`:107-112`, one mutex and one condvar).
    So each step processes batches **strictly in order, one batch at a
    time**, and different steps of different batches overlap.
  - Step 0 returning NULL ends the stream (`:122`).
  - The pipeline workers are separate from the `kt_for` workers that step 1
    starts, so the process briefly has `n_threads + 1` or `+ 2` runnable
    threads.

### 1.2 The mapping pipeline (`map.c`)

`mm_map_file_frag` (`map.c:663-686`) runs `kt_pipeline(pl_threads,
worker_pipeline, &pl, 3)`. `pl_threads` is 1 for `-t 1`, otherwise 2, or 3
with `MM_F_2_IO_THREADS` (`-2`, set by the short-read presets).

`worker_pipeline` (`:541-638`):

| Step | What it does | Parallel? |
|---|---|---|
| 0 read | `mm_bseq_read3(fp, mini_batch_size, …)` reads until the batch holds `mini_batch_size` bases (`:551-552`); assigns `rid = n_processed++` serially (`:556`); allocates one `mm_tbuf_t` per thread (`:557-559`); groups segments into fragments (`:567-572`) | serial |
| 1 map | `kt_for(n_threads, worker_for, s, n_frag)` (`:576`): one item = one fragment (a read or a read pair). `worker_for` (`:425-474`) maps it with `s->buf[tid]` and writes into `s->reg[off]`, `s->n_reg[off]`, the slots the read already owns | `n_threads` |
| 2 write | destroys the tbufs (`:582`); walks fragments and segments **in array order** and formats SAM/PAF into one `kstring_t` per record, then `mm_err_puts` (`:585-631`); frees the batch | serial |

With 2 pipeline threads, one is inside step 1 for batch *k* (holding the
`kt_for` workers) while the other writes batch *k−1* and reads batch *k+1*.
Step 1 of *k+1* cannot start before step 1 of *k* finishes: the pipeline
overlaps **I/O with compute, never compute with compute**. The tail of each
`kt_for` (the last few reads) leaves cores idle once per batch. The
mitigation is batch size: `mm_mapopt_init` sets `mini_batch_size = 500 000
000` bases (`options.c:56`). The short-read presets lower it to 50 M or 100 M
(`options.c:168,189`). `-K` overrides it.

### 1.3 Output order and determinism

- **Order** is input order: each read writes only to its own pre-assigned
  slots, and step 2 walks the array. No locks are taken on results.
- **Thread-count independence:** mapping one read reads only the immutable
  index and options and writes only its slots. The per-thread state
  (`mm_tbuf_t`: the kalloc arena plus `rep_len`/`frag_gap` scratch,
  `map.c:13-26`) is scratch whose contents never feed back into results.
  Output is the same at any `-t`, and at any `-K` (the batch only groups
  reads).
- **Where the output does change:**
  - The multi-part index (`-I`, `index.c:321`: index construction stops
    after `batch_size` bases). Each part is mapped separately. With
    `--split-prefix`, `merge_hits` (`map.c:476-539`) re-merges the parts'
    hits per read, taking the maximum `rep_len` and recomputing MAPQ. That
    is an approximation of a single-index run, not identity.
  - `max_sw_mat` (`align.c:349`) skips an alignment whose DP matrix would be
    too large. It is a per-read input threshold, so it does not depend on
    threads, but it is a hit-changing cap that blast-rs must not copy.

### 1.4 Memory

- **Batch bound:** at most about 3 batches are alive (being read, mapped,
  written). Resident memory ≈ index + 3 × (batch reads + their hits).
  `-K` is the knob.
- **Per-thread arena: `kalloc`** (`kalloc.c`). A free-list allocator over
  large "cores" taken from a parent allocator (`morecore`). Nearly every
  temporary in mapping takes `b->km`. When a read finishes, `map.c:366-378`
  checks `km_stat`:
  - If `largest > 2^28` or `capacity > cap_kalloc` (default 500 MB,
    `options.c:58`), the arena is destroyed and recreated. One pathological
    read cannot pin gigabytes in a thread for the rest of the run.
  - It also asserts `n_blocks == n_cores`: every per-read allocation was
    freed, a leak check at no cost.
  - The tbufs themselves are created in step 0 and destroyed in step 2: one
    arena set per batch.
- **DP cap:** `max_sw_mat` (above). It is output-changing.

### 1.5 Index construction (`index.c`)

- `mm_idx_gen` (`:389-399`) is another 3-step `kt_pipeline`, with at most 3
  threads:
  - read (serial; appends names and 2-bit sequence to the index, `:319-367`);
  - sketch the batch (`:369-379`);
  - **dispatch minimizers into 2^b buckets, serially and in batch order**
    (`mm_idx_add`, `:381-386`).
- Then `mm_idx_post` (`:280-283`) runs `kt_for` over the 2^b buckets:
  - Each bucket is radix-sorted (`radix_sort_128x`) and gets its own hash
    table (`worker_post`).
  - A bucket's content is fixed by the serial dispatch and sorted on a total
    key, so the index is identical at any thread count.
- The pattern: **a cheap serial step that fixes order, then an expensive
  step that is parallel over disjoint shards and sorts to a total key.**

### 1.6 Load balance

Items are reads: small, numerous, uneven. `kt_for`'s stealing handles the
unevenness. There is no unit sizing, no cost model, and no priorities. The
only skew control is the huge batch, which makes the end-of-batch tail a
small fraction.

## 2. BWA-MEM

### 2.1 Decomposition

- `fastmap.c:394-395`:
  - `actual_chunk_size = fixed_chunk_size > 0 ? fixed_chunk_size :
    opt->chunk_size * opt->n_threads`, where `chunk_size = 10 000 000`
    (`bwamem.c:99`).
  - Then `kt_pipeline(no_mt_io ? 1 : 2, process, &aux, 3)`. `-1` disables
    the I/O overlap.
  - `bwa/kthread.c` has the same `kt_for` and `kt_pipeline` as minimap2
    (`alloca` instead of `calloc`).
- `process` (`fastmap.c:64-121`):
  - Step 0: `bseq_read(actual_chunk_size)`. Records are read until the bases
    reach the chunk size, so the boundary depends on the input only.
  - Step 1: `mem_process_seqs`, then `n_processed += n_seqs`. This runs
    serially in the step, so the global read index is assigned in order.
  - Step 2: write each `seqs[i].sam` in order.
- `mem_process_seqs` (`bwamem.c:1235-1263`) is **two `kt_for` phases with a
  serial reduction between them**:
  1. `worker1` (`:1203-1215`): `mem_align1_core` per read (or per pair)
     gives `regs[i]`. The per-thread state is `smem_aux_t` (SMEM interval
     vectors, `:119-137`), created for this call and destroyed after it.
  2. **`mem_pestat`** (`bwamem_pair.c:72`, serial): collects the insert
     sizes of the batch's unique, confidently placed pairs, takes
     percentiles, and sets the proper-pair bounds `pes[4]`. Skipped if `-I`
     gives them.
  3. `worker2` (`:1217-1233`): pairing, mate rescue and SAM formatting per
     read pair, which reads `pes`. The SAM string is stored in
     `seqs[i].sam`.

  Smart-PE (`-p`) classifies the batch into single and paired
  sub-arrays, runs `mem_process_seqs` on each, and scatters results back by
  `id` (`fastmap.c:89-108`).

### 2.2 Determinism: the `-K` story

- `pes` is a statistic of **the batch**. A pair's proper-pair flag, rescue
  and MAPQ depend on which other reads share its batch.
- The default batch is 10 M bases × `-t`, so **paired-end output changes
  with the thread count**. `-K` fixes the batch size in bases independently
  of `-t`, and with it the output.
- lh3 did not make the statistic global or streaming. He made the
  **boundary input-only and thread-independent**, and kept the per-batch
  statistic.
- **Tie-breaking** (choosing among equal-score hits): `a[i].hash =
  hash_64(id + i)` (`bwamem.c:553`) and `hash_64(p->y ^ id << 8)`
  (`bwamem_pair.c:248`). Here `id` is the **global read index** passed down
  as `n_processed + i` (`:1224,1230`). This is a counter-based random number:
  there is no RNG state to advance in order, and a read's choice does not
  depend on which thread ran it or when.
- Single-end output depends on neither `-t` nor `-K`.

### 2.3 Memory and balance

- Memory is three batches, as in minimap2. Each read keeps its SAM text
  until step 2.
- Per-thread state is minimal: `smem_aux_t`, created per call. Everything
  else is `malloc`.
- Two `kt_for` barriers per batch, plus a serial `mem_pestat` and serial
  I/O steps. With 10 M × t bases per batch, each thread gets about 10 M
  bases per phase, enough to hide the tails.

## 3. bowtie2 (briefly)

- **Persistent threads.** `-p N` starts N `std::thread`s running
  `multiseedSearchWorker` (`bt2_search.cpp:3098`, spawned around `:4879-4886`).
  - Each worker loops `nextReadPair`. When its per-thread buffer is empty, it
    takes a batch of `readsPerBatch = 16` reads (`:347`, `--reads-per-batch`)
    under a lock.
  - Only the **light parse** (find record boundaries, copy raw bytes) is
    under the lock (`pat.cpp:192-210`, `CFilePatternSource::nextBatch`
    `:474-486`). The **full parse** (decode, qualities, seed) runs outside
    it (`pat.cpp:154-175`).
  - An optional read-ahead thread (`PatternSourceReadAheadFactory`,
    `pat.h:1289`) keeps up to `4·N+1` parsed batches ready (`bt2_search.cpp:4826`).
- **Per-thread state:** seed-alignment caches (`AlignmentCache scLocal`,
  `scCurrent`, `:3141-3149`), DP and seed memory. A shared cross-thread
  cache exists but is optional.
- **Output** (`outq.{h,cpp}`, created at `bt2_search.cpp:5026-5032`):
  - Without `--reorder`: per-thread buffers of `readsPerBatch` records,
    written under a mutex when full. Order is arbitrary.
  - With `--reorder`: `lines_/started_/finished_` arrays indexed by
    `rdid − cur_`, grown on demand (`beginReadImpl`). The flush writes the
    finished prefix only once it holds ≥ `NFLUSH_THRESH = 8` records
    (`flushImpl`), which amortises the write and the lock. **There is no
    bound**: a slow read at the head lets the buffer grow without limit.
- **Determinism:** `genRandSeed` (`pat.cpp:45`) hashes the read's sequence,
  qualities and name with the global `--seed`. A read's random choices are a
  function of the read, so they are identical at any `-p` and in any order.
  `--non-deterministic` replaces this with a running RNG (`bt2_search.cpp:3274-3276`).
- **Thread stealing across processes** (`--thread-ceiling`,
  `--thread-piddir`, `bt2_search.cpp:4737-4770`):
  - Every process writes its pid into a shared directory.
  - A monitor thread wakes every 10 s. If this process has the lowest live
    pid, it computes `in_use = (num_pids − 1) × orig_threads + nthreads`.
  - If that is below the ceiling, it starts one more worker.
  - As sibling processes finish, the survivors grow into the freed cores. It
    is crude (polling, one process grows at a time, assumes every sibling
    uses `orig_threads`), but it is the only one of the three that fills the
    tail of a many-job run.

## 4. Side by side

| | minimap2 | BWA-MEM | bowtie2 | blast-rs now (M9) |
|---|---|---|---|---|
| Parallel item | read/fragment | read/pair | batch of 16 reads, claimed under lock | subject-chunk unit per setup; traceback group; format group |
| Coupling between items | none (index read-only) | per-batch `pes` (PE) | none | lookup per batch, DiagHash, hit-list heap, culling, batch chain |
| Overlap | I/O ↔ compute (kt_pipeline); compute(k) ↛ compute(k+1) | same | free-running workers; read-ahead thread | reorder window inside a setup; no cross-setup overlap yet (T4) |
| Barrier | end of every batch | 2 per batch + serial pestat | none | end of every setup's prelim and traceback |
| How the barrier is hidden | 500 M-base batches | 10 M × t bases | — | cannot enlarge batches (BLAST's chain fixes them) |
| Output order | serial step walks array | same | arbitrary, or `--reorder` (unbounded) | in-order commit, bounded window |
| RNG | none needed | `hash_64(global id)` | `hash(read)` | BLAST's `CRandom`, fresh state per call or seeded by length (dust.rs:232, subjects.rs:169): already per item |
| Thread-count independent | yes | PE only with `-K` | yes | yes (gate) |
| Per-thread memory | kalloc arena, reset > 500 MB | smem_aux | caches | per-worker Scratch (scheduling.md §4.3) |
| Pool | threads created per batch | same | persistent | persistent rayon pool |

The structural difference: these mappers pick independence and pay with
barriers hidden by big batches. BLAST fixed the coupling, so blast-rs pays
with speculation and validation (DiagHash), ordered commits, and a serial
chain. Big batches are not available, because the chain sizes them. What
transfers is the **mechanics around** the coupling.

## 5. Ideas for blast-rs, ranked

Ranking is by (weakness addressed × likely gain) / (cost × risk). "Exact"
means byte-identical by construction, not by measurement.

### 5.1 Calls are the items: `call_many`, and a jobserver for separate processes

- **Source idea.** All three tools get ≥ 0.9 efficiency because their items
  are many, small and independent, and threads claim them dynamically
  (`kt_for` stealing, bowtie2's locked batch claim). For RepeatMasker the
  independent item is **the call**: thousands of 50 ms calls. bowtie2's
  thread stealing adds the second half: workers grow into cores that sibling
  jobs free in the tail.
- **Weakness:** many tiny calls gain nothing from in-call threads, and the
  tail of a RepeatMasker run (the last few heavy calls, including the 2 s,
  120 kb one at 1.8× on 8 threads) leaves cores idle.
- **For in-process callers (MaskerAide):**
  - `rmblastn::call_many(&[Call], pool)` (small_calls.md §3.6) runs calls as
    top-level items, in `kt_for` style: claim the next call from an atomic
    counter, so the in-flight calls stay near the front.
  - It commits results by call index (a `sched::ordered`-style buffer, or
    just per-call result slots, as minimap2 does with `s->reg[i]`).
  - In-call helpers run only when the call queue is empty, which is
    caller-first's existing rule (scheduling.md §2). The tail calls then
    absorb the freed workers, as bowtie2's survivors do.
- **For separate processes (stock RepeatMasker running the `rmblastn`
  binary under `-pa`):**
  - A bowtie2-like ceiling, done as a **token jobserver** rather than
    pid-directory polling. Use a GNU-make-compatible pipe (`MAKEFLAGS
    --jobserver-auth`) or a named POSIX semaphore holding (cores − 1)
    tokens.
  - A blast-rs process always has its own one thread. Before spawning a
    helper it does a non-blocking take of a token, and it returns the token
    when the helper finishes. No polling, no 10 s latency, no "lowest pid"
    rule.
  - The pool's size stays at `-threads`. The token gates whether helper jobs
    are allowed to run, which caller-first already treats as optional work.
- **Identity:** exact. Which thread runs what never reaches output: helpers
  are caller-first helpers, and validation is unchanged.
- **Cost/risk:**
  - `call_many`: low. It is a loop over `call_in` with a claim counter.
  - Jobserver: medium (platform code, token leaks on crash: tokens must be
    returned on drop and on panic). Opt-in through an env var or flag.
- **Where:** `src/repeatmasker/rmblastn.rs` (`call_many` next to `call` and
  `call_in`); a `src/engine/tokens.rs` consulted by `sched` before a helper
  claims; `cli` reads the jobserver variable.

### 5.2 Mask and encode query records ahead of the batch chain, in parallel

- **Source idea.** minimap2 and bwa do all query reading in a separate
  pipeline step. bowtie2 keeps only the light parse (record boundaries)
  serial and does the full parse outside the lock.
- **In blast-rs**, `query_layer::build` (called from `engine/mod.rs` once per
  batch) does three things serially on the calling thread:
  - DUST/sdust/tantan/WindowMasker masking of each record
    (`query/layer.rs:409-440`);
  - encoding;
  - hard masking.

  Masks are per record and per strand. The RNG is a fresh default-state
  `CRandom` per call (`dust.rs:232`). They do not depend on the batch.
- **Weakness:** serial per-setup work; perf mode and many small setups (0.5
  efficiency); the time before unit 0 of every batch.
- **Proposal:**
  - Compute every record's masks (and its encoded residues if that is
    separable) as an ordered parallel map over records, running ahead of
    the batch loop. Use a bounded window in bases so memory stays capped.
  - `build` then only assembles the batch's concatenated query from
    finished records.
  - The batch boundary (`take_batch`) needs only `lens`, which are known
    at once. This is the "light parse": it stays serial and costs nothing.
- **Identity:** exact. The per-record functions are pure and their inputs do
  not change; assembly stays in record order.
- **Cost/risk:** low. A pure-function lift plus a window. Measure first what
  share masking is in perf mode and the small-setup runs (`BLAST_RS_TIMING`
  around `build`). It matters most with tantan, WindowMasker and ULTRA,
  which cost far more than DUST.
- **Where:** `query/layer.rs` (split `build` into a `prepare_record` and an
  `assemble` part); `engine/mod.rs` `run_on` (a record-mask stream on the
  pool, consumed in order).

### 5.3 Resolve the next batch boundary early, exactly, from partial counts

- **Source idea.** BWA's `-K`: lh3 removed thread dependence by making the
  boundary depend on the input alone. BLAST's boundary is result-dependent
  (`CBatchSizeMixer`, `query/batch.rs`). That cannot change. What can change
  is **how early it is known**.
- **The argument.** For the mixer's default path (no `$BATCH_SIZE`, chunk
  size ≥ 1000):
  1. `saved_total` only grows as batch *k*'s prelim units commit, because
     each unit adds a non-negative count. Any partial sum `h_lo` is
     therefore a lower bound.
  2. In `batch_size(Some(h))`, `ratio` grows with `h`, so `target/ratio`
     falls. After `c_int4` and the clamps, the size is non-increasing in
     `h`. The exception is where `target/ratio` overflows Int4: there
     `c_int4` gives a value < 100, which clamps to `MIN_BATCH_SIZE` (the
     `overflow_clamps_to_minimum` test). Monotonicity therefore holds once
     `h_lo` is past the overflow threshold `h_ovf` (computable from the
     state), or when the overflow region gives the same `n`.
  3. `take_batch` is non-decreasing in size. So `n_final ≤ n(size(h_lo))`.
     Also `n_final ≥ n_min = take_batch(lens, MIN_BATCH_SIZE)`, which is 1
     whenever the next record has ≥ 100 bases.
  4. When `n(size(h_lo)) == n_min`, batch *k+1*'s record range is decided.
     Its setup and prelim can start before batch *k*'s last prelim units
     commit. The mixer's float state (`ratio`, `batch_size`) is still
     updated exactly, in order, at the real commit point. Batch *k+1*'s own
     work does not read that state; only batch *k+2*'s boundary does.
- **Weakness:** the serial batch chain. Today batch *k+1* waits for batch
  *k*'s whole prelim, including its straggler tail. batch_pipelining.md's
  depth-2 limit in chain mode comes from exactly this. This turns some
  chained runs into unchained ones, at the moment the bound is met.
- **Identity:** exact (a proof over monotone functions, no speculation).
  Add a debug assertion that the final `n` equals the early `n`, and run the
  1-thread chaos schedule with the assertion on.
- **Payoff is unknown.** It fires when hits are dense enough to push the
  next size below the next record's length: long queries, or dense
  libraries. Measure before building. Log, per batch, the fraction of prelim
  units committed when the bound first decides `n_{k+1}`, on the corpus,
  16S, and many-contig runs. An extension: a speculative start on an
  extrapolated `h` that is validated at commit is also exact, but it can
  waste CPU. Allow it only on idle cores (caller-first helpers).
- **Cost/risk:** low for the bound (about 40 lines in `batch.rs` plus
  tests). The T4 scheduler work is needed anyway.
- **Where:** `query/batch.rs` (`BatchSizeMixer::decided_n(lens_from_at,
  h_lo) -> Option<usize>`, pure and unit-tested against `batch_size` over a
  grid of `h`). The caller-first commit loop for prelim units in `engine`
  calls it after each commit and opens batch *k+1*'s frame
  (batch_pipelining.md §0) when it returns `Some`.

### 5.4 Cross-batch compute overlap is required: keep T4 near the top

- **Source evidence, not a new mechanism.** `kt_pipeline` overlaps only I/O
  with compute. Both mappers accept a full barrier and tail per batch, and
  they hide it with batches of 500 M bases (minimap2) or 10 M × threads
  (bwa). That makes each tail a few percent. blast-rs batches are sized by
  BLAST's chain, often a single query in RepeatMasker and perf mode, so the
  same barrier costs a large fraction. That matches the measured 0.5
  efficiency on many small setups.
- Copying the mappers' pipeline shape (an in-order stage per step) would
  **not** fix it. Batch *k+1*'s prelim has to run alongside batch *k*'s
  prelim tail, traceback and output. That is batch_pipelining.md's design,
  plus 5.3 to start sooner.
- **Identity:** exact, as designed in batch_pipelining.md.
- **Where:** T4 as planned. This scout's only addition: rank T4 above unit
  sizing (T7 of the round-2 order) for perf mode and many-setup workloads.

### 5.5 Parallel, order-free lookup build (minimap2's `mm_idx_post`)

- **Source idea.** A serial step fixes membership, then a parallel per-shard
  sort to a total key builds the index. The result is independent of
  threads because the sort key is total.
- **In blast-rs**, the lookup is built from `code << 32 | q_off` words
  (`seed/scan.rs` `contiguous`/`discontiguous`), sorted, then compressed by
  `seed::sparse::Chains::new`. The key is a total order, and equal keys are
  equal values, so **any** correct sort gives the same array:
  - `par_sort_unstable` on the word vector, or a two-pass parallel radix
    sort by code prefix;
  - word generation parallel over query segments, with the results
    concatenated;
  - `Chains::new` parallel over code ranges, with a prefix sum for `heads`
    and `rank`.
- **Weakness:** the serial lookup build per setup. It is milliseconds for a
  120 kb query (pipeline_taskgraph.md §4), so it matters for megabase
  queries, megablast batches near the 5 Mb chunk, and perf mode's many
  setups. It does not help the RepeatMasker small calls.
- **Identity:** exact.
- **Cost/risk:** low. Gate it with the existing lookup digest (`obs.lookup`).
  Use it only above a size threshold measured in-run, so tiny setups stay on
  the single-thread path (decisions.md kernel selection).
- **Where:** `seed/scan.rs` (the word builders), `seed/sparse.rs`
  (`Chains::new`).

### 5.6 Per-worker scratch with a high-water reset, and a leak check (kalloc)

- **Source idea.** minimap2 gives each thread an arena. After each read it
  checks `km_stat` and drops and recreates the arena if it grew past
  `cap_kalloc` (500 MB) or holds a block over 256 MB. It asserts that every
  per-read allocation was freed.
- **For blast-rs:**
  - The per-worker `Scratch` and `lanes::Engine` live for the whole run
    (scheduling.md §4.3). A pathological unit (a huge traceback DP, an
    enormous HSP list) leaves that worker holding its peak for the rest of
    the run, multiplied by the thread count. That threatens 2 GB/thread on
    long runs.
  - After each unit or group, if `Scratch::capacity_bytes() > cap`, shrink
    or replace it. The cap is a share of the per-thread budget (for example
    ¼ of 2 GB), not a dataset constant.
  - Report per-worker peak capacity under `BLAST_RS_TIMING`, as the M9
    memory gate.
- **Identity:** exact. Scratch contents never feed results; buffers are
  cleared on reuse.
- **Cost/risk:** low.
- **Where:** the `Scratch` type introduced by scheduling.md §4.3;
  `extend/gapped/lanes`; `traceback/align_ex` DP rows.

### 5.7 Writer stage off the commit path; batched flushes

- **Source idea.**
  - minimap2 and bwa: step 2 (write) runs on its own pipeline thread while
    compute continues (`-2` and `-1` toggle it).
  - bowtie2: flushes only runs of ≥ 8 finished records, to amortise the
    lock and the write.
- **In blast-rs**, formatting is on the pool, but the final write is a
  serial phase on the committing thread.
- **Proposal:** the commit hands formatted byte buffers, in order, to a
  writer through a bounded channel (bounded in bytes, so memory is capped).
  It writes with `write_all` or `writev` of several buffers. The committing
  thread never blocks on the output pipe. That matters when the output is
  piped into a slow consumer, such as RepeatMasker's Perl parser.
- **Identity:** exact. One writer, in commit order.
- **Cost/risk:** low. The writer must surface write errors (EPIPE) at the
  same point the serial code reports them; route them back as a commit
  error.
- **Where:** `output/tabular` sink, `engine` `BatchSink`.
- **Gain:** small except with huge outputs or slow pipes. The cost is an
  extra thread: it counts against `-threads` or blocks most of the time, so
  park it.

### 5.8 Reorder buffer: keep the window bounded, take bowtie2's warning

- **Source:** bowtie2's `--reorder` buffer is unbounded, and one slow read at
  the head grows it without limit. `kt_for`'s interleaving keeps the
  in-flight span about T wide without a window.
- **For blast-rs:**
  - `sched::ordered` already bounds the window in items (`src/engine/sched.rs`).
  - For T4 (several streams in flight), bound by **bytes**, as
    batch_pipelining.md does, not items. A traceback group's output can be
    megabytes.
  - Claim from an atomic cursor near the head, which caller-first already
    does, so stealing never runs far ahead of the commit point.
- **Identity:** exact.
- **Cost:** none beyond the planned work. Listed so the design does not drift
  toward bowtie2's unbounded variant.

### 5.9 Not transferable, or only with output changes (flagged)

- **Per-read independence**, mapping each query alone. It would rescan the
  subjects once per query instead of once per batch (decisions.md
  efficiency), and it would change BLAST's batch-coupled results: lookup
  choice per batch, DiagHash, effective lengths per batch. **Not identical.**
- **Bigger batches to hide barriers** (minimap2 `-K`, bwa `-K`). blast-rs's
  batch sizes come from BLAST's chain. Changing them **changes output**
  (batch composition sets the lookup type, `approx` and the DiagHash mode).
  At most an opt-in non-identical perf-mode setting, and perf mode already
  uses one query per batch.
- **Skipping work past a size cap** (minimap2 `max_sw_mat`, `cap_kalloc`'s
  sibling). **Changes hits.** Not allowed (identical-output policy).
- **Counter-based RNG keyed by item index** (bwa `hash_64(id)`, bowtie2
  `genRandSeed`). Nothing to do: BLAST's `CRandom` uses are already per
  item (fresh default state per DUST call, `dust.rs:232`; seeded by length
  in `db/subjects.rs:169`). No RNG state crosses items, so nothing here
  blocks parallel masking (5.2) or subject decoding. Keep it that way: any
  future feature that needs randomness should key it on (query index,
  subject OID), never a shared stream.
- **Threads created per batch** (`kt_for`'s `pthread_create` per call). A
  cost blast-rs already avoids with the persistent pool. Keep it that way:
  at RepeatMasker's 50 ms calls, per-call thread creation would be visible.

## 6. Suggested follow-ups (measurements only, no code)

1. 5.2: the share of `query_layer::build` (masking split out) in wall time
   for perf mode, the many-small-setup runs, and the 120 kb call, with DUST
   and with WindowMasker/tantan.
2. 5.3: per batch, the committed-unit fraction at which `n_{k+1}` becomes
   decided, on the corpus, 16S, contigs_chr21_400x5k and a many-contig
   megablast run. Build 5.3 only if that fraction is usually < 0.8.
3. 5.6: per-worker peak `Scratch` capacity on the heaviest corpus calls and a
   whole-chromosome perf-mode run.
4. 5.1: the idle core-seconds in the last 10% of a RepeatMasker `-pa` run
   (from MaskerAide's call timings). That is the ceiling on what tail
   filling can recover.
