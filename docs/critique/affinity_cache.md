# Critique: CPU affinity and cache locality (M9 threads)

Review of develop @ efe6eb3 (2026-11-13). Scope: whether thread placement
(affinity, migration, NUMA) and cache locality of the hot structures are
handled, and what to change. Output identity is not affected by anything
proposed here: all of it is placement, layout or decoding speed.

Labels used below: **[measured]** = measured on the dev laptop in this
review (i7-12700H under WSL2, nice 10, paired/interleaved runs, other
review agents running at the same time, so absolute times are noisier than
the bench's); **[reasoned]** = from code reading and hardware figures, not
measured; **[Anvil]** = can only be settled on the EPYC nodes. The exact
experiment is given in §6.

## 1. Summary, ranked

| # | Finding / opportunity | Expected gain | Evidence |
|---|---|---|---|
| 1 | **Whole-chunk subject unpack is slow and touches every base.** `prelim::unpack_padded` decodes with one `base_at` (shift, mask, bounds check) per base, into a fresh Vec per chunk. On zf-bn it unpacks **all 2.16 Gbases (476 buffers of ~4.5 MB)**. A 256-entry byte→4-bases table cuts **zf-bn CPU by ~20%** at 1 and at 8 threads, with identical output | zf-bn 1 thread 6.71 → 5.34 s (−20%); 8 threads wall 1.43 → 1.15 s, CPU 9.0 → 7.2 s. Workloads with small subjects (16S, RM calls): ≤ 1–2% | **[measured]** counter build + A/B; patch parked at `~/rmfast-work/patches/unpack_lut_prelim.patch` |
| 2 | Beyond #1: **decode only windows around initial HSPs** (or reuse one per-thread buffer). A 4.5 MB buffer per chunk is larger than L2 (1.25 MB on Golden Cove, 512 KB on Zen 3). It streams through the cache and evicts the lookup table and diagonal state, for a gapped stage that reads a few kb around each seed | the remaining unpack cost (est. 0.25–0.35 ns/base: another ~8–12% on zf-like genome scans), plus less L2/L3 pollution | **[reasoned]** from #1's numbers; the windowed decode already exists for output/traceback (M9 step 2) |
| 3 | **Pinning is not worth adding now.** The kernel hardly migrates the workers: 9–21 migrations per *process run* (all threads together) at 8 threads. Hard per-thread pinning was neutral or worse: alu-many +15% wall | none on the laptop; at most a few % on EPYC, and only together with NUMA binding (#5) | **[measured]** `/proc/<pid>/task/*/sched` `se.nr_migrations`; taskset/per-tid pin A/B |
| 4 | **No false-sharing or atomics hot spot.** Shared writes (sched Slot/Shared, Run::scratch and helper-state Mutex stacks, timing/CF/WAVE counters) happen per *item* or per wave. That is 50–400 items/s, i.e. well under 0.1% even at one cache miss per write | none to gain; keep it that way (rule: no shared write per seed/extension) | **[measured]** item counts from `BLAST_RS_TIMING`; **[reasoned]** cost |
| 5 | **NUMA: nothing is NUMA-aware, and for the call axis little needs to be.** Per-call tables are built and read by the same worker (first touch local). Library dbs are ≤ 4 MB (L3-resident). Genome db scanning needs only ~83 MB/s per thread of packed sequence. The risk is cross-socket L3 misses in a 128-thread single process | likely ≤ 5%; one process per socket (`numactl --cpunodebind/--membind`) is the cheap test | **[reasoned]** + **[Anvil]** E2 |
| 6 | **Hot structures fit the caches.** Array-mode state is L1/L2-resident. RM-call lookup tables are 0.7–1.7 MB per call: past the Zen 3 L2 (512 KB), within an 8-core CCD's 32 MB L3. Packing the diagonal array into one struct per diagonal (AoS): neutral. THP for the heap: neutral | AoS: 0 (measured); THP: 0 ±5% here; pv+rank cache-line blocking: ≤ a few % on Zen 3 (untested) | **[measured]** AoS build A/B on 16S-bn; `GLIBC_TUNABLES=glibc.malloc.hugetlb=1` A/B; **[Anvil]** E3/E4 |
| 7 | Per-thread scratch comes from LIFO `Mutex<Vec<…>>` stacks (`Run::scratch`, `run_setup`'s `states`), so a helper often gets another core's buffers | small: buffers are refilled per unit (`reset_unit` 48–96 KB, DP rows small); matters only for NUMA page placement on 2 sockets | **[reasoned]** |
| 8 | Library calls (`rmblastn::call_in` / `call_many`) start an extra idle process pool: `TabularWriter::new` calls `Threads::process(r.threads)` eagerly, before `with_threads` replaces it. callmany at -threads 8 has **17 OS threads** (8 of them never run) | no CPU (they sleep); tidiness and thread count on 128-core nodes; one more pool per distinct `-num_threads` | **[measured]** `/proc/<pid>/task` per-thread CPU: 8 threads at 0.00 s |

Hardware ceiling, for scale: in the bench, alu-many (the MaskerAide
pattern) reaches E_rel = 1.00 at 8 threads. Its CPU inflation at 8 (I = 1.41)
equals that of 8 *independent* 1-thread processes (ceiling 0.70). zf-bn and
16S-bn are at I/C ≈ 0.92–0.97. So on this machine the threading design itself
adds no measurable locality loss over independent processes. Affinity and
placement work can only recover part of the *hardware* contention (SMT, shared
L3, turbo), and that contention is not measurable through WSL2 (§2).

## 2. Migration and pinning

**What the code does.** No affinity anywhere: rayon pools
(`seq::pool::get`, one per process per thread count) with default thread
placement, the global pool pinned to *one thread* (`pin_global`, a size
cap, not CPU affinity). `-num_threads` is capped by
`std::thread::available_parallelism()` (`cli/frontend.rs:816`), which
respects the sched affinity mask and cgroup quotas. Under `taskset -c 0` a
`-num_threads 8` run silently becomes 1 thread (seen while testing). That
is correct behaviour under SLURM cpusets, and worth one line in the docs.

**Measured [laptop, WSL2].**

- WSL2 presents 20 identical vCPUs (10 "cores" × 2, all with 48 KB L1d and
  1.25 MB L2). The P/E split is invisible. A 1-thread 16S run pinned to
  vCPU 0, 6, 12, 16 or 19 takes 2.18–2.29 s (no P/E split visible).
  Hyper-V floats vCPUs over host cores, so **guest pinning cannot choose
  P- vs E-cores here**, and hybrid-core conclusions cannot be measured on
  this box.
- Migrations: free-running 8-thread runs show 9–21 `se.nr_migrations`
  summed over all threads per run (alu-many 2.0 s, zf-bn 1.5 s, 16S 0.6 s).
  That is a few per second for the whole process. With threads ≤ CPUs, CFS
  leaves them where they are.
- Pinning A/B (medians of 5, interleaved). Modes: free / process mask over
  the same 8 vCPUs / one vCPU per thread:

| workload @8 | free | mask 0-7 | mask 1 per "core" | per-thread pin |
|---|---|---|---|---|
| alu-many (callmany) wall | 2.02 | 2.10 | 2.01 | 2.32–2.39 |
| zf-bn wall | 1.52 | — | 1.59 | 1.57 |
| 16S-bn wall | 0.59 | — | 0.61 | 0.57 |

  Per-thread pinning is neutral for the single-search workloads and 15%
  *slower* for alu-many. With other load on the host, a pinned worker
  cannot leave a busy or slow host core. A free one can.

**Reasoned, hybrid P/E (native Linux or Windows).** Static pinning is
harmful on hybrid parts. The work distribution already adapts: helpers
claim items dynamically, and a waiting caller runs items ahead. A pinned
E-core worker just runs fewer items. Pinning the *calling* thread
(the in-order committer) to an E-core would be the one bad placement. With
caller-first, a slow caller is covered by helpers running ahead, so even
that costs little. Do not pin on hybrid CPUs.

**Reasoned, 2-socket EPYC 7763.** Pinning alone buys little: CFS rarely
migrates busy threads, and the Zen 3 L2 is only 512 KB, so a migration
costs at most re-warming ~0.5–2 MB from L3. Pinning matters when (a)
threads > allocated cores (oversubscription, see #8), or (b) together
with memory binding, so that threads and their first-touch pages stay on one
NUMA node. SLURM already restricts the job to its cpuset (`--cpu-bind`).
**Recommendation:** no pinning code in blast-rs for now. If E1 (§6)
shows a gain, add an opt-in `BLAST_RS_PIN=compact|spread` that calls
`sched_setaffinity` per rayon worker in `ThreadPoolBuilder::start_handler`.
It would be Linux-only, a no-op elsewhere, chosen by the user, and
never default.

## 3. Shared data, false sharing, commit path

Data many threads touch, and how:

| Data | Access | Verdict |
|---|---|---|
| Lookup table (`seed::sparse::Chains`: pv, rank, heads, offs), `CompressedQuery`, `QueryKernels` | read-only after build, shared | fine: lines replicate per core in S state, no coherence traffic |
| mmapped db (`db/seqdb.rs` `Bytes::Map`) | read-only, sequential per unit | fine; ~83 MB/s packed per thread on zf (540 MB / 6.5 s) is far below bandwidth even ×128 |
| `sched::Slot` array (`AtomicU8` + `Mutex<Option<X>>`, ~40 B, adjacent slots share lines), `Shared` {head, closed, live, started, park} in one line | ~5–10 writes per item | per-item: zf 79 items in 1.4 s, 16S 170 items in 0.44 s → < 4k shared writes/s → < 0.1%. Padding (`#[repr(align(64))]`) would buy nothing measurable |
| `Run::scratch` Mutex stack, `run_setup` `states` Mutex stack | 1–2 locks per unit | negligible |
| `timing::NS`, `sched::CF`, `WAVE_COUNTS`, `TB_WAVE_COUNTS` (global atomics, unconditional) | per phase / per stream / per wave group | negligible now. Rule worth writing down: **no global atomic in per-seed, per-extension or per-DP-row code**. `KSTATS` and `TB_AMB` already respect it (feature-gated) |
| Hit lists / heaps, observer, writer | caller only (`commit`) | single writer, no sharing |
| Results (`Vec<SubjOut>`, inits) allocated by a helper, freed by the caller | cross-thread free | glibc returns them to the helper's arena (arena lock); per unit, not per seed: small. Watch at 128 threads |

The commit path is single-threaded by design (identity), so it has no
coherence cost. Its cost is serial time, which is a scheduling question,
not a locality one.

## 4. Sizes of the hot structures vs the caches

Cache sizes: laptop (as WSL2 reports them) L1d 48 KB, L2 1.25 MB/core, L3
24 MB. Golden Cove E-cores (not visible): L1d 32 KB, L2 2 MB per 4-core
cluster. EPYC 7763: L1d 32 KB, L2 512 KB/core, L3 32 MB per 8-core CCD,
8 CCDs/socket.

| Structure | Size (formula) | Typical | Where it lives |
|---|---|---|---|
| pv (presence bits) | 4^lut / 8 B | lut 8: 8 KB; Mb 10: 128 KB; Mb 11: 512 KB; Mb 12: 2 MB | L1 / L2 / L2(Intel) or L3(Zen 3) / L3 |
| rank | pv / 2 | 4 KB … 1 MB | same as pv, separate lines |
| heads, offs (CSR) | 4 B × distinct codes, 4 B × words | RM 60 kb batch (×2 strands ≈ 120k words): ~0.25 + 0.48 MB | L2/L3 |
| RM call total (ws 6/8/10/15) | | ~0.5 / 0.75 / 1.2 / 1.7 MB | > Zen 3 L2; 8 calls per CCD ≈ 6–14 MB fits the 32 MB L3 (16 MB with SMT siblings busy is still fine) |
| Diagonal array (query ≤ 8000) | pow2 ≥ qlen+window × (4+1+1) B | 16S_2/g3k: 8192 × 6 = 48 KB; worst 16384 × 6 = 96 KB | L1/L2 |
| DiagHash2 (RM calls, query > 8000) | 512 × 4 B backbone + cells reused when stale | small (live diagonals in one window) | L1/L2 |
| Gapped `Workspace` / lanes `Engine` | grow-on-demand rows (4096 cells initial) | tens–hundreds of KB | L2 |
| Unpacked chunk | 1 B/base + pad, per chunk | **zf: 4.5 MB per chunk, 476 chunks** | streams through L2/L3 (#1, #2) |

Access patterns: the subject scan is sequential (prefetch-friendly). pv
probes are random, one per scan step. Chain walks are random into heads/offs.
Diagonal accesses are random within a small array. The SIMD ungapped and
gapped kernels are sequential over short windows. The only structure that
is both large and written in full is the unpacked chunk.

**Tried and dropped [measured]:** packing `Diags2::Array`'s three vectors
(last_hit i32, flag bool, hit_len u8) into one 8-byte struct per diagonal:
16S-bn 1 thread, 6 interleaved pairs, median 2.245 s (now) vs 2.24 s (AoS),
identical output. The array is L1/L2-resident, so the extra lines cost
nothing. Not worth the change.

**Untested candidate [reasoned, Anvil]:** a cache-line rank block for
`Chains` (one 64 B line = a 32-bit rank base + 7 pv words, as in
rank9-style bit vectors). `chain()` then reads one line instead of two (pv +
rank) for every present code. It matters only when pv + rank exceed L2:
Mb 11/12 tables on Zen 3 (RM `-word_size 15` calls, megablast with large
queries). Expected ≤ a few % of scan time there, and probably 0 on Intel
L2s. Test with E4 before writing it.

## 5. Scratch reuse, first touch, NUMA, huge pages

**Scratch [reasoned].** `Run::scratch()` pops any buffer set from a
run-wide LIFO stack. `run_setup`'s helper `states` stack does the same for
(WordFinder, ScratchGuard). With several helpers, a worker often gets
buffers last used, and first-touched, by another core. On one socket this
costs a refill from L3 per unit (≤ ~100 µs vs ms-long units). On 2 sockets
the *pages* stay on the node of whichever thread first touched them, so
L2 misses on those buffers go cross-socket for the rest of the run. Cheap
fix if E2 shows remote traffic: index the stacks by
`rayon::current_thread_index()` (one slot per worker plus one for the
caller). Same buffers, same output, no locks.

**First touch [reasoned].**

- Unpacked chunks, inits and SubjOut are allocated by the scanning thread
  (glibc per-thread arenas), so they are node-local. Good.
- Lookup tables are built in parallel (step 5), so their pages spread over
  the builders' nodes. For array-mode (small) tables this is irrelevant. For
  a hash-mode setup, whose prelim stage runs on one thread, the big table
  may be read remotely for its whole life. It is L3-cached after the first
  pass, so the cost is low unless the table is larger than the CCD's L3.
- mmapped db pages land in the page cache on the node of whichever thread
  faulted them first (on Anvil possibly in an earlier job, or in the GPFS
  pagepool, which is separate from the page cache). Scans are sequential and
  low-bandwidth (above), so hardware prefetch hides remote latency.
  `madvise(MADV_SEQUENTIAL|MADV_WILLNEED)` on the mapping would only help
  cold-cache first reads (I/O, not cache).

**Interleaving [reasoned].** `numactl --interleave=all` suits shared
read-mostly data larger than one node's L3, which this workload mostly
does not have. Per-socket processes (E2) are the better first test.

**Huge pages [measured here, Anvil differs].** The laptop has THP in
`madvise` mode, so by default nothing gets huge pages.
`GLIBC_TUNABLES=glibc.malloc.hugetlb=1` (glibc 2.35 madvises its own
mappings; confirmed `AnonHugePages` 6 MB in a g200k megablast run) A/B,
interleaved:

| workload | 4 KB pages | THP via malloc |
|---|---|---|
| g200k-mb-zf (Mb 12 table, 2 MB pv) wall median | 1.74 | 1.73 |
| alu-many @8 wall median | 2.09 | 2.02 |
| zf-bn @1 wall median | 5.94 | 6.08 |

All within noise (±5%). The Golden Cove L2 TLB covers the working sets. On
Anvil (RHEL 8: THP likely `always`, glibc 2.28, which has no `hugetlb`
tunable) large anonymous Vecs probably get huge pages already. File-backed
db mappings do not, and need not. Not worth code unless E3 says otherwise.

## 6. Experiments for Anvil (exact)

Shared setup: one full node (128 cores), `lscpu`, `numactl -H` (NPS
setting, number of NUMA nodes), `cat
/sys/kernel/mm/transparent_hugepage/{enabled,defrag}`, SMT on/off, and
whether `perf` is available (if so, add `perf stat -e
cycles,instructions,LLC-load-misses,node-load-misses,node-loads` to each
run). Workloads: (W1) callmany on a gator-sized call set (the MaskerAide
pattern) at 64 and 128 threads; (W2) zf-bn-like blastn (g3k vs a genome
db) at 64/128; (W3) a whole MaskerAide run on one chromosome at -pa 128.
Report wall and total CPU-seconds (efficiency, not just wall). Use 3 reps,
interleaved, with the same node held for the whole session
(`salloc --exclusive`).

- **E1 pinning:** `srun --cpu-bind=none` vs `--cpu-bind=cores` (process
  mask) vs per-thread pinning (the `/proc/<pid>/task` pinning script used
  here, compact order: worker i → core i). Also record `se.nr_migrations`
  per task. Expect ≤ 3%. Adopt `BLAST_RS_PIN` only if per-thread pinning
  wins ≥ 5% CPU on W1 and W3.
- **E2 NUMA:** W1/W3 at 128 threads as one process (default first touch) vs
  `numactl --interleave=all` vs two processes of 64 threads, each
  `numactl --cpunodebind=N --membind=N` over half the input. Compare
  CPU-seconds per Mb, plus `numastat -p <pid>` (local vs other node pages).
  If two 64-thread processes win clearly, the cheap fix belongs in
  MaskerAide (one process per socket, a decision based on the topology
  read at startup). In-process fixes: per-worker scratch slots (#7), and
  building the hash-mode lookup on the thread that will scan.
- **E3 THP:** if `enabled=always`, A/B by disabling THP for the run (tiny
  wrapper: `prctl(PR_SET_THP_DISABLE, 1)` then `exec`; it is inherited).
  If `madvise`, a prototype that madvises Vecs ≥ 2 MB (Chains, unpack
  buffers). Workloads: W2 with a megablast 200 kb query (Mb 12 table) and
  W1.
- **E4 L2/L3 sensitivity (decides §4's rank block):** W1-style call set at
  8 threads with `taskset` on the 8 cores of one CCD vs one core in each of
  8 CCDs, and 1 thread alone. Big spread-vs-packed differences mean L3
  sharing matters. Then prototype the rank block and check per-call CPU at
  word sizes 10 and 15.

## 7. Recommended order

1. Apply the byte-table unpack (`~/rmfast-work/patches/unpack_lut_prelim.patch`,
   7 lines in `prelim::unpack_padded`) after the usual gates. It has
   already been checked identical on zf-bn at 1 and 8 threads. Measured
   −20% on genome-db blastn, and it helps every thread count equally.
2. Windowed or recycled subject decoding in the prelim gapped stage, the
   same idea as M9 step 2's windowed decode in output/traceback. Measure on
   zf-bn: unpacked bases and CPU.
3. Make `TabularWriter::new` take its `Threads` (or build the process pool
   lazily), so library calls do not start an idle pool.
4. Document the per-item rule for shared writes (§3) and the
   `available_parallelism` cap (§2).
5. Run E1–E4 on Anvil before any affinity, NUMA or layout code. Pinning,
   interleaving, THP and rank blocks are all expected to be ≤ 5% and stay
   unbuilt unless measured.

## Appendix: how the numbers were taken

- Per-thread migrations, CPU, pinning: a scratch script that runs the
  binary, samples `/proc/<pid>/task/*/{sched,stat}` every 10 ms, and pins
  each new task with `sched_setaffinity` (pin mode) or sets a process mask
  (set mode). Modes interleaved, order reversed on alternate reps, nice 10.
- Unpacked-base count and the LUT/AoS A/Bs: throwaway copies of the source
  with a counter (`unpack_padded`) and the variant, built to separate
  target dirs (since deleted). Outputs compared with `cmp` (identical).
- Microbenchmark (standalone `rustc -O`): current unpack 0.55–0.57 ns/base
  on a warm 5 Mb buffer; table plus reused buffer 0.25–0.33 ns/base. In the
  real run the saving was larger (1.37 s for 2.16 Gbases, ~0.63 ns/base):
  the packed data is cold there, and the per-base path also pays bounds
  checks.
- Binaries: `~/rmfast-work/build/blast_rs-target/release` (built
  2026-11-13 10:14, develop HEAD minus a docs-only commit).
