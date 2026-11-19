# Preliminary gapped extension: exact speed-up techniques (research, 2026-11-19)

Scope: BLAST 2.17's score-only prelim gapped stage as blast-rs runs it
(`src/extend/gapped/{prelim,dp,lanes,greedy,tree}.rs`, `src/engine/prelim.rs::run_dps`;
spec `docs/spec/gapped_extension.md`). The goal is a faster way to compute the identical
result. Read against develop 51b48e5. No code was built or run, and nothing was benchmarked.
All gain figures are estimates with their reasoning stated.

## 0. What the measured workload actually runs (this changes the priorities)

The measured case is megablast on gator (HiFi reads against a 2.35 Gbp db), so the 43%
"gapped prelim" is **the greedy non-affine extension** (`BLAST_GreedyAlign`, spec §2.3).
It is not the affine DP. In our code that means:

- `run_subject_s` with `gp.greedy` runs one chunk at a time and strictly serially.
  `run_subjects_waves` is DP-only (`debug_assert!(gp.greedy.is_none())`), so megablast
  gets **no batching across extensions at all**.
- Genome chunks stay **packed** under the ski-rental decode rule. A packed subject therefore
  runs the **scalar** cells (`cells_scalar`). The AVX2 cell kernel only runs on byte
  subjects (`run_cells`: `side.s.bytes()`). The greedy perf note says so ("Packed (genome)
  subjects stay on the scalar cells"). That branch was measured on 16S, where subjects get
  decoded.
- The packed run compare (`PackedSide::word` → `seq::packed::bytes8`) costs a bounds-checked
  4-byte load and **two LUT lookups per 8 bases** before the XOR with the query bytes.
- There is **no NEON or SSE greedy cell kernel**. That breaks the
  all-architectures rule for this stage, independent of speed.
- From the 16S callgrind (docs/plans/greedy_perf.md): about 11 cells per row and about
  1.8 vectors per row. Time goes to the per-row serial chain (load prev row → compare →
  store) and per-row branches, not to arithmetic. Runs longer than 8 bases were 1.4% on 16S.
  **HiFi against its own genome is different.** True-locus extensions have runs of hundreds
  of bases, and satellite or repeat copies have medium runs, so LCE (run) speed matters more
  here than it did on 16S.

The DP path (blastn, dc-megablast, blastn-short, rmblastn, megablast `-no_greedy`) already
has exact inter-sequence lanes (i16/i32, x86 + NEON) and waves. DP candidates are therefore
ranked lower for this workload.

**Measure before building anything** (counters only, 1 thread, the heavy-read part):
1. Greedy prelim time split by subject form (packed vs decoded).
2. Rows, cells and run-length histogram per extension.
3. Time in `Tree::contains` / `Tree::add` (including midpoint-list lengths walked).
4. Cache misses per extension (`perf stat -e cache-misses` around the prelim, or LLC-miss
   sampling).
5. For speculation: how often init i+1 (sorted order) ends up contained by the HSP that
   extension i saves.

Without these, every estimate below could be off by 2x either way.

---

## Ranked candidates

### 1. Packed-domain greedy: a 2-bit LCE compare plus packed SIMD cells (x86 AVX2/AVX-512, NEON, scalar)

**Technique.** Do the greedy's `s_FindFirstMismatch` and the AVX2 cell kernel's 4-base
gather-compare directly on 2-bit data, so genome chunks get the vector cells without being
decoded.

- **Query.** Pack each context once per setup into 2 bits per base, plus one ambiguity
  bit-plane (code ≥ 4 means it never matches; spec §2.2). Keep a reversed copy for the left
  side, or read it backwards with lzcnt instead of tzcnt.
- **Subject.** Already MSB-first packed. Base j is a big-endian load at byte `j>>2`,
  shifted left by `2*(j&3)`. The query is read the same way.
- **Compare.** `x = q ^ s; y = (x | x>>1) & 0x5555…; y |= ambig_bits`. The first mismatch
  is `lzcnt(y)/2`. That gives **29+ bases per u64 step** (61+ with u128 or SSE), against 8
  per step today, with no LUT.
- **Vector cells (AVX2).** Gather u32 subject words at `j>>2` (`_mm256_i32gather_epi32`),
  byte-swap with `pshufb`, `_mm256_sllv_epi32` by `2*(j&3)`, the same for the query, then
  XOR/collapse. Leading matching bases come from a `cvtepi32_ps` exponent trick (WFA2-lib
  does exactly this for bytes, `wavefront_extend_kernels_avx.c`) or from AVX-512
  `vplzcntd`. Each lane resolves up to about 12 bases per gather instead of 4.
- **Vector cells (NEON).** There is no gather, so do 4 scalar 32-bit loads per vector;
  `vclzq_u32`, `vshlq_u32` and `vrev32q_u8` cover the rest. On aarch64 this alone would add
  the missing greedy SIMD path.

**Identity.** Exact by construction. Equality of 2-bit codes equals equality of decoded
bases, and the ambiguity plane reproduces "query code ≥ 4 never matches" (compressed
branch). The traceback's uncompressed rule (subject N is a mismatch) needs a subject
ambiguity plane there, or can stay on bytes. Cell order, tie rules, sentinel writes and
`>=` vs `>` are untouched, because only the run length is computed differently. The
existing `prelim_kernel_matches_generic` test (20k random pairs, literal loop vs kernels)
and the C greedy oracle (`~/rmfast-work/build/greedy_harness`) are the gate.

**Expected gain.** Two effects:
- Packed chunks move from scalar cells to vector cells. On 16S the AVX2 cells were −30% of
  the greedy+total run (1.90 → 1.48 s on q4).
- The LUT decode disappears, and long runs finish in 1–2 steps instead of `len/8`.

Rough estimate: **20–40% of greedy prelim time on genome chunks**, more if the run-length
histogram on HiFi is long-tailed. Uncertain until counters 1–2 exist. It may also let the
decode rule decode less often, which saves memory traffic.

**License / effort.** Our own code. The WFA2-lib (MIT) clz-via-float trick is reusable.
Moderate effort: one new `SSrc` impl and one new `Cells` impl per ISA, all reusing
`greedy_rows`.

**Cheaper fallback with the same identity (if the packed kernel is too fiddly).**
Decode only a growing **window** of the chunk around the extension (for example ±4 kb,
doubled and restarted on overrun) and run the existing byte AVX2 kernel on it. The result
is deterministic, so a restart cannot change it. This costs restart work in the worst case
and still leaves no NEON kernel.

### 2. Interleaved independent greedy streams (no SIMD-lane redesign): left/right sides, then chunks

**Technique.** The profile shows a latency-bound serial chain per row. Run 2–4 independent
greedy extensions in one loop, one row of each per iteration, so the out-of-order core
overlaps their chains. This is software-pipelined "coroutine" interleaving, in the spirit of
AMAC (Kocberber et al., VLDB 2015) and of the interleaved hash probes already in the
contig scan.

Independent work that needs **no speculation**:
- **(a)** The left and right sides of the same extension. They are always independent
  (spec §2.2); only the final score and seed estimate combine them.
- **(b)** Extensions of *different* subject chunks or subjects of the same part. This is
  exactly the independence `run_subjects_waves` already exploits for DP. The waves need a
  greedy branch: `Replay::next/record` already supports the greedy start, and `record`
  takes `(q_seed, s_seed)`.

Prefetch the packed subject bytes around the next stream's `s_off` and the query around its
`q_off` (genome chunks of 5 Mb exceed L2, so every extension starts on a cold line).

**Identity.** Trivially exact. Each stream runs the unchanged literal loop, and results are
recorded in BLAST's order per replay. The wave scheduler already proves the "no extension
BLAST would skip" property.

**Expected gain.** Interleaving two latency-bound chains typically yields 1.2–1.6x on that
loop. Branch mispredicts on the X-drop and new-best tests do not shrink. (a) gives at most
2 streams per extension. (b) depends on how many chunks with inits a part has at once. The
heavy single-chunk case (10 M inits on one chunk) gets only (a). Estimate **15–35% of greedy
prelim**, overlapping with #1 (both attack per-row latency), so the two do not add up fully.

**Effort.** Moderate. The greedy state (`RowSt`, rows, `max_score`, scratch) must become
per-stream; currently `SCRATCH` is one per thread.

**Full version (higher ceiling, much harder):** inter-extension SIMD lanes for greedy, one
extension per lane, each lane running BLAST's scalar row loop with masks:
- lo/hi/ext/seed per lane in registers;
- runs by 2-bit gather as in #1;
- lanes that finish a row move on;
- finished lanes refill from the wave (SWIPE/bwa-mem2-style lane refill; bwa-mem2 (MIT)
  also sorts its batch by length to cut divergence).

Variable run lengths and per-lane row ends make divergence the main risk. This is a
research build with an uncertain gain (maybe 1.5–2.5x on cells when ≥ 8 tasks are pending).
Only consider it after #1 and #2 are measured.

### 3. Containment test: an exact index over the tree's *reachable* HSP set (measure first)

**Observation.** `Tree::contains` walks BLAST's interval tree, and **midpoint lists are
linked lists scanned linearly** (`midpoint_contains`: `while t != 0`). With thousands of
saved HSPs straddling the same query/subject midpoints (tandem satellites, HiFi reads in
repeats), each test costs O(#HSPs at that node), and the 10 M inits make the whole stage
quadratic-ish. Only the profile (counter 3) can say whether this matters. Nothing in our
current numbers isolates it.

**Technique.** The test is a pure existence query: is there a reachable tree HSP with the
same strand offset, `in.score <= tree.score`, the same frame sign, both endpoints inside it,
and `MB_HSP_CLOSE` on diagonals?
- **The answer is order-independent.** Any index over the *same set* gives the same boolean.
- **The set is "added minus unlinked".** BLAST's endpoint-unlinking quirk
  (`midpoint_has_endpoint` unlinking one of two consecutive worse HSPs; the leaf
  `leftptr/rightptr = 0`) removes HSPs from reach. We see every unlink, so a side index can
  mirror reachability exactly.
- **Proposed index.** Bucket HSPs by (context, diagonal / sep) at start and end, then check
  box and score on the few candidates in the ±1 buckets. Keep the real tree for its
  mutations, or replace it entirely once the reachable-set model is proven.
- **Cheapest exact form:** a negative pre-filter ("no reachable HSP is within sep diagonals
  and covers the box" means not contained; skip the tree walk), with the tree answering only
  the positives.

**Identity.** Exact iff (i) the interval tree is sound and complete over its reachable set
for this query, and (ii) the side index tracks reachability exactly. (i) is the textbook
property, but it is **unverified for BLAST's code**: prove it with a randomized differential
test (tree vs brute force over the reachable set, millions of random adds and queries,
including the quirk paths) before relying on it.

**Expected gain.** Zero if the tree is cheap here. Potentially large on the heavy-repeat
read (where the prelim cost of the satellite read was 264+ s single-threaded) if the
midpoint lists are long. **Unknown, measure first.** This also applies to DP tasks and
rmblastn.

### 4. Speculative look-ahead within one chunk (exact, but runs extensions BLAST skips → user decision)

**Technique.** For the heavy single-chunk case (#2b has nothing to interleave there), extend
init i+1 (the next init not contained by the *known* tree) while init i is in flight. When
i's HSP is recorded, test i+1 against it. If i+1 is now contained, discard its result;
otherwise record it. Extension results depend only on (start, sequences, parameters), and
the max_dist growth has no effect (spec §1, §2.6). So a speculated result is identical to
the one computed later.

**Identity.** Exact (the replay order and decisions are unchanged).

**Cost.** Wasted extensions. This violates the current "no DP that BLAST would skip"
property of the waves. The memory note "no hash speculation" covered the word finder, not
this, but the spirit is similar, so it needs the user's decision. Counter 5 gives the waste
rate offline before any code is written. Sorted order is score-descending, so after a large
HSP the next inits are often contained by it, and waste may be high exactly where it hurts.

**Gain.** It feeds #2 or lane streams in the one-heavy-chunk case. Net gain = stream speedup
× (1 − waste). Possibly negative. Lowest priority of the greedy items.

### 5. DP lanes: i8 cells with per-lane rebasing (DP tasks; not the measured workload)

**Technique.** Our lanes run i16 when `x + max(goe, maxpos) < 32767`. The documented
live-value window is `[best - x - goe, best + maxpos]`, which is 33+7+2 = 42 wide for blastn
and similarly small for dc-megablast and blastn-short. Store cells relative to a per-lane
base (the lane's best at the last rebase) in saturating i8, and rebase every K rows. The best
grows at most `maxpos` per row, so K ≈ (127 − 42)/maxpos ≈ 40 rows for 2/-3; the rebase is
one vector subtract over the band. Saturation below works exactly like the existing i16
argument: dead values pin at −128 and fail in both widths. Fall back to i16 when the window
does not fit.

**Not applicable to rmblastn** (raw `-xdrop_gap` in the hundreds).

**Identity.** Exact, by the same proof as the i16 scheme, if the window and rebase bound
hold. It needs the same `fits_*` gate and a fallback when the best grows past the bound
before a rebase.

**Gain.** Lane count doubles (32 on AVX2, 64 on AVX-512, 16 on NEON). This helps only when
waves hold ≥ 2x the current lane count of tasks, and a wider group increases the union-band
width. Estimate 0–40% of DP prelim on blastn/dc. Uncertain, since wave occupancy is not
measured.

**Prior art.** Difference-based narrow cells are the idea behind libgaba, ksw2 and
Suzuki–Kasahara, but their anti-diagonal order cannot be used (see the rejection below). Only
the narrow-width idea transfers.

### 6. (DP, parked) Within-row vectorization: a lemma that makes it possible, and why it is probably not worth it

BLAST's row loop looks fully serial (running best, row gap F, pruning). One part is
parallel, though:
- F(b) ≤ H(u) − goe for an unpruned u < b in the same row, and H(u) ≤ best_before(b). So
  **an F-derived value can never set a new best**.
- Therefore the running best of a row is the prefix max of H0 = max(diag, E) alone, and can
  be computed for the whole row in parallel.

What remains serial is the F chain, with two BLAST quirks:
- F does **not decay across pruned cells**;
- a pruned non-first cell keeps its **stale `best_gap`**.

F could be done as a segmented max-plus scan, but which cells are pruned depends on F, so a
fix-point iteration is needed, and it is not monotone (an unpruned cell adds decay
downstream).

Bands are about 10–60 cells, and exact inter-sequence lanes already exist, so expect little
gain for a lot of proof work. Recorded so nobody re-derives it. **Not recommended.**

---

## Rejected or ideas only (one line each)

- **Anti-diagonal / adaptive-band X-drop kernels for BLAST's affine DP** (ksw2 extz2/extd2
  [MIT], libgaba [Apache-2.0], LOGAN [GPU], SeqAn2/3 `extendSeed` [BSD-3], LAST
  GappedXdropAligner [GPL-3, ideas only], X-drop on IPU): BLAST prunes cell (a, b) against
  the running best in *row-major* order. That includes row a−1 cells right of b, which lie on
  *later* anti-diagonals, so no anti-diagonal order can reproduce the decisions without
  speculating the row maximum and re-running on mismatch. This is a structural mismatch, not
  a tuning issue. https://github.com/lh3/ksw2 · https://github.com/ocxtal/libgaba ·
  https://arxiv.org/abs/2002.05200 · https://arxiv.org/abs/2304.08662 · https://gitlab.com/mcfrith/last
- **Suzuki–Kasahara difference recurrence** (BMC Bioinformatics 2018): it needs a complete
  band, while BLAST writes MININT into pruned interior cells and keeps stale E values. Only
  the narrow-cell idea survives, as #5.
- **dozeu** (MIT; "BLAST X-drop" for graphs, 16-bit query vectors per column): it drops
  whole vectors and tests against the previous column's max, which is not BLAST's per-cell,
  running-best rule. Its in-vector F scan is the same direction as #6.
  https://github.com/ocxtal/dozeu
- **block-aligner** (MIT): block-granular X-drop and greedy block shifts give different
  extents. Already rejected as a drop-in. https://github.com/Daniel-Liu-c0deb0t/block-aligner
- **WFA2-lib / BiWFA / miniwfa / lv89** (MIT): the diagonal-transition compute and extend
  kernels are what our greedy already does (the AVX2 gather-4-bytes extend is the same
  technique). Their X-drop/Z-drop heuristics act on wavefront scores, not on BLAST's
  `max_score[d − xdrop_offset]` rule. BiWFA needs global ends. Only the clz trick is reused
  in #1. https://github.com/smarco/WFA2-lib · https://github.com/lh3/miniwfa
- **Myers bit-vector / edlib** (MIT), **GenASM, SneakySnake**: they compute unpruned edit
  distances. BLAST's greedy pruning (`i + j < xs`) removes predecessors and changes later
  wavefront values, so the results are not identical. Filters are approximate.
  https://github.com/Martinsos/edlib
- **Memoizing or reusing extensions across overlapping starts** (same diagonal, inside one
  exact run): the right-side extent can be shown equal up to an offset once the run is shared
  (the `max_score` zero prefix only matters while `op*d ≤ X + half`). The **seed (longest
  run) differs**, though: it is fixable by storing the run prefix-maxima, but the left side
  differs completely. Such pairs are mostly already skipped by containment, so expect a tiny
  payoff for a lot of proof work. Tandem repeats put copies on *different* diagonals, which
  never share state under X-drop.
- **Early abort when the score cannot reach the cutoff**: unsaved extensions affect nothing
  but the digest tries, which would be acceptable, but the upper bound (remaining length ×
  reward) is useless on Mb-long chunks.
- **LASTZ `ydrop_align`** (MIT): BLAST-like row-wise Y-drop, but scalar, with its own
  semantics. Nothing to port beyond what `align_asm` already does. https://github.com/lastz/lastz
- **parasail / opal / SSW / SWIPE [AGPL] / DIAMOND [GPL-3, ideas only] / BSAlign [GPL-3]**:
  inter-sequence full or banded SW without BLAST's X-drop semantics. Our lanes already
  implement the inter-sequence idea exactly. DIAMOND's and bwa-mem2's (MIT) "sort the batch
  by length" idea is noted under #2.
  https://github.com/jeffdaily/parasail · https://github.com/Martinsos/opal · https://github.com/bwa-mem2/bwa-mem2
- **G-BLASTN** (claims output identical to megablast; Bioinformatics 2014,
  doi:10.1093/bioinformatics/btu047) and **HS-BLASTN**: GPU scan and seeding. Their gapped
  extension uses NCBI's own routines (per their papers), so there is no new CPU technique to
  take. Ideas only; no GPU.
- **ADEPT, LOGAN, WFA-GPU, QUETZAL** (IEEE 10609714; a hardware vector-extension proposal):
  GPU or hardware. Excluded by the no-GPU rule. The only transferable idea is 2-bit
  in-register comparison, which is #1.
- **arXiv 2606.06811** (Sundram 2026, dataflow in seed-filter-extend; work in LASTZ): from the
  abstract only, it is about pipeline-level offload. Nothing on exact X-drop kernels found.

## Suggested order

1. Add counters 1–5 (cheap, no output change) and run them on the gator heavy-read part.
2. **#1 packed greedy** (also closes the missing NEON greedy path), gated by
   `prelim_kernel_matches_generic` + the C oracle + the usual assess cmps.
3. **#2(a)** left/right interleave, then **#2(b)** greedy waves across chunks.
4. **#3** if counter 3 shows tree time; differential-test tree reachability first.
5. **#4 and #5** only on measured need; #4 needs the user's decision on waste.

Sources: the repos cloned read-only under `~/rmfast-work/research/src/` (WFA2-lib, ksw2,
libgaba, dozeu, block-aligner, lastz, miniwfa, minimap2, bwa-mem2, MMseqs2, diamond); LOGAN
https://arxiv.org/pdf/2002.05200; IPU X-drop https://arxiv.org/pdf/2304.08662;
block aligner paper https://www.ncbi.nlm.nih.gov/pmc/articles/PMC10457662/; G-BLASTN
https://api.crossref.org/works/10.1093%2FBIOINFORMATICS%2FBTU047; QUETZAL
https://ieeexplore.ieee.org/document/10609714; Sundram https://arxiv.org/abs/2606.06811;
Zhang, Schwartz, Wagner, Miller, "A greedy algorithm for aligning DNA sequences", J Comput
Biol 2000; Suzuki & Kasahara, BMC Bioinformatics 2018; Kocberber et al., "Asynchronous
memory access chaining", VLDB 2015.
