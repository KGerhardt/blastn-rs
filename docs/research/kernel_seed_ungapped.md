# Seed scan and ungapped X-drop: external techniques against blast-rs (2026-11-19)

Scope: the contiguous and discontiguous lookup-table scan of 2-bit packed subjects
and the ungapped X-drop extension, compared with blast-rs `develop` at 51b48e5
(src/seed/{scan,lookup,sparse}.rs, src/extend/{ungapped,xdrop_simd}.rs,
src/engine/prelim.rs `run_unit`). Research only. Nothing was built or benchmarked;
every gain below is an estimate with its reasoning, not a measurement.

External source read (shallow clones, not built) under `~/rmfast-work/research/src/`:
MMseqs2, diamond, lastz, minimap2, bwa-mem2, packed-seq, simd-minimizers (ksw2, WFA2-lib,
block-aligner, libgaba were already there).

## 0. What the measured workload is, and what blast-rs already does

**The gator blastn-short run** (from src/cli/frontend.rs and seed/lookup.rs; I did not
re-run it to confirm the table it chose):
- word_size 7, reward 1 / penalty -3, X-drop 20, window 0 (one-hit), no DUST.
- With 200 probes, approx ≥ 250, so the table is SmallNa lut 7, step 1, **Direct**
  extender (no word extension).
- word_size < 11 gives `exact_extension`: every hit not skipped by the diagonal test
  runs `s_NuclUngappedExtendExact` (the SIMD kernel, on packed bases for a genome).
- The default mode uses `Diags2::Exact`: a hash keyed by (query, diagonal), one probe
  per seed, plus `query_at` per seed.
- 2.5 G seeds over 2.35 Gbp is about one seed per scan position. The PV (4^7 bits =
  2 KB) and the chains (a few thousand to ~12 k u32) are L1/L2-resident. **So the cost
  is per seed, not per probe.** The per-seed path is the diagonal probe, the ungapped
  kernel call (the single-thread critique measured about 180 cycles per exact extension
  plus about 50 cycles of bookkeeping) and the closure in `run_unit`.

**Already done in blast-rs** (so not counted as new below):
- PV bitset with rank/CSR chains.
- Block-pipelined prefetching scan, used when the table exceeds L2.
- Discontiguous kernels: per template, pext/runs, in-run variant choice.
- Word-wise exact extender (`PackedQuery`).
- SIMD intra-extension X-drop (16 steps per block, SSE4.1/AVX2/NEON), reading packed
  subjects directly, with:
  - a quiet / fast-stop block summary;
  - an exact-match-run jump.
- Decode-by-measured-walk.
- docs/critique/single_thread.md (2026-11-13) proposed cross-seed vectorisation, a
  BLAST-style compressed query for the approximate pass, and dense heads. Of those, I
  found only the prefetch work landed (git log). I checked `extend_approx_score`: it
  still packs per step.

**A fact that the rest leans on:** an extension that is **not saved** leaves nothing
behind except its decision. In `WordFinder::hit` (ungapped.rs ~945-982):
- a not-saved hit keeps `s_end_pos` = the word end;
- `hit_len` comes from the word, not the extension;
- `NaExtension`'s coordinates reach only the digest hash (`ext_hash`, when `want`);
- `exact_calls` only steers the decode-view choice, never a result.

So, in one-hit mode, and in two-hit mode when `off_found` is false, an extension whose
score provably stays below `cutoff[ctx]` can be skipped without changing any output
byte. The one exception is the debug digests, which would need the full kernel when
`want` is set. 98% of extensions are of this kind.

---

## Ranked candidates

### 1. Exact score upper bound before the X-drop kernel (prefix-maximum bound via 8-base chunk tables)
**Technique.** For each side of a seed, the X-drop pass's best gain is at most the
maximum prefix sum of that side's step scores over any range that contains the walked
range. The bound is computed from the 2-bit packed query and subject, as in the exact
extender:
1. XOR the two windows (u64 = 32 bases).
2. Fold to a match bitmask: `(x | x>>1) & 0x55..`, then pext (BMI2) or a multiply-pack
   (scalar/NEON).
3. Compose 8-base chunks through a 256-entry table of (total, max prefix, min prefix)
   for the reward/penalty scores. The monoid is
   `(t1,M1,m1)∘(t2,M2,m2) = (t1+t2, max(M1,t1+M2), min(m1,t1+m2))`.
4. Stop at the first chunk where the running minimum prefix falls below -X. The real
   pass must have stopped at or before that point: its best is ≥ 0, so a prefix < -X
   meets the stop test. Also stop at the side's limit (`min(s_off,q_off)` left,
   `min(qlen-q_off, s_len-s_off)` right), or at the first sentinel/ambiguity position,
   handled as below.
5. The bound is `maxprefix_left + maxprefix_right`, the right pass including the seed.
   If it is below `cutoff[ctx]` (and `!off_found`), the hit is not saved. Skip the
   kernel and record exactly what the kernel path would record for state.

Why it is an upper bound:
- The left pass's score is `max(0, max prefix over walked steps)`. The right pass's
  is the same with a threshold that is never more permissive than -X, since
  `X_current = max(-X, -score)`.
- A superset range can only raise a maximum.

Positions that are not plain matches or mismatches:
- Sentinels and walls stop the walk, so the bound ends there.
- An ambiguity code scores at most `max_s m[q][s]`. Treat it with that score, or simply
  fall back to the kernel when a window holds one; ambiguity is rare.
- General (rmblastn) matrices: per-position match score `m[q][q]` and best mismatch
  `max_{s≠q} m[q][s]`. Use the maxima over A/C/G/T to keep the single 256-entry table,
  which is coarser but still valid. Or fall back to the kernel's own 16-step block
  summary.

**Identity.**
- Exact by construction: the skipped calls are exactly those the kernel would report
  as not saved, and a not-saved result leaves no state (section 0).
- What would have to change: the digest gates' `ext_hash` (run the kernel when `want`),
  and `exact_calls` accounting for the decode heuristic (count kernel calls only; the
  view choice never changes results).
- Gate: the seed_scan/ext digests with the bound disabled vs enabled, and a debug mode
  that runs the kernel on every bound-rejected hit and asserts not saved.

**Expected gain over ours.**
- Cost: about 2 unaligned loads + XOR + fold + 2-6 table lookups per side, roughly
  15-35 cycles. The kernel call plus its setup is about 180 cycles.
- The rejection rate depends on the score distribution; my estimate below, not
  measured.
  - For blastn-short (1/-3, X 20) the walk drifts -2 per base on random sequence. It
    crosses -20 within about 2 chunks.
  - The ungapped cutoff for 30-50 bp probes against a 2.35 Gbp db at E=1000 is roughly
    11-13 raw. Rough estimate; it depends on the per-context cutoff blast-rs computes.
  - A 7-mer seed gives 7, so the bound rejects unless the flanks add about 4-6 more,
    which random flanks rarely do.
  - **I would expect most (plausibly 80-95%) of the 98% discarded extensions to be
    rejected by the bound.**
- That would cut kernel time on blastn-short by perhaps 2-4×. Overall seed+ungapped
  time drops by however large the kernel's share is, which is unmeasured for gator
  blastn-short: on alu it was ~45% of the run.
- **Measure first:** add a kstats counter for "bound < cutoff" on the gator run before
  building the fast path. That is cheap and settles the estimate.
- On rmblastn matrices the bound is coarser. Gain uncertain; also measure.

**Prior art / licence.**
- The table monoid over packed match masks is standard bit-parallel practice. Lineage:
  - pre-alignment filters SHD, GateKeeper, SneakySnake (edit-distance filters, not
    score bounds; ideas only; licences not checked);
  - DIAMOND's Hamming/ungapped-window prefilters (GPL-3, ideas only);
  - MMseqs2's ungapped diagonal prefilter (Kadane max-segment score, MIT; it computes
    a different quantity for a different purpose).
- No code to import. Ours to write in Rust: scalar core plus BMI2 pext and NEON
  variants, runtime dispatched.

**Arch.** Scalar table code runs everywhere. pext on x86 BMI2 only; the multiply-pack
fold works on scalar/NEON (avoid pext on pre-Zen3 AMD, where it is microcoded; choose
in-run as DiscChoice does).

**Effort.** Low-medium.

---

### 2. Branch-free probe compaction for small (cache-resident) tables, and real prefetch on aarch64
**Technique.**
- `scan_with` uses the plain loop whenever the table fits in L2. That loop branches on
  `t.present(code)` per position.
- For SmallNa 7/1 against a 200-probe query, perhaps 30-60% of codes are present
  (estimate from ~12 k words over 16 k codes). That makes the branch close to
  unpredictable, at ~15-20 cycles per mispredict.
- `scan_blocked` already has the branch-free compaction (`found[m] = …;
  m += present`). Use that compaction (without the prefetch stages) for small tables
  too. Choose plain vs compacted by in-run timing, as `DiscChoice` does, which fits
  the adaptive-kernel rule.
- Separately: `sparse::prefetch` and `disc::prefetch` are no-ops off x86_64, so on
  aarch64 the blocked pipeline runs without prefetch.
  - Rust has no stable aarch64 prefetch intrinsic, but `core::arch::asm!("prfm
    pldl1keep, [{0}]", in(reg) p)` is stable and cannot fault.
  - This matters for the large-table cases (chr21 -21% measured on x86 with prefetch;
    aarch64 currently gets none of it).

**Identity.** None: the same positions, chains and order (the compaction keeps the
block order; emit runs in scan order).

**Expected gain.** Unknown without counters; plausible 10-30% of pure scan time where
present-rates are near 50%. Whether scan time is a large share of the gator run is not
known: seeds ≈ positions, so per-seed work likely dominates. The aarch64 prefetch is
worth whatever prefetch is worth on x86 for big tables (8-21% on chr21/paeru units).

**License.** Ours. The idea is from our own scan_blocked, and NCBI's scanners have the
same branch.

**Arch.** All.

**Effort.** Low.

---

### 3. Cross-seed SIMD ungapped extension (lanes = seeds), only for hits that survive candidate 1
**Technique.**
- **MMseqs2 `UngappedAlignment.cpp`** (MIT since its relicence; checked LICENSE.md):
  runs 4/8/16 diagonals or targets in i32 lanes against a query profile. It computes
  the Kadane max segment, not X-drop. Uses SIMDe for NEON.
- **DIAMOND `dp/ungapped_simd.cpp`** (`window_ungapped`, GPL-3: ideas only): transposes
  up to 16/32 subject windows (`util/simd/transpose16x16.h`) so that each step is one
  vector of lanes in i8. Score add/max per step, fixed window.
- **For us:** batch K = 16 pending extensions. Transpose the 16-byte query and subject
  windows per side (16×16 byte transpose ≈ 4 rounds of unpack). Run the existing
  serial recurrence (score, sum, X-drop stop, best/end tracking) per lane in i16.
  Apply the results in seed order through the diagonal logic.
- **Speculation:** a lane whose seed later proves skipped (`s_off_pos < last_hit`) is
  wasted work, never a wrong result. Skips can be pre-decided exactly, assuming "not
  saved" (word-end update). Re-decide only after a saved hit on the same diagonal.
  This is the plan in docs/critique/single_thread.md finding 1.

**Identity.** Exact: the extension is a pure function of (q_off, s_off, X), and the
diagonal state is applied in order. The kernel is the same recurrence; only lanes
change. Gate: the existing scalar-vs-SIMD unit tests extended to lanes, plus the digest
gates.

**Expected gain.**
- Standalone, the critique estimated 2-3× cheaper per extension (10-15% of RM calls).
- **After candidate 1** it only processes the bound survivors (perhaps 5-20% of today's
  calls), so its marginal value falls a lot for blastn-short. It stays relevant for
  rmblastn matrices, where the bound is coarser, and for long-query blastn.
- Build candidate 1 first and re-measure before deciding.

**License.** MMseqs2 MIT (code could be read or adapted); DIAMOND GPL-3 (ideas only).

**Arch.** SSE4.1/AVX2 and NEON transposes are standard; scalar fallback = the current
kernel.

**Effort.** High: commit loop, speculation, lanes kernel.

---

### 4. Memoise extensions inside one exact-match run (same diagonal)
**Technique.**
- Our kernel jumps the maximal exact-match run around a seed, which needs every
  same-base score positive. After the jump, both passes continue from the run's edges
  with state that does not depend on where in the run the seed sat:
  - left: `sum = pc - bc = 0`, constant threshold;
  - right: the threshold uses `score_left + bc` = the run total plus the left gain,
    the same for any seed in the run.
- So every seed inside the same maximal run on the same diagonal gets the **same**
  (q_start, s_start, length, score).
- With step 1 and lut = ws = 7, a not-saved extension sets `last_hit` to the word end.
  The seed 7 bases later in the same run is therefore extended again, and gets the same
  result.
- Fix: keep, per diagonal entry, the run end and the last result. When the new seed's
  word lies inside that run, reuse it.

**Identity.** Exact, if the run-jump argument holds, which the kernel already relies on.
- Needs `self_sum` (all same-base scores > 0): true for blastn tasks and the usual
  RM matrices.
- Has to respect the kernel's limits (`nl`, `nr`), which change with s_off/q_off only
  at subject/query ends. Store the run as absolute bounds and require both seeds'
  limits to cover it.

**Expected gain.**
- Only on long exact runs (≥ 14 bases) whose extensions are not saved: repeats against
  probes. Unknown share. Count "seed inside the previous unsaved run on its diagonal"
  first.
- Small after candidate 1, since such seeds usually have a high bound (long matches)
  and reach the kernel. The memo then saves a full kernel call each time.

**License.** Ours.

**Arch.** All.

**Effort.** Low-medium (one more field in the exact cell).

---

### 5. Exact diagonal state as per-query ring arrays instead of the `ExactDiags` hash
**Technique.**
- Hits arrive in scan order, so the live diagonals of query i (entries with
  `last ≥ now - horizon`) span less than `horizon + 2·qlen_i + word_length` diagonals.
  - An entry's write position s' satisfies `last' ≤ s' + qlen_i` and
    `s' ≤ now + word_length`.
- A power-of-two ring per query, of at least that size, indexed by
  `diag & (L_i - 1)` and storing the diagonal (or write position) to tell dead from
  live, therefore never aliases a live entry. That is what `ExactDiags` guarantees,
  with one load instead of a bucket walk.
- Off-diagonal neighbour reads (two-hit) index the same ring.
- Put the query index in the chain entry (or a per-offset u16 table), replacing
  `query_at` per seed.
- Rings for 200 probes × (2·len + horizon) are KBs, L1/L2-resident.

**Identity.** Exact if the size bound is right: a debug assert that the slot's stored
diagonal is either the probed one or dead. Compare against the `exact_no_reuse`
reference (existing unit test `setup_queries_as_if_alone`). Warts mode keeps BLAST's
own array/hash.

**Expected gain.**
- The critique called the hash "not a lever" in BLAST-hash mode (1.8 chain steps),
  with about 50 cycles per seed outside the kernel, which includes this.
- After candidates 1-2 the per-seed fixed costs become the floor, so this may matter
  more then. Estimate 5-15 cycles per seed.

**License.** Ours (BLAST's DiagTable is the model).

**Arch.** All.

**Effort.** Low-medium.

---

### 6. Packed-sequence multi-stream code generation (packed-seq / simd-minimizers)
**Technique.**
- `packed-seq` (MIT, Rust, `wide` crate; AVX2 and NEON paths) splits a 2-bit sequence
  into 8 interleaved streams and yields one base per stream per step in a `u32x8`
  (`par_iter_bp`).
- simd-minimizers (MIT) builds k-mer hashes/minimizers on top of it.
- For us: compute 8 lanes of lut-codes or discontiguous keys per step. That needs
  vector PV tests, i.e. gathers, which are weak on most x86 and absent on NEON.

**Identity.** Codes are identical. The order must be restored per block, which the
block pipeline already does.

**Expected gain.**
- Small. Our contiguous code extraction is already one unaligned load + shift per
  probe, and the disc kernels get 4 positions per byte.
- The cost is in PV/chain/emit and per-seed work, not code generation.
- Possible use: the discontiguous keys at step 1 (dc-megablast), where key building is
  a measurable part. pext already covers x86 BMI2; NEON has no pext, so 8-stream runs
  could help there.

**License.** MIT, usable as a dependency (check its MSRV against Anvil's toolchain). The
minimizer logic itself is irrelevant: sampling is not identical.

**Effort.** Medium for little expected gain. Low priority.

---

### 7. Precomputed compressed query for the approximate pass and the SmallNa extenders (BLAST's own `compressed_nuc_seq`)
Listed for completeness, as the critique's finding 7 (not landed):
- `extend_approx_score` packs four blastna codes per step, and `CompressedQuery::byte`
  calls `base()` four times with bounds tests.
- A per-offset byte array built once per setup, with the same aliasing, is exact.
- It matters for word ≥ 11 blastn (paeru/chr21: -8 to -15% estimated), not for
  blastn-short or rmblastn.
- Ours (NCBI public domain design). Low effort.

---

## Rejected (one line each)

**Subject indexes and other seeding schemes:**
- **HS-BLASTN** ([paper](https://pmc.ncbi.nlm.nih.gov/articles/PMC4652774/),
  [code](https://github.com/chenying2016/queries), GPL-3): FMD-index seeding that
  reproduces megablast's seeds. It is megablast-only, and our own FM track
  (seed_fm_findings.md) already covers it: for word 7 every 7-mer is everywhere, so
  locate cost is far above the scan.
- **BWA-MEM2 SMEM / FM-index** (MIT): the same FM argument. Its inter-sequence
  `kswv`/bandedSWA batching is gapped, though the "sort tasks by length to fill lanes"
  idea carries over to candidate 3.
- **minimap2, simd-minimizers, Genome-on-Diet**
  ([arXiv 2211.08157](https://arxiv.org/pdf/2211.08157)): minimizer and sparsified
  seeding change the seed set, so not identical.
- **BLAT, SSAHA2, lastz position tables / spaced seeds** (lastz MIT): subject-indexed
  or different seed rules, so not BLAST's seed set or order. lastz's
  `xdrop_extend_seed_hit` is a scalar X-drop with nothing beyond ours.
- **LAST** (GPL-3): suffix-array subset seeds and a scalar ungapped X-drop. Not
  identical seeds; ideas only, nothing new for the extension.
- **Magic-BLAST / NCBI dbindex (makembindex megablast index)**: hash lookup for large
  words, and indexed megablast. Neither applies to word 7, and indexed megablast does
  not give the non-indexed hits.

**Other ungapped and gapped kernels:**
- **SeqAn2/3 ungapped X-drop seed extension** (BSD): scalar, nothing beyond our SIMD
  kernel.
- **Parasail, ksw2, WFA2-lib, block-aligner, libgaba**: gapped DP. Not this stage.

**Filters and hardware:**
- **SneakySnake / GateKeeper / SHD**
  ([SneakySnake](https://pubmed.ncbi.nlm.nih.gov/33315064/),
  [GateKeeper](https://paperswithcode.com/paper/gatekeeper-a-new-hardware-architecture-for)):
  edit-distance pre-alignment filters, the wrong quantity for a score cutoff. They are
  only the idea lineage for candidate 1.
- **PLAST** ([PMC2770072](https://pmc.ncbi.nlm.nih.gov/articles/PMC2770072)) and
  **BLVector** ([Frontiers 2021](https://www.frontiersin.org/journals/genetics/articles/10.3389/fgene.2021.618659/pdf)):
  - protein, windowed SIMD ungapped, results not BLAST's;
  - BLVector is AVX-512-only;
  - inter-seed lanes is their idea, covered by candidate 3.
- **Mercury BLASTN, SegAlign/KegAlign, GPU BLASTs**: FPGA/GPU, excluded. Mercury's
  profile (word matching 84%, ungapped 16% of NCBI blastn) is background only.

**Background only:**
- **"Dependencies and Dataflow in Seed-Filter-Extend Pipelines"**
  ([arXiv 2606.06811](https://arxiv.org/abs/2606.06811)): confirms that LASTZ is
  dominated by failing X-drop extensions. Its optimisations are the gapped Y-drop
  stage, seed-weight changes (not identical) and GPU work.

**Tooling only:**
- **Portable SIMD crates** (`wide` zlib/MIT/Apache, `pulp` MIT, `multiversion`
  MIT/Apache, nightly `std::simd`): not techniques. Our hand-written per-arch backends
  plus runtime dispatch already meet the arch rule, and adding a crate buys nothing
  specific here.

## Uncertainties and suggested measurements (cheap, before building)
1. On the gator blastn-short run, count four things:
   - seeds;
   - diagonal skips;
   - kernel calls;
   - calls whose candidate-1 bound is below the cutoff (a pure counter alongside the
     kernel).

   This settles candidate 1's value directly.
2. Split thread time between the scan loop and `wf.hit` (BLAST_RS_PROF_SCANONLY from
   the critique worktree), so candidate 2 is aimed at a real share.
3. Present-rate of probes (for the branch-misprediction argument in candidate 2).
4. Count seeds inside the previous unsaved run on the same diagonal (candidate 4).
