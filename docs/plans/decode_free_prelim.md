# Plan: a decode-free preliminary stage (packed subject bases throughout)

Planned against efe6eb3 (develop), 2026-11-13. Status: plan plus a measured
prototype. Nothing in `src/` is changed by this document.

**Goal.** Scan, ungapped extension and the preliminary gapped DP read the
database's 2-bit packed subject (`Target::packed(oid)[chunk.offset/4..]`)
directly. `engine::prelim::unpack_padded` and the `wave_bytes` budget go
away. Waves can then span a whole unit again.

**Why it is faithful.** BLAST's preliminary stage reads the packed subject.
`s_BlastAlignPackedNucl` uses `NCBI2NA_UNPACK_BASE`, and the ungapped
extensions run on `compressed_subject`. Ambiguous subject bases appear in the
packed data as makeblastdb's random substitutes, which is exactly what the
stage must see. `unpack_padded` is a pure function of the packed bytes. A
kernel that reads `base_at(packed, i)` therefore sees the same bases as one
that reads `unpacked[PAD + i]`, at every position `0..clen`. Positions
outside `0..clen` are never scored (see §2), so identity holds by
construction. The gates check it anyway.

Read with: docs/critique/single_thread.md #4, docs/critique/affinity_cache.md
#1–2, docs/critique/memory_sharing.md F1.

---

## 0. Measured vs estimated (summary)

Machine: i7-12700H under WSL2, load average 3–6 from other agents, so every
time below is noisy. A/B runs were adjacent and alternated (base, off, on),
`nice -n 10`. Rows marked "pinned" used `taskset -c 4`.

Two binaries were compared:
- **base:** the efe6eb3 build.
- **proto:** the prototype in worktree `~/rmfast-work/plan-prelim`. The patch
  is `~/rmfast-work/plan-prelim-data/proto.patch`. It is switched on with
  `BLAST_RS_PROTO_PACKED=1`; "off" is the same binary with the switch unset.

The prototype does three things:
- the exact ungapped SIMD kernel reads packed bases;
- the gapped DPs (scalar and lanes) read packed bases;
- there is no unpack and no wave budget. Greedy (megablast) still unpacks.

### Identity

| check | result |
|---|---|
| `tests/xdrop_simd_random.rs` with an added `extend_packed` vs `extend_exact` assert (packed buffer exactly `len/4+1` bytes, no padding) | pass: 800 k extensions × {SSE4.1, AVX2} |
| `tests/gapped_random.rs` (byte entry points now wrap `dyn_prog_s` / `pair_s`) | pass |
| e2e corpus, full, proto on (`OURS=… BLAST_RS_PROTO_PACKED=1 e2e.py --jobs 2`) | **1938 identical, 0 differ, 0 errors** (680 s) |
| A/B outputs below (base vs off vs on) | `cmp`-identical in every run |

### End-to-end (proto on vs base)

| workload | base | proto on | notes |
|---|---|---|---|
| zf-bn, T=1 (3 kb vs 2.16 Gb, blastn) | 5.90–6.40 s | 3.96–4.53 s (**−33%**) | wave rounds 150,233 (0 on lanes) → 10,035 (8,640 on lanes); 151 k extensions on lanes |
| zf-bn, T=4 | wall 1.78–1.89 s, CPU 6.26–6.60 s | wall 1.22–1.25 s, CPU 4.25–4.31 s (**−33%**) | peak RssAnon, sampled every ~50 ms: 92 → 79 MB |
| zf, blastn-short, 120 bp query (exact ungapped on a genome), pinned | 8.62 / 9.63 s | 8.44 / 7.35 s (−10–15%) | today every chunk is unpacked on its first seed |
| gator heaviest rmblastn call, pinned, 6 reps | min 1.97 s (off: 1.96) | min 2.01 s (**+2–3%**) | packed ungapped kernel slower per block; gapped rounds 2,272 → 1,058 |
| alu-many (216 RM calls, `callmany`) | 10.51–11.04 s | 10.86–12.49 s | within noise; a small regression is possible (same cause as gator) |
| 16S-bn, pinned | 2.15–2.18 s | 2.01–2.18 s | neutral or better |
| 16S-mb, pinned | 0.66–0.68 s | 0.65–0.68 s | neutral (greedy still unpacks in the prototype) |

### Microbenchmarks (`~/rmfast-work/plan-prelim-data/mbench`, SSSE3, best of 7)

| operation | cost |
|---|---|
| whole-chunk unpack, today (`base_at` per base, fresh `Vec`) | 0.70–0.76 ns/base (the critique measured 0.80–0.87) |
| unpack, 256×4 LUT into a reused buffer | 0.14–0.33 ns/base |
| unpack, SSSE3 in-register expand into a reused buffer | 0.16 ns/base |
| 16-base block fetch, bytes (unaligned load; reverse adds a `pshufb`) | 1.5–2.7 ns/block fwd, 2.3–3.6 rev |
| 16-base block fetch, packed (u64 BE load, phase shift, expand) | 3.8–4.5 ns/block fwd, 3.8–4.4 rev |
| → extra cost of reading packed in the SIMD ungapped kernel | **≈ +1.5–2.5 ns per 16-base block (+0.1–0.15 ns per base walked)** |
| per-row subject read in a DP (dependent chain), bytes vs `base_at` | 0.70 vs 1.00 ns/row (**+0.3 ns/row**, against rows costing tens of ns) |

### Estimated, not measured

- The greedy packed kernel (§3.6).
- The ski-rental hybrid (§4). The prototype has no hybrid; it always reads
  packed.
- NEON and AVX-512 costs.
- The effect at 64 threads on Anvil.

---

## 1. Every reader of unpacked prelim bytes today (efe6eb3)

| reader | file / function | how it reads the subject now |
|---|---|---|
| unpack | `src/engine/prelim.rs` `unpack_padded`, `run_unit` (lazy on the first seed when `wp.exact_extension`; else after the scan when the chunk has inits) | `base_at` per base into a fresh `Vec` with `PAD`=64 zero bytes each side |
| subject view | `src/extend/ungapped.rs` `SubjectView { packed, len, bases, padded }` | `bases` = `&b[PAD..PAD+clen]` (profile); `padded` = `(&b, PAD)` (SIMD) |
| exact ungapped SIMD | `src/extend/xdrop_simd.rs` `SimdQuery::extend` → `extend_blocks::<B>` (SSE4.1, AVX2, NEON backends); `run_fwd` / `run_back` (exact-run jump) | 16-byte unaligned loads at `sp + s_off ± k0`, reversed with `rev_bytes` on the left pass; reads up to 16 bytes past both ends (inside `PAD`) |
| profile kernel | `ungapped.rs` `extend_profile` (used only when `SimdQuery::new` returns `None`: no SIMD backend, or the matrix/X-drop does not qualify) | `sb[s_off ± k]` |
| scalar exact | `ungapped.rs` `extend_exact` | **already packed** (`base_at`) |
| approximate ungapped | `extend_approx_score` | **already packed** (whole bytes against packed query bytes) |
| scan, `type_of_word`, `seed_masked`, `seed::lookup::extend_exact` | `src/seed/scan.rs`, `lookup.rs`, `ungapped.rs` | **already packed** |
| gapped scalar DP | `src/extend/gapped/dp.rs` `dyn_prog` (`align_asm` on x86-64), `dyn_prog_ref` (`align`); closures `\|j\| sb[(sl - j)]`, `\|j\| sb[(sl + j - 1)]` | one subject byte per **row**. `sl` is always a multiple of 4 (`adj = 4 - s_off % 4`, BLAST's packed-byte alignment) |
| gapped lanes | `src/extend/gapped/lanes.rs` `run_lanes` → `fill_rows` via `DpTask.s: QSrc::Bytes`; `DpTask::pair` builds it | scalar `tk.s.at(r)` per row into the subject ring `sr` (`AHEAD`=16 rows per top-up); rows `1..=m` only, no reads past either end |
| wave scheduler | `src/extend/gapped/prelim.rs` `run_subjects_waves(subjects: &mut [(&[u8], Vec<InitHsp>)])`, `run_subject` | passes `&[u8]` down |
| greedy (megablast prelim) | `src/extend/gapped/greedy.rs` `greedy_gapped_alignment`, `Side::run` (SWAR, 8 bytes per step), `run_bytes` | bytes `subject[s_off..]` and `subject[..s_off]` (reverse); `s_off` has any phase (alignment midpoint) |
| buffering | `engine/prelim.rs` `wave_bytes()` (4 MB, `BLAST_RS_WAVE_BYTES`), `ChunkWork.unpacked`, `run_dps` | the budget flushes waves once `held` unpacked bytes ≥ 4 MB, which is less than one 5 Mb chunk, so zf runs one chunk per wave and every round is scalar |
| PAD convention | `src/seq/packed.rs` `PAD = 64` | readable zeros around unpacked chunks; only the SIMD ungapped kernel relies on it (16 bytes). The lanes do not (rows `1..=m`) |

Not prelim, and left alone: traceback (`traceback/align_ex.rs` builds
`DpTask` with `QSrc::Bytes` over the blastna subject),
`Target::blastna_search(_windows)`, and the ungapped re-evaluation. These
belong to the concurrent traceback plan.

Chunk facts the plan relies on (checked):
- `seqdb::chunks` and `mask::hard_chunks` start every chunk at
  `offset = next - next % 4`, so a chunk's packed slice begins on a byte
  boundary.
- The slice runs to the subject's end. Bases past `clen` are real bases of
  the overlap or the next chunk, plus the final count byte. They are readable
  but never scored.

---

## 2. Boundary, padding and sentinel rules for packed reads

1. **No padding on packed data.** A packed SIMD load is a 64-bit big-endian
   load of 8 bytes at `pos >> 2`, shifted left by `2·(pos & 3)`; the top 32
   bits are bases `pos..pos+16`. This is the fast path when
   `0 ≤ pos>>2 && (pos>>2) + 8 ≤ nb`, where `nb` is the slice length. Any
   other position takes a cold path that assembles the 8 bytes, reading 0
   outside `0..nb`. It is the prototype's `window32` (in `xdrop_simd.rs`).
   So neither the mmapped `.nsq` nor `-subject` packed vectors need slack,
   and `seq::packed::PAD` stays only for decoded buffers (§4).
2. **Bases outside `0..clen` never count, as today.** The left pass's
   `n = (nl - k0).min(16)` and the right pass's `nr` bound the steps, and
   `keep_first(n)` zeroes the lanes past them. Likewise `run_fwd` and
   `run_back` cap at `min(n)`. So the cold path's zeros, the real bases past
   `clen` and the count byte are as harmless as today's `PAD` zeros.
   Today's padding bytes are also 0 (= A), so even a hypothetical leak would
   behave the same.
3. **Walls and sentinels.** Query sentinels and ambiguity codes live on the
   query side (`SimdQuery.codes`, `QPAD`) and are unchanged. A packed subject
   base is always 0..3, as the unpacked one was. `has_wall` / `widen_walls`
   see the same score bytes.
4. **Gapped DP.** `a(j)` for `j in 1..=m` maps to base `sl - j` (left) or
   `sl - 1 + j` (right). `DpTask::pair`'s assert already proves
   `0 ≤ sl ≤ s_len`. The packed source reads exactly those bases, so the
   lanes and scalar DP need no boundary change.
5. **Greedy.** `Side` is bounded by `len1`/`len2` as today. The packed SWAR
   uses the same cold-path loader at the ends (§3.6).

---

## 3. Per kernel: how it reads packed bases

### 3.1 Exact ungapped SIMD (`xdrop_simd.rs`) — prototyped and measured

- **Trait.** `B16` gains `expand(x: u32) -> Bytes` and
  `expand_rev(x: u32) -> Bytes`: 16 bases from a 32-bit window, one per
  byte, forward or reversed.
- **Loaders.** `extend_blocks` gets `const PK: bool`. All four load sites go
  through two loaders: the right pass, the left pass (`rev`), `run_fwd` and
  `run_back`.
  - `s_fwd::<B, PK>(sp, nb, pos)`: `load_bytes` or
    `expand(window32(..))`.
  - `s_rev::<B, PK>(sp, nb, end)`: `rev_bytes(load_bytes(end-16))` or
    `expand_rev(window32(end-16))`.
  - `run_back` uses the forward expand at `s - r - 16`, so it needs no
    reversal, same as today.
- **Entry point.** A new `SimdQuery::extend_packed(packed, s_len, q_off,
  s_off, x)`. The `extend` signature is unchanged, so
  `tests/xdrop_simd_random.rs` keeps working.
- **x86 (SSSE3; shared by the SSE4.1 and AVX2 backends, whose `Bytes` is
  `__m128i`).** Seven vector ops plus the scalar load, bswap and shift:
  1. `movd`;
  2. `pshufb` broadcast (lanes 0–3 ← byte 3 … lanes 12–15 ← byte 0);
  3. nibble select: `idx = ((bc >> 4) & 0x0F & A) | (bc & B)`, with
     `A = [0C,03,0,0]×4` and `B = [0,0,0C,03]×4`;
  4. one `pshufb` through `T = [0,1,2,3,1,·,·,·,2,·,·,·,3,·,·,·]`.

  The reversed form only permutes the broadcast and the two masks; the
  reversal costs nothing extra. Verified bit-exact (mbench asserts and the
  random test).
- **NEON (aarch64; not built here).**
  `vqtbl1q_u8` broadcast → `vshlq_u8(v, [-6,-4,-2,0]×4)` → `vandq_u8(3)`:
  three ops. The reversed form changes only the table and shift vectors. The
  prototype has a scalar placeholder for NEON. Write the real one and run
  `tests/xdrop_simd_random.rs` on an aarch64 host or under qemu-user before
  merging.
- **AVX-512 VBMI (`vpmultishiftqb`)** could do the extraction in one op on
  Ice Lake and later or Zen 4. It is not available on this Alder Lake. Leave
  it as a later, measured option; it is not part of this plan.
- **Cost.**
  - Measured: about +1.5–2.5 ns per 16-base block over a byte load.
  - On the gator call (10.1 M extensions, 0.68 s kernel) that showed as
    +2–3% wall, all of it in this kernel (gapped got fewer, fuller rounds).
- **Cheap improvements to try before step 5's decision.** Each one is a
  separately measurable commit:
  - (a) one bounds test per extension:
    `[s_off - min(s_off,q_off) - 16, s_off + nr + 16]` inside the fast range
    → `const UNCHECKED` path;
  - (b) in the general (non-pair) lookup, `lookup128` only needs the base's
    bit-0 and bit-1 masks. Those come straight from the broadcast:
    `cmpeq(bc & [40,10,04,01]×4, same)` and `[80,20,08,02]`. That is
    4 ops, and drops the nibble-select and the second `pshufb` on that path;
  - (c) `run_fwd` / `run_back`: compare 32 bases per u64 XOR against a 2-bit
    packed query plus an ambiguity mask, as for greedy (§3.6).

### 3.2 Profile kernel (`ungapped.rs` `extend_profile`)

This is the fallback when `SimdQuery` is `None`: no SIMD backend, a
non-qualifying matrix, or an X-drop over 30000.
- Add `extend_profile_packed(p, packed, s_len, …)`. It is the same loop with
  `sb[i]` replaced by `base_at(packed, i)` (shift and mask, about +1 ns per
  step).
- Or, simpler, let the ski-rental decode (§4) give it bytes when a chunk
  turns hot, and use the existing packed `extend_exact` otherwise.

**Recommendation:** the second. It is one path fewer. Never reached on
x86-64 with SSE4.1 or on aarch64 except for odd matrices.

### 3.3 Scalar exact `extend_exact` and approximate extension

Already packed. Unchanged.

### 3.4 Gapped scalar DP (`dp.rs`) — prototyped and measured

- **Subject source.** Add
  `pub enum Sb<'a> { Bytes(&'a [u8]), Packed(&'a [u8], usize) }` with `len`,
  `at`, and `src(pos, step) -> QSrc`.
- **Function variants.**
  - `dyn_prog_s` and `DpTask::pair_s` take `Sb`. The existing
    `dyn_prog(&[u8])` and `DpTask::pair(&[u8])` become one-line wrappers, so
    the tests' reference calls are untouched.
  - In `align_asm` the subject closure becomes `|j| sb.at((sl - j) as usize)`.
    That is one load, shift and mask per row; the per-cell asm row loop is
    untouched.
  - `dyn_prog_ref` gets the same treatment. For non-x86 it needs an
    `Sb`-taking twin; the prototype used `unimplemented!` there.
- **Cost.** +0.3 ns per row, measured. A row is `b_size - first_b` cells at
  about 1 ns or more each, so the change is well under 1%. `sl` is a
  multiple of 4, so the left pass walks whole packed bytes backwards: the
  BLAST access pattern.
- **Optional.** Specialize the closure to read one packed byte per 4 rows.
  Not worth it at <1%.

### 3.5 Gapped lanes (`lanes.rs`) — prototyped and measured

- **New source variant.** Add
  `QSrc::Packed { p, pos, step }`, where
  `at(i) = (p[(pos + i·step) >> 2] >> (6 - 2·((pos + i·step) & 3))) & 3`.
  `DpTask::pair_s` emits it for `Sb::Packed`. `fill_rows` already reads one
  base per row per lane through `tk.s.at(r)`, so nothing in the sweep
  changes. Rows on an ambiguity code cannot occur for a packed subject
  (bases are 0..3).
- **Effect.** The kernel is untouched; what changes is that waves can now be
  built at all (§5). zf: 0 → 8,640 lane rounds.
- **Cost on the query side.** `QSrc::at` now has a second match arm on
  the query side too (`fill`, per column, and traceback's `run_tb`). The
  branch is perfectly predictable per task. The gator call (lanes-heavy,
  traceback 3.7 k alignments on lanes) showed no change from "off" to
  "base". If a later profile shows it, make `DpTask` generic over the
  subject source rather than adding a branch.

### 3.6 Greedy (`greedy.rs`) — estimated, not prototyped

> **Done differently (2026-11-13).** Prelim greedy (g200k-mb-zf) spends
> ~0.03% of instructions in greedy and 3.5% decoding chunks for it, so the
> 32-base packed-query compare below was not built. Instead `Side` is
> generic over its subject source (`&[u8]` or `PackedSide`): the packed form
> builds the same 8-byte words from the packed bases (`seq::packed::bytes8`)
> and keeps the SWAR compare against query bytes. Dense greedy (16S-mb, 70%
> of instructions in greedy) reads packed only until its alignments have
> spanned the chunk length, then decodes the chunk once (`run_subject_s`,
> the same in-run rule as the ungapped stage). Paired wall vs b6eae44:
> g200k-mb-zf −3.8% (T=1) / −3.4% (T=4), 16S-mb −1.7%, g3k-mb-zf ±0.
> `ChunkWork.unpacked` is gone; the wave budget now counts initial HSPs.

- **Where the bytes are read.** `Side.s: &[u8]` is read in `Side::run`
  (SWAR, 8 bases per step, `x = qw ^ sw`) and in `run_bytes` (ends).
  `greedy_traceback` (`uncompressed: true`, blastna) is traceback's and stays
  on bytes.
- **Packed form.**
  - `Side` gets a subject source: bytes for traceback, packed for prelim,
    with the base offset of `s_off` and the direction.
  - `run()` compares **32 bases per step**. It takes 64-bit windows of the
    subject (u128 BE load and shift, or two `window32`s) and of a 2-bit
    packed copy of the query context, built once per setup next to
    `CompressedQuery`.
  - `x = (qw ^ sw) | amb`, where `amb` sets both bits of every query
    ambiguity position. That keeps "a query ambiguity code never equals a
    subject base", which is the compressed branch's rule.
  - The run is `lzcnt(x)/2` going forward (MSB-first windows) or
    `tzcnt(x)/2` going back.
  - `run_bytes` keeps the per-base loop with `at()`.
- **Gates.** The unit test `swar_run` gains a packed arm asserting
  `run_packed == run_bytes` on random sides, phases 0..3 and both
  directions.
- **Cost (estimated).** About 10–12 ops per 32 bases, against about 6 per 8
  today: faster on the long runs megablast sees. The per-call setup (two
  loads and shifts) is noise.
- **Order.** Do greedy last (step 7). Until then megablast keeps unpacking
  per chunk with inits, as today.

### 3.7 Subject view types

- **`SubjectView`.** Replace `bases` and `padded` with
  `decoded: Option<(&[u8], usize)>`, the padded buffer and its start, present
  only when §4 decoded the chunk. `extend_exact_any` then chooses:
  1. `decoded` + SIMD → `extend` (bytes);
  2. SIMD → `extend_packed`;
  3. `decoded` + profile → `extend_profile`;
  4. otherwise → `extend_exact` (packed).

  The prototype added a `simd_packed` flag instead; do not keep that.
- **Cross-plan contract.** `WordFinder::hit` passes the view through
  unchanged. `seed::scan` uses only `packed` and is untouched.

---

## 4. Kernel choice: always packed, except hot chunks (ski rental, no fitted constants)

**The evidence.**
- Reading packed costs about +0.1–0.15 ns per base the ungapped kernel walks.
- Decoding a chunk costs 0.14–0.16 ns per base once, with the LUT or SIMD
  decoder into a reused buffer (today's decoder costs 0.7 ns).
- Genome chunks see few extensions per base: always-packed wins (zf −33%).
- RM library subjects (a few kb, thousands of extensions each) see many:
  decoding wins, which is the +2–3% on gator.

**The rule.** Decide per chunk, in-run, with the classic rent-or-buy rule:
- Run the packed kernel and count the subject bases it has loaded on this
  chunk. The kernel returns its block count, a plain integer.
- Once that count reaches `clen`, decode the chunk once into a per-thread
  reused buffer (`Scratch.decoded`) and use the byte kernel for the rest of
  the chunk.
- Since a loaded packed base and a decoded base cost about the same (both
  about 0.1–0.16 ns), the threshold ratio is 1. That is a property of the
  input (chunk length) and of the run (bases loaded), not a tuned number,
  and it bounds the decode-related cost at about 2× the better of the two
  choices.

**Why it is safe.**
- Output is identical whichever kernel runs.
- The choice depends only on the chunk and the extension sequence, so it is
  deterministic across thread counts and schedules.
- Large subjects are never fully decoded unless they are hot. Small hot
  subjects get today's speed.
- Memory: one buffer per thread, sized to the largest decoded chunk (≤ 5 Mb
  + 2·PAD), reused. No per-chunk allocation, so F1's allocator retention
  goes away.

**The gapped stage never uses the decoded buffer.** It always reads packed
(§3.4–3.5). That is one path, and it keeps waves independent of which
chunks were decoded.

---

## 5. What replaces `wave_bytes` / `run_dps` buffering

- **`ChunkWork`.** Drop `unpacked`. The DP's subject is
  `Sb::Packed(&tgt.packed(oid)[offset/4..], clen)`, re-derived in `run_dps`
  from the group's `oid`: a borrow of the mmap or the subject set, with no
  copy.
- **`run_dps`.**
  - Wave flushing no longer needs a byte budget. `run_unit` calls `run_dps`
    once at the unit's end, so a wave spans every chunk of the unit. Units
    are already sized for threads (`units()`); zf-bn at T=1 has 64 Mb units.
  - Delete `wave_bytes()` and `held`.
  - Keep a test knob, to exercise mid-unit flushes as `BLAST_RS_WAVE_BYTES=1`
    did. Rename it `BLAST_RS_WAVE_CHUNKS=n`, meaning flush every n chunks.
    It is a test hook only; output never depends on it.
  - In the prototype, `ready` matched chunks by `(oid, index)`. Write it
    cleanly instead: collect `&mut ChunkWork` refs once.
- **Memory held per unit.** It is now only the initial HSPs (24 B each) and
  the `ChunkOut`s, all of which today's code also holds until
  `finish_group`. Example: gator heavy has 333 k extensions, about 8 MB. If
  a bound is ever wanted, bound it in InitHsp bytes. It is a memory cap, not
  a speed constant.
- **Greedy.** Until step 7, megablast keeps `need_bytes` (unpack per chunk
  with inits, flushed per chunk because greedy has no lanes).

---

## 6. Order of changes (each step separately gateable)

Every step: `cargo test --release` (lib and integration),
`tests/gates/run_gates.py quick`, and the A/B timing for the workloads named,
using the bench harness (`tests/bench/threads.py run quick --only …`) with
paired runs.

| # | Change | Files / functions | Identity gate | Expected effect |
|---|---|---|---|---|
| 1 | **Equality tests first.** Packed-vs-bytes asserts in the existing random tests: `extend_packed` vs `extend_exact` (packed exactly `len/4+1` bytes, plus a variant where the slice starts at a 4-aligned chunk offset inside a longer sequence with the count byte set); `dyn_prog_s(Sb::Packed)` vs `dyn_prog` in `asm_dp_matches_reference`; lanes on `pair_s(Sb::Packed)` tasks vs `run_ref` in `simd_engine_matches_reference`; greedy `swar_run` packed arm (later, step 7). Add an env check mode `BLAST_RS_PACKED_CHECK=1`, in the style of `BLAST_RS_WINDOW_CHECK`, in which `run_dps` and `extend_exact_any` run both forms and `assert_eq!` (for e2e on real data) | `tests/xdrop_simd_random.rs`, `tests/gapped_random.rs` (+ `gen.rs`), new asserts only | the tests themselves | none (tests) |
| 2 | **LUT/SIMD decode into a reused per-thread buffer** (affinity_cache #1, the parked `~/rmfast-work/patches/unpack_lut_prelim.patch` plus a `Scratch` buffer instead of a fresh `Vec`). A stopgap that also becomes §4's decoder | `engine/prelim.rs` `unpack_padded` → `decode_into(&mut Vec<u8>)`, `Scratch` | e2e quick; `check_cli alu_chr21_1M` | zf-bn −15–20% (measured by the critique: 6.71 → 5.34 s); F1 retention removed; small subjects ±0 |
| 3 | **Gapped DP reads packed** (`Sb`, `QSrc::Packed`, `dyn_prog_s`, `DpTask::pair_s`, `run_subject_s`, `run_subjects_waves(&mut [(Sb, …)])`); `run_dps` passes `Sb::Packed` for non-greedy | `extend/gapped/dp.rs`, `prelim.rs`, `engine/prelim.rs` `run_dps` | step-1 tests; e2e full with `BLAST_RS_PACKED_CHECK=1`; `check_cli` alu + gator; `seed_scan.py` not affected | alone, small (bytes are still decoded for the ungapped kernel); enables 4 |
| 4 | **Drop the wave budget.** `unpacked` freed right after the scan (only the ungapped kernel used it), `wave_bytes`/`held` deleted, one `run_dps` per unit, `BLAST_RS_WAVE_CHUNKS` test hook | `engine/prelim.rs` `run_unit`, `ChunkWork` | e2e full; e2e with `BLAST_RS_WAVE_CHUNKS=1` and `BLAST_RS_UNIT_BASES=65536` (wave composition must not matter); chaos schedule (`BLAST_RS_SCHED=chaos`) | zf-bn: all gapped work on lanes (prototype: 8,640 of 10,035 rounds); zf blastn-type runs no longer decode at all (exact_extension is off for word 11, so nothing else needs bytes): the measured −33% at T=1 and T=4 |
| 5 | **Packed SIMD ungapped kernel** (`B16::expand/expand_rev` per backend incl. a real NEON one; `extend_blocks::<B, PK>`; `extend_packed`), plus the §3.1 a/b/c micro-optimizations as separate commits, each A/B'd on gator-heavy and alu-many | `extend/xdrop_simd.rs` | `xdrop_simd_random` (packed arm); e2e full with `PACKED_CHECK`; `check_cli` alu, contigs, gator | genome exact-extension runs (blastn-short, rmblastn vs genomes): −10–15% measured; RM calls: +2–3% measured until step 6 |
| 6 | **Ski-rental decode** (§4): `SubjectView.decoded`, the kernel returns blocks loaded, per-chunk counter in `run_unit`, decode on `loaded ≥ clen` into `Scratch.decoded`; profile fallback via decode | `extend/ungapped.rs` `SubjectView`, `extend_exact_any`, `WordFinder::hit` (count), `engine/prelim.rs` | as 5, plus a test that forces each policy (env hook `BLAST_RS_DECODE=never\|always\|auto`) and compares outputs | RM calls back to today's speed or better (decode now 0.15 instead of 0.75 ns/base, buffer reused); genomes stay packed |
| 7 | **Greedy packed** (§3.6): packed 2-bit query and ambiguity mask per setup, `Side` subject source, 32-base `run`; megablast's per-chunk unpack deleted, so `unpack_padded` is gone from prelim | `extend/gapped/greedy.rs`, `gapped/prelim.rs` `run_subject_s`, `engine/prelim.rs` | `swar_run` packed arm; e2e (megablast cases) with `PACKED_CHECK`; g200k-mb-zf A/B | megablast vs genomes: no decode (estimate: the decode share of g200k-mb-zf, which is scan-bound; 16S-mb ±0) |
| 8 | Cleanup: delete `bases`/`padded`, the prototype flag, `wave_bytes` docs; update `docs/architecture.md` (`seq/packed`: PAD now only for decoded buffers), `docs/plan.md` M9 note, `decisions.md` if any | docs | — | — |

Steps 2 and 3 are independent. Step 4 needs 3. Step 6 needs 5. Step 7 is
independent of 5–6.

---

## 7. Risks

- **Identity.**
  - Reasoned safe: base values are identical by construction, and
    out-of-range lanes are masked (§2).
  - The real risks are boundary arithmetic on negative positions (`pos >> 2`
    with `pos < 0` must floor; the prototype uses arithmetic shift on
    `isize`, which does) and the phase shift at `pos & 3` for negative `pos`.
    Both are covered by the random test with unpadded packed buffers and by
    `BLAST_RS_PACKED_CHECK`.
  - Prototype e2e (full corpus, proto on): 1938 of 1938 cases identical.
    `check_cli` (RepeatMasker calls) was not run on the prototype; alu-many
    and the gator call were `cmp`-identical in the A/B runs.
- **Regression on small subjects.**
  - Measured +2–3% on the heaviest RM call with always-packed. Step 6 exists
    for this; do not ship step 5 without step 6 unless step 5's
    micro-optimizations already close the gap.
  - 16S and 16S-mb measured neutral.
- **Waves over a whole unit.**
  - Fewer, fuller rounds (gator 2,272 → 1,058 rounds; 16S-bn 164 → 84). But
    the per-round tail, when a few subjects still have pending HSPs, now
    spans more subjects. Lane fill must be watched with `BLAST_RS_COUNTS`.
  - The prototype's gator lane extensions rose (331,951 → 333,348), and
    scalar ones fell.
- **The `QSrc` branch on the traceback path.** It is additive, and no change
  was measured on gator. If the traceback plan makes `DpTask` generic,
  follow that instead (see Dependencies).
- **NEON.** The expand cannot be tested on this machine. Use an aarch64 CI
  host or qemu before step 5 lands on ARM. Until then, the aarch64 kernel
  can keep `PK=false` with the step-6 decode always on.
- **Threads.** No shared state is added. Per-thread `Scratch.decoded` is
  reused like the DP rows, so the rule "no shared write per
  seed/extension" holds.

---

## 8. Dependencies on concurrent work (plan against efe6eb3)

- **Main engineer, `src/engine/`.** Steps 2, 4 and 6 edit `run_unit`,
  `run_dps` and `ChunkWork` in `src/engine/prelim.rs`. Rebase onto whatever
  lands there first. The functions keep their shapes, so the conflict is
  mechanical. `src/repeatmasker/rmblastn.rs` and `src/output/tabular.rs` are
  not touched by this plan.
- **Traceback plan.**
  - The traceback uses `DpTask`/`QSrc` (`traceback/align_ex.rs`,
    `traceback/list.rs`, `lanes::run_tb`). `QSrc::Packed` is additive, but
    if the traceback plan also proposes packed or windowed sources, agree on
    one `QSrc::Packed` definition (base index and step, 2-bit MSB-first) so
    both stages share it.
  - `greedy_traceback` keeps bytes (`uncompressed: true`); step 7 must keep
    that path intact.
- **Output plan.** No overlap.
- **Memory critique F1.** Steps 2 and 4 remove the cause. The `mallopt`
  stopgap becomes unnecessary for prelim, but traceback's `blastna_search`
  buffers (F7) are still the traceback plan's to fix.

---

## 9. Artifacts

- Prototype worktree: `~/rmfast-work/plan-prelim` (detached at efe6eb3,
  uncommitted diff).
- Patch: `~/rmfast-work/plan-prelim-data/proto.patch`.
- Build: `~/rmfast-work/build/plan-prelim-target`.
- A/B script and outputs: `~/rmfast-work/plan-prelim-data/ab.sh`, `ab/`.
- Microbenchmark: `~/rmfast-work/plan-prelim-data/mbench`.
- Baseline binaries: `~/rmfast-work/plan-prelim-data/base/`.
- e2e log (proto on): `~/rmfast-work/plan-prelim-data/e2e_proto.log`.
