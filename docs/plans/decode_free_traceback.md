# Traceback without whole-subject decoding: plan (against efe6eb3, 2026-11-13)

Question: can the traceback (`engine/tback.rs` → `traceback/`) and the
ungapped re-evaluation (`engine/prelim.rs` → `hits/reevaluate.rs`) stop
decoding the subject to blastna bytes, and read the 2-bit `.nsq` data plus
the database's sparse ambiguity runs instead, with output byte-identical to
BLAST 2.17?

Short answer:
- **Yes for the subject as a whole.** Nothing needs a subject-length buffer
  (today: `Target::blastna_search_windows` callocs `len + 2` bytes per
  traced subject and fills the windows). The `.nsq` ambiguity table can be
  indexed **in place** (zero-copy, binary search). A decoded window is then
  built straight from the packed bytes with a 256-entry LUT.
- **No for the DP inner loops.** `ALIGN_EX` (scalar, and the lanes'
  eviction fallback) and greedy read the subject once per cell. Reading
  2-bit data plus an ambiguity overlay per cell costs +3-5% DP time with no
  ambiguities, and 2.9-3.7× with ambiguity runs at RepeatMasker-library
  density (measured). The kernels therefore keep reading bytes from a small
  decoded window. That window is decoded once per (group, subject) into a
  reused arena, never per DP and never at subject length.
- **Speed is not the reason to do this.** Subject decoding is 0.4% of
  traceback on the RM calls and ≤1% on 16S (measured). On zf it is 10 ms of
  the 29 ms traceback. The gains are:
  - the 2 GB of calloc'd virtual memory on zf (memory_sharing.md F7) goes;
  - a hard-mask page-fault hazard goes;
  - per-call ambiguity-list decoding and per-window allocations go;
  - window decode gets 2.5-3.6× faster;
  - there is one decode path instead of four.

What I measured and what I estimated is listed in §7.

---

## 1. Who reads subject bases after the preliminary stage (efe6eb3)

| reader | where | access pattern | per |
|---|---|---|---|
| start finder | `start_for_gapped`, `offsets_for_gapped` (align_ex.rs:298, 374) | sequential, inside the prelim HSP ± clen | HSP |
| scalar DP | `align_ex` via `gapped_alignment` / `align_scalar` (align_ex.rs:30, 193; list.rs:395) | `b(b_index)` **per cell**, rows restart at `first_b` | cell |
| lanes DP | `run_tb` → `fill` (lanes.rs:461) reads `tk.q.at(b)` (the subject is the column source in traceback) | once per column per lane, monotone | column |
| lanes fallback | `align_ex_task` (align_ex.rs:240) on eviction (ambiguous query row, band, i16 limit) | per cell, through `QSrc` raw pointers | cell |
| greedy traceback | `greedy_traceback(ctx, win, ..)` (list.rs:399, greedy.rs:727) | byte slice, per diagonal step | cell-ish |
| identities | `identities_len` in `TbReplay::record` / `finish` | sequential over the alignment | column |
| ambiguity re-evaluation | `reevaluate_with_ambiguities` (list.rs:214) | sequential, plus the exact-match extension (≤ clen per side) | column |
| ungapped re-evaluation | `reevaluate_ungapped_list` (reevaluate.rs:47) | sequential over `[s_off, s_end)` | column |
| tabular row | `Row::new` (tabular.rs:372, fed by `blastna_window` per HSP at :1009) | sequential over the final HSP | column |

The decode_ranges.md §2.2 bound (`P = 2·clen + 3000 + 2` around each
preliminary HSP, subjects ≥ 90,000) covers every one of these reads. It is
already used by tback.rs:99-124, and it stays the window definition here.

What is decoded today:
- **Traceback.**
  - Subjects < 90 kb: `blastna_search` builds a fresh `Vec` of the whole
    subject per group.
  - Subjects ≥ 90 kb: `blastna_search_windows` callocs a full-length
    buffer, fills the merged windows, then runs `apply_hard` over the
    **whole** buffer.
- **Ungapped re-evaluation.** The same `blastna_search_windows` over the
  HSP extents.
- **Output.** `blastna_window` per HSP: a fresh `Vec`.
- **Every one of these calls** re-decodes the subject's whole ambiguity
  list into a `Vec<(u32, u32, u8)>` (`Volume::ambiguities`), even for a
  20-base window.

## 2. The `.nsq` ambiguity table, and how to index it per subject

Layout, per OID, after the packed bytes (`.nin` ambiguity offset table,
`Volume::amb_at`); see `decode_ambiguities` (seqdb.rs:177). The writer is
writedb_convert.cpp `CAmbigDataBuilder::GetAmbig`; the reader is seqdbvol.cpp
`s_SeqDBRebuildDNA_NA8`.

- **Header word** (big-endian u32): bit 31 is the "new" (long) format; bits
  0-30 hold the number of **words** that follow. In the long format that is
  2 × runs.
- **Short (old) format**, one word per run:
  `code:4 | (len-1):4 | pos:24`. Runs are 1-16 long. Positions must be
  < 2^24.
- **Long (new) format**, two words per run: `code:4 | (len-1):12 | unused:16`,
  then `pos:32`. Runs are 1-4096 long.
- **Which one makeblastdb writes.** Long if the sequence is longer than
  0xFFFFFF, or if any run is longer than 15. Otherwise short.
  - A run longer than 4095 (`eMaxLength`) is split into consecutive runs.
  - Old formatdb databases can hold thousands of 16-base runs for one N
    block.
- **Order.** The writer emits runs in sequence order, and they never
  overlap (one region per letter value and contiguous offsets).
  - BLAST's partial fetch relies on this: `s_SeqDBRebuildDNA_NA8` `break`s
    at the first `position >= region.end`.
  - blast-rs's whole decode applies the runs in list order, so a later run
    wins. That is identical whenever the runs are sorted and disjoint.

Measured on the databases at hand (prototype `ambstat.py`, §7):

| database | seqs with runs | runs | format | notes |
|---|---|---|---|---|
| RM human/retrolib | 100 / 101 | 6,704 | 94 short, 6 long | 1 ambiguous base per ~92; all N |
| RM human/shortlib | 753 / 1,075 | 5,231 | mostly short | N plus S, K, M, W |
| RM sinecutlib / shortcutlib | 11 / 71, 450 / 695 | 14 / 1,944 | short | |
| 16S_ribosomal_RNA | 5,140 / 27,618 | 22,124 | 53 long | |
| zf (2.16 Gb) | 3 / 84 | 104 | long (length > 2^24) | 98 runs at the 4095 cap |
| edta_gator, bact, chr21, is.lib | 0 | 0 | | |

All of them are sorted and disjoint.

**Index design (zero-copy).** `AmbRuns<'a>` holds `{ words: &'a [u8], long: bool, n: usize, sorted: bool }`.
It borrows the mmap slice
`nsq[amb_at(i) .. seq_at(i+1)]`, which `Volume` already slices for
`ambiguities()`.

- `run(r) -> (pos, end, ncbi4na)`: one or two big-endian loads.
- `n` is clamped to the words actually present, as `decode_ambiguities`
  does now (`i < w.len()`).
- `sorted` is computed once per use: one O(runs) pass that checks
  `pos ≥ previous end`. No allocation; this replaces the `Vec` decode each
  window does now.
- `first_ending_after(lo)`: binary search on `end`, which is monotone when
  the runs are sorted and disjoint. Then walk while `pos < hi`. Per window
  this costs O(log runs + runs inside).
- **Fallback.** When `sorted` is false (never seen; possible only in
  hand-made databases), apply every run in list order, clipped to the
  window. That is today's semantics, so the result is identical by
  construction.
- **No cache.** The pass is O(runs) on file-backed pages. 16S's largest
  subject has 84 runs, retrolib's 416. For a database with huge run lists
  per subject, cache `sorted` in a per-OID `OnceLock<bool>` on the `SeqDb`.
  That is optional; measure first.
- `-subject` sets (`Target::Subjects`) already hold `blastna` in memory.
  Their view borrows that slice directly: no decode, no runs.

**Hard masks** (`-db_hard_mask`, `DbMasks::apply_hard`, mask.rs:323): the
masked bases become blastna 10, applied **after** the ambiguities, so the
mask wins. `masks(oid)` is decoded once per (group, subject) and validated
the same way (sorted by start, disjoint), then applied clipped to each
window by binary search. Fallback: the existing linear loop, with its
quirks:
- skip leading intervals whose end is 0;
- stop at the first interval that starts at or beyond the length.

**Decode one window** `decode_into(oid, from, to, hard, out: &mut Vec<u8>)`,
where `s(k)` runs over `k ∈ [from, to)`, `from ≥ -1`, `to ≤ len+1`, and
positions -1 and len give sentinel 15. The steps:
1. the head bases one by one, up to a 4-aligned position;
2. one `LUT[packed_byte]: [u8; 4]` copy per byte;
3. the tail;
4. the ambiguity runs inside the window (`NCBI4NA_TO_BLASTNA`);
5. the hard masks inside the window.

The prototype (examples/amb_index_proto.rs in the worktree) matched
`SeqDb::blastna` on 119,628 random windows (155 MB) over retrolib,
shortlib, 16S, viral and zf. It ran at 0.21-0.51 ns/base against
0.74-1.27 ns/base for today's `blastna_window`, i.e. 2.5-3.6× faster.

## 3. Can the kernels read packed bases plus an ambiguity mask?

Measured with examples/tb_packed_bench.rs: scalar `gapped_alignment` with
traceback, homologous pair, 15% substitutions, 2% indels, 6 kb flanks, best
of 5.

| query, subject | bytes (today) | packed + runs per access | decode the DP's 15 kb window, then bytes | window decode alone |
|---|---|---|---|---|
| 300, 12.3 kb, no ambiguities | 65.6 µs | 68.7 (+5%) | 75.7 (+15%) | 10.8 |
| 3 kb, 15 kb, no ambiguities | 656 | 680 (+4%) | 652 | 12.5 |
| 3 kb, 15 kb, 1 run per ~92 bases | 646 | 1,899 (×2.9) | 653 | 13.3 |
| 3 kb, 15 kb, 1 run per ~20 bases | 674 | 2,463 (×3.7) | 678 | 14.0 |

Conclusions:
- **Scalar `ALIGN_EX`, the lanes fallback and greedy must read bytes.** A
  per-cell 2-bit extract costs 4-5%. A per-cell overlay test is a
  disaster on ambiguity-rich subjects, and those are exactly the RM
  libraries (retrolib, shortlib).
  - A smarter overlay (a per-row cursor to the next run boundary) would
    still add a compare and branch per cell. Estimate: +5-8%. Not measured.
- **Per-DP decoding loses for short DPs.** 300-base DPs cost 15% more, and
  RM's average traceback DP is about 15 µs (alu: 87,344 lane alignments in
  1.3 s). The decode must be shared by every DP of the subject in the
  group, which is what the per-group windows do.
- **The lanes engine could read packed data cheaply.** `fill` touches each
  subject column once per lane, at O(columns) against O(cells) for the
  band. A `QSrc::Packed { p, base, step, runs }` variant with a monotone run
  cursor would cost about 1 ns per column. Estimate: <1% of `run_tb`.
  - It buys nothing. The decode it would avoid is 0.4% of traceback, and
    evictions (`align_ex_task`) would still need bytes.
  - It also adds a `match` arm to `QSrc::at`, which the preliminary scalar
    DP calls per cell (dp.rs:252).
  - **Do not do it**, unless the preliminary-stage plan introduces a packed
    `QSrc` anyway (§6). Even then, traceback should keep `Bytes`.
- **Sequential readers can take either.** The start finder, identities, the
  re-evaluations and `Row::new` are O(alignment) readers. They read the
  same decoded window, because it exists anyway and a cursor-based packed
  reader would only add a second code path.

**What stays decoded, and why:**
1. **Per (group, subject):** the merged §2.2 windows, or the whole subject
   below 90 kb. They live in a per-worker arena, compact (no subject-length
   buffer), decoded once from packed data plus indexed runs. Reason: the
   DPs read it O(cells) times. Decode is O(window) once, and measured at
   ≤0.4% of traceback.
2. **Per output job:** each HSP's `[s_off, s_end)`, into a reused buffer
   (no `Vec` per HSP).
3. **The query:** `Query::buf` (blastna, both strands) and the `nomask`
   copy stay as they are.
   - The lanes engine streams the query as its rows, and the scalar DP
     reads it per cell.
   - The buffer is built once per batch and shared by every subject. It is
     2 × the batch length (120 kB for a 60 kb RM batch).
   - Packing it would save nothing measurable and would put an overlay on
     the row path, where ambiguous query rows already evict lanes.
   - A whole-genome query is memory_sharing.md F6, a separate issue.

## 4. Memory effect

- **Full-length calloc buffers go** (F7). zf-bn at T=1 allocated 2.00 GB of
  them over 54 subject decodes to fill 7.57 MB of windows (measured).
  - The windows now live in an arena of the windows' own size: about
    140 kB per chromosome, reused across groups.
  - This removes the reliance on glibc serving large callocs with fresh
    mmaps, the `ulimit -v` / strict-overcommit exposure, and arena
    retention for subjects between 128 kB and the dynamic threshold.
- **The hard-mask hazard goes** (code reading; not measured, because no
  corpus database has hard masks on ≥ 90 kb subjects).
  `blastna_search_windows` calls `apply_hard` on the full-length buffer, so
  it **writes 10 into every masked base of the whole subject**. That
  faults in those pages: RSS of about the masked fraction × subject length
  per traced subject in flight (e.g. 30% of a 150 Mb chromosome = 45 MB per
  group per thread), plus O(masked bases) of writes. Clipping masks to the
  windows removes both.
- **Allocation churn goes.** Per-group `Vec` per subject (alu: 6,411),
  per-HSP output `Vec` (alu: 87,272), per-call ambiguity `Vec` (alu: 93,683
  decodes of 167,908 runs). All small, but they all feed the F1 pattern.
- **RSS without hard masks** is about unchanged: the calloc pages were
  never touched. zf max RSS is 552 MB, dominated by file-backed `.nsq`
  pages.

## 5. Order of changes

Each step builds, passes its gate on its own, and can be merged
separately. Steps 1-2 touch only `src/db` and `src/seq`, which nobody else is
editing. Steps 3-5 touch files the main engineer is editing now (§6).

### Step 0: gates first (no engine change)

1. **New e2e fixture `amb_long`** (tests/gates/e2e.py; fixture built with
   stock makeblastdb, oracle = stock blastn as usual). The corpus has **no
   subject ≥ 90 kb with ambiguities** (zf is not in e2e), so the windowed
   path is unguarded on ambiguity reads today. FASTA, derived from
   bact/chr21:
   - (a) a 5 Mb sequence with IUPAC codes at RM-library density
     (1 per ~90 bases, all 11 ambiguity letters, runs of 1-15) → short
     format;
   - (b) the same with N runs of 16, 4095, 4096, 4097 and 10,000 → long
     format, split runs;
   - (c) a 17 Mb concatenation (long format by length);
   - (d) runs at positions 0, len-1, and straddling the 5 Mb chunk boundary;
   - (e) a 60 kb sequence (the < 90 kb whole path).

   Query: trN-like slices taken from the ambiguous regions (unambiguous
   query, ambiguous subject), on both strands. Cases:
   - tasks blastn, megablast (greedy, re-evaluates every HSP),
     dc-megablast;
   - each with `-ungapped`;
   - each with `-db_hard_mask` (a dustmasker asnb of the same FASTA);
   - `-outfmt "6 std nident positive qseq sseq btop"`.
2. **Window-check gate mode.** Make e2e.py leave `BLAST_RS_*` out of its
   cache key and environment for stock, then add
   `run_gates.py windowcheck`: e2e (all cases) plus
   `check_cli gator_slice` with `BLAST_RS_WINDOW_CHECK=1`.
   - Note: with `TbParams::tries` (being added now) false in production,
     the check-mode differential must force `tries: true` or compare only
     the `TbHsp`s.
3. **Expected:** all pass at efe6eb3. This validates the gate before
   anything moves.

### Step 1: zero-copy ambiguity index and LUT window decode (db layer only)

- `src/seq/packed.rs`: `unpack_into(packed, from, to, out)` with the
  256×4 LUT. This is the only 2-bit → byte unpacker. The preliminary-stage
  plan's `unpack_padded` replacement should call it (§6).
- `src/db/seqdb.rs`:
  - `AmbRuns` (§2) and `Volume::amb_runs(i) -> AmbRuns<'_>`;
  - `SeqDb::decode_into(oid, from, to, out)`;
  - `blastna`, `blastna_window` and `iupac` reimplemented on top of these;
  - `decode_ambiguities` kept for `dbcheck` and as the reference.
- `src/db/mask.rs`: `DbMasks::hard_view(oid) -> HardMasks` (decoded once,
  validated) with `apply_range(from, to, out, base)`. `apply_hard` stays as
  the reference.
- `src/db/target.rs`: `Target::decode_into(oid, from, to, hard: bool, out)`.
  For `Subjects`, a slice copy.
- **Tests (new, lib):** `db::seqdb::tests::window_decode_random`.
  - Build small databases with the crate's `makeblastdb` (identical to
    NCBI's): random sequences with random ambiguity runs of length 1-5000,
    which hits short format, long format and the 4095 split. Also a
    synthetic long-format word table with positions > 2^24, tested on
    `AmbRuns` directly, with no 17 Mb sequence.
  - Then 10^4 random `(from, to)` with and without random hard masks:
    assert `decode_into == blastna_search()[from+1 .. to+1]`.
  - Add a hand-made unsorted and an overlapping run list, to exercise the
    fallback.
- **Gate:** `run_gates.py quick`, then `--only db,subject,mask,e2e`, and
  `dbcheck` on the RM libraries and 16S.
- **Effect:** window decode 2.5-3.6× faster (measured, prototype). No
  per-call run `Vec`. Output (`blastna_window`) benefits at once. Run time:
  ≤0.2% (estimate).

### Step 2: compact subject windows (`SubjWins`, `SubjView`), not yet used

- `src/db/target.rs`, following decode_ranges.md §2.4, but backed by one
  reusable byte arena:

  ```rust
  /// One subject's decoded windows, sorted and disjoint, in sb coordinates
  /// (sb[0] and sb[len+1] are the sentinels).
  pub struct SubjWins { oid: u32, s_len: i32, wins: Vec<(i32 /*lo*/, u32 /*at*/, u32 /*len*/)>, buf: Vec<u8> }
  impl SubjWins {
      pub fn fill(&mut self, tgt: &Target, oid: usize, ranges: &[(i32, i32)], hard: bool); // reuses buf
      pub fn view_at(&self, x: i32) -> SubjView<'_>;   // the window holding sb index x (binary search)
      pub fn s_len(&self) -> i32;
  }
  #[derive(Clone, Copy)]
  pub struct SubjView<'a> { buf: &'a [u8], lo: i32, s_len: i32 }
  impl SubjView<'_> {
      #[inline] pub fn sb(&self, x: i32) -> u8;          // bounds-checked
      #[inline] pub fn s(&self, k: i32) -> u8 { self.sb(k + 1) }
      #[inline] pub fn ptr(&self, x: i32) -> *const u8;  // for DpTask
      pub fn slice(&self, x0: i32, x1: i32) -> &[u8];    // greedy
      pub fn covers(&self, x0: i32, x1: i32) -> bool;    // check mode
  }
  ```

- Subjects < 90 kb get one window, `[0, len+2)`. `-subject` sets borrow
  rather than copy (`buf: Cow`, or a `SubjView` built straight from
  `Subject::blastna` with a 2-byte sentinel strategy). Simplest: copy;
  they are small and decoded once per group.
- **Why `view_at` and no window index carried per HSP.** Every read made
  for HSP `h` lies in `W(h)`, which lies inside exactly one merged window,
  so any position of `h`'s preliminary or traced alignment selects that
  window. `TbHsp` (compared by the digests) stays unchanged.
- **Test:** for random range sets, `view_at(x).sb(x) == blastna_search()[x]`
  over every covered x.
- **Gate:** lib tests.
- **Effect:** none yet.

### Step 3: traceback through views (the main change)

- `src/traceback/list.rs`:
  - `plan(q, w: &SubjWins, ..)`: `sub` → `w.view_at(s_off + 1).s(k)`;
    `s_len` from `w`.
  - `align_scalar(p, q, v: SubjView, pl)`: `sadj(k)` → `v.s(pl.shift + k)`;
    greedy `win` → `v.slice(shift+1, shift+1+s_len)`.
  - `traceback_waves(eng, p, q, nomask, jobs: &[(&SubjWins, &[Hsp])])`:
    pass `view_at(pl.shift + 1)` to `tb_tasks` and `align_scalar` (any sb
    index inside the DP's range selects the HSP's window).
  - `TbReplay::new` takes `s_len` from `SubjWins`. `record` and `finish`
    read through `view_at(h.s_off + 1)`.
  - `traceback_list` (the scalar reference) takes `&SubjWins`.
- `src/traceback/align_ex.rs`: `tb_tasks(.., v: SubjView, shift, ..)`, with
  `at(k)` = `v.ptr(shift + k + 1)`. Under check mode, assert
  `v.covers(shift, shift + s_len + 2)` per task (sb indices, half-open: the
  DP reads `s(shift-1) ..= s(shift+s_len)`). The lanes' raw-pointer reads
  are known exactly (decode_ranges.md §2.5).
- `src/engine/tback.rs`:
  - `decode` builds `SubjWins` (the windows exactly as today, tback.rs:99-123)
    into a pool held in the worker's scratch: a `wins: Vec<SubjWins>` next
    to `lanes` in `engine::prelim::Scratch`;
  - the `poison` argument goes, because out-of-window scalar reads now
    panic (slice bounds) and lanes reads are asserted;
  - the differential check (whole subject vs windows) stays;
  - `traceback_waves` refs become `(&SubjWins, &[Hsp])`.
- `align_ex`, `gapped_alignment`, the lanes engine and greedy are
  **unchanged**: they still get bytes.
- **Tests (new):** `tests/tb_windows_random.rs`, modelled on
  tests/gapped_random.rs and the align_ex.rs randomized test (which already
  plants "a few ambiguity codes" in the subject):
  - random subjects of 90-400 kb with ambiguity runs at 1/20-1/200 and
    random hard masks;
  - queries mutated from slices that straddle runs;
  - prelim HSPs from an ungapped seed on the true diagonal;
  - assert `traceback_waves` on `SubjWins` (merged §2.2 windows) equals
    `traceback_list` on the whole decoded subject, for every `TbHsp`,
    with `tries` on.
  - Add a mutation case: shrink P to `clen + 3000` and to 0, and assert the
    check fires.
- **Gate:**
  - `run_gates.py full`, including check_cli gator_slice, alu_chr21_1M and
    contigs_chr21_400x5k;
  - `run_gates.py windowcheck`;
  - the step-0 `amb_long` cases;
  - zf-bn and g200k-mb-zf md5 against efe6eb3 at T = 1, 2 and 8.
- **Effect:**
  - zf: the virtual 2.0 GB of subject buffers drops to about 8 MB of
    arena, and traceback decode goes from 10 ms to about 3 ms (estimate).
  - RM calls: allocation churn only. Time effect within noise (estimate,
    because decode is 0.4% of traceback).
  - `-db_hard_mask` on genomes: masked-page faulting gone.

### Step 4: ungapped re-evaluation through views

- `src/hits/reevaluate.rs`: `reevaluate_ungapped_list(.., w: &SubjWins, ..)`,
  where `sub` reads through `view_at`.
- `src/engine/prelim.rs:327-341`: windows = HSP extents (no pad, as now),
  filled into a scratch `SubjWins`; the check compares against
  `blastna_search`.
- **Gate:**
  - e2e `-ungapped` cases, including `amb_long` and `dbm/*/ug/*`;
  - `windowcheck`;
  - lib tests (`ungapped_reeval_tests` takes a whole-subject `SubjWins`).
- **Effect:** the last full-length buffer goes.

### Step 5: output strips and removing the old API

- `src/output/tabular.rs` (`fmt` at :1009): one `Vec<u8>` per `fmt` job;
  per HSP, `tgt.decode_into(oid, s_off, s_end, false, &mut buf)` →
  `Row::new(.., &buf, s_off, ..)`. `Row::new`'s contract is unchanged.
  Coordinate with the output-path plan, which may restructure `fmt`.
- Delete `Target::blastna_search_windows`, the `poison` path and
  `SeqDb::blastna_window`. Keep `blastna` / `blastna_search` as the
  whole-subject references for check mode, `dbcheck` and tests.
- **Gate:** `run_gates.py full`.
- **Effect:** about 87k fewer allocations per alu call set; output decode
  2.5-3.6× faster on the decode part (17 ms → about 6 ms on alu,
  estimate).

### Step 6 (measure-gated, M9): group sizing by window bytes

- tback.rs:147 counts `tgt.len(oid) + 2` per subject towards
  `TB_GROUP_BYTES`, so every chromosome forms its own group.
- With step 3, count `Σ` merged window bytes instead (decode_ranges.md §4).
  Groups become bounded by DP work, and chromosome lists can share groups
  and lanes waves.
- Output is unchanged, because a group is a pure function of its lists
  (tback.rs:176).
- **Gate:** md5 at T = 1, 2, 8, plus the M9 efficiency grid (zf-bn, 16S-bn,
  alu-many; target ≥ 90%).
- **Effect:** traceback utilisation on genome databases (estimate: zf T=8
  traceback util from about 0.83 towards about 0.95). Keep it only if it
  measures better.

### Not recommended (with reasons)

- **Per-cell packed reads in `align_ex`, greedy or the fallback:** +4-5%
  without ambiguities, ×2.9-3.7 with them (measured, §3).
- **`QSrc::Packed` in `run_tb`:** at most a 0.4% gain on traceback
  (measured ceiling), a second code path, and a new `match` arm in the
  preliminary DP's per-cell `QSrc::at`.
- **Per-DP lazy strips** (decoding only the columns `b_size` reaches): no
  shared work across a subject's DPs, and the arena already makes
  per-group windows cheap.
- **Packing the query or replacing `nomask` with mask intervals:** buffers
  are 2 × batch length and shared by every subject.

## 6. Dependencies and concurrent work

- **The main engineer's tree** (uncommitted, seen 2026-11-13) touches the
  same files:
  - `TbParams::tries` (traceback/mod.rs, list.rs). Check modes and the new
    randomized test must set it to true.
  - `Target::oids` returning `Cow` (db/target.rs).
  - `run_unit` / `finish_group` changes (engine/prelim.rs).
  - tabular.rs and tback.rs edits.

  Steps 1-2 (db/seq only) can land in parallel. Steps 3-5 should rebase onto
  those changes.
- **The preliminary-stage plan (packed kernels).** Share
  `seq::packed::unpack_into` (the LUT unpack) with its `unpack_padded`
  replacement (single_thread.md #4a), so there is one unpacker (one-engine
  rule).
  - If that plan windows the preliminary DP (#4b), its subject reads see
    makeblastdb's random substitutes, **not** the ambiguity runs. It must
    not use `SubjWins` with runs applied. It needs `unpack_into` alone.
  - If it adds `QSrc::Packed`, traceback still passes `QSrc::Bytes`.
- **The output-path plan** owns `fmt` and `Row::new`. Step 5 only needs
  `Target::decode_into` and a reused buffer per job, so it can be folded
  into their change.
- **Scratch placement.** The window pool goes into
  `engine::prelim::Scratch` (worker-local, returned to the `Run`). That is
  the same lifetime as `lanes::Engine`, and gives no cross-call sharing for
  library callers, which is fine at about 140 kB per pool.
- **Layering.** `SubjWins` / `SubjView` live in `db/`. `traceback/` and
  `hits/` may use `db/` (architecture.md layer order).

## 7. Measured vs estimated

Measured at efe6eb3 plus timing probes (worktree `~/rmfast-work/plan-tb`,
patch `~/rmfast-work/plan-tb-data/probes.patch`; build
`~/rmfast-work/build/plan-tb-target`; T=1, nice 10, load average about 3.5,
single runs):

| workload | traceback | of which subject decode | lane/scalar waves | output | of which HSP windows |
|---|---|---|---|---|---|
| alu callmany (216 RM calls) | 1.929 s | 0.007 s (6,411 subjects, 7.1 MB) | 1.909 s | 0.607 s | 0.017 s (87,272 windows, 10.4 MB) |
| 16S-bn / -mb / -dc | 0.223 / 0.072 / 0.228 s | 0.001-0.002 s (1,100 subjects, 1.6 MB) | 0.221 / 0.070 / 0.226 | 0.046 / 0.021 / 0.020 | 0.001 s |
| zf-bn (3 kb query) | 0.029 s | 0.010 s (54 subjects; 2.00 GB full-length buffers allocated, 7.57 MB windows filled) | 0.018 s | 0.904 s* | 0.000 s |

\* zf output 0.9 s is not subject decoding (423 rows, 17 kB of windows). It
is for the output-path plan (deflines/SubjectInfo, suspected; not
investigated).

Other measurements:
- **Ambiguity list decodes:** 93,683 per alu run (167,908 runs); about
  2,100 per 16S run.
- **zf-bn max RSS:** 552 MB (`/usr/bin/time -v`; file-backed `.nsq`
  dominates).
- **Microbenchmarks** (`examples/tb_packed_bench.rs`,
  `examples/amb_index_proto.rs` in the worktree): the §3 table, and the
  §2 decode speed and identity on 5 databases.
- **Ambiguity statistics:** `~/rmfast-work/plan-tb-data/ambstat.py` (§2
  table).

Estimated (not measured):
- every end-to-end time effect in §5;
- the lanes `QSrc::Packed` cost;
- the cursor-overlay cost;
- the hard-mask RSS hazard (from code reading; no corpus database
  exercises it);
- step 6's utilisation gain.

## 8. Risks

- **Run order semantics.** Identical only if the runs are sorted and
  disjoint. This is validated per use, with a list-order fallback, and
  tested with hand-made unsorted and overlapping tables.
- **Long-format count.** The header counts words, not runs (writer:
  `num_amb * 2`). Short-format positions are 24-bit. Truncated tables are
  clamped exactly as `decode_ambiguities` does now.
- **Hard mask after ambiguities** (the mask wins), clipped to
  `[0, len)` and to the window. The `apply_hard` quirks (leading empty
  intervals, stop at the first start ≥ len) are reproduced, or the
  fallback is used.
- **Sentinels.** Windows that reach sb index 0 or len+1 must contain 15
  there. The `+2` in P covers `shift-1` and the half-open end.
  `decode_into` emits them for `from = -1` and `to = len+1`.
- **`view_at` selection.** Correct only because merged windows are disjoint
  and each `W(h)` lies inside one. The check-mode `covers` asserts, and the
  slice bounds, turn any violation into a panic, never a silent difference.
- **Lanes raw pointers** into the arena: the arena must not grow while a
  wave runs. Fill every `SubjWins` of the group before `traceback_waves`,
  as `trace` does now.
- **Merge conflicts** with the in-flight engine edits (§6). Keep steps
  small and rebase steps 3-5.
