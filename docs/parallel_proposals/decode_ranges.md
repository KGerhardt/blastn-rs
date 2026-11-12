# Decoding subject ranges instead of whole subjects (HEAD 3202fb5, 2026-11-12)

Problem (array_review.md item 1). On db_big/zf (84 sequences, 2.16 Gb, the
largest 153 Mb) with a 3 kb query, two places decode whole chromosomes to
report 423 rows (16,304 aligned subject bases):

- `trace` in src/engine/tback.rs:93-97 calls `tgt.blastna_search(oid)` for
  every subject of a group.
- `TabularWriter::batch` in src/output/tabular.rs:989-994 decodes
  `tgt.blastna(oid)` for every hit subject and holds all of them at once in
  `sblastna: HashMap<u32, Vec<u8>>`.

Together that is 41% of the 1-thread time, the worst-scaling phase, and
2.5-3.2 GB RSS. A third copy of the problem sits in prelim.rs:283: an
ungapped (`-ungapped`) search decodes each subject that has hits.

This document covers four things: what BLAST does (with source references),
a windowed-decode design with a proven bound, an evaluation of the
subject-major alternative, and the effects on M9 threading and the
2 GB/thread budget. Nothing here changes output.

---

## 1. What NCBI BLAST 2.17 does

Source: `~/rmfast-work/ref/blastsrc_full/ncbi-blast-2.17.0+-src/c++`. The
SeqDB reader and object-manager files are not in that extracted tree. They
come from the tarball: `~/rmfast-work/ref/ncbi-blast-2.17.0+-src.tar.gz`,
extracted for this note to `/tmp/claude-1000/dr_src`.

The user's guess is right: BLAST streams, in three separate ways.

### 1.1 Traceback: one subject at a time, with partial fetch

- **One OID per batch.** `BLAST_ComputeTraceback`
  (algo/blast/core/blast_traceback.c:1497-1700) converts the HSP stream into
  `BlastHSPStreamResultsBatch`es (`BlastHSPStreamToHSPStreamResultsBatch`).
  Each batch holds all the HSP lists, over all queries of the search, for
  one OID. So BLAST's traceback is already subject-major: one fetch per
  subject per query batch. OpenMP runs over the batches with
  `schedule(guided)`, and each thread holds one subject at a time.
- **Partial fetch.** When `BlastSeqSrcGetSupportsPartialFetching` is true,
  `BLAST_SetupPartialFetching` (blast_traceback.c:1323-1374) builds a range
  for every HSP: `[subject.offset, subject.end]`, which is the
  **preliminary** extent.
  - `BlastSeqSrcSetRangesArgAddRange` (blast_seqsrc.c:467-485) widens each
    range by `BLAST_SEQSRC_OVERHANG` = 1024 on both sides, clamped to
    [0, len].
  - `BlastSeqSrcSetRangesArgBuild` (blast_seqsrc.c:496-520) sorts the
    ranges and merges any two whose gap is ≤ `BLAST_SEQSRC_MINGAP` (1024).
  - `s_SeqDbGetSupportsPartialFetching` (api/seqsrc_seqdb.cpp:233-259)
    enables this for nucleotide databases whose longest sequence is ≥ 5000
    and whose average length is ≥ 2048. zf qualifies.
- **The decode.** `s_SeqDbGetSequence` (seqsrc_seqdb.cpp:287-412) calls
  `CSeqDBVol::GetAmbigPartialSeq` (seqdb_reader/seqdbvol.cpp:1541-1600).
  That function:
  - **mallocs a full-length buffer** (`base_length + 2`);
  - writes `FENCE_SENTRY` (201, blast_util.h:364) at `begin-1` and `end`
    of every range;
  - decodes only the ranges: 2-bit→8-bit (`s_SeqDBMapNA2ToNA8`), then
    ambiguities (`s_SeqDBRebuildDNA_NA8`), then hard masks
    (`s_SeqDBMaskSequence`), then blastna, each per `SSeqDBSlice`;
  - writes the two end sentinels (15).

  The rest of the buffer is never written. A large malloc is a fresh
  anonymous mmap, and its untouched pages are never faulted in, so they
  cost no RSS. The 150 MB "copy" of a chromosome costs only the pages
  around its HSPs.
- **Fence and retry.** `Blast_GappedAlignmentWithTraceback` /
  `ALIGN_EX` (blast_gapalign.c:569-575) checks every subject byte it reads
  for `FENCE_SENTRY`. If it finds one it sets `fence_hit` and breaks. The
  greedy aligner does the same (greedy_align.c:336-361).
  `Blast_TracebackFromHSPList` (blast_traceback.c:290-310, 505-519) keeps a
  copy of the list (`BlastHSPListDup`) and abandons it on a fence hit. The
  caller (blast_traceback.c:1651-1688) then sets `reset_ranges`, refetches
  the **whole** subject and runs the list again, asserting no fence. So the
  ±1024 overhang is a guess, not a bound, and correctness comes from
  detect-and-retry.
- **What the fence does not check.** `BlastGetStartForGappedAlignmentNucl`,
  the identity count, `Blast_HSPReevaluateWithAmbiguitiesGapped` (including
  its extension over exact matches) and RMBlast's complexity adjustment all
  read the buffer without checking for the fence. BLAST relies on these
  staying inside what the DP read:
  - the start finder stays inside the preliminary HSP, which is inside its
    range;
  - re-evaluation and identities stay inside the traced alignment, which the
    DP read without hitting a fence;
  - the exact-match extension can pass the traced end only over letters the
    DP had to read. A match one cell past the end would have raised the
    DP's best score, so that cell was computed.

  So partial fetch does not change BLAST's results. That is consistent with
  blast-rs, which always decodes whole subjects, being identical on the
  gated cases.
- **Ungapped searches** are the exception. `Blast_HSPListReevaluateUngapped`
  (blast_hits.c:2643-2668) refetches the subject with no ranges, which is a
  whole decode, inside the preliminary stage. BLAST pays the full cost
  there too.

### 1.2 Formatting: the object manager loads 64 kb slices on demand

- `CBlastTabularInfo::SetFields` (objtools/align_format/tabular.cpp:900-1000)
  builds a `CAlnVec` over the HSP's Dense-seg and calls
  `GetWholeAlnSeqString(1, m_SubjectSeq)`. That goes per segment through
  `CAlnVec::GetSeqString(buff, row, start, stop)`
  (objtools/alnmgr/alnvec.cpp:283) into a `CSeqVector`. Only the aligned
  range is requested.
- The BLAST-DB data loader (objtools/data_loaders/blastdb/) splits every
  sequence longer than `kSequenceSliceSize` = 65536 into fixed 64 kb delta
  chunks (`CCachedSequence::SplitSeqData`, cached_sequence.cpp:120-155;
  `use_fixed_size_slices = true` by default, bdbloader.hpp:67). A chunk is
  loaded through `CSeqDB::GetSequence(oid, begin, end)` only when a
  `CSeqVector` touches it.
- The scope is dropped after each query batch: `formatter.ResetScopeHistory()`
  in the `blastn_app.cpp:277` loop calls `m_Scope->ResetDataAndHistory()`
  (blast_format.cpp:2295-2313).

So formatting memory is bounded by the 64 kb slices that alignments touch
in one batch.

### 1.3 The preliminary scan

The scan reads the memory-mapped ncbi2na data in place and decodes nothing,
just as blast-rs already does with `Target::packed`. Those pages are
file-backed page cache, which is shared and reclaimable.

### 1.4 What carries over

| BLAST mechanism | blast-rs today | proposal |
|---|---|---|
| traceback: one OID per batch, all queries' lists | the same (jobs sorted by OID, `Group`s) | keep |
| traceback: partial fetch ±1024 + fence + full retry | whole decode | ranges with a **proven** pad, no fence, no retry (§2.2) |
| formatting: 64 kb slices on demand | whole decode of every hit subject, all held at once | decode exactly the HSP extents (§2.3) |
| ungapped re-evaluation: whole fetch | whole decode | extent-only decode (an improvement on BLAST, same output) |

---

## 2. Windowed decoding for blast-rs

### 2.1 What reads the subject, and where

Notation:
- `sb[x]` is the virtual whole-subject buffer: `sb[0]` and `sb[s_len+1]`
  are sentinels (15), and `s(k) = sb[k+1]`.
- `clen` is the HSP's context length.
- `[s_off, s_end)` is the **preliminary** HSP's subject extent, as handed to
  `traceback_batch`.
- `G = MAX_TOTAL_GAPS` = 3000. `AdjustSubjectRange` applies only when
  `s_len ≥ MAX_SUBJECT_OFFSET` (90,000).

| reader | code | subject indices read (`s(k)`) |
|---|---|---|
| start finder | `start_for_gapped` (align_ex.rs:298) | forward loop: `[s_gs, s_gs + q_end - q_gs)`; backward loop down to `s_gs - q_gs`; window scan inside `[s_off, s_end)` |
| fallback start | `offsets_for_gapped` (align_ex.rs:374) | inside `[s_off, s_end)` |
| ALIGN_EX / lanes DP | `gapped_alignment`, `tb_tasks` (align_ex.rs:193-227) | `s(shift-1) ..= s(shift + s_len_adj)` (the left DP reads `s(-1)` of the window, i.e. absolute `shift-1`) |
| greedy traceback | `align_scalar` → `greedy_traceback` (list.rs:395) | the slice `sb[shift+1 .. shift+1+s_len_adj]`, bounds-checked |
| identities after the DP | `TbReplay::record` → `identities_len` | the traced alignment |
| ambiguity re-evaluation | `reevaluate_with_ambiguities` (list.rs:236) | the traced alignment, plus the exact-match extension: left while `qp > 0`, right while `qp < clen` |
| identities after re-evaluation | `TbReplay::finish` | the re-evaluated alignment |
| tabular row | `Row::new` (tabular.rs:372) | exactly `[s_off, s_end)` of the **final** HSP |
| ungapped re-evaluation | `reevaluate_ungapped_list` (reevaluate.rs:47) | exactly `[s_off, s_end)` of the preliminary HSP |

`TbReplay::new` and `finish` also use `s_len = sb.len() - 2` for the
interval tree and the re-evaluation bounds. The windowed view must carry the
true length.

### 2.2 The traceback bound (a proof, not a guess)

Claim. Take a subject with `s_len ≥ 90,000` and a preliminary HSP `h` of
context length `clen`. Every subject byte the traceback of `h` can read lies
in

```
W(h) = [s_off - P, s_end + P)   in s() coordinates,   P = 2·clen + G + 2,
```

clipped to `[-1, s_len]`, where the sentinels live. Subjects under
90,000 are decoded whole: they are small, and the DP sees all of them.

Proof, reader by reader. All coordinates are absolute subject positions.

1. **Start finder.** BLAST's preliminary gapped start lies inside the HSP:
   `q_off ≤ q_gs ≤ q_end` and `s_off ≤ s_gs ≤ s_end`.
   - The forward loop stops before `qi = q_end`, so `si < s_gs + (q_end - q_gs) ≤ s_end + clen`.
   - The backward loop stops at `qi = -1`, so `si ≥ s_gs - q_gs ≥ s_off - clen`.
   - The scan reads inside `[s_off, s_end)`.

   Reads are therefore inside `[s_off - clen, s_end + clen)`. The start it
   returns, `s_gs'`, lies in `[s_off, s_end]`: it is the old start, a point
   inside the scanned run, or (fallback) a point inside the HSP.
   **Implementation guard:** the windows are computed before the start
   finder runs. If `(q_gs, s_gs)` were ever outside the HSP, widen that HSP's
   window by `|s_gs - clamp(s_gs, s_off, s_end)|`. That costs nothing, and
   the check mode (§2.5) asserts it never happens.
2. **DP.** `adjust_subject_range(s_gs', s_len, q_start, clen)` gives
   - `shift ≥ s_gs' - q_start - G ≥ s_off - clen - G`;
   - window end `shift + s_len_adj = min(s_len, s_gs' + clen - q_start + G) ≤ s_end + clen + G`.

   The DP reads `s(shift-1) ..= s(shift + s_len_adj)`, which lies inside
   `[s_off - clen - G - 1, s_end + clen + G]`. This is the same window BLAST
   gives `ALIGN_EX`. In BLAST the DP cannot read outside it either: the
   column count is `s_len_adj`, plus the one byte before the shifted pointer.
3. **Traced alignment.** It lies inside the DP window, because the DP only
   emits columns it read. So identity counting in `record` is inside (2).
4. **Re-evaluation.** It walks the traced alignment, which is inside (2),
   then extends:
   - left by at most `best_qs ≤ clen` letters;
   - right by at most `clen - best_qe ≤ clen` letters.

   Reads are therefore inside `[s_off - 2·clen - G - 1, s_end + 2·clen + G + 1)`.
   `purge_endpoints` only trims edit scripts (`cut_edit_script`), so trimmed
   HSPs stay inside (3).
5. The greedy traceback reads a bounds-checked slice of the DP window (2).
   Its re-evaluation of every HSP is covered by (4).

The `+2` in `P` covers the `shift-1` byte and the half-open end. ∎

The bound depends only on the preliminary HSP, so the windows can be
computed before decoding. For a 3 kb query, `P` ≈ 9 kb, which makes each
HSP's window about 18 kb plus its extent. BLAST's own ±1024 guess is
smaller, but it needs the fence check in the DP's inner loop and a
whole-subject retry. The proven pad needs neither. The DP code (scalar
`align_ex`, the lanes engine, greedy) stays exactly as it is. That matters
because a fence compare in the SIMD inner loop would cost speed on every
search.

**Tighter, if ever needed.** Decode in two passes:
1. `[s_off - clen, s_end + clen)` for the start finder;
2. then, from the actual `shift` and `s_len_adj` of each planned HSP, the
   window `[shift - 1 - clen, shift + s_len_adj + 1 + clen)`.

This saves about `clen` per side. It is not worth a second pass at
present.

**Per list, then merged.** For each subject in a group:
- take `W(h)` for every HSP of every list on that subject (all queries);
- sort the windows and merge any that overlap or are ≤ `MERGE_GAP` apart
  (BLAST uses 1024; any value is correct, and it only trades bytes for
  window count).

Each HSP's own `W(h)` is contiguous, so it lies inside **exactly one** merged
window. Every read made while tracing `h` therefore falls in one contiguous
buffer. That is what keeps the raw-pointer DP (`tb_tasks`'s `at(k)`)
unchanged: it gets a pointer into that buffer instead of into the whole
subject.

If the merged union covers more than about half the subject (dense hits,
very long queries), decode the subject whole as one window. The union can
never exceed `s_len + 2` anyway.

### 2.3 The output bound (trivial and exact)

`Row::new` reads `s(k)` for `k ∈ [s_off, s_end)` of the final HSP and nothing
else. The output windows are those extents, merged per (list, subject), with
no pad. They are decoded with `blastna`, **not** `blastna_search`: output
rows show the real letters, while identities under `-db_hard_mask` follow
the existing `need_seq` / `-warts-and-all` rule. No result can change,
because the coordinates are final.

The ungapped re-evaluation (prelim.rs:283) is the same: the extents of the
preliminary HSPs, no pad, decoded with `blastna_search`.

### 2.4 Data structures

In `src/db`, next to `SeqDb::blastna`, with `Target` dispatching to it:

```rust
/// One decoded window: sb[lo .. lo + buf.len()] of the virtual
/// whole-subject buffer (sentinels at sb[0] and sb[s_len + 1]).
pub struct SubjWin { pub lo: i32, pub buf: Vec<u8> }

/// The decoded parts of one subject: disjoint windows sorted by lo.
pub struct Sparse { pub oid: u32, pub s_len: i32, pub wins: Vec<SubjWin> }

/// A borrowed view the traceback and output code read through.
#[derive(Clone, Copy)]
pub struct SubjView<'a> { buf: &'a [u8], lo: i32, s_len: i32 }
impl SubjView<'_> {
    #[inline] pub fn sb(&self, x: i32) -> u8 { self.buf[(x - self.lo) as usize] } // bounds-checked
    #[inline] pub fn s(&self, k: i32) -> u8 { self.sb(k + 1) }
    #[inline] pub fn ptr(&self, x: i32) -> *const u8 { self.buf.as_ptr().wrapping_offset((x - self.lo) as isize) }
    pub fn s_len(&self) -> i32 { self.s_len }
}

impl Target {
    /// `ranges`: sorted, disjoint, in sb coordinates; `hard`: apply
    /// -db_hard_mask (blastna_search) or not (blastna).
    pub fn blastna_ranges(&self, oid: usize, ranges: &[(i32, i32)], hard: bool) -> Sparse;
}
```

Filling one window `[lo, hi)` in sb coordinates:

- **Sentinels.** `sb[0]` and `sb[s_len+1]` are 15 if they fall in the window.
- **Packed bases.** Unpack `(p[k/4] >> (6 - 2·(k%4))) & 3` for
  `k ∈ [max(lo-1, 0), min(hi-1, s_len))`. This reads only the `.nsq` pages
  under the window.
- **Ambiguities.** `decode_ambiguities` (seqdb.rs:177) applies every run in
  list order. A run's length is at most 4096 in both formats (12 bits + 1 in
  the long format, 4 bits + 1 in the short one), so a run can only reach
  `[lo, hi)` if `pos ∈ [lo - 1 - 4096, hi)`.
  - Decode the run list once per (subject, group); it is small next to the
    sequence.
  - If the list is sorted by `pos` (check once, O(n); makeblastdb writes
    them sorted), binary-search that interval. The selected runs are then
    still in list order, so later runs win exactly as in `blastna`.
  - Otherwise scan linearly, which is still correct.
  - Clamping (`.min(n)`) is unchanged.
- **Hard masks** (`hard` only). Do what `MaskData::apply_hard`
  (mask.rs:323) does, clipped to the window. The mask list is sorted, so
  binary-search the first interval ending after `lo`.
- **Short subjects.** `Target::Subjects` (`-subject`) is already decoded in
  memory, so a window is a copy of the slice, or a borrowed view; the same
  API works with `buf: Cow`.

Call-site changes:

- **traceback.**
  - `traceback_waves(eng, p, q, nomask, jobs: &[(&Sparse, &[Hsp])])`.
  - `plan()` picks the window containing `W(h)` and stores its index in
    `Planned`.
  - `tb_tasks` takes `SubjView::ptr`.
  - `align_scalar`, `record` and `finish` read through `SubjView::sb` or
    `s` instead of `sb[...]`, and `s_len` comes from the view. This is a
    mechanical rewrite of `sb[(x) as usize]` → `v.sb(x)` and
    `sb.as_ptr().wrapping_add(x)` → `v.ptr(x)`.
  - In `finish`, an HSP's view is the window of its `Planned`. Carry the
    window index in `TbHsp` or alongside the list; `purge_endpoints` only
    reorders and trims.
  - The `traceback_list` scalar reference takes the same view.
- **tback.rs.** The group decodes `blastna_ranges(oid, merged W, true)`
  instead of `blastna_search`.
- **tabular.rs.** Delete the `sblastna` map. Each `fmt` job decodes its own
  list's extents (`blastna_ranges(oid, extents, false)`), and
  `Row::new(h, …, view, so)` reads through the view. Jobs then share no
  decoded data, and there is no decode phase before formatting.
- **prelim.rs:283.** `blastna_ranges(oid, prelim extents, true)` and the
  same view in `reevaluate_ungapped_list`.
- `Target::blastna` and `blastna_search` stay as the whole-subject
  reference used by the check mode and by `dbcheck`.

### 2.5 Check mode

`BLAST_RS_WINDOW_CHECK=1` (a runtime env, like `BLAST_RS_TIMING`), or a
`devtools` cfg if the per-access cost should vanish from release builds:

1. **Read guard.**
   - Scalar reads go through `SubjView::sb`, which is a bounds-checked
     slice index. Any read outside the HSP's window panics, with or without
     check mode.
   - The raw-pointer reads of the lanes DP are checked in `tb_tasks`: assert
     `[shift-1, shift+s_len_adj]` ⊂ the window when it builds a
     `DpTask`. A task reads `n` columns from `p` in `step` direction, so
     its read range is known exactly.
   - Assert the guard from §2.2 (1): the preliminary start is inside its
     HSP.
2. **Differential.**
   - For every group, also decode the whole subject and run
     `traceback_waves` on it.
   - Assert that `(Vec<TbHsp>, Vec<TbTry>)` is equal per list. `TbTry`
     includes `shift`, `s_start` and the alignment, so this is stronger
     than comparing output.
   - For output, assert that `Row::new` is equal both ways.
3. **Mutation test** (unit test, not a runtime mode). Shrink `P` to
   `clen + G` and to 0 on a long synthetic subject with gappy, repeat-rich
   alignments, and show that the check fires. This proves the check can
   see a too-narrow window.

Gate:
- the 89 identity cases with `BLAST_RS_WINDOW_CHECK=1`;
- zf bn, both with and without `-db_hard_mask`;
- a megablast (greedy) genome run;
- one long-query run (query > 90 kb, so `clen` dominates `P`);
- md5 against the whole-decode build at 1/2/8 threads.

### 2.6 Expected effect

For zf bn, using array_review's numbers:
- traceback decode goes from 150-210 ms per chromosome group to µs (tens of
  kb per subject);
- the output decode of 1246 ms (T=2) / 484 ms (T=8) disappears;
- T=1 goes from about 9.8 s to about 5.9 s.

That is about 4-5 CPU-s saved per run. Output stays byte-identical by
construction (§2.2-2.3), and the check mode verifies it.

---

## 3. Subject-major organisation (the user's alternative)

Proposal: for each search range (a chromosome), decode it once and format
all queries' HSPs on it, then restore BLAST's order by sorting.

What exists already:

- **Traceback is already subject-major inside a query batch.** BLAST and
  blast-rs both trace all lists of one OID, from all queries of the batch,
  together, with one fetch.
- **Output is per batch.** The query batches come from the batching chain
  that M9 must not change. Within a batch, `TabularWriter` already formats
  jobs in any order (on the pool) and emits them in BLAST order (`segs`).
  "Format out of order, print in order" is therefore already the structure.
  Only the decode granularity is wrong.

### 3a. Default mode: subject-major internally, re-sorted, byte-identical

Within a batch, group the output jobs by OID: decode the subject once,
format every query's rows on it, drop the subject, then emit in BLAST order.

- **Memory.**
  - At most T subjects decoded at a time, instead of all hit subjects:
    zf T=1 would hold ~150 MB instead of ~2 GB. That is still 150 MB per
    thread for nothing.
  - Plus the batch's formatted text, which is already buffered today. It is
    small for zf (~50 KB), but for a large `-max_target_seqs` run it is the
    whole batch's output.
- **CPU.** Unchanged. Every hit chromosome is still decoded whole once per
  batch for output, plus once per traceback group. A run with many query
  batches decodes each chromosome many times.
- **Fusing output into the traceback** (decode once for both) does not
  work. The per-query final prune (`tback_pipe`, `filter_list`, hitlist
  truncation, culling) needs every subject's results before it knows which
  HSPs survive. The traceback would have to format speculatively, or keep
  the subject alive, or keep aligned slices of every traced HSP. Carrying
  the aligned subject letters in `TbHsp` would work, but it couples output
  to the traceback and buys nothing once decoding is windowed.

### 3b. Opt-in subject-major output order (a registered departure)

Print rows grouped by subject across queries, under a flag such as
`-outorder subject`, registered in decisions.md as an output-order
departure (same rows, different order).

- **It cannot stream at the batch level.** All queries must be finished
  before any subject's rows are complete. Within one batch that is free
  (the batch is buffered anyway). Across batches it means holding every
  batch's rows until the run ends.
- **Why not stream per subject?** Because `-max_target_seqs` / hitlist
  pruning is per query across all subjects: a row on subject 3 can be
  pruned by better hits on subject 50. Streaming per subject would need the
  engine's outer loop to become subject-major over the whole run, plus
  per-query pruning deferred to the end. That is a different engine
  organisation and a much bigger departure.
- **Benefit after windowing:** none for decode CPU or RAM. The only benefit
  is locality for a downstream consumer that wants per-chromosome output.
  A `sort -k2,2 -s` gives the same thing.

### Comparison

| | whole decode (today) | 3a subject-major, re-sorted | 3b subject-major order | windowed decode (§2) | windowed + 3a |
|---|---|---|---|---|---|
| decode CPU per batch | Σ hit-subject length ×2 | Σ hit-subject length ×2 | same as 3a | Σ windows (≈ aligned bases + pads) | same as windowed |
| decoded RAM | all hit subjects (output) + groups in flight | ≤ T subjects | ≤ T subjects + all rows of the run | Σ windows in flight (KB-MB) | same |
| row buffering | per batch | per batch | **whole run** | per batch | per batch |
| streaming (batch granularity) | yes | yes | no | yes | yes |
| output | identical | identical | **departure** | identical | identical |
| effort / risk | — | small / none | small / registered departure | moderate (view rewrite) / none, with the §2.5 check | windowed + small |

**Recommendation.**
- Do the windowed decode. It removes the cost (CPU and RAM), not just the
  peak.
- 3a adds nothing measurable on top. Grouping output jobs by OID for cache
  locality can come free with the windowed rewrite (run the `fmt` jobs in
  OID order; the `segs` already restore BLAST's order), but it is not
  needed.
- Do not pursue 3b. Its only property that windowing lacks is the output
  order itself, which `sort` provides. It costs streaming, and it needs the
  whole run in memory.

---

## 4. Effects on threading (M9) and the 2 GB/thread budget

- **Traceback groups (tback.rs:62-107).**
  - `TB_GROUP_BYTES` (64 MB, divided by 4T with threads) is a memory cap
    that counts `tgt.len(oid) + 2` per subject. On zf, every chromosome
    fills a group by itself, so the groups are single-list groups of very
    uneven work. This is the 0.83 util at T=8.
  - With windows, count `Σ merged window bytes` instead. A group is then
    limited by list count and DP work, not by subject length, so
    chromosomes can share groups and the ~16 groups per thread target
    becomes achievable.
  - The decode inside `trace` drops from 150-210 ms to µs, so a group's
    time is DP time, and its timing becomes predictable.
  - Expect traceback util to reach the 0.95 that 16S already shows.
- **`sched::ordered` window** (4T groups in flight). Memory per item falls
  from up to 64 MB/(4T) of decoded subject (and much more for a single
  chromosome, which has no cap) to the windows. That makes the window a
  latency control only, and it stays safe at T=64.
- **Output** (tabular.rs:974-1121).
  - The serial-looking "decode every hit subject" phase disappears.
  - Each `fmt` job decodes its own extents, so the jobs are independent and
    the decode parallelises with the formatting.
  - The separate output pool (array_review item 4) is unaffected by this
    change, and should still become the run's pool.
- **Units phase** (prelim): unaffected for gapped searches, which read
  packed data. Ungapped searches stop decoding chromosomes inside units,
  which removes a long serial step per unit on genome databases.
- **RSS** at T threads ≈ the touched `.nsq` / `.nhr` pages (file-backed;
  the scan touches all ~540 MB of zf's 2-bit data) + the lookup table and
  query + preliminary hit lists + T × (DP engine buffers + windows).
  - The anonymous, decode-driven part (~2 GB at T=1, ~2.7 GB at T=8)
    should drop to tens of MB.
  - Estimate: well under 1 GB at T=1 and roughly flat with T, which is
    inside 2 GB/thread at any T. This is an estimate, not a measurement:
    confirm with `/usr/bin/time -v` max RSS on zf at 1/8 threads after the
    change.
  - Under cgroup accounting (Anvil/SLURM), page cache is charged but is
    reclaimable. The anonymous part is what the 2 GB/thread rule must
    budget.
- **Not recommended: a calloc-backed full-length buffer**, BLAST's own
  trick of a whole-length allocation with only the windows written. It
  would be a 10-line change that keeps `&[u8]` everywhere, and it would get
  the RSS win on Linux by relying on lazy zero pages. The problems:
  - Reads outside the windows silently return 0 (`A`) instead of failing,
    so the bound is no longer checked by construction.
  - The virtual commit counts against `ulimit -v` and strict-overcommit
    nodes (`vm.overcommit_memory=2`, seen on some HPC systems).

  At most it could be an interim step behind the check mode.

## 5. Order of work

1. **Output windows.** `Target::blastna_ranges`, `SubjView`, `Row::new`
   through the view, `sblastna` removed. Zero risk. On its own it removes
   ~1.2-2.1 s at T=1 on zf and most of the RSS.
2. **Traceback windows.** The view rewrite of traceback/{align_ex,list}.rs,
   the §2.2 windows in tback.rs, and the §2.5 check mode with its mutation
   test.
3. **Ungapped re-evaluation windows** (prelim.rs:283).
4. **Re-size the traceback groups** by window bytes and lists, then remeasure
   util and RSS on zf at 1/2/8 threads. Add zf to the efficiency grid, as
   array_review recommends.

No experiments were run for this note. All figures come from
array_review.md and the source reading above.
