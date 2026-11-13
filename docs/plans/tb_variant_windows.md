# Traceback variant: shared decoded windows from the run list (exp/tb-windows, 2026-11-13)

Branch `exp/tb-windows` (from b405fe9). Context: docs/plans/decode_free_traceback.md
(§2, §5 steps 1-3). Compared with b405fe9 (base) and 994ba93
(exp/inplace-traceback: packed bases + override runs read per cell).

## Design

- **Per (group, subject), done once:**
  - **The override run list.** `Target::subject_runs`, taken from 994ba93,
    paints the ambiguity runs (list order, clipped) and then the hard masks
    (as 10) into sorted, disjoint runs.
  - **The windows.**
    - Subjects under 90 kb get one window: the whole subject plus
      sentinels.
    - Longer subjects get the decode_ranges §2.2 rule as before:
      `[s_off - P, s_end + P)` with `P = 2·clen + 3002`, merged when the gap
      is 1024 or less.
    - Each subject range `[a, b)` becomes the sb window `[a, b + 2)`, so the
      sentinels are included at the ends (`seq::packed::sb_windows`).
- **Decode** (`Target::decode_windows`):
  - only the windows are decoded, appended to a per-worker
    `seq::packed::SubjArena`;
  - the arena is one byte buffer plus a `(lo, offset)` table per window. It
    lives in `engine::prelim::Scratch` next to the lanes engine and is reused
    across groups;
  - packed bytes are unpacked through a 256×[u8; 4] LUT (`unpack_into`),
    then the runs that overlap the window are filled in;
  - `-subject` sets copy their blastna slices;
  - no buffer is ever as long as the subject.
- **View:**
  - `seq::packed::Subj` holds `s_len`, the window table and the bytes.
    `Subj::win_at(x)` is a binary search over the windows.
  - `SubjView { buf, lo }`: `sb(x) = buf[x - lo]`, bounds-checked.
  - `Planned` records the window of its prelim HSP (`win_at(s_off + 1)`).
- **Who reads through the view:**
  - The DP inputs read through that window:
    - `align_scalar`, including the greedy slice;
    - `record` (identities);
    - `tb_tasks`, which gets the window slice and `shift - lo`. Its raw
      pointers point into the window.
  - `plan` (start finders) uses the prelim HSP's window. `finish`
    (ambiguity re-evaluation, identities) uses the window at the traced
    `s_off + 1`.
  - The inner loops still load bytes.
- **Range assertion:** before each lanes task, the code asserts that the
  window covers the DP's whole reachable sb range
  `[shift, shift + s_len + 2)`.
  - This assertion is **unconditional**, because it guards raw-pointer
    reads and costs two compares per HSP.
  - A read by the scalar or greedy code outside the window panics on slice
    bounds.
- **Ungapped re-evaluation** (`engine/prelim.rs`) uses the same machinery:
  - the windows are the HSP extents, merged with gap 0;
  - the arena is thread-local;
  - `reevaluate_ungapped_list` takes a `Subj` and picks a window per HSP.
- **`BLAST_RS_WINDOW_CHECK`:**
  - the traceback differential against `Subj::whole(blastna_search)` stays,
    and the ungapped one too;
  - new: every decoded window byte is compared with the whole-subject
    decode.
- **Removed:** `Target::blastna_search_windows` and the poison path. Output
  (`blastna_window` per HSP) is unchanged.

## Identity

All runs were complete before the coordinator's "no e2e" directive
arrived. The localized before/after comparisons below were added after it.

**Before the directive:**

| gate | result |
|---|---|
| `cargo test --release --features devtools` | all pass |
| e2e `^(amb/\|dbm/\|ug/)` with `BLAST_RS_WINDOW_CHECK=1` | 624/624 identical |
| e2e full | 1950/1950 identical |
| check_cli alu_chr21_1M | 216/216 identical, rc=0 |

**Localized comparisons, after the directive:**

| check | result |
|---|---|
| new lib tests | all pass (`seq::packed`: `unpack_into_matches_base_at`, `paint_matches_a_painted_buffer`) |
| `db::target::window_tests::decode_windows_matches_whole_subject` | 1,244 random window sets, equal to `blastna_search` byte for byte and through `Subj::view` (see below) |
| `~/rmfast-work/tbwin/cmp.sh`: base binary vs this branch with `BLAST_RS_WINDOW_CHECK=1` | 19/19 identical (stdout, stderr, rc) |
| callmany alu_chr21_1M `-threads 1`, `BLAST_RS_WINDOW_CHECK=1` | md5 a877b8cf…, same as base, rc 0 |
| callmany alu_chr21_1M, all 3 builds | md5 a877b8cf… (equal) |
| gator_slice heavy call, outputs from the measurement runs | equal across base, inplace and windows |

`decode_windows_matches_whole_subject` covers:
- databases: db_amb/amb, amb_dust with hard mask 11, 300 random 16S
  subjects, and 3 zf chromosomes;
- random merged ranges, sometimes the whole subject.

`cmp.sh` covers:
- db_amb amb, and amb_dust with `-db_hard_mask 11`;
- tasks blastn, megablast and dc-megablast, each with and without
  `-ungapped`;
- 16S_2 with blastn and megablast, each with and without `-ungapped`;
- zf g3k at T = 1 and 8, and `-ungapped`;
- output format `-outfmt "6 std nident positive qseq sseq btop"`.

**Mutation check:** with P set to 0, the e2e `amb/` cases panic in 9 of 12:
- 6 at the lanes range assertion;
- 3 at slice bounds in `align_scalar`.

So an escaped read is loud, never a silent difference.

## Numbers

All runs used `nice -n 10`, one measurement at a time, with load average
about 4 (other agents). Columns: base = b405fe9
(`build/bench-base`), inplace = 994ba93 (`build/wt-tb-windows-inplace`),
windows = this branch (`build/wt-tb-windows`).

### (1) callgrind, 16S (`-task blastn`, 2 queries, db16S), Ir

| | base | inplace | windows |
|---|---|---|---|
| PROGRAM TOTALS | 27.333e9 | 30.648e9 | **27.310e9** |
| `traceback_batch` incl. | 4.206e9 | 5.198e9 | **4.187e9** |
| `tb_avx2_16` incl. (lanes.rs) | 4.160e9 | 5.137e9 | 4.160e9 |
| `tb_avx2_16` incl. (list.rs-attributed line; the reference "3.20e9") | 3.204e9 | 4.071e9 | 3.204e9 |
| `align_ex_task` self | 2.134e9 | 2.895e9 | 2.134e9 |
| `decode_windows` incl. (1,100 calls) | – | – | 7.8e6 |
| `subject_runs` incl. | – | 0.9e6 | 0.8e6 |

### (2) callgrind, gator_slice call 1790303248847426255-881844-3359, Ir

This is check_cli's argument list. At its `-num_threads 4`, the inclusive
`traceback_batch` counts only the caller thread's share, and totals vary
with scheduling:
- totals: 28.22e9 / 30.64e9 / 28.75e9;
- `traceback_batch`: 2.77e9 / 1.30e9 / 1.89e9.

Those numbers cannot be compared. The table below uses the same call with
`-num_threads 1` (`NT=1 ~/rmfast-work/tbwin/gator_call.sh`):

| | base | inplace | windows |
|---|---|---|---|
| PROGRAM TOTALS | 25.202e9 | 26.742e9 | **25.158e9** |
| `traceback_batch` incl. | 1.926e9 | 2.136e9 | **1.883e9** |
| `tb_avx2_16` incl. (lanes.rs) | 1.385e9 | 1.579e9 | 1.385e9 |
| `tb_avx2_16` (list.rs line) | 0.109e9 | 0.132e9 | 0.109e9 |
| `align_ex_task` self | 70.3e6 | 96.3e6 | 70.3e6 |
| `decode_windows` incl. | – | – | 13.0e6 |

### (3) wall, `callmany alu_chr21_1M -threads 1`, `BLAST_RS_TIMING=1`

Three rounds, interleaved base → inplace → windows. Each cell is
traceback / total, in seconds.

| round | base | inplace | windows |
|---|---|---|---|
| 1 | 1.927 / 10.745 | 2.520 / 11.557 | 1.974 / 10.874 |
| 2 | 2.008 / 11.046 | 2.637 / 11.857 | 2.003 / 10.992 |
| 3 | 1.954 / 10.870 | 2.513 / 11.374 | 2.077 / 11.256 |
| median | 1.954 / 10.870 | 2.520 / 11.557 | 2.003 / 10.992 |

Windows is within noise of base (callgrind says 2% fewer traceback Ir on the
RM-style call). In-place is +29% in traceback.

### (4) memory, zf, `g3k.fa` (gator_200k bases 50000..53000)

Measurements:
- **max RSS** comes from `/usr/bin/time -v`;
- **max RssAnon** and **VmPeak** come from polling `/proc/<pid>/status`
  every 10 ms (`~/rmfast-work/tbwin/mem.sh`).

Two runs each, interleaved. Each cell is run 1 / run 2.

| T | | base | inplace | windows |
|---|---|---|---|---|
| 1 | max RSS (MB) | 552.3 / 552.1 | 542.8 / 542.7 | 550.2 / 550.1 |
| 1 | max RssAnon (MB) | 19.9 / 19.9 | 10.3 / 10.3 | 17.7 / 17.7 |
| 1 | VmPeak (MB) | **2,566** | 614 | 623 |
| 8 | max RSS (MB) | 682.7 / 696.1 | 609.6 / 614.5 | 609.5 / 609.9 |
| 8 | max RssAnon (MB) | 151.3 / 164.7 | 78.1 / 83.0 | **78.0 / 78.8** |
| 8 | VmPeak (MB) | 1,868 | 1,184-1,211 | 1,211 |
| 1 / 8 | wall (s) | 6.5, 6.4 / 1.35, 1.48 | 6.4, 6.35 / 1.33, 1.47 | 6.4, 6.3 / 1.41, 1.46 |

What the table shows:
- **Virtual memory:** the 2 GB of calloc'd virtual memory is gone.
- **8 threads:** anonymous RSS halves (base ~158 MB → ~78 MB), the same as
  in-place.
- **1 thread:** windows holds about 7.4 MB more anonymous memory than
  in-place, because the arena keeps a group's windows (zf: ~7.6 MB of
  windows over 54 subjects). This explanation is not verified per group.

## Not verified

- **`run_gates.py windowcheck` / `full`** were not run as such. I ran
  their components listed above. I did not run check_cli on gator_slice or
  contigs, or the `amb_long` megablast/dc variants beyond what e2e
  contains.
- **zf md5 at T = 2.** zf md5 was checked only at T = 1 and 8, against
  base.
- **No randomized traceback test.** There is no `tb_windows_random.rs`
  (plan step 3: random subjects, traceback on windows vs whole). The window
  decode itself is tested at random against the whole-subject decode (lib
  test above). The DP-range rule rests on:
  - the unconditional assertion;
  - the check-mode differentials;
  - the mutation check.
- **Unsorted or overlapping ambiguity tables** are handled by `paint` (a
  later run wins, as in the whole decode). I did not test this on a
  hand-made database.
- **The arena's peak size per group** (the T = 1 RssAnon difference) was
  not broken down.
- **Wall times** are noisy (load ~4). Lead with callgrind.
