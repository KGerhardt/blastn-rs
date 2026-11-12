# ULTRA and WindowMasker as blast-rs maskers

Scoping for two more `Masker` implementations next to `dust`, `sdust`,
`longdust` and `tantan` (docs/research/lowcomplexity_research.md §3,
docs/decisions.md "Query masking modes beyond BLAST's DUST").

- **ULTRA** is an external tool (BSD-3, C++11). It goes in **through FFI**: a
  small `extern "C"` shim compiled with the `cc` crate, behind an optional
  cargo feature.
- **WindowMasker** is part of BLAST's own source. User decision 2026-11-09:
  it is **ported to Rust**, not linked. §2 is the port plan.

`[verified]` marks things run for this document (2026-11-09, niced, ≤ 4
jobs). The original scratch files in `/tmp/claude-1000/mask_scope/` are
gone (/tmp was cleared). WindowMasker's are rebuilt persistently (2026-11-10):
sources in `~/rmfast-work/ref/winmask_src/`, counts files in
`~/rmfast-work/winmask-oracle/` (README there).

Source paths:
- `ULTRA/` = `~/rmfast-work/ref/maskers/ULTRA` (HEAD 99418b9, version
  string 1.2.2).
- `NCBI/` = `ncbi-blast-2.17.0+-src/c++/`. The winmask files are extracted
  from `~/rmfast-work/ref/ncbi-blast-2.17.0+-src.tar.gz` into
  `~/rmfast-work/ref/winmask_src/` because they are missing from
  `blastsrc_full`.
- Stock binaries: `~/rmfast-work/tools/ncbi-blast-2.17.0/ncbi-blast-2.17.0+/bin`.

---

## 1. ULTRA (FFI)

### 1.1 Library entry points

ULTRA is mostly driven by `main()` with file I/O, but it has a real
library mode:
- `CMakeLists.txt` has `BUILD_ULTRA_LIB` (off by default). It builds
  `ultra_core` from every source except `main.cpp`.
- `examples/library_example.cpp` shows the intended use.

The pieces:

| Piece | Where | Role |
|---|---|---|
| `struct Settings` | `ULTRA/src/cli.hpp:20-131` | All parameters as plain fields. It also contains a `CLI::App` member, so `CLI11.hpp` (header-only, bundled) is always needed |
| `Settings::assign_settings()` | `cli.cpp:628-698` | Derives `overlap` (= max_period), the automatic `window_size` (from states × period: 100 000 for `-p 100`) and the base frequencies from `at` |
| `Settings::run_without_reader` | `cli.hpp:113`, `ultra.cpp:491` | Set it to `true` to skip opening a FASTA file |
| `Ultra::Ultra(Settings*)` | `ultra.cpp:399-564` | Builds one `UModel` (the DP matrix) per thread and the writers |
| `Ultra::FindRepeatsInString(const std::string&)` | `ultra.cpp:152-200` | The official in-memory call |
| `Ultra::AnalyzeSequenceWindow(SequenceWindow*, uthread*)` | `ultra.cpp:202-273` | Viterbi plus traceback over one window; appends `RepeatRegion`s |
| `Ultra::OutputRepeats(bool flush)` | `ultra.cpp:275-345` | Sorts, joins repeats that overlap across windows (`repeats_overlap` / `joint_repeat_region`), and applies `min_score` and `min_units`. Then calls each `RepeatFileWriter::WriteRepeat` |
| `class RepeatFileWriter` | `RepeatFileWriter.hpp` | Virtual `WriteRepeat(RepeatRegion*)`: the hook where results are captured |
| `RepeatRegion` | `repeat.hpp:20-98` | Fields `sequenceStart`, `repeatLength`, `repeatPeriod`, `regionScore`, `string_consensus` / `GetConsensus()`, `mismatches` / `insertions` / `deletions`, `splits` / `consensi` |
| `Ultra::PvalForScore(float)` | `ultra.cpp:145-150` | `exp(-(score − loc)/scale) · freq`, with the defaults loc 4.273, scale 1.891, freq 3.30e-4. It does not depend on the period |

**`FindRepeatsInString` is not usable as is for masking:**
- It runs **one** DP window over the whole string. It refuses strings
  longer than the matrix (`ultra.cpp:156`), and the matrix memory grows
  with the window length. **[verified]** `--win_size 1000000` at `-p 100
  -i 3` takes 3.1 GB RSS.
- It skips the cross-window join and the `min_score` / `min_units`
  filters, because those live in `OutputRepeats`.
- Its coordinates are window-relative (the example prints `windowStart`).

**The shim therefore drives the windows itself, exactly as the CLI's
reader does (`FASTAReader.cpp:125-191`):**
- Each window holds `window_size` new symbols, plus `overlap` symbols
  copied from the end of the previous window. The copy happens only once
  the bases read so far in the sequence reach `overlap`.
- The shim calls `AnalyzeSequenceWindow` on each window, then
  `OutputRepeats(true)` with a capturing writer.

**[verified]** The shim reproduces `ultra -t 1` exactly: identical
start, end, period and score for every repeat on
- chr21 1.2 Mb at `-p 100 -i 3` (1,322 repeats), `-p 100 -i 10`, `-p 10`;
- reads_long, viral_q and gator_200k at `-p 10` and `-p 100`;
- E. coli at `-p 10` (318 repeats).

It works one record per call, including on multi-record files. Driver:
`/tmp/claude-1000/mask_scope/ultra/{ultra_shim.cpp,drv.cpp}`.

The C ABI, as built and tested:

```c
typedef struct { uint64_t start, end;  /* 0-based, half-open */
                 int32_t period; float score; double pvalue; } ultra_repeat;
typedef struct { uint32_t max_period, max_insert, max_delete;  /* -p -i -d */
                 float min_score; uint32_t min_units;            /* -s --min_unit */
                 int64_t window_size, overlap;                   /* -1 = ULTRA auto */
                 float at, match_probability; } ultra_params;    /* --at -m */
void  *ultra_new(const ultra_params *);          /* Settings + Ultra(threads=1) + capture writer */
size_t ultra_find(void *, const char *seq, size_t n, ultra_repeat **out);
void   ultra_free_repeats(ultra_repeat *);
void   ultra_free(void *);
```

The core of `ultra_find`:
1. Reset the per-call state: `uth->activeReadID`, `uth->smallestReadID`,
   `primaryThread`, `total_coverage`, `last_rep_end`.
2. Loop `PrepareWindow(name, 1, pos, ovlen)` → `CopyOverlap` →
   fill `newSeq` with `SymbolForChar` → `readID++` →
   `AnalyzeSequenceWindow(win, threads[0])`.
3. Call `OutputRepeats(true)`.

Notes for the shim:
- Settings: `no_split = true` (subrepeat naming isn't needed for masking)
  and `hide_settings = true`.
- The production shim must wrap everything in `try/catch(...)`: C++
  exceptions (`std::bad_alloc` from the DP matrix) must not cross the FFI.
- **Inputs.**
  - `SymbolForChar` maps A/C/G/T in either case; everything else becomes
    `N_UNK` (`Symbol.cpp:8-30`). So Rust passes blastna 0..3 as `ACGT`
    and any other code as `N`.
  - Non-alphanumeric characters are dropped from the coordinates by the
    CLI's reader (`SequenceWindow.cpp`, `isalnum`). blastna input has none.
- **Fields to return.** Masking needs only start and end. Period, score and
  p-value are cheap to return as well.
  - The consensus (`r->GetConsensus()`) and the substitution / indel
    counts are also available (JSON writer, `JSONFileWriter.cpp:88`).
  - They are worth exposing only if `-mask-out` grows annotation columns.

### 1.2 Threading and global state

**Re-entrancy:**
- There are no mutable globals:
  - no `static` data in `src/` outside CLI11;
  - `rand()` appears only in commented-out code;
  - `std::random_device` is used only by `ShuffleSequenceWindow`
    (`SequenceWindow.cpp:150-161`), i.e. for `--fdr` and `--tune`.
- The `Settings`, `Ultra`, `UModel` and `SplitWindow` objects belong to
  one handle.
- `exit()` calls (29) are only in the CLI, file-open and mutex-init paths,
  not in the DP, traceback or output-join code.

So one handle per Rust worker thread (a thread-local or a pool) is safe.

**Thread count changes ULTRA's own output. [verified]**
- On chr21 at `-p 100 -i 3`:
  - `-t 4` differs from `-t 1` at a window boundary: a repeat
    199965–199999 becomes 199965–200000 with a different score;
  - three `-t 4` runs gave three different md5 sums (line order and joins
    at window boundaries);
  - `-t 2`, and `-t 1 --disable_streaming_out`, matched `-t 1`.
- Cause: `OutputRepeats` merges whatever has arrived across windows,
  ordered by an unstable sort keyed only on (seqID, start), and the
  `maxReadID` streaming cutoff depends on thread progress
  (`ultra.cpp:279-326`).
- **blast-rs therefore never uses ULTRA's threads.** Each query is masked
  whole by one single-threaded handle, and parallelism is across queries.
  Output is then independent of `-num_threads` and equals `ultra -t 1`.

**The window size changes the output.**
- **[verified]** On chr21 `-p 100 -i 3`, `--win_size 10000` changes 14 rows
  and 1 000 000 changes 17, out of ~1,320.
- So the window size is a fixed, documented parameter, never derived from
  memory or threads. The default is ULTRA's automatic value, so the CLI
  stays the oracle.

### 1.3 Build

- **Dependencies:** only the C++11 standard library and pthreads.
  CLI11 v2 is bundled as `src/CLI11.hpp`. There's no zlib, no htslib, no
  SIMD intrinsics.
- **[verified]** With g++ 11.4, `-O3 -std=c++11`:
  - all 16 `.cpp` files compile cleanly with plain `g++`;
  - wall time 8.9 s at `-P4` (25 s CPU); `cli.cpp` alone takes 5.4 s
    (CLI11) and `ultra.cpp` 3.0 s;
  - the binary is 640 KB.
- `cli.cpp` can't be dropped: `Settings` holds a `CLI::App` member, and
  `assign_settings` lives there.

The `cc` crate setup (`build.rs`, under `#[cfg(feature = "ultra")]`):

```rust
cc::Build::new().cpp(true).std("c++11").opt_level(3).warnings(false)
    .include("vendor/ULTRA/src")
    .files(ULTRA_SRCS.iter().filter(|f| !f.ends_with("main.cpp")))
    .file("src/mask/ultra_shim.cpp")
    .compile("ultra");          // the C++ runtime and pthread are linked by cc
```

Vendoring:
- Pin 99418b9 as a git submodule or a vendored copy.
- BSD-3 requires reproducing `LICENSE` in binary distributions; add it to
  the release's third-party notices.

The feature is optional and off by default. The licence would allow it on
by default, but the feature adds a C++ toolchain to the build, matching
the tantan arrangement.

Example output **[verified]** (`examples/example_1.fa`):

```
SeqID      Start End  Period Score      Consensus #Subrepeats SubrepeatStarts SubrepeatConsensi
Rand_seq_1 447   592  2      175.659958 AT        2           0,81            AT,CG
Rand_seq_1 859   920  4      49.729370  AGGC      1           0               AGGC
Rand_seq_1 1104  1167 3      71.850250  AGT       1           0               AGT
```

### 1.4 Cost and default parameters

chr21 1.2 Mb, one thread **[verified]**:

| Setting | Wall | Peak RSS | Bases covered | Estimated FDR (`--fdr`) |
|---|---|---|---|---|
| `-p 100 -i 10 -d 10` (ULTRA default) | 14.9 s | 837 MB | 60,924 | — |
| `-p 100 -i 3 -d 3` | 4.5 s | 328 MB | 60,774 | 3.4 % |
| `-p 100 -i 3 -d 3 -s 10` | — | — | 38,061 | 0.28 % |
| `-p 10` (`-i 10` == `-i 3`: identical output) | 0.42–0.7 s | 46–62 MB | 47,686 | 3.3 % |
| `-p 10 -s 10` | — | — | 29,419 | 0.24 % |

For comparison on the same chr21 query (lowcomplexity_research.md §2): DUST
masks 54,039 bp in 0.06 s, and tantan masks 71,661 bp in 0.09 s.

E. coli 4.6 Mb:
- `-p 10`: 10,434 bp covered, FDR 20 %, ~2 s per run.
- `-p 100 -i 3`: 25,345 bp covered, FDR 10 %, ~17 s per run, 336 MB.

On a sequence with few true repeats, the false fraction is high, but the
false bases themselves are few.

**[verified]** ULTRA bridges a 30-base N run inside a CA repeat (one
interval, 296–490). A 500-base N run splits it. Short IUPAC runs are
bridged.

**Recommended query-masking defaults:** `period 100, indels 3, min score
ULTRA's −100, min units 2, window auto (100 000)`. This is the README's
"faster run configuration" for period 100.
- Masking a few false bases costs little.
- `-s 10` is the stricter option. It halves coverage and brings the FDR to
  about 0.3 %.
- Period 10 is the cheap mode: ~0.5 s/Mb, about 50 MB per thread.

Cost:
- About 4 s/Mb of query and ~330 MB per worker thread. That is 70–250×
  DUST, which is acceptable next to a genome search and within the
  2 GB/thread budget.
- For many short queries it is per-base, so it scales the same way.

Excluded:
- `--tune` and `--fdr` shuffle with `std::random_device`, so they are
  non-deterministic. Leave them out (or later re-implement them with a
  seeded RNG).
- Split / consensus naming is not needed for masks.

### 1.5 Rust side and options

```rust
#[cfg(feature = "ultra")]
pub struct UltraMasker { params: UltraParams }          // shared, Copy
struct UltraHandle(*mut c_void);                        // one per worker thread, !Sync
impl Masker for UltraMasker {
    fn mask(&self, seq: &[u8]) -> Vec<Range<u32>> {
        ULTRA_TLS.with(|h| {                            // lazily ultra_new(&self.params)
            let ascii: Vec<u8> = seq.iter().map(|&b| b"ACGT"[..].get(b as usize).copied().unwrap_or(b'N')).collect();
            h.find(&ascii).into_iter().map(|r| r.start as u32..r.end as u32).collect()
        })                                              // overlaps are unioned by the composer
    }
}
```

Options (new, hyphenated):
- `-mask-algo ...,ultra`;
- `-ultra-period N` (100), `-ultra-indel N` (3; sets `-i` and `-d`),
  `-ultra-min-score F` (−100), `-ultra-window N` (auto);
- without the feature, `ultra` in `-mask-algo` is refused with "built
  without feature `ultra`".

**Oracle / gate:** `ultra -t 1 -p P -i I -d I -s S [--win_size W] q.fa` →
columns 2–3 → BED, compared with `-mask-out`.

**Effort:** shim 150 lines; build.rs and feature 40 lines; Rust wrapper and
options 150 lines; gate script. About 1 day.

**Risks:**
- ULTRA is under active change: `-s` was only fixed in 99418b9. Pin the
  commit and re-gate on bumps.
- Memory per thread is large at period ≥ 100.
- Output depends on the window size, so the window must stay fixed.
- The shim touches internals: `threads[0]`, `primaryThread` and
  `SequenceWindow` fields, which are public but not an API. A bump may
  need shim edits.
- Repeats bridge short N runs. That's fine for masking, but it differs
  from DUST.

---

### 1.6 Status (2026-11-10): done, parallel

- `src/mask/ultra.rs` + `vendor/ULTRA/ultra_shim.cpp`, feature `ultra`.
- **Parallel and deterministic** (user: "runs ultra with -t 1 on multiple
  chunks in parallel"): ULTRA's windows are independent DP problems
  (`RestartMatrix` per window); only the output join is order-dependent.
  `blastrs_ultra_window` analyses one window on the calling thread's handle
  (rayon, one handle per worker thread, ~310 MB each at `-p 100`);
  `blastrs_ultra_join` then joins the windows' repeats in window order as the
  single-threaded run does. Window geometry depends only on the window size
  and overlap. Records are also masked in parallel, written in input order.
- **Definition of the result:** `ultra -t 1 --disable_streaming_out` run on
  each record alone. Stock ULTRA's whole-file output depends on the other
  records in the file, in two ways (both found 2026-11-10 on a 6-record
  file with 5 kb windows, 7–9 boundary joins differ):
  1. streaming output: the flush timing of a buffer shared across records
     decides joins at window boundaries;
  2. even without streaming, `OutputRepeats` sorts all records' repeats with
     an unstable `std::sort` keyed on (sequence, start), so tie order, and
     with it joins, depends on the other records.
  Per-record results are the only definition that allows independent,
  parallel masking. On single-record inputs it equals plain `ultra -t 1`.
- **Speed** (chr21 2 Mb, `-p 100 -i 3`): 7.5 s at 1 thread (stock 7.3 s),
  2.3 s at 4, 1.65 s at 8. 3 Mb dense repeats: 11.5 → 2.3 s at 8.
  Scaling is bounded by the window count (20 on chr21) and their uneven cost.
- **Build fix:** the cc-built objects were 2× slower than plain `g++ -O3`
  because `-fPIC` allows symbol interposition, blocking inlining; build.rs
  now adds `-fno-semantic-interposition` for all vendored code.
- Gate: `mask_gate.py` ultra cases, reference per record, blast-rs at
  `-num_threads 1` and `8`: all identical (243/243 overall).

## 2. WindowMasker (Rust port)

### 2.1 How blastn uses it

**Options** (`NCBI/src/algo/blast/blastinput/blast_args.cpp:437-469`):
- `-window_masker_db FILE`:
  - `DiscoverStatType` is checked;
  - **only `obinary` and `binary` are accepted**; otherwise it fails with
    "Only optimized binary windowmasker stat files are supported".
    **[verified]** for an ascii file: exit 1.
- `-window_masker_taxid N` resolves to the file
  `<path>/<N>/wmasker.obinary` (`winmask_filter.cpp:73, 401-415`). The
  `<path>` comes from:
  1. `WindowMaskerPathInit` (not reachable from the command line);
  2. otherwise `[WINDOW_MASKER] WINDOW_MASKER_PATH` in `.ncbirc`, or the
     environment variable `WINDOW_MASKER_PATH`;
  3. otherwise the **current directory** (`s_FindPathToWM`, `:371-399`).

  **[verified]** All three resolve: the env path gives the same masks as
  `-window_masker_db`; with no env, an unset path fails with "could not
  open", and the CWD fallback works.
- Using more than one of `-filtering_db`, `-window_masker_taxid` and
  `-window_masker_db` is an error.

**Masker construction** (`winmask_filter.cpp:99-154`):
- `CSeqMasker(lstat, window_size=0, window_step=1, unit_step=1, textend=0,
  cutoff=0, max=0, min=0, set_max=0, set_min=0, merge_pass=false,
  trigger="mean", discontig=false, use_ba=true)`.
- Every zero means "take it from the counts file". There is no merge pass,
  no discontiguous pattern and no min trigger, so blastn needs only the
  simplest path of the algorithm.

**Per query** (`winmask_filter.cpp:279-313`):
- A `CSeqVector` is built over the query seqloc in `eCoding_Iupac`, plus
  strand. These are the original IUPAC letters: no DUST-style random N
  substitution, and lower case becomes upper case.
- `masker(psv)` returns `[start, end]` pairs, end inclusive.
- `s_BuildMaskedRanges` (`:156-205`):
  - offsets them by the seqloc start (so `-query_loc` masks only the
    sub-range);
  - adds a plus-frame and a minus-frame `CSeqLocInfo` for each pair.
- Then `query.SetMaskedRegions(mqr)`.

**Combination with DUST and lower case. Important: it replaces them.**
- `CBlastQuerySourceOM::x_CalculateMasks` runs, in order:
  1. DUST (combined with the user and lower-case masks);
  2. the repeat `-filtering_db`;
  3. WindowMasker

  (`NCBI/src/algo/blast/api/blast_objmgr_tools.cpp:175-226`).
- DUST merges: `Blast_FindDustFilterLoc` takes `queries.GetMasks(i)`,
  unions it with the dust intervals and sets the result
  (`dust_filter.cpp:165-185`).
- WindowMasker doesn't: `CBlastSearchQuery::SetMaskedRegions` "replaces
  any existing masked regions" (`include/algo/blast/api/sseqloc.hpp:221-229`).

**[verified]** On chr21 1.2 Mb with a chr21 counts file:
- `-dust no` and the default dust both give the same 7,185 intervals
  (165,700 bp). DUST alone gives 1,922 intervals.
- `-lcase_masking` together with `-window_masker_db` also gives exactly the
  WindowMasker set: a lower-cased 1 kb block, which `-lcase_masking` alone
  masks, is no longer masked.

So stock blastn with a WindowMasker database **silently drops DUST and
lower-case masking**. This is a wart candidate; see §2.5.

### 2.2 The algorithm blastn runs

`CSeqMasker::DoMask` is at `NCBI/src/algo/winmask/seq_masker.cpp:170-262`.
The merge pass at `:264-406` is unused by blastn.

**Counts and thresholds** (`seq_masker_istat_obinary.cpp:136-156`,
`seq_masker_istat_bin.cpp:120-143`):
- The file supplies `t_low`, `t_extend`, `t_threshold` and `t_high`.
  The `##pct:` count map is ignored, because blastn passes no `*_pct`.
- `use_min = (t_low+1)/2` and `use_max = t_high`.
- The score of a unit `u`, `at(u)` (`:219-227`):
  - first canonicalise: `u = min(u, revcomp(u))` (`seq_masker_util.cpp:54-65`);
  - `c = lookup(u)`;
  - return `use_min` if `c == 0 || c < t_low`; `use_max` if `c > t_high`;
    otherwise `c`. blastn never overrides `use_max`, so it equals `t_high`.

**Window** (`seq_masker_window.cpp:49-157`):
- Unit size `U` comes from the file: 1..16, 2-bit packed with A=0 C=1 G=2
  T=3.
- Window size `W = U + 4`; window step 1, unit step 1, so there are
  `W − U + 1 = 5` units per window.
- Any letter other than an upper-case A, C, G or T restarts the window just
  after it (`FillWindow` / `Advance`).
- If the sequence is shorter than `W` there is no window and no mask.

**Score:** the integer mean of the 5 unit scores, `sum / num`
(`seq_masker_score_mean.cpp:48-109`). The incremental update is exact, so a
port can recompute the score or keep a ring.

**Main loop.** With `s` = window score, `limit = t_extend`,
`cutoff = t_threshold`, `start/end/cend` = the current open interval:

```
if s < t_extend:      close the open interval if window.start > cend
                      (cache-boost skip, see below)
elif s < t_threshold: if an interval is open: close it if window.start > cend+1,
                      else cend = window.end      (extension zone)
else:                 if open and window.start > cend+1: emit, start = window.start
                      elif not open: start = window.start
                      cend = end = window.end
emit the open interval at the end
```

Output: `(start, end)` pairs, end inclusive. They are sorted and
non-overlapping.

**Cache boost** (`seq_masker_cache_boost.cpp:40-80`):
- In `obinary` there is an optional bit array `cba`: one bit per unit
  (`divisor` = 32 units per word, `seq_masker_istat_obinary.cpp:158-188`).
  A 0 bit means "count < t_extend".
- When `s < t_extend`, the loop skips ahead while every unit (or only the
  new last unit, on step 1) has a 0 bit.
- This is only an optimisation. **[verified]** ascii, binary, oascii and
  obinary versions of the same counts give byte-identical intervals (E. coli
  and chr21).
- The port can omit it at first and add it behind the gate.

### 2.3 Counts file formats

**Format discovery** (`seq_masker_istat_factory.cpp:61-196`):
- **Binary header:** the first word `== 3` means a v3 binary header; then
  comes a length, then NUL-separated metadata strings (skip = 8 + len). A
  first word `< 3` means old binary.
- **Text header:** leading `##` lines.
- **The first data word after the header** decides the type:
  - `0` → binary;
  - `1` or `2` → obinary (`1` = no bit array);
  - `0x41414141` ("AAAA") → oascii;
  - anything else → ascii.

| Format | Reader | Layout | blastn |
|---|---|---|---|
| obinary | `seq_masker_istat_obinary.cpp:70-212` + `seq_masker_uset_hash.cpp:73-111` | Words (native little-endian u32): ver(1/2), U, M, k, roff, bc, t_low, t_extend, t_thres, t_high, [divisor, cba[4^U/32]], ht[2^k], then vt[M] (u16). Lookup: `hash_code(u,k,roff)` (`seq_masker_util.hpp:81-87`) gives the key and an 8-bit check; `coll = ht[key] & (2^bc − 1)`. If coll = 1, compare `ht>>24` with the check and return `(ht>>bc)&0xFFF`. If coll > 1, scan `vt[ht>>bc ..][..coll]` for `(v>>9) == check` and return `v & 0x1FF` | accepted |
| binary | `seq_masker_istat_bin.cpp:56-144` + `seq_masker_uset_array.cpp:64-82` | Header word 0, U, then sorted (unit, count) u32 pairs, then the 4 thresholds as a trailer. Lookup by binary search | accepted |
| ascii | `seq_masker_istat_ascii.cpp` (168 non-comment lines) + `uset_simple` | `##` metadata; a `U` line; `unit count` hex/decimal lines; `>t_low N` … trailer | refused by blastn |
| oascii | `seq_masker_istat_oascii.cpp` (181) | A text dump of the obinary tables | refused by blastn |

**[verified]** Sizes and contents:
- chr21 counts file sizes: ascii 109 KB, binary 90 KB, oascii 306 KB,
  obinary 567 KB.
- Unit sizes: 9 for chr21 and 10 for E. coli.
- chr21 thresholds: t_low 24, t_extend 63, t_threshold 82, t_high 126.

### 2.4 Port plan

All of it is public-domain NCBI code. The Rust goes in `src/mask/winmask/`
(one module, `Masker` impl).

| # | Step | C++ (non-comment lines) | Rust est. |
|---|---|---|---|
| 1 | `util`: `revcomp(u, U)`, `hash_code(u, k, roff)` | `seq_masker_util.{hpp,cpp}` 44 | 30 |
| 2 | Format discovery and metadata skip (binary v3 / `##` lines) | `seq_masker_istat_factory.cpp` 330 (most of it is pct handling and error plumbing) | 80 |
| 3 | `obinary` reader + hash lookup + `at()` thresholds | `istat_obinary` 197 + `uset_hash` 106 + `istat.hpp` 168 (accessors) | 150 |
| 4 | `binary` reader + sorted-array lookup | `istat_bin` 131 + `uset_array` 81 | 60 |
| 5 | Window + mean score + `DoMask` main loop (no merge pass, no discontig, mean trigger) | `seq_masker_window` 145 + `score_mean` 76 + `DoMask` ~90 of `seq_masker.cpp` 539 | 150 |
| 6 | blastn wiring: `-window_masker_db` / `-window_masker_taxid` resolution (env, `.ncbirc`, CWD), type check, exclusivity with `-filtering_db`, `-query_loc` offset, inclusive → half-open, combination rule (§2.5). Remove the two options from `NOT_PORTED_EARLY` (`src/blastn/frontend.rs:181-182`) | `winmask_filter.cpp` 483 (≈120 relevant) | 120 |
| 7 | Gate script (`tests/blastn/wm_gate.sh`) | — | 80 (shell) |
| 8 | Optional: cache boost (speed only) | `cache_boost` 62 | 40 |
| 9 | Optional, superset: ascii / oascii readers (stock blastn refuses them; the `windowmasker` app accepts them) | `istat_ascii` 168 + `istat_oascii` 181 + `uset_simple` 77 | 150 |

**Core total: ~600 Rust lines for steps 1–7, about 2–3 days.**

Masking cost is negligible:
- **[verified]** `windowmasker` masks chr21 1.2 Mb in 0.03 s and E. coli in
  0.10 s with obinary;
- loading an ascii file costs ~0.4 s.

Sketch:

```rust
pub struct WmStats {                 // loaded once, Arc-shared, read-only
    unit: u8, t_low: u32, t_extend: u32, t_thres: u32, t_high: u32,
    use_min: u32, use_max: u32,
    table: WmTable,                  // Hash { k, roff, bc, ht: Vec<u32>, vt: Vec<u16> } | Sorted(Vec<(u32,u32)>)
    cba: Option<Vec<u32>>,
}
impl WmStats { pub fn open(p: &Path) -> Result<Self>; fn score(&self, unit: u32) -> u32; }
pub struct WindowMasker { stats: Arc<WmStats>, window: u8 /* unit+4 */ }
impl Masker for WindowMasker { fn mask(&self, seq: &[u8]) -> Vec<Range<u32>> }  // blastna 0..3 = ACGT, rest = break
```

The masker is pure per sequence and holds no RNG, so the output is
thread-independent by construction.

**Oracle and gate:**
1. Make counts with the stock tools:
   `windowmasker -mk_counts -in G.fa -out G.ascii`, then
   `windowmasker -convert -in G.ascii -sformat obinary|binary -out G.<fmt>`.
2. Reference masks, two equivalent ways:
   - **(a)** `windowmasker -ustat G.obinary -in Q.fa -outfmt interval`
     (lines `s - e`, inclusive);
   - **(b)** `blastn -query Q.fa -subject tiny.fa -window_masker_db
     G.obinary -outfmt 11`, with masks extracted from the archive
     (`/tmp/claude-1000/mask_scope/wm/asnmask.py`).

**[verified]**
- (a) == (b) byte for byte on chr21 (7,185 intervals).
- (a) and (b) agree as interval sets on gator_200k, reads_long, viral_q,
  adversarial, sars2 and E. coli (328 / 40 / 74 / 13 / 47 / 4,343
  intervals).
- The `windowmasker` app exits 3 on adversarial's empty records, but only
  after writing every mask.

Gate matrix:
- {chr21, E. coli} counts × {obinary, binary} × all corpus queries;
- plus synthetic queries with N runs, IUPAC codes, queries shorter than
  U+4, and a run of exactly U+4 bases.

Use (b) for the combination rule and for `-query_loc`.

Real-size counts (unit 15) would come from NCBI's pre-built
`wmasker.obinary` per taxid. These are not downloaded yet; get one for
human for a final gate.

**Later: porting `windowmasker -mk_counts`.**

What it does:
- `win_mask_gen_counts.cpp` (514 non-comment lines).
- Unit size: `U = 1 + max{N ≤ 15 : genome_size >> 2N ≥ 5}` (`:270-276`).
- Counting proceeds by prefix passes under `-mem` (`:280-300`).
- The percentile thresholds use `th = "90,99,99.5,99.8"` for t_low,
  t_extend, t_threshold and t_high (`win_mask_config.cpp:353`,
  `win_mask_gen_counts.cpp:300-360`).

What a port involves:
- the writers: `ostat` 216, `ostat_ascii` 114, `ostat_bin` 76, `ostat_opt`
  287 (hash-parameter search for k, roff and bc), `ostat_opt_bin` 91,
  `ostat_opt_ascii` 67;
- `win_mask_counts_converter` 146;
- `win_mask_dup_table` 323 (for `-checkdup`).

Size: about 1,800 C++ lines, roughly 900 Rust lines, about 4–6 days. Gate
first on the ascii counts (deterministic text), then on byte-identical
obinary.

`makeblastdb -mask_data` with WindowMasker masks (algorithm id 30) is a
separate, later item.

### 2.5 Combination rule: decision needed

There are two ways to treat stock BLAST's replacement behaviour (§2.1).

**Option A:** treat it as BLAST parity and reproduce it always.

**Option B (recommended):** treat it as a **wart**.
- By default, take the union of the WindowMasker masks with DUST, the
  `-mask-algo` maskers and lower case, like every other masker in
  blast-rs.
- `-warts-and-all` reproduces the replacement exactly.
- Register it in decisions.md.

The case for B: `-dust` stays at its default `yes` and `-lcase_masking` is
explicitly requested, yet both are dropped. That is wrong output, not a
documented mode.

**Options:**
- BLAST's own `-window_masker_db FILE` and `-window_masker_taxid N`, with
  stock semantics for the lookup path and the accepted types.
- Optionally, as a superset: ascii and oascii files are accepted, with a
  note saying stock blastn refuses them.
- In `-mask-algo`, the name `windowmasker` is implied whenever one of the
  two options is given. Listing it without a counts file is an error.

**Risks:**
- Native-endian files: NCBI files are little-endian, so read them as
  little-endian.
- `obinary` v1 (no bit array) vs v2.
- Unit 16 masks: `unit_mask = 0xFFFFFFFF`, and the window size must fit in
  a `Uint1`.
- The bit-array skip must not change results. It hasn't in any test, but
  gate it.
- `-query_loc` and minus-strand queries: the masker sees the plus strand
  of the sub-range.
- The replacement wart: §2.5.

### 2.6 Status: port done (2026-11-10, branch `winmask`)

Code:
- `src/mask/winmask.rs`: `WmStats` (all four counts formats: obinary v1/v2,
  binary, ascii, oascii; v3 binary headers, header-less files, `##` text
  metadata; blastn's thresholds) and `WindowMasker` (`DoMask` with blastn's
  settings). `taxid_to_db` (env `WINDOW_MASKER_PATH`, `.ncbirc`
  `[WINDOW_MASKER]`, cwd). The cache-boost bit array is skipped, not used:
  every window it skips scores below `t_extend`, so the interval logic is
  unchanged (gated: v1 and divisor-0 files give the same masks).
- API: `WindowMasker::load(path)`, `mask(seq) -> Vec<Range<u32>>` (upper-case
  IUPAC, U as T), `mask_query(seq, loc)` (plus strand of the range; the
  corrected behaviour), `mask_query_blast(seq, loc, minus_only)` (blastn
  exactly, wart below), `stats().format().blastn_accepts()` +
  `BLASTN_FORMAT_REFUSAL` for blastn's type check.
- `src/bin/winmaskcheck.rs`, `tests/blastn/winmask_gate.py`.

Gate: **193/193 identical** (~8 s at 4 jobs): `windowmasker -ustat
-outfmt interval` over 25 counts files (4 genomes × 4 formats, unit sizes
1, 2, 3, 4, 6, 9/10, 12, metadata, header-less, v1, no bit array) × chr21
2 Mb, 40 chr21 contigs, Salmonella 500 kb, P. aeruginosa 300 kb, 60 chr21
pieces with N/IUPAC/lower case/U, 120 short records; `blastn
-window_masker_db -outfmt 11` with `-query_loc`, `-strand`, default DUST
and `-lcase_masking`; refusal of ascii/oascii; `-window_masker_taxid` via
env and cwd. ~118 k intervals compared.

Speed: same as stock `windowmasker` (chr21 2 Mb 0.06 s, 6.3 Mb genome
0.21 s, incl. FASTA reading); blastn's whole run is 0.38 / 0.95 s.

**New BLAST defect found [verified] (wart candidate, not yet decided):**
with `-strand minus` the query Seq-loc is on the minus strand, so the
`CSeqVector` (`eNa_strand_plus` relative to the loc) yields the reverse
complement of the range, but `s_BuildMaskedRanges` adds the positions to
the range start without flipping them. The masks land mirrored inside the
range: on 40 chr21 contigs every query differs from the plus-strand masks.
`mask_query_blast(.., true)` reproduces it (gate: contigs and syn, with and
without `-query_loc`); `mask_query` gives the plus-strand masks, which is
what `-strand plus/both` use (WindowMasker's masks are meant to be
strand-independent; DUST, by contrast, flips its minus-strand intervals back).

**Second wart candidate [verified], not decided:** the replacement (§2.5)
happens even when WindowMasker finds nothing. `query.SetMaskedRegions(mqr)`
is called with an empty list, so the query ends up with no masks at all: the
DUST masks of a CA-repeat query (`-dust "4 16 1"`: 2 intervals, 4–12 and
18–102) vanish with a Salmonella counts file that masks nothing. It is a
case of the already-registered replacement wart; the register entry should
say that it covers the empty result too (decision for the user).

Open:
- front-end wiring (`-window_masker_db`/`-taxid`, exclusivity with
  `-filtering_db`, type check, NOT_PORTED_EARLY), composition with the other
  maskers (union; replacement and the minus mirror under `-warts-and-all`);
- query splitting: whether chunks re-run WindowMasker (`x_CalculateMasks`
  per chunk, as for DUST) is unverified;
- unit 16 counts (`unit_mask = 0xFFFFFFFF`) and NCBI's pre-built
  `wmasker.obinary` (human, unit 15) not gated (files of 128–512 MB);
- `windowmasker -mk_counts` port (§2.4, later).

---

## 3. Summary

| | ULTRA | WindowMasker |
|---|---|---|
| Route | FFI shim (`cc`, C++11), optional feature `ultra` | Rust port of NCBI code (public domain) |
| Exactness target | `ultra -t 1` with the same `-p -i -d -s --win_size` (shim matches it **[verified]**) | stock `blastn -window_masker_db … -outfmt 11` == `windowmasker -ustat -outfmt interval` **[verified]** |
| Thread independence | one single-threaded handle per query; ULTRA's own `-t` > 1 is non-deterministic **[verified]** | pure function of (counts, sequence) |
| Cost per Mb | ~4 s and 330 MB/thread (`-p 100 -i 3`); ~0.5 s and 50 MB (`-p 10`) | ~0.03 s; the counts file is loaded once |
| Effort | ~1 day | ~2–3 days core (+1–2 days for the extras); mk_counts later, ~4–6 days |
| Options | `-mask-algo …,ultra`, `-ultra-period`, `-ultra-indel`, `-ultra-min-score`, `-ultra-window` | `-window_masker_db`, `-window_masker_taxid` (BLAST names) |
| Open decision | defaults (§1.4) | union vs replace (§2.5) |
