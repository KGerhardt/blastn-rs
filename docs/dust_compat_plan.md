# DUST: SDUST core + NCBI compatibility layer — implementation plan

Plan, 2026-11-09. Goal: query DUST in blast-rs whose default output is
identical to blastn 2.17's (`Blast_FindDustFilterLoc` → `CSymDustMasker`),
built as one SDUST-derived core plus thin layers (NCBI, SDUST mode).
Prerequisite reading: lowcomplexity_research.md §1, query_layer.md §3, §5.

Experiments: `/tmp/claude-1000/dust_research/` (single-threaded or ≤ 4
jobs, `nice`). **That directory was lost (2026-11-10, /tmp cleared);
`ncbidust.c` and the generators must be rebuilt under `tests/blastn/dust/`
if needed. The gate uses `blastn -outfmt 11` directly.** Key files were:
- `ncbidust.c`: a line-for-line C port of `symdust.cpp` with `CRandom`,
  `-q` (query_loc), `-m` (minus strand), `-F` (merge fix, §5).
- `layered.c`: lh3/sdust `sdust.c` lines 1–127 **verbatim** (included as
  `sdust_core_verbatim.inc`), a per-pass driver and the NCBI layer of §3,
  with ablation flags `-r 0` (no restarts), `-f 0` (sdust's own flush),
  `-s 0` (sdust's save timing).
- `cmp.py` (port vs `blastn -outfmt 11`), `cmp2.sh` (port vs layered, raw
  interval lists), `gen.py`, `fuzz.py`, `chunkpick.py`, `ucmp.py`.

Sources: BLAST = `~/rmfast-work/ref/blastsrc_full/ncbi-blast-2.17.0+-src/c++/`
(`util/random_gen.*` only in `~/rmfast-work/build/rmblast-instr/c++/`);
sdust = `~/rmfast-work/ref/maskers/sdust/sdust.c` (lh3/sdust @89c42cb).

## 0. Results in one paragraph

- The layered design works and is **exact**. sdust's core functions are
  used verbatim (`shift_window`, `save_masked_regions`, `find_perfect`,
  sdust.c:65–127). The NCBI layer adds three things: the base supplier,
  the pass driver and the linker merge. The core changes in one place: the
  flush start at the end of a pass (sdust.c:152).
- **[verified]** The C port matches `blastn -outfmt 11` on 156
  fixture × parameter runs and in the targeted runs below:
  - parameter sweep: level 2–64, window 8–64, linker 1–32, plus
    out-of-range values;
  - N and IUPAC codes, long and short N runs, homopolymers, sequences of
    1–80 bp, leading N;
  - `-query_loc`, `-strand minus`, lower case, chr21 1.2 Mb;
  - 3000-record fuzz files.
- **[verified]** The layered version gives byte-identical raw interval
  lists to the port:
  - 30 fixture × parameter runs;
  - 72 fuzz × parameter runs (18,000 sequences, 12 parameter sets);
  - chr21, E. coli, gator 200 kb and long reads.
- Surprises:
  1. `-strand minus`: DUST runs on the **reverse complement** (§4.3).
  2. The restart passes don't make NCBI mask more at sequence ends:
     - the back-only merge swallows almost everything they find (§5);
     - the low-level sdust ≠ dustmasker differences at sequence ends
       (lowcomplexity_research.md §1.2 item 2, §4) come from **sdust's own
       flush bug** (sdust.c:152), not from restart passes. That doc
       should be corrected.
  3. Restart passes change the output only through (a) new N draws on the
     re-read bases and (b) homopolymer runs ≥ window (§2).
  4. Query splitting re-runs DUST per chunk with a fresh `CRandom`. It
     changes the search **[verified]** (§4.4).

## 1. symdust vs sdust, variable by variable

| Aspect | symdust (`symdust.cpp`) | sdust (`sdust.c`) | Equivalent? Where it lives in the layered design |
|---|---|---|---|
| Base → 2 bits | converter `symdust.hpp` `CIupac2Ncbi2na_converter`: C1 G2 T3, **N → `CRandom::GetRand()&3`**, everything else → 0 | `seq_nt4_table`: non-ACGT = 4 = break (sdust.c:141–155) | **Layer (pre-processing, lazy).** The core sees only 2-bit codes, so sdust's N path is never reached |
| Window | `triplet_list_` deque, `max_size_ = window-2` (symdust.cpp:43,76) | `kdq` with `W-SD_WLEN+1 = W-2` (sdust.c:68) | identical |
| Suffix `L` | absolute index of the suffix start; length `stop_-L` | suffix length `L` | identical semantics |
| Suffix shrink | `c_v[t] > low_k_`, `low_k_ = level/5` (cpp:99, 175) | `cv[t]*10 > T<<1` (sdust.c:78) | identical for integers: `c > T/5 ⟺ c > ⌊T/5⌋` |
| Processing test | `needs_processing`: `10*r_w > thresholds_[stop_-L]` with `thr[0]=1`, `thr[i]=i·level` (hpp; cpp:177–181) | `rw*10 > L*T` (sdust.c:148) | identical (`r_w` is an integer, so `>1` and `>0` agree) |
| Candidate test in `find_perfect` | `cnt>0 && score*10 > thr[count]` (cpp:140) | `new_r*10 > T*new_l`, no `cnt>0` (sdust.c:111) | identical: a `cnt==0` candidate never beats the running max ratio, and the first one can't pass (suffix counts ≤ low_k) |
| Insertion / tie rule | `score*max_len >= max_score*count`; scan P while `pos <= first` (cpp:144–163) | same with `j` loop (sdust.c:112–124) | identical |
| Single-triplet window (`num_diff ≤ 1`) | `shift_high` (cpp:52–70); `P.clear()` + whole window (cpp:110–113); inner loop; **pass ends** at the first different triplet (`done`, cpp:255–267) | no special case | the in-pass union is identical (**[verified]** by the layered = port result). The pass end is a **layer** rule (§2) |
| Save timing | `save(w.start())` **before** the shift, old window start (cpp:245,257) | `save(start)` with the **new** window start (sdust.c:145–146) | no effect **[verified]**: layered `-s 0` = port on all fuzz and fixtures |
| End-of-pass flush | `wstart = w.start()`, then `++` (cpp:271–278) | `start = max(l-W+1,0)+(i+1-l)` = window start **+2** at end of input (sdust.c:152) | **different, and the one core hook.** sdust's start pops non-back perfect intervals without saving them. `-f 0` gives 2–12 diff lines per fuzz file **[verified]**. This is the old "sdust ≠ dustmasker at low levels" r82 case (`4937–4999` vs `4937–4944, 4982–4986`): layered with only `-f 0` reproduces sdust exactly, and with `-r 0 -f 0 -s 0` equals stock sdust byte for byte on `oldsyn.fa` **[verified]** |
| Merge into result | `res.back().second + linker >= b.first` → extend `.second` only (cpp:194–200) | `p->start <= f` with exclusive `f` (sdust.c:95) = the linker-1 rule | **Layer (post-processing).** Re-merging sdust's per-pass output with the linker rule equals symdust's merge, because within a pass saves come in non-decreasing `first` order |
| Restart | outer `while(stop > 2+start)` with `start += w.start()` (cpp:229, 280–281) | none | **Layer:** call the core again on a fresh slice (§2) |
| Coordinates | inclusive base coords (`perfect(start_, stop_+1)`) | `finish` exclusive | the layer converts |

So the core needs these interface hooks, and no others:
1. Input is a slice of 2-bit codes, with fresh state per call (sdust_core
   already resets per call).
2. The flush start comes from the caller (`flush_start = window start at
   pass end`). Use the symdust rule in the SDUST mode as well, because
   sdust's own rule loses intervals (see §6).
3. Output is the raw saved intervals in save order.

## 2. Restart passes: trigger and reproduction [verified]

`operator()` (symdust.cpp:229–282) runs passes until one ends with
`w.start() == 0`. Each pass starts with an empty window, an empty P, and
re-converts every base it reads (`*it` once per position per pass, in
order; c1 then c2 first, cpp:237–238).

A pass ends in one of two ways:
- **End of range:** `it > stop`. Then
  `w.start() = max(0, n - W)`, where `n` is the number of bases read in
  the pass.
- **`done`:** the window was full and held one triplet (num_diff ≤ 1,
  which means the last W converted codes are equal: a homopolymer of ≥ W
  bases *after conversion*), and a different code arrives.
  - That breaking base is converted (and draws, if it is N) but gets no
    `find_perfect`.
  - `w.start() = n - W + 1`, with `n` the bases fed to the core, the
    breaking base excluded.

Layer algorithm (this is `layered.c: ncbi_layer`, verified identical):
```
rng = CRandom::default()        // per query, per DUST call (see §4)
start = 0; stop = len-1; res = []
while stop > start + 2:
    codes = [conv(seq[start]), conv(seq[start+1])]     // c1 draws first
    run, homofull, done = ...
    for i in start+2 ..= stop:
        c = conv(seq[i])                               // lazy: draw only when read
        if homofull && c != codes.last: done = true; break   // drawn, not fed
        codes.push(c); run = c==prev ? run+1 : 1
        if run >= W: homofull = true
    ws = done ? n-W+1 : max(0, n-W)
    raw = core.pass(codes, flush_start = ws)            // fresh state
    for (a,b) in raw: merge_back_only(res, a+start, b+start, linker)
    if ws > 0: start += ws else break
```

What restarts actually change **[verified by `-r 0` ablation]**:
- **No change** on N-free input whose homopolymers are shorter than W
  (fzH*, syn, oldsyn: 0 diffs at 12 parameter sets). The end-of-sequence
  pass still runs, but every interval it saves starts inside the last
  result, and the back-only merge (§5) swallows it.
- **Changes** happen through two mechanisms:
  - homopolymer runs ≥ W (`homo.fa`: 4–11 lines per parameter set);
  - fresh N draws on re-read bases (synN, longN: up to 26 lines), and
    that includes runs of non-N IUPAC codes, which convert to A
    homopolymers;
  - examples: `short.fa` all-A, the end windows with trailing N.

Even so, the layer must always run the passes: they cost only O(W) per
pass and they keep the RNG stream aligned.

## 3. Layer API sketch (Rust)

```rust
// src/mask/dust.rs   (one engine: both modes share DustCore)
pub struct DustCore { level: u32, window: u32 }      // already clamped

impl DustCore {
    /// One pass of sdust's algorithm over 2-bit codes (0..=3), fresh state.
    /// Pushes inclusive (first, last) intervals, relative to `codes`, in save
    /// order; the final flush starts at `flush_start` (symdust's rule).
    pub fn pass(&self, codes: &[u8], flush_start: u32, out: &mut Vec<(u32, u32)>);
}

/// CSymDustMasker as blastn calls it.
pub struct NcbiDust { core: DustCore, linker: u32, merge: DustMerge }
pub enum DustMerge { BackOnly /* BLAST */, Union /* candidate wart fix, §5 */ }

impl NcbiDust {
    /// Clamping as in symdust.cpp:172-175: level ∉ 2..=64 → 20,
    /// window ∉ 8..=64 → 64, linker ∉ 1..=32 → 1. Silent.
    pub fn new(level: i32, window: i32, linker: i32, merge: DustMerge) -> Self;
    /// `seq` in blastna (A0 C1 G2 T3, N 14, other codes → 0). A fresh
    /// CRandom::default_state() per call. Half-open ranges, sorted.
    pub fn mask(&self, seq: &[u8]) -> Vec<std::ops::Range<u32>>;
}

/// Non-BLAST mode: non-ACGT splits the input; each ACGT run is a fresh core
/// call (this is pydustmasker's N reset, so sdust's N bug can't occur).
pub struct SDust { core: DustCore }
impl SDust { pub fn mask(&self, seq: &[u8]) -> Vec<std::ops::Range<u32>>; }

/// blastn driver (query layer): what DUST sees and how masks combine.
pub fn dust_query(full: &[u8], loc: Range<u32>, strand: QueryStrand,
                  d: &NcbiDust) -> Vec<Range<u32>>;   // full-query coords
```
- `CRandom` moves out of `makeblastdb.rs` into a shared module with two
  constructors: `seeded(seed)` (the existing one, which keeps the 330
  warm-up draws) and `default_state()` (`Reset()`: `sm_State`, `rj = 12`,
  `rk = 32`, no warm-up; random_gen.cpp:234–264).
- DUST draws `GetRand() = x_GetRand32Bits() >> 1` (random_gen.hpp:217–241),
  then `& 3`.

## 4. What blastn feeds DUST

### 4.1 Bases [verified]
- `Blast_FindDustFilterLoc(CBlastQueryVector&)` (dust_filter.cpp:166–187)
  builds a `CSeqVector` of the query Seq-loc in `eCoding_Iupac`, so input
  is upper case: lower case is ignored by DUST (`synNlc.fa` = `synN.fa`).
- `>?N` gap lines read as N; `-`, `*`, `X` and digits are dropped by the
  reader (query_layer.md §1). So in blastna only codes 0–14 reach DUST:
  - 1, 2, 3 map to themselves;
  - 14 (N) draws;
  - everything else maps to 0.
- **Draw order:** c1 draws before c2 **[verified]**. A c2-first variant
  differs from blastn on `nstart.fa` (level 4) and `fzN1.fa` (level 12);
  the c1-first port matches blastn on both.
- **RNG lifetime:** a fresh `CSymDustMasker`, and so a fresh `CRandom`
  in `Reset()` state, per query per call (dust_filter.cpp:99)
  **[verified]**. Multi-query N fuzz files (3000 records) match only
  with a per-query reset. The state continues across restart passes
  within one call.

### 4.2 `-query_loc` [verified]
- DUST runs on the sub-range as its own sequence: RNG reset, passes
  relative to `from`.
- `s_CreateSeqLocMapper` (dust_filter.cpp:74–90, 117–119) maps the
  results back by `+from`.
- Matched for `101-2500`, `37-900`, `1-60` at three parameter sets on
  synN, longN and homo.

### 4.3 Strand [verified]
- `-strand minus`: the query Seq-loc carries the minus strand, so the
  `CSeqVector` yields the **reverse complement** of the range. DUST runs
  on that (RNG and passes run in revcomp order) and the mapper flips the
  intervals back: `[a,b] → [len-1-b, len-1-a]`.
- Without this, 101 of 150 synN records differ; with it, 0 (also with
  `-query_loc`).
- `-strand plus` and `both` run on the plus strand.
- Complementing an ambiguity code other than N yields another non-N code,
  which converts to 0, so `BLASTNA_COMPLEMENT` (query.rs:10) is enough.
- For chunks, the strand is `BlastSetup_GetStrand(...)` from the query
  (split_query_cxx.cpp:265–268), so the same rule applies per chunk
  (source).

### 4.4 Query splitting [verified, one case]
- Each chunk's `CBlastQueryVector` computes its masks again
  (`MakeLocalQueryData` → `CBlastQuerySourceOM::x_CalculateMasks`,
  blast_objmgr_tools.cpp:175–200).
- DUST runs on the chunk interval with a fresh `CRandom`. The result is
  unioned with the restricted full masks (split_query_cxx.cpp:278–284).
- **Proof:**
  - query `pick_3.fa` (longN record 3, 2299 bp), `-dust "12 64 1"`,
    `CHUNK_SIZE=1150`, so chunks `[0,1200)` and `[1100,2299)`;
  - the port predicts chunk 1 alone masks `1298–1349` (N draws differ);
  - with `-soft_masking false` and the query as `-subject`, the
    self-alignment `1299–1347` is present without splitting and **absent
    with `CHUNK_SIZE=1150`**.
- On N-free, homopolymer-free input no chunk-only masks were found
  (syn.fa, levels 2–20). With N, 15–19 of 150 synN records gain
  chunk-only masks.
- Untested: `-query_loc` combined with splitting. The restriction
  interval lacks `loc_from` (query_layer.md §5); the DUST interval
  presumably includes it.

### 4.5 Combining masks (dust_filter.cpp:92–144)
1. If DUST finds nothing, nothing changes, and lower case isn't re-merged
   (cpp:104).
2. Otherwise, union with the lower-case mask using
   `fStrand_Ignore|fMerge_All|fSort`, which merges overlapping **and
   abutting** intervals.
3. A whole-query result becomes `[0, len-1]`.
4. `PackedSeqLocToMaskedQueryRegions` puts it on both frames (query_layer
   §3 pipeline from step 2 on).
- ~~`-outfmt 11` omits a whole-query mask.~~ Wrong: it lists them
  (all-A records of 16–40 bp show `from 0, to len-1`; checked 2026-11-10).

## 5. Parameters, defaults, output; the merge wart candidate

- **`-dust`:** `yes`, `no`, or `"level window linker"` (frontend.rs:314).
  - Clamping happens silently in the constructor
    (symdust.cpp:172–175) **[verified]**: `1 64 1`, `65 64 1`, `20 7 1`,
    `20 65 1`, `20 64 0` and `20 64 33` all equal the defaults in effect.
  - Values < 0: the frontend parses digits only, so this needs no work.
- **Defaults per task (digest `O` line) [verified]:**
  - blastn, megablast, dc-megablast and rmblastn: `20 64 1`;
  - blastn-short: off (`query.dust=-`).
  - Side note: the same digest prints `query.mask_at_hash=1` for
    blastn-short with `-subject`, while frontend.rs sets false. Recheck
    it under M2.
- **Output:** sorted, disjoint, half-open ranges in full-query
  coordinates, plus-strand based. The list goes into the union of §4.5,
  then onto both strands.
- **Candidate wart: back-only merge (symdust.cpp:197–198).**
  - When a saved interval starts *before* `res.back().first`, only
    `.second` is extended, so `[b.first, back.first)` is dropped.
  - Within a pass this never happens **[verified]**:
    `-F` makes no difference with `-r 0`.
  - It happens only on restart passes. In practice, the end-of-sequence
    pass loses the leading part of what it found. Example (syn r60,
    default): BLAST gives `2845–2966, 2968–2992`; a proper union gives
    `2845–2992`.
  - **[verified] frequency:** at `20 64 1`, 2 of 200 syn records (3 kb)
    lose 23 bases in total, and 189 of 3000 fuzz records (short
    sequences) lose 1484. At level 12: 12 of 200 lose 210. It never
    happens at linker 32.
  - It is a real loss of found perfect intervals, so it qualifies as a
    `-warts-and-all` candidate (`DustMerge::BackOnly`).
  - But correcting it changes default masks, and so seeds and hits, versus
    BLAST, in roughly 1% of 3 kb queries. **Decided (user, 2026-11-10):
    corrected by default (`Union`), `BackOnly` under `-warts-and-all`;
    registered in decisions.md. The rest of this item is the original
    analysis.**
    `BackOnly` under `-warts-and-all`; registered in decisions.md.**
    user accepts default ≠ BLAST here. Otherwise keep `BackOnly` as the
    default and offer `Union` as an opt-in.
  - Either way the layer supports both modes with one enum.
- Not warts:
  - minus-strand DUST: deliberate, because it is the searched strand;
  - random N draws: they affect `approx`/segments, so they must be
    reproduced exactly.

## 6. Layered vs straight port: recommendation

- **Recommendation:** implement the layered design (`DustCore` +
  `NcbiDust` + `SDust`), and keep the C port as a test oracle, not as a
  fallback in `src/`.
- **Exactness:** both are exact **[verified]**. The layer needs no
  in-loop hooks, only:
  - a codes slice;
  - a caller-supplied flush start;
  - raw output.
- **Size:**
  - the core is ~110 lines of Rust (sdust's three functions plus the pass
    loop);
  - the NCBI layer is ~60 (RNG supplier, homopolymer pass detection,
    merge);
  - the SDUST layer is ~15;
  - a straight port is ~250 lines and serves NCBI only. A separate SDUST
    mode would then be a second engine, which the one-engine rule
    forbids.
- **Safety:** the risk sits in the layer's pass-end rule (homopolymer
  detection, `ws` formulas, lazy draws). Those rules are explicit,
  unit-testable and fully differential-tested against the C port. The
  port's `std::list`/deque subtleties (`perfect_iter` after insert,
  `P.clear()` in `shift_window`) don't exist in the layered code.
- **Flexibility:** SDUST mode = the same core on ACGT runs.
  - This fixes sdust's N bug by construction, and also fixes sdust's
    flush bug (sdust.c:152).
  - So the SDUST mode will differ from stock sdust/minimap2 at run ends.
  - If the user wants byte-equality with minimap2's sdust instead, make
    the flush rule a `DustCore` parameter. That is a one-line difference
    and should be decided up front.
- **Fallback:** if a future BLAST release changes symdust, port it
  directly. `ncbidust.c` is already that port.

## 7. Implementation order

**Status (2026-11-10):** steps 1–3 and the DUST part of step 4 are done:
`src/crandom.rs`, `src/mask/dust.rs` (`DustCore`, `NcbiDust`, `DustMerge`,
`SDust`, `dust_query`), the `dustcheck` bin and `tests/blastn/dust_gate.py`.
The gate runs blastn `-outfmt 11` directly (the C port was lost with /tmp):
**337/337 cases identical** under `-warts-and-all` (7 fixture classes ×
38 parameter sets incl. out-of-range ones, `-query_loc`, `-strand
plus/minus/both`, minus + `-query_loc`, blastn-short `-dust yes`), ~2.3 min
at 4 jobs. The default (`Union`) only adds bases (6645 over 710
query-cases, almost all short/fuzz records); 0 on chr21 2 Mb, 400 chr21
contigs and the 6.3 Mb P. aeruginosa genome, which are also identical.
Speed: 6.3 Mb in 0.11 s including FASTA reading. Remaining: the
lower-case union and query-layer hook (steps 4–5), chunk re-DUST (6),
`-mask-algo sdust` CLI (7; `SDust` itself exists, not yet gated).

1. **`CRandom`** to a shared module, plus `default_state()`. Unit test:
   the first 8 values of `GetRand()&3` from the C port.
2. **`DustCore::pass`** (sdust.c:65–127 + driver; inclusive output;
   flush start parameter). Unit tests:
   - fixed sequences from `homo.fa`/`syn.fa`;
   - with the sdust flush rule (test-only), equal to stock sdust on
     `oldsyn.fa`.
3. **`NcbiDust::mask`** (§2 algorithm, clamping, `DustMerge`).
   Differential test against the C port on fuzz files (fzN*, fzH*: 3000
   records each, 12 parameter sets) and the corpus.
4. **`dust_query`:** `-query_loc` slice + offset, minus = revcomp + flip,
   union with lower case (§4.5), whole-query rewrite.
5. **Hook into the query layer** (query_layer.md implementation order
   step 3). Then `-mask-out` BED (lowcomplexity_research §3b), which the
   gate needs because `-outfmt 11` hides whole-query masks.
6. **Chunk re-DUST** in the splitter (query_layer.md step 6): DUST on the
   chunk interval with the query's strand, unioned with the restricted
   full masks.
7. **`SDust` mode** (`-mask-algo sdust`), after the flush-rule decision.

## 8. Test / gate plan

**Oracles:**
- `blastn -outfmt 11` (stock, or `blastn.digest`): the authoritative
  source for N and IUPAC, `-query_loc` and `-strand`;
- `ncbidust.c`: high-volume differential testing, already verified
  against blastn;
- `dustmasker`: only for N-free input (lowcomplexity_research §1.3);
- hard-mask self-alignment with `CHUNK_SIZE`: chunk masks, which no
  digest line exposes yet. query_layer.md §6 hook (a) would make this
  direct.

**Fixture classes** (generators: `gen.py`, `fuzz.py`):

| Class | What it exercises |
|---|---|
| syn (tandem repeats, 3–5 kb) | core, levels 2–64 |
| synN (short N/IUPAC runs) | draws, conversion to A |
| longN (N runs 1–300, leading/trailing) | draws across passes |
| homo (homopolymers 20–200 near ends, poly-N, poly-R) | `done` restarts |
| short (1–80 bp, all-A, all-N) | `stop > start+2`, empty |
| nstart (leading N^k) | c1/c2 draw order |
| fuzz (small alphabets, 3–2000 bp) | everything |
| corpus chr21, E. coli, reads | scale |
| lower-case copies | DUST ignores case |
| multi-query files | per-query RNG |

**Parameter grid:**
- level {2, 3, 4, 5, 7, 8, 12, 16, 20, 30, 64};
- window {8, 9, 13, 16, 20, 24, 32, 40, 48, 63, 64};
- linker {1, 2, 3, 5, 7, 16, 32};
- out-of-range values {1 64 1, 65 64 1, 20 7 1, 20 65 1, 20 64 0, 20 64 33}.

**Modifiers:**
- `-query_loc` {101-2500, 37-900, 1-60, `from == len-1`};
- `-strand` {plus, minus, both}, minus together with `-query_loc`;
- `-task blastn-short` (no masks), and `blastn-short -dust yes`;
- `CHUNK_SIZE` {1150, 1200} on 2.2–3 kb queries with N, plus
  `-query_loc` + split.

**Script** `tests/blastn/dust_gate.py`, in the style of params_gate.py:
```
fixtures()      -> writes FASTA classes into SCRATCH (seeded random.Random)
cases()         -> (fixture, dust, extra_args) grid; --filter REGEX
oracle(case)    -> blastn -query F -subject subj.fa -outfmt 11 -dust D EXTRA;
                   parse 'from a, to b ... id local str "Query_n"' -> {q: [(a,b+1)]}
ours(case)      -> blast-rs -mask-out BED (or a `dustcheck` bin like paramcheck)
normalise()     -> union overlapping+abutting, drop whole-query masks (oracle hides them)
compare         -> per case PASS/FAIL, first 3 differing queries
chunk_cases()   -> CHUNK_SIZE=1150 -soft_masking false, query self-subject,
                   -outfmt "6 qstart qend sstart send score": compare HSP sets
                   (blast-rs vs blastn), plus a prediction check that a chunk-only
                   mask actually exists (otherwise the case proves nothing)
differential()  -> blast-rs NcbiDust vs ncbidust on fuzz files, raw lists (no blastn)
```
- Move `ncbidust.c` (public-domain transliteration) and the generators
  into `tests/blastn/dust/`. The gate builds the port with `gcc`.
- Gate rule: every case identical; the default must also pass with
  `DustMerge::BackOnly`.

## 9. Open risks

- **Chunk re-DUST is verified on one case**, and `-query_loc` + split is
  untested. The DUST interval and the mask-restriction interval differ
  by `loc_from` (split_query_cxx.cpp:278).
- **Minus-strand chunks:** whether DUST runs on the revcomp of each chunk
  is read from the source only.
- **Window equal to sequence length,** and the `ws` formula at the exact
  `n == W` boundary: covered by short.fa and fuzz, but add explicit unit
  tests.
- **Homopolymer detection uses converted codes:** a run mixing A with
  R/Y/… counts as one A run, and N draws can extend runs. Already covered
  by synN, longN and homo; keep them in the gate.
- **Reader mapping:** the reader's mapping for anything that could reach
  DUST as code 15 (gap). Today `-` is dropped by the reader. If a future
  reader keeps gaps, `CSeqVector` Iupac gives `N` (draws), not code 0.
- **The wart decision (§5) and the SDUST flush decision (§6)** must be
  made before step 3 or 7 is fixed.
- `CRandom` with `wrapping` arithmetic: the existing `get()` in
  makeblastdb.rs differs in form from C (rj/rk handling). It is
  equivalent because rj and rk never reach 0 together, but test
  `default_state()` directly against C values.
