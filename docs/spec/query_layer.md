# M2: the query layer in BLAST 2.17 blastn

Everything between the `-query` FASTA and the concatenated, masked query a
lookup table is built from. Read from the RMBlast 2.17.1 tree
(`$BLASTN_RS_TESTDATA/build/rmblast-instr/c++/src`, paths below are relative to
it) and checked against the stock 2.17.0 `blastn` on 2026-11-09.
**[verified]** = observed on the stock binary (or on `blastn.digest` where
noted); everything else is from the source.

Note: `blastn.digest` is built from the RMBlast tree, which rethrows
`eEmptySequence` (`api/blast_setup_cxx.cpp: SetupQueries_OMF`, `-RMH-`), so
it aborts with "BLAST engine error: Sequence contains no data" on any empty
query **[verified]**. Gates that involve empty queries take their output from
the stock binary.

## 1. Reading queries

### Path
- `app/blast/blastn_app.cpp: CBlastnApp::Run`:
  - an empty or whitespace-only input stream gives "Warning: [blastn] Query
    is Empty!" and exit 0 **[verified]**;
  - otherwise `CBlastFastaInputSource` + `CBlastInput`, with the strand,
    `-lcase_masking`, `-parse_deflines` and `-query_loc`.
- `blastinput/blast_fasta_input.cpp: x_InitInputReader` builds the
  `CFastaReader`; `x_FastaToSeqLoc` turns each record into a Seq-interval.

### Flags: the same as for subjects
`x_InitInputReader` is the very code `-subject` uses, so the reader
transform in `src/subjects.rs` (`ncbi_nucleotide`) applies unchanged:
- `fNoParseID|fDLOptional` (or `fParseRawID` with `-parse_deflines`),
  `fAssumeNuc`, `fNoSplit`, `fHyphensIgnoreAndWarn`, `fDisableNoResidues`,
  `fQuickIDCheck`;
- the same residue rules, `;` comments and plausibility check;
- `>?N` gap lines become N **[verified]**: `>?1` gives exactly the alignment
  a literal `N` gives.
- **Verified on queries:**
  - U → T;
  - `-` is dropped with "CFastaReader: Hyphens are invalid and will be
    ignored around line L";
  - `*`, `X` and digits are dropped with "FASTA-Reader: Ignoring invalid
    residues at position(s): On line L: 62-64, 66" (spaces are skipped
    silently). Runs of positions are printed as ranges; `subjects.rs`
    prints them one by one, a stderr-only difference.

### What differs from subjects
Parameterise the per-use layer with these:

| | queries | subjects |
|---|---|---|
| generated id | `Query_<n>` | `Subject_<n>` |
| `n` without `-parse_deflines` | record index, 1-based, counting every record (empty and skipped ones too) **[verified]** | the same |
| `n` with `-parse_deflines` | counts only the records that have no id: `>` + empty defline after `>a`, `>b` gives `Query_1` **[verified]** | (not checked) |
| no defline at all (data first) | accepted: title empty, id `Query_1` **[verified]**; with `-parse_deflines` it is fatal: "CFastaReader: Input doesn't start with a defline or comment around line 1", exit 3 **[verified]** | |
| `-*_loc` | `-query_loc` (below) | `-subject_loc` cuts (subject_mode.md) |
| empty record | warning, the query is kept and its contexts are invalid (§2) | kept with length 0, counts in NumSeqs |
| `-lcase_masking` | masks both query strands (§3) | scan ranges |
| DUST | yes (task default) | never |
| strands | both, or `-strand` | plus only |

- **Ids:**
  - without `-parse_deflines`, the reported id is the title's first token
    (`lcl|foo` stays `lcl|foo`; `gi|123|gb|AB000001.1|` keeps the pipes);
  - with it, the id is parsed (`lcl|foo` → `foo`, `gi|…` → acc
    `AB000001`, accver `AB000001.1`, gi 123) **[verified]**;
  - an empty title gives `Query_<n>`.
- **Duplicate ids with `-parse_deflines`:** the scope resolves both records
  to the first one's Bioseq **[verified]**:
  - a shorter second record is searched with the first record's first
    `len2` bases, and `qlen` reports the first record's length;
  - a longer one is fatal: "CSeqVector_CI: cannot locate segment at …",
    exit 3.
- **Warning prefix** (`SetupQueries_OMF`): `id + " " + title`, cut to the
  first 25 characters + `".. "` when longer than 35.
- **Exceptions:** `CBlastInput::GetNextSeqBatch` (`blastinput/blast_input.cpp`)
  swallows every exception from reading one record except
  `CObjReaderParseException` (`continue; //SB-2307`). Parse errors such as
  the plausibility check are rethrown (fatal); range errors silently drop
  the record.

### `-query_loc` (`x_FastaToSeqLoc`)
- **It applies to every record and cuts:** the query becomes the
  Seq-interval `[from, to]`, 0-based inclusive.
- **Rules:**
  - `from = start-1`;
  - `to` is clipped to `len-1` when it is past the end;
  - `ParseSequenceRange` rejects `from == to` ("range cannot be empty") and
    values ≤ 0 (both fatal, exit 3) **[verified]**.
- **Per record** **[verified]** on a 50 bp record:
  - `from > len` (0-based): the record is **dropped silently**. It isn't
    reported, but its `Query_n` number is used up.
  - `from == len` (`-query_loc 51-200` on 50 bp): the interval is empty, so
    "Sequence contains no data" and invalid contexts.
  - `from == len-1`: a 1-base query.
- **Engine and output:**
  - the engine sees only the range (lengths, KA, splitting all use the
    range);
  - DUST runs on the range and its masks are mapped back to full-sequence
    coordinates **[verified]** (`-outfmt 11` masks `60..139` for
    `-query_loc 61-160`);
  - lower-case masks are clipped and shifted by
    `BlastSeqLoc_RestrictToInterval` (`core/blast_setup.c`);
  - output `qstart`/`qend` are in full coordinates **[verified]**.
- **Batching** counts the **full** record length (`GetLength` of the id, not
  of the interval).
- **M7 note:** tabular `qlen` prints the *requested* range length, even past
  the end (`-query_loc 40-400` on 300 bp prints `qlen` 361) **[verified]**.

### Lower case
- `x_FastaToSeqLoc` saves the reader's mask (`SaveMask`) and sets its
  strand to plus.
- `GetNextSequence` converts it with `PackedSeqLocToMaskedQueryRegions(…,
  apply_mask_to_both_strands = true)`.
- Runs span line breaks (`objtools/readers/fasta.cpp: ParseDataLine`,
  `OpenMask` only opens a run when none is open), so two lower-case runs
  never abut.

## 2. Contexts and the concatenated buffer

### Context table
- **`SetupQueryInfo_OMF`** (`api/blast_setup_cxx.cpp`): two contexts per
  query, `2i` plus and `2i+1` minus (`BlastQueryInfoNew`; all start valid).
- **Strand** (`s_BlastSetup_GetStrand`): `-strand plus|minus` overrides the
  Seq-loc strand (both).
  - **plus:** the minus context has length 0.
  - **minus:** the plus context has length 0, and `first_context = 1` (set
    from query 0).
  - These hold **[verified]** (digest `P` lines).
- **Offsets** (`s_QueryInfo_SetContext`):
  ```
  offset[0] = 0
  offset[c] = offset[c-1] + (len[c-1] ? len[c-1] + 1 : 0)
  len[c] == 0  =>  is_valid = false
  ```
  So an empty context takes no sentinel and shares its offset with the next
  one **[verified]**. Example: `-strand plus` with 300/50/250 bp gives
  offsets 0, 301, 301, 352, 352, 603.

### Buffer (`SetupQueries_OMF`)
- **Layout:**
  - `calloc(buflen+1)`, with
    `buflen = off[last] + len[last] + (len[last] ? 2 : 1)`
    (`core/blast_query_info.c: QueryInfo_GetSeqBufLen`);
  - each query's `GetBlastSequence(blastna, strand, eSentinels)` is copied
    at `buf[offset]`: `[15 plus 15 minus 15]`, `[15 plus 15]` or
    `[15 minus 15]`;
  - `BlastSeqBlkSetSequence(buf, buflen-2)` makes `sequence = buf+1`, so
    q_off k is `buf[k+1]` and `length` covers the contexts plus the
    sentinels between them.
- **Errors per query:** an empty query throws `"Sequence contains no data"`
  from `IBlastSeqVector::size()`. Stock catches it as a `CException`, adds a
  warning and invalidates **both** contexts (`s_InvalidateQueryContexts`).
  Its bytes are never written (positions stay 0); harmless, since they take
  no space.
- **A batch with no valid context is fatal:** `BlastSetup_Validate` fails
  and the messages are thrown: "BLAST engine error: Warning: Sequence
  contains no data", exit 3 **[verified]**.
  - It happens for a file of only empty records, and **mid-run** when a
    batch-filling query is followed only by empty records (earlier batches'
    output is already printed) **[verified]**.
  - An empty record followed by a real one shares that one's batch and is
    harmless.
  - This narrows plan departure 1: stock does not always skip empty records
    cleanly.

### Invalid contexts, in the order they arise
1. Length 0: an empty record, the unused strand, or an empty `-query_loc`
   interval.
2. `SetupQueries_OMF` exceptions.
3. Ungapped KA failure (`core/blast_stat.c: Blast_ScoreBlkKbpUngappedCalc`,
   inside `BlastSetup_ScoreBlkInit`), on the sequence **as masked**:
   - **[verified]**: an all-N query warns "Could not calculate ungapped
     Karlin-Altschul parameters …" with soft masking too;
   - poly-A (fully DUSTed) is valid under soft masking but fails under
     `-soft_masking false`.
   - It runs **after** `BLAST_ComplementMaskLocations`, so a KA-invalid
     context **still has lookup segments**.

The digest `P` line of an invalid context shows `cutoff = 2147483647`,
`x_dropoff = 0` **[verified]**.

## 3. Masking

### Pipeline (one batch, or one chunk)
1. **C++ masks** (`api/blast_objmgr_tools.cpp:
   CBlastQuerySourceOM::x_CalculateMasks`, run lazily from
   `SetupQueries_OMF` → `s_GetRestrictedBlastSeqLocs` → `GetMaskedRegions`):
   - if DUST is on, for each query `api/dust_filter.cpp:
     Blast_FindDustFilterLoc` runs `CSymDustMasker` on the query's Seq-loc
     (the `-query_loc` range), as IUPAC through a `CSeqVector`;
   - it maps the intervals to full coordinates and unions them with the
     query's existing masks (lower case) using
     `fStrand_Ignore|fMerge_All|fSort` (merges overlapping **and abutting**
     intervals);
   - it stores the result back into the `CBlastQueryVector`
     (`SetMaskedRegions`), so later query factories over the same vector
     see DUST included;
   - the result is converted by `PackedSeqLocToMaskedQueryRegions(masks,
     blastn)`. The merged intervals carry no strand (or both), so they land
     on both frames: lower case with or without DUST masks both strands
     **[verified]**.
2. **Restrict** to `[from, to]` and shift by `from`
   (`BlastSeqLoc_RestrictToInterval`):
   - `left = max(0, left-from)`, `right = min(right, to) - from`;
   - drop the interval if `left > right`;
   - a no-op when `from == to == 0`.
3. **Per context** (`s_AddMask`): the plus frame goes to context `2i`, the
   minus frame to `2i+1`. **Both are in plus-strand coordinates**, relative
   to the range (they are not reversed here).
4. **Core** (`core/blast_setup.c: BLAST_MainSetUp`):
   - `BlastSetUp_GetFilteringLocations` (`core/blast_filter.c`) does no DUST
     itself (`BlastSetUp_Filter` is SEG and read quality only);
   - it takes each context's list and runs `BlastSeqLocCombine(list, 0)`:
     sort by left, merge when `prev.right > next.left` (strict, so it
     doesn't merge abutting intervals; the C++ step already did);
   - invalid contexts get no list.
5. `mask_at_hash = SBlastFilterOptionsMaskAtHash` (`-soft_masking`, default
   true for nucleotides). If false: `BlastSetUp_MaskQuery` (§3.4).
6. `BLAST_ComplementMaskLocations` → `lookup_segments` (§3.5).
7. `BlastSetup_ScoreBlkInit`: KA per context on `query_blk->sequence`,
   which is masked under hard masking.

### 3.1 DUST options
- **`-dust`:**
  - default `20 64 1`; `blastn-short` defaults to `no`;
  - `yes` restores the defaults;
  - three numbers set level, window and linker and turn DUST on
    (`blastinput/blast_args.cpp: CFilteringArgs::ExtractAlgorithmOptions`;
    `SetDustFilteringLevel` allocates the options).
- **Clamping in `CSymDustMasker`'s constructor** (`algo/dustmask/symdust.cpp`),
  silent:
  - level outside 2..64 → 20;
  - window outside 8..64 → 64;
  - linker outside 1..32 → 1.
- **Derived values:**
  - `low_k = level / 5`;
  - `thresholds[0] = 1`, `thresholds[i] = i*level` for `i = 1..window-3`.
- **A fresh masker per query per call**, so a fresh `CRandom` too.

### 3.2 DUST algorithm (`CSymDustMasker::operator()(seq, 0, len-1)`)
- **Base → 2 bits** (`CIupac2Ncbi2na_converter`):
  - C 1, G 2, T 3;
  - **N → `rand.GetRand() & 3`**;
  - everything else, A and the other ambiguity codes included, → 0.
- **`rand` is a default-constructed `CRandom`:**
  - `Reset()` loads the fixed 33-word table `sm_State`
    (`util/random_gen.cpp` line 242), with `RJ = 12` and `RK = 32`;
  - there is **no** seeding pass. That differs from `makeblastdb.rs`'s
    seeded `CRandom`, which needs a second constructor.
- A triplet is the 6-bit code of 3 consecutive bases. The window holds at
  most `window-2` triplets in a deque, newest at the front.

Transliterate the following exactly. The state is `start_`, `stop_`
(relative to the pass), `L` (suffix start), `c_w[64]`/`r_w` (whole window
counts and score), `c_v[64]`/`r_v` (suffix), `num_diff`, and the perfect
list `P` (`std::list`, front = newest). `add(r,c,t){r+=c[t]; c[t]++}`,
`rem(r,c,t){c[t]--; r-=c[t]}`.
```
res = []                                   // inclusive (from,to) pairs
start = 0; stop = len-1
while stop > start + 2:
    P.clear(); w = triplets(...)           // start_=stop_=L=0, counts 0
    t = (conv(seq[start]) << 2) + conv(seq[start+1])   // N: draw order of
                                           //   the two conv() calls is
                                           //   compiler-defined (check gcc)
    it = start + 2; done = false
    while !done && it <= stop:
        save(res, w.start_, start)
        t = ((t<<2) & 63) + (conv(seq[it]) & 3); it++
        if w.shift_window(t):
            if w.stop_-w.L < size && 10*w.r_w > thr[w.stop_-w.L]:
                w.find_perfect()
        else:                              // window is one repeated triplet
            while it <= stop:
                save(res, w.start_, start)
                t = ((t<<2) & 63) + (conv(seq[it]) & 3)
                if w.shift_window(t): done = true; break   // `it` not advanced
                it++
    ws = w.start_
    while !P.empty(): save(res, ws, start); ws++
    if w.start_ > 0: start += w.start_ else break      // re-reads bases: N
                                                       // draws again

save(res, wstart, start):                  // save_masked_regions
    if P nonempty and P.back.first < wstart:
        b = (P.back.first+start, P.back.second+start)
        if res nonempty and res.back.to + linker >= b.from:
            res.back.to = max(res.back.to, b.to)
        else res.push(b)
        pop_back P while P.back.first < wstart
```
- **`shift_window`, `shift_high` and `find_perfect`** are short; port them
  line for line from `symdust.cpp` lines 40–160. Points to keep exactly:
  - the suffix shrink loop
    `off = size-(L-start_)-1; do { rem(r_v,c_v,list[off]); L++ } while (list[off--] != t)`;
  - `P.clear()` + a single `perfect(start_, stop_+1, 0, 0)` when the window
    is full and `num_diff <= 1`;
  - `shift_high` inserting at the front without clearing;
  - `find_perfect`'s tie rule `score*max_len >= max_score*count`.
- **Coordinates:** perfect bounds are inclusive **base** coordinates
  (`stop_` is the last triplet's index plus 1, so `stop_+1` is the last
  base).
- **Observed** (`-outfmt 11` masks) **[verified]**:
  - `(ACGTTGCA)×5 + A×100 + a 48-base mixed tail` masks `39..139`;
  - `100 random + (CA)×40 + …` masks `94..179`;
  - an all-N 100-mer (random draws) masks `41..48`.
- **Oracle for a DUST port, no rebuild needed:** `-outfmt 11` writes each
  query's merged mask list (plus1 frame, full coordinates). It **omits a
  mask covering the whole query** (200×A shows none, yet the query is
  masked: no hits against a poly-A subject unless `-dust no`)
  **[verified]**.

### 3.3 Soft masking (mask at hash, the default)
- **Masks only keep words out of the lookup table.** Extensions run through
  masked bases: a 300 bp match with 30 lower-case bases in the middle gives
  one HSP 1–300 **[verified]**.
- **`masked_locations`** (`core/blast_nalookup.c`; used by `s_TypeOfWord`):
  - SmallNa: whenever `ws > lut`;
  - Na / MB: when `ws > lut` and `s_HasMaskAtHashEnabled`.
  - They are computed by `s_SeqLocListInvert(lookup_segments,
    query->length)`:
    ```
    first gap [0, max(0, seg0.left-1)] only if (that stop - 0) > 2
    for each segment: [seg.right+1, next.left-1], or [last.right+1, length-1] after the last
    ```
    So they include the inter-context sentinels and any inverted segments
    (§3.5).

### 3.4 Hard masking (`-soft_masking false`)
- **`BlastSetUp_MaskQuery`** (`core/blast_filter.c`):
  - if any context has a mask, it copies the whole buffer to
    `sequence_start_nomask`;
  - then it writes `kNuclMask` (14, N) over each valid context's masked
    bases (`Blast_MaskTheResidues`, reversed for the minus context:
    `start = len-1-right`).
- **The masked copy feeds** the lookup table, the ungapped and gapped
  extensions and KA.
- **The unmasked copy feeds** only `Blast_HSPGetNumIdentitiesAndPositives`
  (`core/blast_hits.c`, `blast_traceback.c`): identities and positives.
- **Results** **[verified]**:
  - the same 30-base mask splits the hit into 1–100 and 131–300;
  - output `qseq` still shows the original letters;
  - an all-masked query fails KA, so its contexts are invalid with a
    warning.

### 3.5 Lookup segments (`BLAST_ComplementMaskLocations`)
Per **valid** context, in context order:
```
s = offset; e = offset + len - 1
no mask list: segment [s, e]
minus context: reverse the list in place (BlastSeqLocListReverse; this
               mutates the returned mask too)
first = true; open = true
for m in list:
    (fs, fe) = minus ? (e - m.right, e - m.left) : (s + m.left, s + m.right)
    if first:
        first = false
        if fs > s: left = s
        else: left = fe + 1; continue
    segment [left, fs-1]
    if fe >= e: open = false; break
    left = fe + 1
if open: segment [left, e]
```
- **A fully masked context yields the inverted segment `[e+1, e]`**:
  - `EstimateNumTableEntries` (`core/lookup_util.c`) sums `right-left`, so
    it **subtracts 1** from `approx`;
  - `max_q_off` takes `max(right)`;
  - table construction skips it because it is shorter than a word.
  - Abutting masks would yield the same kind of segment, but the C++ merge
    rules them out.
- **Feeds** `approx`, `max_q_off`, the table choice (docs/spec/seed_order.md §1)
  and per-segment word insertion; `seed.rs::SeedParams::for_query` must
  take the segments, not `Σ(len-1)`.

## 4. Query batching

### What blastn does (`blastn_app.cpp: Run`)
- **Fixed size:** `GetQueryBatchSize(…, use_default = false)`
  (`blastinput/blast_input_aux.cpp`) returns `$BATCH_SIZE` when that is
  set, else 0. With a non-zero size, every batch has that size.
- **Otherwise `CBatchSizeMixer(SplitQuery_GetChunkSize(program) - 1000)`:**
  - the maximum batch is 999,000 for blastn, blastn-short (and rmblastn),
    and 4,999,000 for megablast and dc-megablast;
  - **`$CHUNK_SIZE` changes it too**. Below 1000 the maximum is ≤ 0: the
    size goes negative and becomes huge when compared with the unsigned
    `size_read`, or reads nothing at exactly 0.
- **Initial size:** `SetTargetHits(GetDbTotalLength()/3000)` when the
  database total is > 0, which gives `batch = max(T/3000, 1e6)/200`; else
  5000.
  - For `-subject`, `GetDbTotalLength` is the subjects' `TotLen`
    (`format/blast_format.cpp`, dbscan branch, cast to `int`).
- **After each batch:** `GetBatchSize(CLocalBlast::GetNumExtensions())`,
  i.e. `good_init_extends` from the full search's diagnostics.
- **`GetNextSeqBatch`:**
  - adds records while `size_read < batch_size`, using each record's full
    length;
  - empty records add 0, so they join the next record's batch;
  - dropped (`-query_loc`) records add nothing.
- **Verified** **[verified]**:
  - 40×300 bp gives batch 0 = 17 queries, then the remaining 23;
  - `CHUNK_SIZE=3300` (maximum 2300) with a split 9 kb query gives the next
    batch 1 query (100 bp minimum), then 8, 8, 3.

### Split batches report 0 extensions
- Chunk searches use their own `SInternalData` with their own diagnostics
  (`SplitQuery_CreateChunkData`), and nothing merges them into the full
  one.
- So **after a split batch `hits = 0`** **[verified]**:
  `target/((0+1)/batch)` overflows `Int4` → `INT_MIN` → the size is clamped
  to 100 (`batch.rs::c_int4`). Without the overflow it would have been 8
  queries.

### `src/batch.rs` vs blastn
- **Already right:** the mixer arithmetic, the overflow, `take_batch`.
- **Generalise:**
  1. `max_batch_size` per task: chunk size − 1000, and the `CHUNK_SIZE` env;
  2. `BATCH_SIZE` env;
  3. lengths are full record lengths (`-query_loc`), and empty or dropped
     records count 0;
  4. `hits = 0` after a split batch;
  5. a batch of only empty records is fatal (§2).

### Thread count
- **`-mt_mode`:** with `-num_threads > 1` and a database, `mt_mode`
  auto/1 can switch to `x_RunMTBySplitQuery` (`CBlastNodeInputReader`), a
  different batching (`blastn_app.cpp` lines 134–170).
- **Design rule:** single-thread batching always.

## 5. Query splitting

### When (`api/split_query_aux_priv.cpp`, `api/split_query_cxx.cpp: CQuerySplitter`)
- **Inputs:**
  - `C = SplitQuery_GetChunkSize(program)` (`api/local_blast.cpp`): 1e6 for
    blastn and blastn-short, 5e6 for megablast and dc-megablast; the
    `CHUNK_SIZE` env overrides it for every task **[verified]**;
  - `O = 100` (`OVERLAP_CHUNK_SIZE` env);
  - `T = Σ` the batch's query lengths (one strand, after `-query_loc`).
- **Not split when ungapped** (`-ungapped`, "SB-1082") **[verified]**.
- **Chunk count and size:**
  ```
  n = C > O ? T / (C - O) : 0;   if n <= 1: no split
  C' = (T + (n-1)*O) / n;  if n < C' - O: C'++
  start = 0
  for k in 0..n:
      end = start + C'; if end >= T or k == n-1: end = T
      bound[k] = [start, end)
      start += C' - O; if start > T or end == T: break
  ```
  - Example: T=3000, C=1200 gives `[0,1551)` and `[1451,3000)`; the digest
    shows contexts of 1551 and 1549 **[verified]**. T=9000, C=3300 gives
    4551 and 4549 **[verified]**.
  - With blastn's 999,000 batch cap, a split needs a single query of about
    1 Mb or more (T ≥ 2·(C−100)).

### Queries, contexts and masks per chunk
- **Query placement:** query i occupies `[Σ_{j<i} len_j, +len_i)` with no
  sentinels. Chunk k takes every query whose range intersects its bounds;
  an empty query intersects nothing, so it is in no chunk (source; not
  checked).
- **Chunk-local interval** (`s_SetSplitQuerySeqInterval`):
  `from = max(0, chunk.from - q.from) + loc_from`,
  `to = (chunk.end >= q.end ? q.len : chunk.end - q.from) + loc_from - 1`.
  The strand is the query's.
- **Contexts** (`x_ComputeQueryContextsForChunks`): the chunk's query j gets
  contexts `2j`/`2j+1`. They map to absolute contexts `2i`/`2i+1`, or to
  `kInvalidContext` for the strand not searched.
- **Masks:**
  1. the restricted full masks:
     `m_UserSpecifiedMasks[i].RestrictToSeqInt(chunk interval without loc_from)`.
     This runs after the full setup has stored DUST into the vector, so
     they are lower case plus full-query DUST. With `-query_loc` the
     restriction interval lacks `loc_from`; test that combination.
  2. A new `CBlastQueryVector` per chunk. Its `MakeLocalQueryData(options)`
     runs **DUST again on the chunk's sub-range** and unions the result
     with (1).
  3. Chunk masks are therefore ⊇ the restricted full masks. DUST at a chunk
     edge sees a truncated window and can mask more (source).
  4. blast-rs's `-mask-combine min:N|all` (N > 1; docs/decisions.md) skips
     step 2: a chunk keeps the whole-query vote restricted to it.
- **Per chunk** (`prelim_stage.cpp: CBlastPrelimSearch::Run` →
  `SplitQuery_CreateChunkData` → `BlastSetupPreliminarySearchEx`): its own
  `BLAST_MainSetUp`, so its own buffer, segments, KA per chunk context and
  `is_valid`, plus its own lookup table and diagonal state.
  - A chunk whose contexts all fail is skipped: its "all contexts" and KA
    errors are swallowed.

### Offsets back to the full query (`x_ComputeContextOffsets_NonTranslatedQueries`)
For chunk k and chunk context c, with absolute context x, starting chunk
SC (the first chunk containing x), and `clen(x, j)` the length of x in
chunk j (0 if absent):
```
plus:  corr = Σ_{j=k..SC+1} ( clen(x,j-1) - min(min(O, clen(x,j)), clen(x,j-1)) )
minus: corr = len_full(x) - Σ_{j=k..SC} ( clen(x,j) - min(min(O, clen(x,j)), clen(x,j-1)) )
invalid: INT4_MAX
```

### Merge (`core/blast_hspstream.c: BlastHSPStreamMerge`, after each chunk's prelim search)
- **Remap each chunk HSP:** `context = abs ctx`; `query.offset/end/
  gapped_start += corr`; `frame` recomputed;
  `split_points[abs ctx % 2] = corr`.
- **`Blast_HitListMerge`** (`core/blast_hits.c`):
  - a sorted-by-OID merge of the chunk hit list into the running one;
  - the query counts as "split" if any `split_point > 0` (so chunk 0
    appends);
  - same OID and split → `Blast_HSPListsMerge`, else
    `Blast_HSPListAppend`.
- **`Blast_HSPListsMerge`, query-split branch:**
  - **Candidates:**
    - old plus HSPs with `end > sp`, and old minus HSPs with
      `offset < sp + O`;
    - new plus HSPs with `offset < sp + O`, and new minus HSPs with
      `end > sp`.
  - **Pairs** of the same context with
    `|end_diag(first) - start_diag(second)| < 10` (`OVERLAP_DIAG_CLOSE`),
    where the old HSP is "first" on the plus strand and the new one on the
    minus. They are merged by `s_BlastMergeTwoHSPs`:
    - the same subject frame is required;
    - so is containment of an end in the other's box;
    - ungapped mode needs the same diagonal (`allow_gap` is
      `GetGappedMode()`);
    - the result is the union of the bounds; `gapped_start` and score come
      from the higher-scoring HSP;
    - the score is `max((int)(density * new_qlen), score)`, where
      `density = (s1+s2)/(qlen1+qlen2)`.
  - **Then** `s_BlastHSPListsCombineByScore` up to `hsp_max`, and at the end
    `Blast_HSPListSortByScore` on every list.
- **Details found in the port (2026-11-11, gated identical, 163 cases):**
  - the merge goes through a **fresh hit-list heap** of the chunk's size
    (`prelim_hitlist_size`): the only place a split batch loses whole
    subjects, ranked by the stored preliminary e-values;
  - a merged HSP **keeps the old HSP's preliminary e-value** (D2 in
    query_split_plan.md);
  - the **minus split point** is the new chunk's minus offset, 0 in the
    query's last chunk (D1);
  - each chunk has its own HSP writer (collector, culling or best-hit);
    the full stream's writer never receives an HSP;
  - a chunk with no valid context is skipped (no merge);
  - the traceback runs on the full setup: full masks, KA, search spaces.

  Implemented in `blastn/engine.rs` (`stream_merge`),
  `gapped::merge_hsp_lists` (`Split::Query`) and
  `query_layer::chunk_contexts`.

### Whole-query vs per-chunk statistics
- **Whole query:**
  - the effective search space: `SplitQuery_SetEffectiveSearchSpace`
    computes one value per full context into the options (unless
    `-searchsp`), from the full setup's score block;
  - the traceback's query, masks and KA. After a split, `m_Queries` is
    rebuilt from the full factory if needed, and output masks
    (`GetFilteredQueryRegions`) are the full-query ones.
- **Per chunk:** the KA used in the prelim search (cutoffs, `P` lines) and
  the length adjustment in `BLAST_CalcEffLengths`, which uses the chunk's
  `query_length`.
- **Quirk (source; to check in M3/M5):** `s_GetEffectiveSearchSpaceForContext`
  indexes the full-query vector by the **chunk** context index. A chunk
  that doesn't start at query 0 then uses another query's search space.
  With one long query per batch (the usual split case) the index is the
  same.

## 6. Instrumentation for the gate
Extend `instrument_na_ungapped.py` (same `RMB_DIGEST` file, tagged lines,
splitmix hash):

**(a) `core/blast_setup.c: BLAST_MainSetUp`.** Only when
`lookup_segments != NULL`: the prelim setups, i.e. the full batch, then each
chunk; traceback / restore calls pass NULL.
- **Before `BLAST_ComplementMaskLocations`** (which reverses the minus
  lists):
  `K setup ctx n hash(left,right…)` from `filter_maskloc->seqloc_array[ctx]`.
- **After it:** `S setup nseg approx max_q_off hash(left,right…)` over
  `*lookup_segments`.
- **After `BlastSetup_ScoreBlkInit`:**
  - `Q setup ctx offset len valid` for every context;
  - `B setup len hash(sequence[0..len)) hash(sequence_nomask[0..len))`.
- `setup` is a counter of these calls.

**(b) `core/lookup_wrap.c: LookupTableWrapInit_MT`, after the table is
built** (one call per batch or chunk table):
`L setup lut_type lut_width word_size n_masked hash(masked_locations)`,
reading `masked_locations` from the concrete table struct (SmallNa / Na /
MB).

**(c) Chunk boundaries: `core/blast_hspstream.c: BlastHSPStreamMerge`,** at
entry: `C chunk left right queries… contexts… offsets…` from `squery_blk`
(`chunk_bounds`, `SplitQueryBlk_Get*ForChunk`) and
`SplitQueryBlk_GetChunkOverlapSize`. Optionally, a `H` hash of the merged
hit list per query after the merge, for the merge gate.

**Without a rebuild:**
- `P` lines (context layout and validity);
- `-outfmt 11` masks (DUST and lower case, except whole-query masks);
- the existing seed digests, with `CHUNK_SIZE` to force splits on small
  inputs.

## What exists in blast_rs
- **`src/fasta.rs`:** the one reader. Fine for queries.
- **`src/subjects.rs::ncbi_nucleotide`:** the residue rules, lower-case
  runs, gap lines, plausibility. Reusable as is once the id prefix and
  numbering are parameters; the invalid-residue positions should print as
  ranges.
- **`src/query.rs`:** the blastna buffer with both strands and sentinels.
  Its `parse_fasta` is RepeatMasker-grade: `-` becomes code 15, anything
  else non-IUPAC becomes N. It has no strand option, no zero-length
  contexts, no validity flags and no masks.
- **`src/batch.rs`:** the mixer, for rmblastn's chunk size only.
- **`src/seed.rs`:** table choice and words. It takes `approx`/`max_q_off`
  from whole contexts and skips per context, where BLAST works per segment.
- **`src/blastn/frontend.rs`:** M0 parsing of `-dust`, `-soft_masking`,
  `-lcase_masking`, `-strand`, `-query_loc`, `-parse_deflines`.

## Missing
- the query reader transform: ids, numbering, `-query_loc` dropping and
  cutting, duplicate-id resolution;
- contexts with strand, zero-length sharing, validity, the empty-batch
  error;
- DUST and `CRandom::Reset` state;
- mask union and restrict, `BlastSeqLocCombine`, complement, segments
  (incl. inverted), `masked_locations`, hard masking with the nomask copy;
- KA-driven invalidation (M3 supplies KA; M2 must run it after the
  segments);
- batching generalisation;
- query splitting, chunk masks with re-DUST, offset corrections, HSP merge;
- the digest hooks above.

## Status (2026-11-10)

Built in `src/blastn/query_layer.rs` (+ `src/batch.rs`, `src/mask/`):
- step 1 reader (`read`, `cut`: numbering, `-query_loc` cut/empty/drop);
- step 2 contexts and buffer (`build`), gate `qlayer_gate.py` 94/94 on `P`
  lines;
- step 3 DUST (and every other masker, `MaskConfig`), gates `dust_gate.py`,
  `mask_gate.py`, `winmask_gate.py`;
- step 4 masks → segments → hard masking (`query_masks`, `build`), gate
  `seed_scan_gate.py` `ql_*` (21 cases);
- step 5 batching (`batch::Batcher`, `take_batch`): first batch and fixed
  `BATCH_SIZE` gated; later mixer batches need the engine's extension count;
- step 6 splitting, layout and masks (`plan_chunks`, `stored_masks`,
  `chunk_masks`, `build_chunk`), gate `seed_scan_gate.py` `sp_*` (17 cases,
  BLAST-exact under `-warts-and-all`). Two BLAST defects in chunk masks are
  registered as warts (decisions.md): the `RestrictToSeqInt` off-by-one and
  the missing `-query_loc` offset. DUST and WindowMasker re-run per chunk
  (BLAST does); the non-BLAST maskers keep their whole-query masks.

Still open, with the stage that needs them: KA-driven context invalidation
(wire `params::derive_batch` in when the prelim search runs), offsets back
to the full query and the HSP merge after a split (M5/M6), `masked_locations`
(M4), empty-record handling end to end (stock semantics, departure 1),
`-parse_deflines` ids, the `-query_loc` + split mask defect confirmed only
through seeds (no direct mask hook).

## Implementation order
1. **Query reader** (generalise `subjects.rs` into a shared nucleotide
   transform, parameterised). Gate: ids and lengths vs stock tabular output
   on edge files.
2. **Contexts and buffer** (`-strand`, empty, `-query_loc`). Gate: `P`
   lines.
3. **DUST + `CRandom` default state.** Gate: `-outfmt 11` masks on the
   corpus (`q/*.fa`), plus an N-rich synthetic set.
4. **Masks → segments → `approx`/`max_q_off` → `masked_locations`; hard
   masking.** Gate: hooks (a)/(b) and the seed digests with
   `-dust no|yes`, `-lcase_masking`, `-soft_masking false`, `-strand`.
5. **Batching generalisation.** Gate: the batch columns of the digest
   across tasks and `CHUNK_SIZE`.
6. **Splitting:** chunk bounds and contexts (hook c), chunk masks (hook a
   per chunk), then offsets and merge (seed and `G` digests, then final
   output) with `CHUNK_SIZE` 1200–5000 on small queries, then real
   1–6 Mb queries (`chr21_1p2M.fa`, `ecoli.fa`, `paeru_6M.fa`).

## Edge cases to test
- **Empty records:**
  - first, middle, last;
  - only empty;
  - a big query followed only by empty records (fatal mid-run);
  - an empty record that would sit alone in a split batch.
- **No defline,** with and without `-parse_deflines`; an empty title; a
  long title (warning truncation).
- **`-parse_deflines`:** `lcl|`, `gi|…|gb|…|`, duplicate ids (shorter /
  longer second), an id-less record among parsed ones (`Query_1`
  numbering).
- **Residues:** `-`, `*`, `X`, digits, spaces, U, lower-case U, `;` inside a
  line and at line start, `>?N`/`>?unkN`, CRLF.
- **`-query_loc`:** `from > len` (silently dropped), `from == len` (empty),
  `from == len-1`, `to` past the end, combined with lower case, DUST and a
  split.
- **`-strand plus|minus`:** offsets sharing, `first_context = 1`,
  `max_q_off`.
- **Masks:**
  - DUST at the query ends;
  - a fully masked context (inverted segment, `approx-1`), soft vs hard
    (KA invalid);
  - an all-N query; N inside low-complexity runs (random draws, and
    re-reads after a window restart);
  - `-dust` with out-of-range values (silent clamping);
  - lower case touching DUST intervals (abutting merge);
  - lower case on minus-only hits.
- **`masked_locations`:** first gap ≤ 3 bases (omitted), SmallNa with no
  masks (sentinel gaps only).
- **Batching:**
  - sizes at exact boundaries (`size_read == batch`);
  - `BATCH_SIZE` env;
  - `CHUNK_SIZE` < 1000;
  - megablast's 4,999,000 cap;
  - a batch after a split batch (forced to 100).
- **Splitting:**
  - n exactly 2 vs 1 (`T` near `2(C-100)`);
  - multi-query batches where a query straddles a chunk;
  - several queries per chunk (the eff search space index quirk);
  - an HSP crossing the overlap on both strands;
  - a chunk with all contexts KA-invalid (swallowed);
  - `-ungapped` (no split).

---
**Addendum (2026-11-09, docs/research/lowcomplexity_research.md §1):** an exact DUST
port also needs:
- the random-draw order for N (`c1` before `c2`);
- the restart passes (`start += w.start()` with an empty perfect list
  rescans the tail and masks more near the end at low levels);
- no re-merge with lower-case masks when DUST finds nothing;
- a whole-query mask rewritten as `[0, len-1]`;
- non-N ambiguity codes scored as A without a draw.

`dustmasker` differs from blastn's DUST on queries with N runs, so the
reference for DUST is `blastn -outfmt 11`.

