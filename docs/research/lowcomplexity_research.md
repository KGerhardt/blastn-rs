# Low-complexity masking: BLAST's DUST and the alternatives

Research note, 2026-11-09. Scope: (1) check docs/spec/query_layer.md §3.1–3.2
against `symdust.cpp`, (2) survey other low-complexity and tandem-repeat
maskers, (3) recommend modes, (4) one small experiment.
Experiments were run in `/tmp/claude-1000/lowcomp/` (single-threaded, `nice`).

## 1. BLAST's DUST, checked against the source

Sources: `algo/dustmask/symdust.cpp` and `include/algo/dustmask/symdust.hpp`
(Morgulis, `$Id: symdust.cpp 621815 2020-12-17`), `algo/blast/api/dust_filter.cpp`,
`app/dustmasker/dust_mask_app.cpp`, all in `~/rmfast-work/build/rmblast-instr/c++`.
Algorithm paper: Morgulis et al., *J Comput Biol* 13(5):1028–1040 (2006).

### 1.1 The spec is correct
query_layer.md §3.1–3.2 matches the source line for line: the clamping
(level 2..64 → 20, window 8..64 → 64, linker 1..32 → 1), `low_k = level/5`,
`thresholds = [1, level, 2·level, …]` (window−2 entries), the converter
(C 1, G 2, T 3, `N` → `GetRand() & 3`, everything else → 0), the outer
restart loop, `shift_window`/`shift_high`/`find_perfect`, and
`save_masked_regions` with `res.back().to + linker >= b.from`.

### 1.2 Additions the spec needs for an exact port
1. **The open question about N draw order is answered: `c1` draws first.**
   The disassembly of the local `symdust.o` (GCC 11.4, the compiler named in
   the `blastn` binary) shows `c1`'s `cmp $0x4e` (the N test) and its
   inlined draw before `c2`'s. Check it once against the oracle with
   queries that start `NN…`.
2. **The outer restart loop is not a formality. It changes the output.**
   - Every pass that reaches `stop` ends with `start += w.start()`, so every
     sequence longer than the window gets one more pass over its last
     ≤ window−2 triplets.
   - That pass starts with an empty perfect list `P`. Suffixes that pass 1
     rejected (a contained perfect interval scored higher) can be accepted
     in pass 2, so BLAST masks **more** near the sequence end.
   - **[verified]** At `-dust "12 64 1"` on 400 synthetic 5 kb sequences,
     `blastn -outfmt 11` and dustmasker both mask `r82:4937–4998`, where
     sdust gives `4937–4944` and `4982–4986`. At level ≥ 20 this is rare:
     none of the 2.0 Mb synthetic or the corpus queries showed it.
   - The same applies after every early exit from a single-triplet run
     (`done = true`), at `-query_loc` ends, and at the edge of every query
     chunk (query_layer.md: DUST is rerun per chunk).
   - Test cases for the port: level 12 on `syn.fa` (§4), plus homopolymer
     runs longer than 62 triplets.
3. **No DUST hits means no merge.** `s_CombineDustMasksWithUserProvidedMasks`
   returns early when DUST finds nothing, so the lower-case mask is not
   re-merged with `fMerge_All`. This is harmless, because the FASTA reader
   never produces abutting lower-case runs (query_layer.md §1). Keep it in
   mind if another mask source, such as an alternative mode, is ever
   unioned in this way.
4. **A whole-query result** (`IsWhole`) is rewritten as `[0, len-1]`
   before `ChangeToPackedInt`. `-outfmt 11` omits it, as the spec says.
5. **The input is IUPAC from a `CSeqVector`**, so it is always upper case.
   Lower-case (masked) letters still score by their base. Ambiguity codes
   other than N score as A, without drawing. Gap literals inside the record
   (`>?N` lines, hyphens if the reader turns them into gaps) come out of an
   IUPAC `CSeqVector` as `N`, so they draw too. Check this against the
   oracle once the reader is settled.
6. **Count types:** `c_w`/`c_v` are `Uint1`, and scores and `L` are
   `Uint4`. No overflow is reachable (window ≤ 64), so Rust can use
   `u8`/`u32` or wider without any change in behaviour.

### 1.3 dustmasker is not blastn's DUST when the sequence has N runs
- `dustmasker` (`GetDustMasks_SkipNs`) first finds N runs
  (`s_FindSegmentWithLongNs(window)`):
  - every run longer than the window (`Ns > window`), plus a leading or
    trailing N run of any length;
  - it **masks those runs**;
  - it runs `CSymDustMasker` separately on the pieces between them, with
    one masker and therefore one `CRandom` across the pieces;
  - it merges with `back.to + linker == next.from` (equality, not `>=`).
- blastn runs `CSymDustMasker` on the whole query and turns every N into a
  random base.
- **[verified]** On 20 sequences with 65–300 bp N runs, dustmasker
  reported 77 intervals (e.g. `r0:230–532`, which includes the N run) and
  blastn reported 80 (`r0:335–342`, a few random-draw hits inside the run,
  and `r0:473–532`).
- With no long, leading or trailing N runs, the two are identical
  **[verified]**: corpus queries, plus 20 sequences containing short
  N/R/Y/K/M runs, `blastn -outfmt 11` vs `dustmasker -outfmt interval`,
  0 differences.
- **Consequence:** dustmasker is a valid oracle only for N-free input. For
  queries with N, use `blastn -outfmt 11` (parser in
  `/tmp/claude-1000/lowcomp/exp/asnmask.py`).
- A dustmasker port (for `makeblastdb -mask_data`) must reproduce
  `GetDustMasks_SkipNs` on top of the shared core.

## 2. Alternatives

| Algorithm | What it masks | Relation to NCBI DUST | Cost | Licence | Rust / library | What it would give blast-rs users |
|---|---|---|---|---|---|---|
| **NCBI symmetric DUST** (`CSymDustMasker`) | Short LCRs: perfect intervals ≤ window (64) by triplet score | the reference | O(w³·L) worst case, fast in practice | public domain (US Gov) | none yet; port is ~300 lines | exact BLAST behaviour (default) |
| **SDUST** (lh3/sdust, minimap2 `sdust.c`) | same as DUST | README: "identical output to NCBI's dustmasker except in assembly gaps, and four times as fast". **[verified]** identical on all N-free inputs tested (§4). Differs on N and ambiguity codes, has no linker (fixed at 1), and skips the end-of-sequence restart pass | same complexity; no restart passes; no RNG | MIT | `sdust` crate 0.1.0 (2022, port of minimap2's; unmaintained); `pydustmasker` 3.3.0 (2026-10, MIT, Rust core, resets state at N) | DUST without random N draws: deterministic, strand-symmetric, N splits the sequence. Speed hardly matters, because DUST is a negligible share of a search |
| **longdust** (Li & Li, *Bioinformatics* 42(3) btag112, 2026; arXiv 2509.07357) | **Long** LCRs: satellites, VNTRs, STRs with long units (k=7, w=5000 default) | not DUST: k-mer count likelihood score, heuristic O(w·L), union of both strands | authors' (commented-out) README numbers on T2T-CHM13: 63 min vs SDUST 4 min, tantan ~35 min | MIT | C (lh3/longdust v1.4, 2025-11); Rust in `pydustmasker` (MIT) | Masks centromeric and satellite arrays and long VNTRs that DUST's 64 bp window cannot cover. Fewer spurious hits and less seed explosion on long reads and T2T-era assemblies |
| **tantan** (Frith, *NAR* 39(4):e23, 2011; "gentle masking", *PLoS ONE* 6:e28819, 2011) | Tandem repeats up to period 100 (`-w`), with per-base repeat probability from an HMM forward–backward | not DUST: much broader. **[verified]** masks 1.3× (chr21) to 3.5× (E. coli) more bases than DUST at defaults | linear; SIMD; the authors' README puts it at ~35 min on T2T | **GPL-3.0** (gitlab.com/mcfrith/tantan) | C++; Rust in `pydustmasker` (MIT licence on a re-implementation; provenance unclear) | Designed to stop false homology from simple repeats. Used by LAST. Its probabilities also allow "gentle" masking (score adjustment instead of removal) |
| **WindowMasker** (Morgulis et al., *Bioinformatics* 22(2):134–141, 2006) | Over-represented k-mers from genome-wide counts: interspersed repeats as well as LCRs | different purpose; already in BLAST (`-window_masker_db`, `-window_masker_taxid`) | needs a counts file per genome | public domain | NCBI C++ only | Cheap de-novo repeat masking of queries from a known genome. Supporting it is BLAST parity, not a new mode |
| **ULTRA** (Olson & Wheeler, *Bioinformatics Advances* vbae149, 2024) | Tandem repeats, with periods, consensus, p-values and FDR tuning | not DUST | ~7× less CPU than TRF at period 10; slower than tantan (memory trf-alternatives) | BSD-3 | C++11 (TravisWheelerLab/ULTRA, active 2026-08) | Best-annotated tandem repeats, which matters for RepeatMasker/MaskerAide. Heavy for a query pre-mask |
| **Kmask** (preprint 2026, Kraken database construction) | Low-entropy k-mer windows, hard-masked | not DUST | — | no repository or licence found | — | Nothing over SDUST for BLAST; the authors report a false-positive rate near SDUST's |
| **SEG / segmasker** | proteins | — | — | — | — | not relevant to blastn |

Notes:
- SDUST's N handling has a bug, which pydustmasker fixes:
  - standalone and minimap2 `sdust_core` reset only `l` and `t` at an N;
    the window deque, the counts, `rw`/`rv` and `L` carry over;
  - intervals after an internal N can therefore be shifted and mis-scored;
  - **[verified]** a poly-A at 618–643 after `NNNNN` is reported at 656–681,
    and a GT run at 473–532 after a long N run at 477–536;
  - this is the "except in assembly gaps" caveat, but it fires on any N.
    Any SDUST mode in blast-rs should reset the state at N, as pydustmasker
    does.
- **Measured on corpus queries** (bases masked / wall time, startup included):

  | Query | sdust | longdust | tantan |
  |---|---|---|---|
  | chr21 1.2 Mb | 54,039 / 0.06 s | 18,246 / 0.07 s | 71,661 / 0.09 s |
  | E. coli 4.7 Mb | 15,092 / 0.03 s | 5,472 / 0.12 s | 52,730 / 0.35 s |

  dustmasker needed 0.13 s and 0.42 s. All of these are negligible next to
  a search.

## 3. Recommendation

**(a) Default: exact `CSymDustMasker`, as blastn calls it.**
- Port it from query_layer.md §3.2 plus §1.2 above: `c1` draws first, the
  restart passes, and a fresh `CRandom` (unseeded `sm_State`) per query per
  call.
- `-dust` keeps its BLAST syntax.
- The oracle is `-outfmt 11`, not dustmasker, whenever the query has N.
- Port dustmasker's `GetDustMasks_SkipNs` wrapper as a separate function
  when makeblastdb `-mask_data` / a `dustmasker` port is wanted.

**(b) Alternative modes.**
- They are opt-in and labelled non-BLAST. Each one only changes the mask
  list fed to the existing union / `BLAST_ComplementMaskLocations` path, so
  soft and hard masking, lookup segments and KA all stay unchanged.
- The proposed option is `-mask-algo LIST`, a comma-separated union; the
  default `dust` means BLAST's DUST, controlled by `-dust`:
  - `dust`: the exact port, the default.
  - `sdust`: DUST without random N draws. N and other ambiguity codes split
    the sequence (state reset, the pydustmasker semantics), there is no
    restart pass, and `-dust`'s level and window are honoured. Use it when
    the query has assembly gaps or IUPAC codes: it is deterministic, strand
    symmetric, and never masks random bases inside an N run. Cheap: ~250
    lines, MIT reference.
  - `longdust`: a long-LCR mask, best as `dust,longdust`.
    - Parameters: `-longdust "k w t"`, default `7 5000 0.6`.
    - Target users are long reads and whole-chromosome queries, where
      satellites and VNTRs otherwise flood the lookup table and the
      ungapped extensions.
    - Port from lh3/longdust v1.4 (MIT); pydustmasker's Rust is a
      cross-check.
    - Pin the version: its output changed in 1.2, 1.3 and 1.4.
  - `tantan`: tandem-repeat masking, period ≤ 100, with `-tantan-r`
    (default 0.005).
    - The strongest protection against false homology.
    - **Licence blocker:** tantan is GPL-3. Either write a clean-room
      version from the paper (Frith 2011 NAR describes the HMM fully), or
      run the external `tantan` binary through a `-mask-cmd`-style hook.
      Don't copy its source or pydustmasker's port into an MIT/BSD crate.
    - Its probabilities would also allow a later "gentle masking" mode,
      which is a larger change to scoring and not needed now.
  - Not recommended now:
    - ULTRA: an annotation tool, its value is in MaskerAide's TRF stage
      (trf-alternatives memory);
    - Kmask: no code or licence;
    - WindowMasker's `-window_masker_db`: BLAST parity, already listed as
      "later, if asked" in plan.md.
  - Also offer `-mask-out FILE`, a BED of the final per-query masks. It
    makes every mode inspectable and is the natural regression oracle. For
    `dust` it must equal `-outfmt 11`'s list, whole-query masks included.

**(c) Subject (database) masking.**
- Yes, through the existing BLAST mechanism, not in the search:
  - makeblastdb stores per-OID masks tagged with an `EBlast_filter_program`
    id: dust 10, windowmasker 30, repeat 40, and **other 100–254**, which
    `mask_info_registry` assigns with an options string;
  - `blastn -db_soft_mask/-db_hard_mask ID` applies them (docs/spec/seed_order.md
    §7).
- So `makeblastdb -mask-algo sdust|longdust|tantan` can write masks as
  algorithm "other" with a descriptive options string. Stock blastn can then
  read and use them, so the databases stay format-compatible. Only the
  masking is new.
- Masking the subject at search time is not BLAST's model, and would cost
  the scan per subject. Keep subject masking at database build time.
- longdust is the most valuable one here: it keeps satellite arrays in a
  genome database from producing hits.

## 4. Experiment: SDUST vs NCBI DUST

Setup: lh3/sdust @89c42cb, RMBlast 2.17.1 `dustmasker` and `blastn`.
Files are in `/tmp/claude-1000/lowcomp/exp/` (`gen.py`, `gen2.py`,
`dm2bed.awk`, `asnmask.py`).

| Input | Result |
|---|---|
| 13 corpus query files (16S, chr21 1.2 Mb, E. coli, P. aeruginosa 6.4 Mb, gator 200 kb, reads, viral, …; ~4,350 intervals) | sdust == dustmasker on all 12 that dustmasker accepts. adversarial.fa makes dustmasker exit 3 (empty records) |
| `syn.fa`: 400 × 5 kb mutated tandem repeats, no N; W/T = 64/20, 64/30, 32/20, 48/25, 20/40 | identical |
| `syn.fa` at low levels (T = 2–16) | 2–6 lines differ, all at sequence ends: the restart pass (§1.2 item 2). blastn `-dust "12 64 1"` == dustmasker |
| `homo.fa`: 300 sequences of homopolymers and microsatellites, T = 10/20/30 | identical |
| `synN.fa`: short runs of N and other IUPAC codes | sdust differs (79–1,008 lines); blastn == dustmasker (20 sequences checked) |
| `longN.fa`: N runs longer than 64 | blastn ≠ dustmasker (§1.3); sdust positions shifted (bug, §2) |

**Conclusion:**
- On N-free input at the default level, SDUST and NCBI DUST give the same
  intervals. That supports the sdust README claim, with two caveats: low
  levels at sequence ends, and anything containing N or IUPAC codes.
- SDUST is therefore not a substitute for the exact port. As its own mode
  it is the "clean" DUST.

## Sources
- Morgulis A, Gertz EM, Schäffer AA, Agarwala R. A fast and symmetric DUST implementation to mask low-complexity DNA sequences. *J Comput Biol* 13:1028–1040 (2006). https://pubmed.ncbi.nlm.nih.gov/16796549
- Morgulis A et al. WindowMasker. *Bioinformatics* 22:134–141 (2006).
- lh3/sdust README and `sdust.c`: https://github.com/lh3/sdust ; minimap2 `sdust.c`: https://github.com/lh3/minimap2
- Li H, Li B. Finding low-complexity DNA sequences with longdust. *Bioinformatics* 42(3):btag112 (2026); arXiv:2509.07357. https://github.com/lh3/longdust
- Frith MC. A new repeat-masking method enables specific detection of homologous sequences. *NAR* 39:e23 (2011); Gentle masking of low-complexity sequences improves homology search. *PLoS ONE* 6:e28819 (2011). https://gitlab.com/mcfrith/tantan (GPL-3.0)
- Olson D, Wheeler T. ULTRA-effective labeling of tandem repeats in genomic sequence. *Bioinformatics Advances* vbae149 (2024). https://github.com/TravisWheelerLab/ULTRA (BSD-3)
- pydustmasker (Rust core, MIT): https://github.com/apcamargo/pydustmasker ; `sdust` crate: https://lib.rs/crates/sdust
- Kmask preprint (2026): https://sciety.org/articles/activity/10.64898/2026.09.22.753623
