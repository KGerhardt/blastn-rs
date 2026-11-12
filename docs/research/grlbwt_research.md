# grlBWT and fast FM-index seeding: research notes (2026-11-09)

This informs the deferred item "Revisit the FM-index seeder" (docs/decisions.md).
Prototype findings are in docs/research/seed_fm_findings.md and plan.md M9
("Large genome"). Reference numbers are in §7. The local microbenchmark is in
§4; it lives in `/tmp/claude-1000/grlbwt/` (`chase.c`, `lat.c`).

## 0. Short answer
- **grlBWT only builds the BWT.** It is a semi-external *construction*
  algorithm for the multi-string (BCR) BWT of highly repetitive
  collections. It outputs a run-length BWT and nothing else: no rank
  structure, no SA samples, no locate, no text access. It does not make
  "inspecting the flanking sequence" easier.
  - It builds a grammar internally, but uses it only for construction and
    then throws it away.
  - It is aimed at pangenome-scale collections (hundreds of human
    assemblies). It offers nothing for a single 2 Gb genome over
    libsais.
- **The user's memory more plausibly fits one of these three:**
  1. A **bidirectional** BWT index: the FMD-index, or its run-length
     successors b-move and move-rb. These extend a match left *and*
     right inside the index, which is how SMEM/MEM finders work.
  2. **GBWT/Giraffe**, which extends seeds without gaps along indexed
     haplotypes. The name "GBWT" is close to "grlBWT".
  3. **Grammar-compressed self-indexes**, which give random access to
     the text.
- **Flanking access is already solved for blast-rs** by the 2-bit
  sequence. What blast-rs can usefully take from (1) is the *maximality
  test*: locate only the left-maximal occurrences, then extend right in
  the 2-bit sequence. That is the "one locate per conserved run" lever.
- **Our 19–40 ns per LF step reflects how the code walks the index, not
  the index itself.** Tuned FM-indexes are just as latency-bound
  (~80–150 ns per dependent step in DRAM). They get ~8–15 ns per step by
  doing **many independent LF chains at once with prefetch**, with
  **one cache line per step**.
  - Measured here on 2 GiB: 147–189 ns dependent, 10 ns with 32 chains,
    prefetch and huge pages.
  - Our locate walks one chain at a time and touches about two lines per
    step.
- **Recommendation (§6).** Before trying any new structure, make three
  changes to our own index:
  1. batch the locates with prefetch, using a one-line block layout and
     huge pages;
  2. add the left-maximal filter;
  3. use one index per volume with a k-mer interval table.

  Expected effect on locate cost per seed: about 2.5× from batching at
  sample 32 (≈10× at sample 8), times up to `step`× from the filter. On
  a single 2 Gb genome this probably only reaches parity with the scan.
  The FM case is large databases (nt-like) with modest query sets,
  where scan cost grows with database size and FM cost does not.

## 1. What grlBWT is
- **Paper.** D. Díaz-Domínguez and G. Navarro, "Efficient construction
  of the BWT for repetitive text using string compression".
  - CPM 2022 (LIPIcs 223); journal version in *Information and
    Computation* 294:105088 (2023); arXiv 2204.05969.
- **Code.** github.com/ddiazdom/grlBWT, C++17, depends on sdsl-lite,
  **GPL-3.0**. It is marked experimental.
- **What it builds.** The BCR BWT of a string collection: the
  multi-string BWT of Bauer–Cox–Rosone, with one separator per string.
  For a single string this is the ordinary BWT.
- **Algorithm.** SA-IS-style induced sorting:
  - parse into LMS phrases, recurse on the phrase string, then induce
    the BWT back up the levels;
  - phrases are kept as a grammar, and intermediate BWTs are kept
    run-length encoded;
  - redundancy in the input therefore saves both memory and work.
  - It is semi-external, linear expected time, and partly multithreaded
    (`-t`, hashing phase).
- **Output.**
  - A run-length array of (symbol, length) in a custom `.rl_bwt` format.
  - `grl2plain` / `grl2rle` convert it to plain or standard run-length
    form; `reverse_bwt` recovers the strings.
  - No rank structure, no SA or SA samples, no locate.
- **Performance (authors).**
  - On human-assembly collections (14–75 GB): about 5× faster than
    ropebwt2 with 1.7× less peak memory, and about 2.8× faster than
    PFP-based builders (pfp-ebwt, r-pfpbwt) using much less memory.
  - 400 human assemblies (1.2 TB) took 41.2 h at 118.8 GB, about 10% of
    the input.
  - On short reads (less repetitive) it comes second in speed and
    memory.
  - ropebwt3's README names grlBWT as a possibly faster BWT builder.
- **What it does not give.** Suffix-array samples, locate support, text
  extraction.
  - To use its BWT as an FM-index you must add a rank structure and SA
    samples.
  - Samples come from a full inversion pass, n LF steps; ropebwt3 does
    this with its `ssa` command.
  - Or from a PFP builder (Big-BWT, move-r's `pfp` mode), which produces
    the r-index samples during construction.
- **Relevance to blast-rs.**
  - Single genome (n/r ≈ 2–4, so little run-length gain): none. libsais
    builds SA and BWT directly, multithreaded. `libsais_bwt_aux` even
    emits samples of the inverse SA at a power-of-two rate.
  - nt-like collections: grlBWT or ropebwt3 could build the BWT, but
    either way the SA-sample problem and the GPL licence remain.

## 2. "Inspecting flanking sequence around a seed": what actually does that
| Candidate | What it does | Fit to the recollection |
|---|---|---|
| **FMD / bidirectional BWT**: Lam et al. 2009 (2BWT); Li 2012 (FMD, used by BWA-MEM SMEMs and ropebwt3 `mem`); EPR bidirectional (Pockrandt et al. 2017) | Keeps intervals in both the BWT and the reverse BWT, so a match can be extended *left or right*. Finds maximal exact matches without leaving the index. | **High.** "Extend a seed match on both sides" is exactly this. |
| **b-move** (Depuydt et al., WABI 2024; AMB 2025; AGPL-3.0) and **move-rb** (Nalbach, MIT) | Bidirectional extension on the move structure, O(r) space. b-move is 5–7× faster than br-index; locate uses φ move tables. | High, for repetitive collections. |
| **GBWT / Giraffe** (Sirén et al., Bioinformatics 2020; Science 2021) | Indexes haplotype paths in a graph. Giraffe extends minimizer seeds without gaps along those haplotypes. | Plausible name confusion (GBWT ↔ grlBWT); "extend seeds into flanking haplotype sequence". |
| **Grammar-compressed indexes** (random access: Bille et al., SICOMP 2015; Claude & Navarro grammar self-indexes) | Extract any substring from the compressed text in about O(log n) per access. | grlBWT *has* a grammar, but only during construction. |
| **r-index toehold / φ** (Gagie, Navarro, Prezza, JACM 2020) | From one SA value, walks to its SA-neighbours' values. That gives *neighbouring occurrences*, not flanking text. | Low. |

- **Conclusion for blast-rs.** Random access to the flanks is solved by
  the 2-bit `.nsq` sequence (one cache line per 256 bases).
- **The idea worth borrowing** from the bidirectional indexes is the
  maximality test. In BWT row `i` of the interval of word `q[a..a+w)`:
  - `BWT[i] == q[a−1]` means the match also extends one base left, so
    the same subject run is found again from `a−1`;
  - only rows with `BWT[i] != q[a−1]` (left-maximal) need locating;
  - the right side is then read from the 2-bit sequence, and every
    `(a+j, s+j)` word match of the run is enumerated arithmetically.
- **Why this works.**
  - Each subject run of exact identity costs **one locate**, not up to
    `L−w+1`. The flanks are read with cheap 2-bit compares.
  - The BWT characters of an interval sit in adjacent cache lines, so
    scanning them is sequential.
  - It needs no reverse index.
  - Equivalent alternative: enumerate all MEMs ≥ w with an FMD index.
    That costs 2× the index for the same effect.
- **Expected locate reduction** on our data: 9 occurrences per seed on
  the 40 kb zebra-finch region; 6.6, 4.7 and 2.2 on 16S. It is larger
  for reads that match long runs exactly, since a 150 bp read with
  ws 28 gives up to 123 word occurrences per run.

## 3. State of the art for blast-rs's two needs
### (a) Seeding: find every occurrence of the query words, then sort by key
- **Cost model.** Measured: one dependent LF step costs about one memory
  latency.
  - FM time ≈ (indexes × words × ~12–16 search steps) + (located
    occurrences × sample/2 steps), plus the sort.
  - Scan time ≈ 0.53 ns per subject base.
- **Fast LF comes from four things:**
  1. **One cache miss per rank.**
     - Counts and the 2-bit BWT for a block share one 64-byte line,
       interleaved per symbol.
     - Examples: BWA-MEM2's 64-byte one-hot occurrence blocks
       (Vasimuddin et al., IPDPS 2019); AWFM-index / AWRY (Anderson &
       Wheeler, AMB 2021: strided bit-vectors, AVX2 popcount, 4–8×
       SeqAn3); genedex `Flat`/`Condensed` (Gottlieb & Reinert, AMB
       2025).
     - QuadRank (Groot Koerkamp, SEA 2026): four 16-bit deltas inside
       the line, 224 bases per line, 2.29 bits/bp for the whole count
       index.
  2. **Batching plus software prefetch** across independent queries or
     locates.
     - QuadRank: about 80 ns dependent vs about 8 ns per rank per
       thread with prefetch (laptop DRAM). Up to 8× on 1 thread.
     - QuadFm (32-query batches) is up to 4× faster than genedex.
     - genedex `locate_many` batches 64 queries for about 2×.
     - Movi: about one cache miss per step, plus prefetch, gives up to
       30× over r-index tools.
  3. **A k-mer interval lookup table** skips the first k steps (genedex
     depth 10, AWFM). It also removes the widest, cache-unfriendly
     intervals.
  4. **Huge pages.** Random access over a GB-scale index otherwise adds
     TLB misses. Measured here: 189 → 147 ns dependent, 14 → 10 ns
     batched. Move-r allocates large pages.
- **Locate, the dominant cost for many occurrences:**
  - A text-position sampled SA costs about sample/2 LF steps per
    occurrence. Each step is a dependent chain, so locates should be
    interleaved.
  - With a dense SA (sample 4–8; genedex/sview benchmark at 4), locate
    is a few steps.
  - With a full SA, the occurrences of an interval are *contiguous*:
    one miss, then sequential reads. That is 4 B/base u32 for indexes
    under 4 G rows. At that point the FM-index is just a suffix array
    with a fast interval finder, and seed.rs's sorted k-mer index is
    the same idea.
- **Repetitive collections:**
  - r-index φ-locate and move-r's φ⁻¹ move tables or RLZ-compressed SA
    give nearly sequential decoding of many occurrences (Dinklage et
    al., SPIRE 2025).
  - b-move's balanced φ tables are up to 7× faster than br-index φ.
  - These pay off only when n/r is large. For a single genome n/r ≈ 2–4
    (b-move's chr19 ×2 has n/r 3.58; E. coli ×2 has 1.99), so the
    move-structure index is *larger* than a 2-bit FM-index: 3–8 B per
    run (Movi 2 modes) against 0.3–0.8 B per base.
- **Ordering.** Every index returns occurrences in SA order, never
  subject order. Our `(OID, chunk, ⌈s_off/step⌉, diagonal)` key needs a
  sort (or radix sort per chunk) whatever the index. The cost of
  seed volume (extend+sort, memory for 984 M seeds) is the same for
  every index type.

### (b) Extension: subject flanks
- Already trivial in our design: the 2-bit sequence, mmapped.
- No compressed index beats a direct 2-bit read: grammar access costs
  about O(log n) misses, and FM extraction costs one LF step per base.
- Keep the 2-bit sequence as the source of truth, as findings
  recommendation 1 already says.

## 4. Local measurement: dependent vs batched random line access
- **Machine:** i7-12700H, WSL2, nice 19, single thread.
- **Workload:** `chase.c` runs k independent chains. Each step loads a
  64 B line, does a popcount and hashes to the next line, which models
  one LF step with a one-line rank. `lat.c` is a pure pointer chase.

| array | k chains | prefetch | huge pages | ns / step |
|---|---|---|---|---|
| 4 MiB (cache) | 1 | – | – | 22.5 |
| 4 MiB | 32 | yes | – | 2.3 |
| 2 GiB | 1 | – | no / yes | 189 / 147 |
| 2 GiB | 8 | no | no / yes | 22.3 / 19.5 |
| 2 GiB | 32 | yes | no / yes | 14.2 / **10.0** |
| 2 GiB pointer chase (`lat.c`) | 1 | – | no / yes | 169 / 124 |

- **Where our prototype sits.** It walks one locate chain at a time and
  touches about two lines per step: the occ block, then the `sampled`
  bitvector and `sampled_rank` arrays, which are separate.
  - On a cache-resident 5 Mb pack it costs 19 ns, matching the k=1
    cache row above.
  - On one index per volume it would approach 150–190 ns per step.
- **Batched,** the same index should reach about 10–15 ns per step on
  2 GB: ~10× over dependent access in DRAM.
- **Another miss in our code.** For `c == 0`, `Fm::occ` runs a
  `partition_point` over `special` on every A rank. That binary search
  is cheap with 84 sequences and costly in packs of many short
  sequences.

## 5. Options in or callable from Rust
| Option | What | Licence | Notes for us |
|---|---|---|---|
| **Own index, re-laid-out** | Our `fmindex.rs` | ours | Preferred: keeps the exact separator, chunk and segment semantics the gate depends on. |
| quadrank (crate) | BiRank/QuadRank one-line rank with `prefetch4`; QuadFm (count only) | MIT | AVX2 only. Usable as the rank layer, or copy the layout. No locate. |
| genedex (crate) | FM-index for text sets, libsais build, batched `locate_many`, lookup table, SA sampling | MIT / Apache-2.0 | Early (0.2.x). The best ready-made Rust FM-index, but it would need our segment/chunk mapping and special-symbol handling. |
| awry (crate) | Rust port of AWFM-index (AVX2/NEON), rayon batch search | BSD-3 | Excluded from the rust-fmindex-benchmark for unresolved issues; slower than genedex according to the QuadRank paper. |
| qwt (crate) | Quad wavelet tree, prefetch variants | MIT | Built for large alphabets. For σ=4, QuadRank is ≥1.5× faster. |
| libsais / libsais-rs | SA, BWT and `bwt_aux` construction, OpenMP | Apache-2.0 | Replaces our 8 Mbp/s SA-IS for single-genome volumes. |
| fmindex-collection (C++) | Gottlieb's rank / FM variants, incl. bidirectional | BSD-3 / CC0 / MIT parts | Reference for layouts. |
| sdsl-lite | Classic succinct library | GPL-3 (simongog); xxsds fork BSD-style | Slower on DNA rank than the above (QWT: ~2× faster than SDSL). |
| ropebwt3 | Run-length BWT build, FMD `mem`, slow sampled-SA locate | MIT | Good BWT builder and SMEM reference for collections. Locate is its admitted weak point. |
| grlBWT | BCR BWT construction | GPL-3.0 | Construction only (§1). Licence matters if blast-rs links it (blast-rs declares no licence yet; NCBI BLAST is public domain). Could run as an external tool. |
| Movi / Movi 2 | Move-structure pangenome index: MEMs, PMLs, count, classify | GPL-3.0 | No general locate. For pangenome classification, not BLAST seeding. |
| move-r / move-rb | Optimized r-index: φ⁻¹ move or RLZSA locate, bidirectional, PFP build | MIT | Best locate for redundant collections. C++/OpenMP, callable via FFI. |
| b-move | Bidirectional move structure, φ locate | AGPL-3.0 | Licence makes it reference-only. |

## 6. Recommendation
1. **Do not prototype grlBWT.** It is a builder for highly repetitive
   collections. Our problem is query-time locate cost, and nothing in
   grlBWT addresses it.
   - Revisit it (or ropebwt3, MIT) only if we build run-length indexes
     for nt-like collections, and then only as an external construction
     step.
2. **First prototype: fix our own FM seeder.** Keep the gate and the
   order key. In order of expected payoff:
   1. **Left-maximal filter.** Skip rows whose BWT symbol is
      `q[a−1]`, locate the rest, extend right in 2-bit and enumerate
      cells.
      - Gain: up to `step`× fewer locates; measured 2.2–9 occurrences
        per seed, more on reads.
      - Check against the gate. Ambiguous `q[a−1]`, context starts and
        chunk edges count as left-maximal.
   2. **Batched locate and search.**
      - Keep 32 chains in flight, advance them round-robin, and
        `prefetch` each chain's next block.
      - Put the sample-mark bits and their rank inside the same 64-byte
        line as the counts and BWT, e.g. 128 rows per line with u16
        deltas, QuadRank style.
      - Fold the special-symbol correction into a per-block count,
        removing the binary search.
      - Gain: at DRAM scale about 10× per step over dependent access.
        Per occurrence at sample 32 this goes from ~0.4 µs to roughly
        0.15–0.2 µs; at sample 8, to about 0.05 µs.
   3. **One index per volume or per 100s of Mb, never 5 Mb packs;
      huge pages (`madvise`).**
      - Add a 4^12 k-mer → interval table (128 MB as u32 pairs), so a
        ws ≥ 12 search costs ws−12 steps or fewer.
      - Fixes the 405-pack search blow-up (1.14 G search steps fall to
        about the 11-pack level of 42 M or below).
   4. **Stream seeds per chunk** (already noted) to bound memory.
   5. Replace SA-IS with **libsais** (Apache-2.0) for build speed.
3. **What to expect.**
   - **Zebra finch, megablast reads:** today 15.8 s (11 packs) vs scan
     2.36 s. With 1–3, locate falls to under 1 s; extend+sort of 14.2 M
     seeds remains. Expect roughly parity with the scan, not a clear
     win.
   - **blastn ws11 (984 M seeds):** seed volume dominates. The scan
     stays better.
   - **Where FM should win clearly:** nt-scale databases with a
     moderate query set.
     - Scan cost is linear in database size: ~800 s per pass at
       1.5 Tbp.
     - FM cost is about (words × ~5 batched steps × 10 ns) +
       (left-maximal occurrences × ~0.1–0.2 µs), independent of
       database size.
   - **Seeding is about 2% of a whole BLAST search** (2.4 s of 112 s),
     so for single genomes this stays low priority, consistent with the
     deferral.
4. **Second prototype, only for highly redundant collections:**
   move-r-style φ⁻¹ or RLZSA locate.
   - Space O(r), and many occurrences decode almost sequentially.
   - Try it after measuring n/r on the target database. It is not worth
     it for single genomes (n/r ≈ 2–4).
   - Spaced seeds (dc-megablast) remain a sorted-template-index problem
     either way.

## 7. References
- Díaz-Domínguez & Navarro. Efficient construction of the BWT for repetitive text using string compression. CPM 2022 / Inf. Comput. 294 (2023). arXiv:2204.05969. https://github.com/ddiazdom/grlBWT
- Li H. BWT construction and search at the terabase scale (ropebwt3). Bioinformatics 2024. arXiv:2409.00613. https://github.com/lh3/ropebwt3
- Li H. Exploring single-sample SNP and INDEL calling with whole-genome de novo assembly (FMD-index). Bioinformatics 28 (2012).
- Lam T.W. et al. High throughput short read alignment via bi-directional BWT. BIBM 2009.
- Gagie, Navarro, Prezza. Fully functional suffix trees and optimal text searching in BWT-runs bounded space (r-index). JACM 2020.
- Nishimoto & Tabei. Optimal-time queries on BWT-runs compressed indexes (move structure). ICALP 2021; arXiv:2006.05104.
- Zakeri, Brown, Ahmed, Gagie, Langmead. Movi: a fast and cache-efficient full-text pangenome index. iScience 2024. Movi 2: bioRxiv 10.1101/2025.10.16.682873. https://github.com/mohsenzakeri/Movi
- Depuydt et al. b-move: faster bidirectional character extensions in a run-length compressed index. WABI 2024 (LIPIcs 312:10); AMB 2025. https://github.com/biointec/b-move
- Bertram, Fischer, Nalbach. Move-r: optimizing the r-index. SEA 2024 (LIPIcs 301:1). Dinklage, Fischer, Nalbach, Zumbrink. RLZ-r and LZ-End-r: enhancing Move-r. SPIRE 2025; arXiv:2507.17300. https://github.com/LukasNalbach/Move-r
- Boucher et al. Prefix-free parsing for building big BWTs. AMB 2019.
- Anderson & Wheeler. An optimized FM-index library for nucleotide and amino acid search (AWFM). AMB 16 (2021). https://github.com/TravisWheelerLab/AvxWindowFmIndex ; Rust port https://github.com/UM-Applied-Algorithms-Lab/AWRY_Index
- Groot Koerkamp R. QuadRank: engineering a high throughput rank. SEA 2026; arXiv:2602.04103. https://github.com/RagnarGrootKoerkamp/quadrank ; https://curiouscoding.nl/posts/quadrank/
- Gottlieb & Reinert. Engineering rank queries on bit vectors and strings. AMB 2025 (10.1186/s13015-025-00291-9).
- Pockrandt, Ehrhardt, Reinert. EPR-dictionaries. RECOMB 2017; arXiv:1608.02413.
- genedex: https://github.com/feldroop/genedex ; benchmark: https://github.com/feldroop/rust-fmindex-benchmark (hg38, 377 MB of 50-mers, SA sample 4, 56-core Xeon). Plot labels read from the SVG: locate 1.6–2.6 s for genedex vs 2.3–2.4 s sview vs 7–10 s rust-bio. The bar-to-label mapping is inferred and thread use is not stated, so treat these as relative only.
- Kurpicz, Savino, Venturini. Faster wavelet tree queries (QWT). SPE 2025. https://github.com/rossanoventurini/qwt
- Vasimuddin, Misra, Li, Aluru. Efficient architecture-aware acceleration of BWA-MEM for multicore systems. IPDPS 2019.
- Sirén et al. Haplotype-aware graph indexes (GBWT). Bioinformatics 2020. Sirén et al. Pangenomics enables genotyping of known structural variants in 5202 diverse genomes (Giraffe). Science 2021.
- Bille et al. Random access to grammar-compressed strings and trees. SICOMP 2015.
- libsais: https://github.com/IlyaGrebnov/libsais (Apache-2.0).
