# Query maskers: what the accuracy evidence says

Research note, 2026-11-09. It follows docs/research/lowcomplexity_research.md, which
covers the exactness of DUST and SDUST, licences, porting, and timings on
chr21/E. coli; none of that is repeated here. This note covers a different
question: **is there evidence that tantan, ULTRA, longdust or WindowMasker
find the sequence that causes spurious alignments more accurately than DUST,
or are they just faster or more aggressive?**

Tags:
- **[measured]**: I ran it myself. Scripts and outputs are in
  `/tmp/claude-1000/mask_accuracy/` (`scripts/`, `masks/`, `out/`, `out2/`,
  `null_results.txt`, `sens_results.txt`, `mask_stats.txt`,
  `strand_stats.txt`).
- **[derived]**: I computed it from the authors' raw data, not from a number
  printed in the paper.
- **[unverified]**: from an abstract or excerpt only; I did not read the full
  text.

## 0. Summary

- **tantan: yes, the claim holds for homology search, and it is the only tool
  with direct evidence.**
  - The evidence: Frith 2010 (BMC Bioinf 11:80) and Frith 2011 (NAR
    39:e23). Their test aligns a genome to a *reversed* genome, which has no
    true homologs, so every alignment found is spurious.
  - After masking with DustMasker, alignments with E < 1e-30 remained
    (NAR Fig. 4). This held even at `-level 16`, where DUST masked as much
    as TRF or more (BMC Table 1).
  - tantan brought the counts down to roughly what shuffled sequence gives
    (NAR Fig. 5).
  - So the advantage is in *which* bases get masked, not *how many*:
    tantan finds longer-period and compound repeats that DUST's 3-mer,
    64 bp window cannot see.
  - The cost: a small loss of true hits (PLoS ONE 2011), poor strand
    symmetry, and over-masking of GC-rich or AT-rich DNA with the default
    matrix.
- **ULTRA: more sensitive as a tandem-repeat *annotator* only. Nobody has
  shown that it reduces spurious alignments.**
  - Olson & Wheeler 2024 measure genome coverage against coverage on
    window-shuffled sequence (the "FDR").
  - They compare with TRF, and with tantan's `-f4` tandem-repeat mode,
    which tantan's README says is *not* for avoiding false homologs.
  - The paper has no homology-search test. In my small test, ULTRA was
    about as good as tantan with hard masking and worse with soft masking.
    It was also ~40× slower and used 3.3 GB.
- **longdust: a different target (long LCRs and satellites). It does not
  replace DUST for spurious hits.**
  - Li & Li 2026 say plainly that there is no ground truth, so no accuracy
    is claimed. They report agreement instead: 97.9% of TRF's repeats with
    ≥4 copies.
  - Used alone it leaks spurious hits from short LCRs **[measured]**.
    Its value is in a union with DUST, on satellite-rich queries.
- **WindowMasker: targets over-represented k-mers, not low complexity.**
  - Morgulis 2006 measured it against RepeatMasker-masked databases, in
    "matches to repetitive sequence" and "apparently non-repetitive" matches.
  - Interspersed repeats are genuine homologs (Frith 2010/2011), so
    WindowMasker cuts output volume, not false homology. It needs DUST
    alongside it.
- **SDUST is DUST.** Same scoring and same intervals on N-free input
  (lowcomplexity_research.md §4). Its accuracy is DUST's, and any difference
  between them is speed and N handling.
- **The biggest single factor in my test was soft vs hard masking, not which
  masker.**
  - BLAST's default masks only in the lookup table (seeding), not in
    extension.
  - Frith 2010/2011 showed seed-only masking does not stop spurious
    alignments. My test agrees **[measured]**:
    - default blastn (DUST, soft) leaves 30 alignments with E ≤ 1e-3,
      the best at E = 3e-18;
    - the same DUST mask applied hard leaves 0;
    - tantan soft leaves 6 (best 1e-10);
    - dust+tantan soft leaves 2 (best 3e-6).

## 1. Comparison table

| Tool | Targets | Misses by design | Evidence on sensitivity / precision | Effect on homology search (published) | Speed | Main caveats |
|---|---|---|---|---|---|---|
| **DUST** (symmetric; dustmasker / blastn `-dust`) | Short compositional LCRs scored by 3-mer counts, perfect intervals ≤ 64 bp, level 20 | Tandem repeats with units long enough that 3-mer counts look random; anything needing context > 64 bp; satellites (Li & Li 2026 §3.1: "naturally misses … all alpha satellite") | Morgulis 2006 JCB: masks a superset of the old DUST; "percentage of additional bases masked and the effect on MegaBLAST outputs are very small" (abstract; excerpt: < 2% per human chromosome **[unverified]**). No truth-set benchmark. | Fails to stop spurious alignments even with hard masking: C. elegans vs reversed P. pacificus (Frith 2011 NAR Fig. 2A, 4A), nematode/fish/plant pairs (Frith 2010 Fig. 1–2, `-level 16`). Over-masks AT-rich genomes yet still lets spurious alignments through: masks 47% of P. falciparum (NAR Table 2) | 18 s per 100 Mb (NAR) | Soft (seed-only) use is BLAST's default and leaks. Off for blastn-short |
| **SDUST** (lh3; minimap2) | = DUST | = DUST | Same intervals as DUST on N-free input **[measured]** (lowcomplexity_research.md §4, and here: human 2 Mb differs only by the 30 N bases). Kmask preprint: SDUST-masked Kraken DB, FP rate 5.17% vs unmasked 7.52% (abstract **[unverified]**) | = DUST | ~4× dustmasker | Its N handling has a bug (state carries across N) |
| **longdust** (Li & Li, Bioinformatics 42:btag112, 2026) | Long LCRs: satellites, VNTRs, STRs with long units; k = 7, w = 5 kb | Repeats with < ~4 copies (min copies ≈ 3 + (k−1)/r, §3.1); short LCRs below the T = 0.6 per-k-mer threshold; units > w (e.g. an 18 kb satellite) | "Due to the lack of ground truth, we could not calculate the accuracy" (§3.1). Agreement on T2T-CHM13: 277.1 Mb found, 224.3 Mb in annotated satellites; 97.9% of TRF's ≥4-copy repeats (244 Mb) found; only 14.8% of TRF's < 4-copy repeats | None for search. Motivated by variant-calling false positives (Li 2025) and by speeding up whole-genome alignment (blocks > 10 kb are 99.2% satellite) | T2T: 0.94 CPU-h (SDUST 0.07, tantan 0.56, TRF 12.8, ULTRA 146) | Heuristic; strand symmetry comes from taking the union of both strands. Output changed in 1.2–1.4 |
| **tantan** (Frith, NAR 39:e23, 2011) | Tandem and "non-tandem simple" repeats, period ≤ 100 (`-w`); forward–backward posterior ≥ 0.5 | Periods > w; it deliberately leaves the first unit unmasked; it is tuned to mask "only the most egregious repeats" | Reversed-sequence test: no excess over shuffled sequence for nematodes, plants, proteins, and AT-rich DNA with `atMask` (NAR Fig. 5A–C, E). Mammals not fully cleaned at r = 0.005 (Fig. 5D). Masks < 10% of most genomes at r = 0.005 (Fig. 6) | **The only masker with direct published evidence of eliminating spurious alignments.** Gentle masking (PLoS ONE 6:e28819) recovers the true hits lost to masking: +12 human NUMTs out of 914, +703 metagenomic reads out of 543,115, 6,422 protein-coding segments missed by harsh masking. Specificity is unchanged | 78 s per 100 Mb (NAR); T2T 0.56 h | Strand asymmetric (Li & Li Fig. 3; 46% here **[measured]**). Over-masks biased composition with the default matrix. GPL-3. Soft masking does not work with it (NAR Fig. 8) |
| **ULTRA** (Olson & Wheeler, Bioinf Adv vbae149, 2024) | Tandem repeats with explicit indel states, per-repeat scores and p-values, period ≤ 100 by default (≤ 500 or more possible) | Repeats with < 2 units by default (`--min_unit 2`) | Coverage at an estimated FDR ≤ 10% (coverage on 20 kb window-shuffled genomes) is higher than TRF and `tantan -f4` on 5 genomes (Fig. 4). Not on P. falciparum (80.7% AT) | **None.** The paper motivates ULTRA by BLAST/HMMER false positives (§1.1.2) but never measures them | T2T, period 10: 1.2 CPU-h (16 threads). Period 500: 115 CPU-h (Table 3) | Memory (3.3 GB for 2 Mb with 4 threads **[measured]**). FDR depends on composition; it needs `--tune`. Large period ⇒ fragmented blocks (N50 of 10 kb on satellites vs 2.9 Mb for longdust) |
| **WindowMasker** (Morgulis et al., Bioinformatics 22:134, 2006) | Genome-wide over-represented k-mers: interspersed repeats and some LCRs, from a per-genome counts file | Repeats that are not frequent in the genome the counts were built from; LCRs (it is used together with DUST) | Against RepeatMasker-masked human: "more matches that are apparently non-repetitive and fewer matches to repetitive sequences" (abstract **[unverified]** beyond the abstract) | Interspersed repeats give genuinely homologous hits, so WindowMasker controls output volume, not false homology (Frith 2010 Background; PLoS ONE Discussion). WindowMasker+DustMasker, soft: spurious alignment < 1% of total alignment at a suitable cutoff (Frith 2010 Fig. 3) | Linear; needs counts (5 s for a 46 Mb chr21 **[measured]**) | Masks 15–37% of genomes (Frith 2010 Table 1); 25% of a chr21 window **[measured]** |
| **TRF** (RepeatMasker's simple-repeat engine) | Tandem repeats; RepeatMasker uses periods ≤ 10 | Compound repeats; "not designed to find compound repeats" (NAR Fig. 2C) | TRF with tuned parameters (`2 5 5 80 10 30 200`, hard) was "the only one" of six methods that suppressed spurious alignments well (Frith 2010 Fig. 1). It still leaves excess on human vs opossum (NAR Fig. 4C) | Good with hard masking only; standard parameters do worse | 677 s per 100 Mb (NAR); 8.7–12.8 h on T2T | Crashes or runs very slowly on satellites; licence |
| **SEG / nseg / runnseg** (Wootton & Federhen 1996) | Compositional bias (entropy) | Tandem repeats with complex units | Fails in reversed-sequence tests (Frith 2010; SegMasker on proteins, NAR Fig. 2B, 4B) | Leaks | Fast | Mostly for proteins |
| **Kmask** (preprint 2026) | Low-entropy k-mer windows, hard-masked to N, for Kraken databases | — | False positives on human reads: 5.78% (Kmask) vs 7.52% (unmasked) vs 5.17% (SDUST); masks 1.33% vs SDUST's 1.85% (abstract **[unverified]**) | k-mer classification only | — | No code or licence found |
| **mdust** (TIGR) | DUST variant used in EST/variant-calling pipelines (Li 2014) | — | No benchmark found | — | — | Not considered further |

## 2. Per tool

### 2.1 DUST and SDUST
- **Targets:** short LCRs, scored by triplet counts. The score is
  Σ c(c−1)/2 / ℓ, and a run must reach `level` (20). Intervals are limited
  to the 64 bp window.
- **What it misses by design:**
  - Tandem repeats whose unit is long enough that the triplet profile looks
    near-random over 64 bp. Frith 2010 Fig. 2 shows a C. elegans repeat
    unit chance-matching a reversed C. brenneri unit that DustMasker does
    not mask: "DustMasker and runnseg can detect short-period tandem
    repeats, but … it is important to detect longer-period repeats too."
  - Anything that needs context longer than 64 bp, such as satellites.
- **Over-masking:**
  - DUST is composition-blind. It masks 47% of P. falciparum and 37% of
    D. discoideum (NAR Table 2), yet those pairs still give spurious
    alignments much stronger than expected (NAR Fig. 4D).
  - So DUST is not a "precise" masker. In AT-rich genomes it masks a lot
    and still misses the regions that cause the trouble.
- **The 2006 symmetric-DUST paper is about consistency, not accuracy.**
  - The new rule is reversal-symmetric and context-free, and masks a
    superset of the old rule.
  - Its additional masking and its effect on MegaBLAST are "very small".
  - It has no truth set and no false-positive benchmark.
- **SDUST:** identical scoring and intervals. Its "accuracy" is DUST's
  **[measured]**, and the only differences are N handling and speed
  (lowcomplexity_research.md).

### 2.2 tantan
- **Model:** an HMM with one background state and repeat states for offsets
  1..w (w = 100 for DNA).
  - Repeat states are weighted by a decay of 0.9 per extra period.
  - It computes per-letter posteriors by forward–backward and masks
    positions with posterior ≥ 0.5.
  - It is meant to capture slippage-born sequence, including "non-tandem
    simple regions" that are weakly self-similar at many offsets. TRF
    misses these (NAR Fig. 2D).
- **Parameters were set "by guesswork, trial and error".**
  - Maximum-likelihood fitting masked most of the sequence (NAR, Masking
    parameters).
  - Frith flags the risk that he over-fitted them to his test cases
    (Discussion).
- **Accuracy evidence:**
  - Test design: whole genome vs reversed genome with LAST, compared with
    the theoretical E-value curve and with shuffled sequence.
    - DustMasker, SegMasker and TRF left alignments with E < 1e-30 (Fig. 4,
      Discussion).
    - tantan brought the counts down to the shuffled level for
      nematode/nematode, plant/plant, protein/protein, and AT-rich pairs
      with `atMask` and r = 0.01 (Fig. 5).
    - Human/opossum still showed an excess at r = 0.005. Raising r to 0.01
      reduces it.
  - **Cost in true hits** (PLoS ONE 2011, Table 2 and text):
    - harsh tantan masking missed 12 of 914 human NUMTs found with gentle
      masking, plus 1 of 1 in C. elegans (a known NUMT);
    - it missed 703 of 543,818 metagenomic read matches;
    - it missed 6,422 of 225,002 protein-coding segments in human;
    - in the reversed-read control, gentle masking aligned 7,910 reads and
      harsh masking 7,907, so specificity was essentially unchanged.
  - The masking-rate figure (NAR Fig. 6): < 10% of most genomes at
    r = 0.005, and ~24% of P. falciparum with the at77 matrix, which falls
    to 17% with `atMask`.
- **Recommendations from the authors** (README, NAR):
  - Mask both sequences. If you mask only one, use r = 0.02 (0.05 for
    AT-rich DNA).
  - Hard masking, or re-alignment without masking after homology is
    decided.
  - Seed-only soft masking "does not reliably prevent false homology
    predictions".
- **Caveats:**
  - It deliberately leaves the first repeat unit unmasked, which makes it
    strand asymmetric. The README warns that masking one strand and
    aligning the other can leave non-equivalent units unmasked.
  - Li & Li Fig. 3: a large fraction of tantan regions is strand-specific,
    60% outside satellites.
  - **[measured]** 1 − Jaccard between the forward and reverse-complement
    masks: 46.1% on human chr21:30–32 Mb and 42.7% on the gator slice.
    - The same figure is 0.02% / 0% for DUST, 0% for longdust (which takes
      the union) and 1.3% for ULTRA.
    - The union of both strands is 8.0% of human bases, against 6.2% for
      one strand.
  - **Over-masking of biased composition [measured]** (the default matrix
    assumes 50% GC):
    - P. aeruginosa (66% GC): 4.84% masked (10.3% at r = 0.02), vs DUST
      0.59% and ULTRA 2.52%;
    - E. coli: 1.14%, vs DUST 0.33%.
    - Bacterial genomes produce no spurious-alignment excess even unmasked
      (Frith 2010 Fig. 1). In my test, P. aeruginosa vs reversed E. coli
      gave 0 alignments at E ≤ 1e-3 unmasked. So this extra masking
      removes coding sequence for no specificity gain.
  - Its FAQ says plainly that it masks functional sequence ("Of course").

### 2.3 ULTRA
- **Model:** an HMM like tantan's, plus explicit period-specific
  insertion/deletion and J-state offset chains.
  - Decoding is Viterbi, with emission/background ratios.
  - It reports per-repeat scores, exponential-fit p-values, consensus units
    and subrepeat splits.
- **Accuracy evidence** (Olson & Wheeler 2024 §3.1, Fig. 4, Suppl. S1–S8):
  - "Accuracy" is coverage at an estimated FDR, where FDR = coverage on a
    20 kb window-shuffled genome / coverage on the real genome.
  - With defaults and with grid-optimized parameters (FDR ≤ 10%), ULTRA
    covers more than TRF and tantan on M. tuberculosis, N. crassa, maize
    and T2T. It also had the lowest FDR on most genomes, but not on
    P. falciparum.
  - **[derived]** From the authors' `results/coverage.xlsx`
    (github.com/TravisWheelerLab/ULTRA-paper), taking each tool's highest
    coverage with FDR ≤ 10%:

    | Genome | Max period | ULTRA | tantan `-f4` | tantan (no `-f4`) | TRF |
    |---|---|---|---|---|---|
    | T2T-CHM13 | 10 | 7.37% | 3.82% | 7.32% | none ≤ 10% FDR |
    | T2T-CHM13 | 500 | 19.21% | 11.35% | 15.91% | 12.89% |
    | Maize | 500 | 16.53% | 3.97% | 9.88% | 8.20% |
    | P. falciparum | 10 | 21.25% | 12.55% | 13.09% | none |
    | S. coelicolor (72% GC) | 500 | 11.00% | 1.50% | 2.02% | none |

  - The figure uses `tantan -f4`. Run in its default (masking) mode,
    tantan almost matches ULTRA at period 10 on T2T (7.32% vs 7.37%).
- **What this shows and does not show:**
  - It shows that ULTRA labels more sequence as tandem repeat per unit of
    shuffled-sequence false coverage.
  - It does not show that the extra coverage is what causes spurious
    alignments.
  - It does not compare with tantan's homology-oriented posterior mode;
    `-f4` is a Viterbi tandem-repeat finder.
  - The paper itself frames masking thresholds as a trade-off: "low
    thresholds mask too much and result in reduced annotation sensitivity".
- **Other caveats:**
  - Its FDR depends on composition (`--tune`/`--tune_indel` are
    recommended).
  - At large periods it splits satellites into many blocks.
  - Cost: 146 CPU-h and 33 GB for T2T at period 500 (Li & Li Table 1). In
    my run: 7.1 s and 3.3 GB on 2 Mb with 4 threads, against 0.17 s for
    tantan **[measured]**.
  - Its value is annotation: periods, units, and RepeatMasker's planned
    TRF replacement.

### 2.4 longdust
- **Model:** a k-mer-count likelihood complexity score.
  - The score is S = Σ log c(t)! − T·ℓ − f(ℓ), with k = 7, T = 0.6 and
    w = 5 kb.
  - It finds "good" LC intervals heuristically in about O(wL).
  - It is strand-symmetric because it takes the union of both strands.
- **Evidence:** Li & Li 2026 §3:
  - It has no accuracy figure, only consistency with other tools.
  - It finds 277 Mb on T2T, of which 224 Mb are satellite, and only 3.2 Mb
    is not found by T2T satellite annotation, TRF or SDUST.
  - It misses low-copy repeats: of TRF's < 4-copy repeats, only 14.8%
    overlap.
  - Its blocks are long (satellite N50 of 2.9 Mb, vs 340 bp for tantan),
    which suits masking whole arrays.
- **Applications:** the authors cite use in variant filtering (Li 2025) and
  structural-variant stratification, where SDUST "missed long LC regions
  that harbor false variant calls". These are not homology search.
- **[measured]** On euchromatic human chr21:30–32 Mb:
  - longdust masks 1.8% (DUST 4.7%), and 93% of its bases fall inside the
    DUST mask (pairwise table in `mask_stats.txt`);
  - in this region it adds almost nothing to DUST: the union is 96.3 kb vs
    93.7 kb for DUST alone.
- **[measured]** On the 3 Mb gator slice:
  - longdust masks 8.6% (DUST 4.8%), and only 29% of it overlaps DUST;
  - dust+longdust masks 10.9%.

### 2.5 WindowMasker
- **What it masks:** k-mers that are frequent in a given genome (from a
  counts file). This mostly means interspersed repeats.
- **Evidence:** Morgulis 2006 used BLAST outputs against WindowMasker- vs
  RepeatMasker-masked databases. WindowMasker gave more non-repetitive
  matches and fewer repetitive ones (abstract; the numbers are in a paper
  I did not read in full **[unverified]**).
- **Why it does not reduce false homology:** the "repeat" hits it removes
  are true homologies, between copies of the same TE family. They cost
  time and output, not specificity (Frith 2010 Background; PLoS ONE
  "Interspersed repeats are not low complexity").
- **[measured]**
  - Without DUST, WindowMasker alone with soft masking leaves strong
    spurious alignments (best E = 1e-35, 172 alignments at E ≤ 1e-3).
  - WindowMasker+DUST soft leaves 4 (best 6e-9).
  - The cost in sensitivity is the largest of all the maskers: hard
    masking falls from 95.2% to 79–80% correct coverage at 20% divergence
    (§3).
  - It is meant for speed and output control, used soft.

### 2.6 Other tools
- **TRF:** what RepeatMasker uses for simple repeats. With tuned parameters
  and hard masking it was the best of the 2010-era methods (Frith 2010).
  It is slow on satellites and not an option for blast-rs.
- **SEG / nseg / runnseg:** these fail the reversed-sequence tests (Frith
  2010, 2011).
- **Kmask:** an entropy masker for k-mer classifiers. It is about as good
  as SDUST and masks less; there is no code to evaluate.
- **mdust:** a DUST variant with no benchmark.
- **BLASTZ/lastz entropy adjustment:** this also leaks spurious alignments
  (Frith 2010 Fig. 1, row 6).

## 3. Homology search: my small experiment [measured]

- **Why I ran it:** none of the published tests use BLAST's own seed and
  extend with BLAST's default (seed-only) masking, and none include
  longdust or ULTRA. So I repeated the reversed-sequence design at a small
  scale with stock blastn 2.17.0.
- **Masks:** each masker's mask was applied through lower case with
  `-dust no -lcase_masking`:
  - "soft" is `-soft_masking true`, BLAST's default (lookup table only);
  - "hard" is `-soft_masking false`;
  - "both" is a hard query mask plus the same masker's mask applied to the
    subject as N, before reversing it.
- **Sequences:** query human chr21:30,000,001–32,000,000 (2 Mb), and
  subject a 3.06 Mb gator slice, reversed but not complemented. I also ran
  the swap: gator vs reversed human.
- **Check on the setup:** `dust soft` gives exactly the same alignments as
  default blastn on unmasked input: 5 and 25 alignments at
  E ≤ 1e-3 (of 95 and 257 at E ≤ 10) in the two directions. So lowercase plus
  soft masking reproduces BLAST's default behaviour exactly.

### 3.1 Spurious alignments
Each cell gives the number of alignments with E ≤ 1e-3, then the best
E-value. "H→rG" is human vs reversed gator and "G→rH" is gator vs reversed
human. The expected count is about 0.001.

| Masker | blastn soft (H→rG / G→rH) | blastn hard | megablast soft |
|---|---|---|---|
| none | 127,602 / 127,466, best 1e-35 | (same) | 122,252 / 122,246, best 1e-26 |
| dust (= BLAST default) | **5 / 25, best 3e-18** | 0 / 0, best 2e-2 | 0 / 0 |
| longdust | 693 / 101, best 3e-18 | 425 / 59, best 3e-13 | 1 / 0, best 1e-6 |
| tantan (r = 0.005) | 1 / 5, best 1e-10 | 0 / 0, best 0.2 | 0 / 0 |
| tantan r = 0.02 | 1 / 4, best 1e-10 | 0 / 0 | 0 / 0 |
| ULTRA (default, p ≤ 100) | 20 / 1, best 8e-20 | 5 / 0, best 5e-4 | 5 / 0, best 2e-4 |
| WindowMasker | 71 / 101, best 1e-35 | 2 / 4, best 1e-10 | 0 / 0 |
| wm+dust | 0 / 4, best 6e-9 | 0 / 0 | 0 / 0 |
| dust+longdust | 5 / 22, best 1e-17 | 0 / 0 | 0 / 0 |
| dust+tantan | **0 / 2, best 3e-6** | 0 / 0 | 0 / 0 |

- With both sides masked ("both"), every masker gave ≤ 1 alignment at
  E ≤ 1e-3.
- A non-reversed but unrelated control (human vs gator, E ≤ 1e-5) gave the
  same ranking:
  - none: 57,984;
  - every masker 0, except longdust (soft 189, hard 45), ULTRA soft (11)
    and WindowMasker soft (7).
- In bacteria (P. aeruginosa vs reversed E. coli, blastn), there were 0
  alignments at E ≤ 1e-3 even unmasked. Masking has nothing to fix there.
- **Example of the soft-masking leak:** the 1e-17 hit after DUST soft
  masking is a 74 bp `(AT)n` run in gator (`_J000000:2184248`).
  - DUST masks it, but only from seeding.
  - The extension from flanking seeds runs straight through it.

### 3.2 Lost true hits
- **Setup:** a simulated homolog.
  - The same human 2 Mb, with RepeatMasker's interspersed repeats replaced
    by N (to avoid an explosion of paralogous Alu hits), keeping simple and
    low-complexity repeats. This leaves 1.10 Mb of non-N sequence.
  - It was evolved to 20% substitutions + 4% short indels (and 10% + 2%).
- **Metric:** the percentage of non-N query bases covered by
  correct-locus alignments at E ≤ 1e-5. The second figure is the same
  percentage within RepeatMasker simple/low-complexity regions (35.4 kb).

| Masker | blastn, 20% div: soft | hard | both | megablast, 10% div: soft | hard |
|---|---|---|---|---|---|
| none | 95.24 (LCR 90.8) | | | 87.88 (LCR 77.0) | |
| dust | 94.63 (78.4) | 89.90 (25.7) | 89.69 | 86.51 | 81.00 |
| longdust | 94.81 (82.0) | 93.21 (56.3) | 93.16 | 87.24 | 85.57 |
| tantan | 94.44 (78.3) | 88.75 (22.4) | 88.05 | 85.81 | 77.60 |
| tantan r = 0.02 | 94.09 | 84.53 | 81.99 | 83.94 | 70.70 |
| ULTRA | 94.53 (77.4) | 89.04 (20.7) | 88.80 | 86.35 | 78.18 |
| WindowMasker | 94.27 | 80.46 | 77.67 | 83.41 | 64.74 |
| wm+dust | 93.99 | 79.05 | 76.11 | 83.06 | 63.14 |
| dust+longdust | 94.59 | 89.70 | 89.48 | 86.47 | 80.77 |
| dust+tantan | 94.33 (76.6) | 86.93 (16.7) | 86.05 | 85.53 | 75.48 |

**What the two tables show:**
- **Soft masking costs almost nothing in sensitivity:** 0.3–1.3 points.
  But it leaks spurious alignments for every single masker.
  - dust+tantan soft was the best compromise in this test: 2 spurious
    alignments with best E = 3e-6, and 94.33% sensitivity against 94.63%
    for BLAST's default.
- **Hard masking removes the spurious alignments for DUST, tantan,
  wm+dust and dust+tantan.**
  - At this 2–3 Mb scale, hard DUST is as clean as hard tantan.
  - Frith's genome-scale tests (100 Mb–3 Gb, more diverse repeat periods)
    do separate them. My test is too small to reproduce that, so it does
    not contradict it.
  - Hard masking costs 5–6.5 points of coverage at 20% divergence. Within
    simple repeats, 70–80% of the homologous LCR sequence becomes
    unalignable.
  - That cost is inherent: a masker cannot tell homologous LCRs from
    convergent ones. It is why Frith proposes gentle masking and
    re-alignment.
- **Per unit of specificity, tantan's sensitivity cost is close to DUST's**
  (88.75 vs 89.90 hard, 94.44 vs 94.63 soft), and its soft-mode leakage
  is lower. That is the "more precise, not just more" claim, in miniature.
- **longdust alone keeps sensitivity but leaks badly.** It is not a
  short-LCR masker.
- **ULTRA hard is as sensitive as tantan, slightly leakier, and much
  costlier to run.**
- **The simulation's limits:**
  - real LCRs re-expand by slippage, so true LCR homology is less
    alignable than in the simulation;
  - the scale is small;
  - one region of one genome;
  - E-values are relative to a 3 Mb database.
  - Treat these results as direction, not effect size.

## 4. Recommendations for blast-rs

1. **Keep `dust` (exact BLAST) as the default.**
   - In the documentation, make the soft vs hard point first: with
     BLAST's default `-soft_masking true`, no masker reliably prevents
     spurious alignments (Frith 2010, 2011; §3.1).
   - Users who care about false homology should add
     `-soft_masking false`.
   - Worth planning: **gentle masking** as a future scoring mode, where a
     masked pair scores min(s, 0) in extension (PLoS ONE 2011).
     - It is a score-matrix change: lower-case rows score 0 for matches
       and keep mismatch penalties.
     - It keeps hard masking's specificity and recovers part of the lost
       true hits.
     - Optionally, add a final unmasked re-alignment as LAST does.
2. **`tantan` is the specificity masker.**
   - Recommend `dust,tantan` (the union) for eukaryotic genomic DNA where
     false homology matters: whole-genome or chromosome comparisons,
     NUMT/pseudogene/TE-host searches, cross-species searches, and
     contamination screening.
   - Defaults:
     - r = 0.005 when both query and database are masked;
     - r = 0.02 when only the query is masked, which is the usual blast-rs
       case (tantan README §Recommendations 2);
     - offer the `atMask` matrix with r = 0.01 for AT-rich genomes
       (Plasmodium, Dictyostelium).
   - Make it **strand-symmetric** by taking the union of the forward and
     reverse-complement masks, as longdust does.
     - blastn searches both strands with one query mask, and tantan's
       one-strand masks differ by about 45% **[measured]**.
     - This is a blast-rs design choice; there is no published evaluation
       of it.
3. **`longdust` is the satellite/VNTR masker. Always use it together with
   DUST (`dust,longdust`), never alone.**
   - For long reads, whole chromosomes and T2T assemblies, and
     satellite-rich genomes, its value is mostly speed and seed volume.
   - Large satellite arrays become single masked blocks, which matters
     most for database masking (`makeblastdb`).
   - For specificity on the same queries, use `dust,longdust,tantan`.
4. **Bacteria, viruses, organelles and GC-rich genomes: keep `dust`.**
   - These genomes show no spurious-alignment excess even unmasked
     (Frith 2010; §3.1).
   - tantan's default matrix over-masks them: 4.8% of P. aeruginosa, i.e.
     mostly coding sequence.
5. **Genes, transcripts and protein-coding queries: keep `dust`, used
   soft.**
   - tantan and ULTRA mask coding repeats (tantan FAQ). Use `dust,tantan`
     with hard masking only when you are hunting distant homologs and
     false positives are expensive.
6. **Short reads (< ~150 bp): use no masking or `dust`.**
   - blastn-short already disables DUST.
   - Masking can cover a whole read, and for orthology-style mapping it
     can favour paralogs (PLoS ONE Discussion, "Masking and orthology
     search").
7. **WindowMasker: offer it for parity, and document it as an
   output-volume and speed filter for interspersed repeats** in queries
   from a genome with a counts file.
   - Always use it with DUST, as BLAST does.
   - Use it soft only: hard costs about 15 points of sensitivity
     **[measured]**.
8. **ULTRA: don't add it as a blast-rs query masker.**
   - There is no homology-search evidence for it.
   - It is about 40× slower than tantan and uses GBs of RAM.
   - Its FDR depends on composition and needs tuning.
   - Its place is annotation: MaskerAide's TRF stage (trf-alternatives
     memory).
   - If it is offered at all, offer it as an external-BED mask input
     (`-mask-bed`), not as a built-in.
9. **Unions that make sense:**
   - `dust,tantan`: specificity;
   - `dust,longdust`: long and satellite-rich queries;
   - `dust,longdust,tantan`: both;
   - `wm,dust`: BLAST parity.
   - **Unions that don't make sense:** `longdust` alone, or `wm` without
     DUST; both leak short-LCR hits **[measured]**. And `tantan,ultra`:
     their masks overlap 66–78%, and ULTRA adds cost without evidence.

## 5. Sources
- Frith MC, Hamada M, Horton P. Parameters for accurate genome alignment. *BMC Bioinformatics* 11:80 (2010). PMC2829014. Fig. 1–3 and Table 1 (reversed-genome tests; DustMasker `-level 16`, TRF, nseg, WindowMasker+DustMasker; hard vs soft).
- Frith MC. A new repeat-masking method enables specific detection of homologous sequences. *NAR* 39(4):e23 (2011). PMC3045581. Fig. 2, 4–8, Table 2 (and timing).
- Frith MC. Gentle masking of low-complexity sequences improves homology search. *PLoS ONE* 6:e28819 (2011). PMC3242753. Table 2, metagenome and protein-coding counts.
- Olson DR, Wheeler TJ. ULTRA-effective labeling of tandem repeats in genomic sequence. *Bioinformatics Advances* 4:vbae149 (2024). PMC11580682. Fig. 4, Tables 2–3. Raw data: github.com/TravisWheelerLab/ULTRA-paper `results/coverage.xlsx`.
- Li H, Li B. Finding low-complexity DNA sequences with longdust. *Bioinformatics* 42(3):btag112 (2026). PMC13003316. Table 1, Fig. 2–3, §3.1–3.4.
- Morgulis A, Gertz EM, Schäffer AA, Agarwala R. A fast and symmetric DUST implementation to mask low-complexity DNA sequences. *J Comput Biol* 13:1028–1040 (2006). Abstract only.
- Morgulis A, Gertz EM, Schäffer AA, Agarwala R. WindowMasker: window-based masker for sequenced genomes. *Bioinformatics* 22:134–141 (2006). Abstract only.
- Kmask: Improving metagenomics classification with Kmask (preprint, 2026), doi:10.64898/2026.09.22.753623. Abstract only.
- tantan README (local `~/rmfast-work/ref/maskers/tantan/README.rst`): recommendations for homology search, strand caveat, `-f4` "not recommended for avoiding false homologs".
- Tool versions used **[measured]**: dustmasker/windowmasker/blastn 2.17.0+; lh3/sdust; longdust (local `ref/maskers/longdust`); tantan (local); ULTRA 1.2.2 (built with g++ -O3).
