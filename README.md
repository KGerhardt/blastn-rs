# blastn-rs

Blastn-rs is a rust port of the various blastn behaviors of NCBI's BLAST+ and RepeatMasker's RMBlast that enables custom scoring matrices alongside a few other enhancements. For the most part, blastn-rs is constrained to a faithful replication of the final outputs of BLAST+'s blastn, with one significant exception (which I think objectively improves the quality of results). However, it takes opportunities to do what I consider to be seamless improvements to the function of blastn.

# Improvments

## Basic

* It's faster. SIMD instructions targeting most major architectures are implemented in compute-heavy components of the code.
* It scales better. BLAST+'s blastn parallelized over either queries or targets. Sometimes that's great, sometimes that leaves hard edges. Blastn-rs parallelizes over both. It also parallelizes components that BLAST+ did not, leaving significantly less serial code to bog down high-thread jobs.
* Its scaling doesn't require partitioning queries. An old BLAST+ trick designed to ensure good thread scaling is to split the query sequences into as many pieces as you have processors (or some nice fraction of these like 1/2 or 1/4) and run each batch of queries with 1, 2, 4 threads per blast invocation. Blastn-rs scales better on threads than on partitions, so the trick isn't necessary.
* It uses less RAM. A lot of tricks and effort reducing lobe memory work to cap the amount of RAM in use to a reasonable degree when a job would risk running out of memory. My target was driven by ANVIL's limitations, which means consistently coming in at or under 2GB / thread supplied. Check the figures.

## Structural

* Blastn-rs uses a parquet database as its primary store. Parsing plain text files is silly in 2026.
* You can get text files, anyway. Blastn-rs has a suite of viewing tools that enable it to translate its parquet stores into alignment blast, tabular blast, SAM, and PAF formats and back again.
* It includes SAM CIGAR strings to make that translation possible and correct in the process.
* The BLAST (on by default) DUST algorithm has been reimplemented with Heng Li's SDUST. Blast's peculiarities were maintained so that masking is faithful to the original BLAST.
* Other maskers were added as options. LongDUST, tantan, and ULTRA are supported for masking low-complexity sequence that DUST misses, such as satellite arrays and HORs.

## Interoperability

* Blastn-rs features Py03 bindings to the rust code that enable calling most of its behaviors directly through Python. No subprocessing needed, no multiprocessing needed.
* Parquet databases are the native preference of the polars dataframe library. It's way better than pandas in general and you should switch for everything else you're doing. Blastn-rs gives built-in tools for viewing its parquet outputs easily with polars.

# Installation

# Benchmarks

## BLAST tasks

NCBI's BLAST+ blastn is not actually just "blastn" but a few different parameterizations of the same seed and extend workflow. When you call 
```bash
blastn
```
You're actually calling megablast's defaults unless you specify -task blastn|blastn-short|dc-megablast. These make different assumptions about how similar your query and target sequences are and tune both seedfinding and sequence similarity scores to fit. The shorter the word size, the smaller the exact kmer match to start a seed has to be, but the more spurious matches you'll find as seeds. It's a sensitivity vs runtime tradeoff. dc-megablast doesn't require an exact seed and so is a little unique, but otherwise is quite similar.

| Task | Word | Match/mismatch | Gaps (open/extend) | Meant for |
|---|---|---|---|---|
| megablast | 28 | 1 / −2 | linear (0/0) | near-identical sequences |
| dc-megablast | 11 of an 18-base template | 2 / −3 | 5 / 2 | cross-species, coding regions |
| blastn | 11 | 2 / −3 | 5 / 2 | more distant similarity |
| blastn-short | 7 | 1 / −3 | 5 / 2 | queries under ~30 bases |

rmblastn is blastn with a full scoring matrix in place of match/mismatch, plus RepeatMasker's complexity adjustment.

## Workloads

Tests were run on Purdue's ANVIL HPC on shared nodes. They're a bit noisy because the shared nodes were concurrently occupied by other people also doing work, the nodes themselves are a little bit variable in performance, and I did not repeat most of these measurements more than once with the final code. All jobs were run with `-max_target_seqs 5 -max_hsps 5`.

| | Task | Query | Records | Query bases | Mean length (range) | Database | Sequences | Database bases |
|---|---|---|---:|---:|---:|---|---:|---:|
| w01 | blastn | EDTA TE library, alligator | 8,301 | 16.9 Mb | 2,030 (32–18,870) | alligator genome | 195 | 2.35 Gb |
| w02 | dc-megablast | EDTA TE library, alligator | 8,301 | 16.9 Mb | 2,030 (32–18,870) | zebra finch genome | 199 | 1.06 Gb |
| w03 | blastn-short | probes | 10,000 | 0.33 Mb | 33 (25–40) | alligator genome | 195 | 2.35 Gb |
| w04 | blastn | NCBI 16S records | 20,000 | 29.0 Mb | 1,449 (304–3,600) | NCBI 16S rRNA | 27,618 | 40.0 Mb |
| w05 | megablast | alligator RNA-seq reads | 4,000,000 | 302 Mb | 75 (35–76) | alligator genome | 195 | 2.35 Gb |
| w06 | megablast | alligator RNA-seq reads | 10,000,000 | 754 Mb | 75 (35–76) | alligator genome | 195 | 2.35 Gb |
| w07 | megablast | *A. thaliana* WGS reads | 4,000,000 | 600 Mb | 150 | *A. thaliana* genome | 7 | 120 Mb |
| w08 | megablast | *E. coli* NovaSeq reads | 100,000,000 | 15.0 Gb | 150 (50–151) | *E. coli* genome | 1 | 4.6 Mb |
| w09 | rmblastn | alligator genome in 60 kb slices | 600 | 36.0 Mb | 60,000 | EDTA TE library | 8,301 | 16.9 Mb |
| w10 | megablast | alligator HiFi reads | 9,999 | 218 Mb | 21,830 (1,263–50,442) | alligator genome | 195 | 2.35 Gb |

# Figures

# License

