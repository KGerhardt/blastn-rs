# blastn-rs

Blastn-rs is a rust port of the various blastn behaviors of NCBI's BLAST+ and RepeatMasker's RMBlast that enables custom scoring matrices alongside a few other enhancements. For the most part, blastn-rs is constrained to a faithful replication of the final outputs of BLAST+'s blastn, with one significant exception (which I think objectively improves the quality of results). However, it takes opportunities to do what I consider to be seamless improvements to the function of blastn.

As a warning, almost all of the code generated in this project is LLM-mediated via Claude. However, this is the kind of work I've previously done manually, and I have done my best to be careful in what kinds of changes I was making and where.

The quick and dirty summary is that this code is faster mostly because it (1) adds SIMD instructions to BLAST's extension and traceback stages, which are most of BLAST's compute, and (2) adopts a 2-axis parallelization scheme over queries and subject sequences where BLAST uses only one of those axes at a time. There are structural changes, but there are not large algorithmic overhauls in what BLAST is doing or how it's doing it. I believe that most of the changes are conservative, and that's by design.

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

## Deviations from BLAST+

There's actually a few changes in blastn-rs that could potentially affect results. I think they're all improvements. You'll have to use some unusual parameters to even find some of the ones that aren't bugfixes. Some are objectively bugfixes. This codebase does support faithful BLAST+ replication with the new -warts-and-all flag, but you shouldn't use it and I don't care if performance or RAM usage aren't as good in that mode.

There's one output-altering change that I think is worth discussing because it can and does affect output a little. The original BLAST+'s seedfinding mechanism would start extensions when two seed were nearby. However, it shared the alignment diagonal between pairs of queries with a sentinel value indicating where one query had ended and another began. Alignments couldn't cross this sentinel.

But it would begin extending those seeds and could report alignments resulting from those extensions when a pair of seeds on two different queries were close enough together. So an alignment event could be triggered by unrelated adjacent sequences, and that even wouldn't happen if you switched the order of sequences or happened to use a parallel setting that batched the queries differently.

Blastn-rs doesn't do that (unless you ask it to). Each query is handled independently. Query order doesn't matter. There are no alignments that happen because the end of one sequence and the start of another were spliced together.

Do you really want it to behave like BLAST+ in this regard?

There is a longer document going into the other changes. They're less likely to affect any results you see, but they're all like this one: they're decisions that I can't see a biological backing for and decided to do what made biological sense instead of being dogmatic about the correctness of every detail of BLAST+.

# Installation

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

## Stock blast strategies

This is here as a historical record that helps to contextualize why I did some of the tests I chose to do. BLAST is an old tool but is an essential sequence alignment workhorse in many workflows even today. So, I wanted to represent how BLAST is actually used instead of choosing a test that would be more favorable to my results. The following shows how BLAST+ (v2.17) performs in each of the above workloads, in terms of runtime, parallel scaling efficiency between 16, 32, and 64 threads, and RAM usage.

![Stock BLAST+: disk partitions vs threads](docs/figures/stock_relative.png)

The point here is that the old trick of splitting the queries is a usually safe way to get better scaling performance and scaling out of BLAST, because there's times it just doesn't do a great job of that like where partitions is 16x faster on the 64 core run and -threads 64 is only making use of 4 threads on average. The worst partitioned queries case is just barely behind its threading approach in workload W02, and it's like 5% behind. That's within the inter-run variability in my testing. I did not include the time needed to split the queries in any of the timings.

So if blastn-rs works, it has to beat the speed you'd see when doing the query partitioning trick for BLAST+

## Regular workloads

And it does. Each row in the figure below shows two columns, where each row depicts the same job run with (1) BLAST+ using -threads 16|32|64 on an intact query, (2) BLAST+ with the query partitioned into 16|32|64 partitions with approximately equal bp counts, each run with -threads 1, (3) blastn-rs run using the same query partitioning as (2), and (4) blastn-rs using -threads 16|32|64.

On the left are runtimes for (1) (2) (3) and (4) at different core counts. A line going from top left to bottom right is what I want to see. When the line is lower on the right half of the plot, blastn-rs is faster. When it's lowest in the rightmost column, blastn-rs is fastest in threaded mode beating its own (faster) serial code without splitting the queries. Y axis values are in minutes. They're a little noisy, these are not repeat measurements. Bit lazy.

On the right are scaling efficiencies from 16 -> 32 and 32 -> 64 threads. Values are inherently relative here, ranging from 0 to 1. 0 means that when the cores were doubled, the job did not get any faster. 1 means that when the cores were doubled, the job completed in half the time. 1 is perfect parallelism, and it's usually unrealistic. 

![Wall time and scaling efficiency by strategy](docs/figures/strategy_stack.png)

It isn't perfect. I'd like some of the thread numbers to be closer to 1 than they are. But threaded jobs are still routinely as fast or faster than the best scaling partitioned jobs. 

There are places where BLAST+ "outscales" blastn-rs with increased threadcounts, at least in terms of relative efficiency from doubling cores. I believe these cases to be an artifact of the slower working code of BLAST+ letting the program spend relatively more time in the fully parallel working steps and less time in the small serial components that remain. Blastn-rs is still significantly faster in all of these cases, anywhere between 2 and 4x faster than the fastest BLAST+ strategy.

There's also places where the partition approach has better scaling than the threaded mode. Usually that's because threaded started with a faster runtime that exposed more of the serial remnant in blastn-rs and so was harder to scale. Threads is still usually the fastest blastn-rs strategy in terms of total runtime, or they're very close and the difference isn't worth worrying about.

Look, my point is that you should just use -threads in blastn-rs.

And it uses less RAM. Okay, it uses more when BLAST+ uses ~4 GB, but when it's a job you phone doesn't have enough RAM for, blastn-rs uses way less memory for the same work.

![Peak RAM, blastn-rs vs BLAST+](docs/figures/ram_panels.png)

## Big boy

Another port of BLAST+ to rust exists. It's more directly 1:1 with BLAST+ and I think it covers proteins, too, which blastn-rs does not. However, the author seems to have shelved the project for now. There was an issue on that repo I was interested in, though: https://github.com/henriksson-lab/blast-rs/issues/4

None of my databases were that big, and I took it as an insult.

![BLAST+ vs blastn-rs on large search databases](docs/figures/huge_db.png)

This required implementing a slightly different parallelism strategy that blastn-rs will automatically select for you when it sees that the database is very large. Not pictured is that I reran the test with a larger set of 1000 queries instead of 500 and blastn-rs capped around 28 GB of RAM instead of 10. Blastn-rs is designed to cap the amount of RAM used in a fashion similar to BLAST+. You run out of working memory, and you have to start writing results. You could run more queries, it'd still work. And it's still 2-4x faster. 

Maybe not doing this is why the other blast-rs ran out of memory. I do not know.

# License

blastn-rs is released under the MIT license (see [LICENSE](LICENSE)).

It includes third-party code under its own licenses, listed in [vendor/README.md](vendor/README.md):

* [longdust](https://github.com/lh3/longdust) (MIT), compiled in by default.
* [ULTRA](https://github.com/TravisWheelerLab/ULTRA) (BSD-3-Clause), built with `--features ultra`.
* [tantan](https://gitlab.com/mcfrith/tantan) (GPL-3.0-or-later), built only with `--features tantan`. A binary built with it falls under the GPL. The default build and the conda package leave it out.

The DUST masker is a Rust port of [sdust](https://github.com/lh3/sdust) (MIT). Much of the code reimplements the behavior of NCBI BLAST+, which is a US government work in the public domain, and RepeatMasker's RMBlast.
