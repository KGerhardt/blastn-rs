# blastn-rs

Blastn-rs is a rust port of the various blastn behaviors of NCBI's BLAST+ and RepeatMasker's RMBlast that enables custom scoring matrices alongside a few other enhancements. For the most part, blastn-rs is constrained to a faithful replication of the final outputs of BLAST+'s blastn, with one significant exception (which I think objectively improves the quality of results). However, it takes opportunities to do what I consider to be seamless improvements to the function of blastn.

# Improvments

## Basic

* It's faster. SIMD instructions targeting most major architectures are implemented in compute-heavy components of the code.
* It scales better. BLAST+'s blastn parallelized over either queries or targets. Sometimes that's great, sometimes that leaves hard edges. Blastn-rs parallelizes over both. It also parallelizes components that BLAST+ did not, leaving significantly less serial code to bog down high-thread jobs.
* Its scaling doesn't require partitioning queries. An old BLAST+ trick has been to divide queries into N partitions to get around the scaling issues of the program. Blastn-rs scales better on threads than on partitions.
* It uses less RAM. A lot of tricks and effort cap the amount of RAM in use to a reasonable degree. The target is consistently coming in at or under 2GB / thread supplied. Check the figures.

## Structural

* Blastn-rs uses a parquet database as its primary store. Parsing text files is silly at modern scales.
* You can get text files, anyway. Blastn-rs has a suite of viewing tools that enable it to translate its parquet stores into alignment blast, tabular blast, SAM, and PAF formats and back again.
* It includes SAM CIGAR strings to make that translation possible and correct in the process.
* The BLAST (on by default) DUST algorithm has been reimplemented with Heng Li's SDUST. Blast's peculiarities were maintained so that masking is faithful to the original BLAST.
* Other maskers were added as options. LongDUST, tantan, and ULTRA are supported for masking low-complexity sequence that DUST misses, such as satellite arrays and HORs.

## Interoperability

* Blastn-rs features Py03 bindings to the rust code that enable calling most of its behaviors directly through Python. No subprocessing needed, no multiprocessing needed.
* Parquet databases are the native preference of the polars dataframe library. It's way better than pandas in general and you should switch for everything else you're doing. Blastn-rs gives built-in tools for viewing its parquet outputs easily with polars.

# Installation

# Figures

# License

