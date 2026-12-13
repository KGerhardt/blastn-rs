# EDTA on blast-rs: one batched blastn per site

`patch_edta_blastrs.sh` makes an installed EDTA (2.3.5, as on the OSC rice
run) search with one threaded blast-rs `blastn` call where it now runs one
NCBI `blastn` per sequence or per small chunk. The output does not change.

```bash
patch_edta_blastrs.sh                      # EDTA.pl found on PATH (bioconda: $PREFIX/share/EDTA)
patch_edta_blastrs.sh --edta /path/to/EDTA
patch_edta_blastrs.sh --status
patch_edta_blastrs.sh --revert             # restores every file exactly
```

Edits are exact-string, anchored replacements, marked `blast-rs batch
patch`. If any anchor is missing nothing is changed. Each file is backed up
once as `<file>.blastrs-orig`. After applying, the script checks that the
Perl still compiles (`perl -c`) and the Python still parses. It coexists
with MaskerAide's `tools/edta/patch_edta.sh` and the TEsorter2 patch, which
edit other lines.

Each patched script runs `${blastplus}blastn -version` once. The new code
runs only if that output names `blast_rs`. With NCBI's blastn the scripts
take their original path unchanged. `EDTA_BLASTRS_BATCH=0` in the
environment also keeps the original per-sequence/per-chunk path, on
blast-rs too.

Use static blast-rs builds (docs/architecture.md, "Static builds"):
ltrbound_denovo.py still starts one process per entry. A static blast-rs
`blastn -version` takes about 1 ms here; NCBI 2.17's from conda takes about
450 ms.

## What changes, per site

| Site (caller) | Before | Patched, with blast-rs |
|---|---|---|
| `bin/flanking_filter.pl` (EDTA_raw.pl, TIR and Helitron) | candidates' end5/end3 queries, then flank queries, in chunks of ≤64; one single-threaded `blastn -db genome` per chunk under `timeout -s KILL 120s`; high-multiplicity queries run as singletons | each stage is one chunk: one `blastn -num_threads <t>` over every query, no KILL timeout, no singleton routing. Counting, decisions and `.pass.fa` code unchanged. |
| `bin/TE_purifier.pl` (EDTA_processK.pl) | per RepeatMasker region of TE1: one `blastn -db TE1` and one `-db TE2`, query through `<(echo -e "$seq")`, `timeout -s KILL 188s`; on a KILL, a megablast (`-word_size 20`) salvage | `purify_batched()`: all regions in one FASTA, one `blastn -num_threads <t>` per database; the same filters (`pident >= miniden`, `length >= minlen`) and the same `.stat` rows. Falls back to the threads if a search fails. |
| `bin/cleanup_nested.pl` (EDTA.pl, final) | per iteration: one `blastn` per query against the iteration's snapshot DB, `timeout -s KILL 120s`, megablast salvage; the main thread applies results in a fixed (MD5) order | `blast_batched()`: the iteration's queries, in queue order, in one `blastn -num_threads <t>` against the same snapshot; rows get `blaster()`'s filters and go to the unchanged main loop. |
| `bin/ltrbound_denovo.py` (EDTA.pl, final) | one `blastn -query p -subject p` per #LTR/ entry | **still one call per entry** (see below). Only blast-rs's result file is placed and removed. |

`cleanup_proteins.pl` (blastx) and `evaluation.pl` are out of scope.

### cleanup_nested.pl: why batching is exact

Within an iteration, later queries do depend on earlier ones: a query
modified or discarded earlier is skipped, and so is a subject that was
already modified. But in the script as it stands (the 11/06/2026 rewrite),
every query is searched against the iteration's snapshot database
(`$IN.iter$i`), which no removal changes, and with the query's
snapshot sequence (a query that changed is `touched` and skipped, so its
search result is never used). All the order dependence lives in the main
thread, which applies results one query at a time, in MD5 order, checking
`touched` for the query and for each subject. The patch batches only the
searches. It hands the main loop the same per-query hit lists, in the same
order, and the main loop is unchanged. The batch also searches queries that
the threaded version would have skipped as already touched. Those results
are thrown away by the same check, so they cost time but change nothing.

The batch falls back to the per-query threads (never differs) if:
- an ID or sequence contains `\ ' " `` ` `` $`, characters the original
  `bash -c '... <(echo -e ">$id\n$s") ...'` command would alter;
- the search exits non-zero; or
- a `qseqid` in the output is not one of the query IDs.

### ltrbound_denovo.py: not batched

Each entry is aligned with itself (`-query p -subject p`). One call would
need each query paired with its own subject only. blast-rs has no such
mode; `-query all -subject all` is a different search: all against all
(quadratic), with the hit list capped at 500 subjects per query and
statistics over every subject. So the per-entry calls stay. With a static
blast-rs they took 2.2 s, against NCBI's 190 s, for 1,397 entries at 4 processes.

## blast-rs behaviour EDTA's per-sequence paths hit (found here)

1. **Result-file collision (correctness).** blast-rs keeps a result
   database behind its text output. By default it is
   `<query stem>.vs.<db>.parquet` in the working directory, and text is
   rendered from it at the end of the run. EDTA's per-sequence calls pass
   the query as `<(echo -e ...)`, i.e. `/dev/fd/63`, so every concurrent
   call in one directory writes `63.vs.<db>.parquet(.partial)`. The calls
   then fail (`cannot move 63.vs.LTR.fa.parquet.partial`, `not a Parquet
   ... file`, exit 3) or read each other's files. EDTA ignores the exit
   status and counts the empty output as no hits. Measured: 157 concurrent
   TE_purifier-style calls at 4 at a time gave 125 failures. Unpatched
   cleanup_nested.pl on blast-rs gave a different `.cln` from NCBI. The
   patch gives every blast-rs call its own `-store` path (per thread for
   the per-sequence fallbacks) and removes the file. With that, the same
   157 concurrent calls all succeed, and the per-sequence fallback paths on
   blast-rs give output identical to NCBI's (`rsseq` arm below).
   **Fixed in blast-rs** (branch fix-edta-store-and-bare-fasta): a text
   run writes its result file under a name private to the process, renders
   the text from that file, and only then renames it into place, so runs
   sharing a name (default or `-store`) never fail or read each other's
   results. A query on a pipe, `/dev/fd/N` or standard input keeps no file
   unless `-store` is given. Older blast-rs builds must not run unpatched
   EDTA: with them, a run could also exit 0 and print another call's hits.
2. **No-defline query.** TE_purifier.pl's per-region query is the bare
   sequence (`echo -e "$seq"`, no `>` line). NCBI reads it as one query;
   blast-rs refuses it (`not valid FASTA/FASTQ ... Expected '@' or '>'`,
   exit 3), and EDTA then counts zero richness for every region. The patch
   adds a `>q` defline on that path when blastn is blast-rs. Outputs use only
   columns 3-4, so nothing else changes. The batched path writes its own
   deflines. **Fixed in blast-rs** (branch fix-edta-store-and-bare-fasta):
   a query or `-subject` with no `>` line is read as one sequence,
   `Query_1` / `Subject_1`, as NCBI 2.17 does; makeblastdb still refuses
   it, as NCBI's does.
3. blast-rs `makeblastdb` also writes a `<db>.blastrs.arrow` sidecar.
   flanking_filter.pl removes only `.nhr .nin .nsq` of the genome DB (it
   already leaves NCBI's `.ndb .not .ntf .nto .njs`), so the sidecar stays
   beside the genome too. cleanup_nested.pl's final `unlink glob "$IN.iter*"`
   removes its sidecars.

Nothing else was missing: custom `-outfmt "6 qseqid ... qlen slen"`,
`-subject`, `/dev/fd/N` queries, `-word_size 7`, `-dust no`,
`-num_threads` all match NCBI on these inputs.

## KILL timeouts

The batched paths have no per-query `timeout -s KILL`, by design: blast-rs
finishes the whole set in one call, so there is no per-query cap to
reproduce. Because of that, TE_purifier's and cleanup_nested's megablast
salvage (which runs only after a KILL) never runs. That would differ from
NCBI only for a query that NCBI cannot finish within 120 s or 188 s.
There, NCBI's result was a megablast count (TE_purifier, cleanup_nested)
or `NA` (flanking_filter, which then fails the candidate), and blast-rs
gives the full word-size-7 result. None of the test queries came near a
cap under NCBI (see below). The per-sequence fallback paths keep the
timeouts.

## Equivalence evidence

`test_edta_blastrs.sh` (harness) with `make_inputs.py` (inputs) and
`blast_equiv.py` (search-level comparisons). Every command ran under
`taskset -c 0-3` at 4 threads/processes. NCBI is BLAST+ 2.17.0 (conda);
blast-rs is 7f71d52, static non-PIE build. Perl is system perl 5 with
threads 2.40.

Inputs (`make_inputs.py`, fixed seed, from rice MSU7, EDTA's
`Rice_MSU7.fasta.std7.0.1.out.gz` annotation and `rice7.0.1.liban`):
- `tir.ext30.fa`, 1,000 candidates: 800 near-full-length (repeat begin ≤ 10, (left) ≤ 10)
  annotated DNA-TIR/MITE copies of 80-3,000 bp, plus 200 random loci of
  the same lengths. Named `Chr:from..to` and extended 30 bp each side, as
  get_ext_seq.pl makes them.
- `hel.ext30.fa`, 500 candidates: 400 annotated Helitron loci of 200-6,000 bp, plus 100 random loci.
- `LTR.fa` (TE1, 500): 250 library LTR entries and 250 genome LTR copies, of
  which 150 carry an inserted genome TIR copy.
- `TIR.fa` (TE2, 500): 250 library TIR/MITE entries and the 250 genome TIR copies.
- `nested.fa` (800): 400 library entries of every class and 400 genome copies.
- `ltr_lib.fa` (1,397): every library #LTR/ entry (1,197) and 200 intact genome
  LTR elements (LTR-INT-LTR fragments sharing one RepeatMasker ID).

### Status

- **blast-rs batched vs blast-rs per sequence: verified** on the inputs above
  (search level and script outputs).
- **blast-rs (patched) vs NCBI (unpatched): pending: OSC comparison.** The
  local runs against NCBI BLAST+ 2.17 below all matched. But the reference
  is the OSC rice run (unpatched EDTA 2.3.5, NCBI BLAST+ 2.16, job
  58356623), and its per-site files have not been compared yet (see
  "Reference comparison").

### Search level (`blast_equiv.py`): one batched call vs one call per query

Per query, the comparison checks the same rows (all 12 outfmt-6 columns,
E-values and bit scores included), in the same order. Each query's rows
must also be contiguous and in input order in the batched output.

| Site | Queries | Rows | Batched blast-rs vs NCBI 2.17 | Batched vs blast-rs per query |
|---|---:|---:|---|---|
| flanking_filter: end5/end3/flank queries vs MSU7 genome DB | 4,500 (1,000 TIR + 500 Hel candidates × 3) | 4,212,730 | all 4,500 identical vs NCBI over the same queries in the script's 64-query chunks; 40 sampled queries (9,682 rows) identical vs NCBI one process per query | 40/40 identical |
| TE_purifier: 157 RepeatMasker regions vs TE1 DB / TE2 DB | 157 / 157 | 1,253 / 1,569 | identical (NCBI given the bare sequence, as the script does; qseqid not compared) | 157/157, 157/157 |
| cleanup_nested: iteration-0 snapshot, custom outfmt 6 | 800 | 9,183 | 800/800 identical | 800/800 |
| ltrbound_denovo: `-query p -subject p` per entry (not batched) | 1,397 | 5,945 | blast-rs per entry identical to NCBI per entry | n/a |

E-values: for `-db` searches the effective search space comes from the
database and the query length. Batching changes neither, and the
identical E-value columns confirm it.

### Script outputs: patched EDTA + blast-rs vs unpatched EDTA + NCBI 2.17 (local)

| Site | Output | Result |
|---|---|---|
| flanking_filter, TIR (`-maxct 20`) | `.pass.fa` (868 of 1,000 pass; 31 reached the flank stage), tabout (sorted rows) | identical |
| flanking_filter, Helitron (`-maxct 5`) | `.pass.fa` (373 of 500), tabout | identical to blast-rs on the original chunked path (NCBI arm not run; see below) |
| TE_purifier, LTR.fa vs TIR.fa, `-mindiff 1` | `LTR.fa-TIR.fa.fa` (500 records; 148 of 157 regions judged contaminants), `.stat` (sorted rows) | identical |
| cleanup_nested, `-sameclass 1` (EDTA default) | `.cln` (720 of 800), `.stat` (1 cleaned, 80 discarded) | identical, `.stat` byte for byte |
| cleanup_nested, `-sameclass 0` | `.cln` (734), `.stat` (19 cleaned, 66 discarded, events in 2 iterations) | identical |
| ltrbound_denovo | LTRbound (459 of 1,397 entries; sorted, the script writes in completion order) | identical |

The `rsseq` arm (patched scripts on blast-rs with `EDTA_BLASTRS_BATCH=0`,
i.e. the original per-sequence/chunked code including its `/dev/fd`
queries) also gave identical outputs for every site. Before the `-store`
edit it did not: cleanup_nested's `.cln` differed (collision 1 above).
The Helitron set ran without an NCBI arm because the user stopped local
NCBI baselines at that point.

KILL caps: no test query came near one under NCBI. The slowest single
NCBI query took 1.07 s in flanking_filter (cap 120 s per chunk), 0.70 s in
TE_purifier (cap 188 s) and 0.66 s in cleanup_nested (cap 120 s). No
flanking_filter end count was `NA`.

### Timings (wall seconds, 4 threads, same machine)

| Site | Unpatched + NCBI 2.17 | Patched + blast-rs (batched) | Patched + blast-rs, original path (`EDTA_BLASTRS_BATCH=0`) |
|---|---:|---:|---:|
| flanking_filter TIR, 1,000 candidates (makeblastdb included) | 140.7 | 148.0 | 129.6 |
| flanking_filter Helitron, 500 candidates | not run | 73.9 | 68.2 |
| TE_purifier LTR vs TIR (RepeatMasker step included) | 48.9 | 3.5 | 4.2 |
| cleanup_nested `-sameclass 1` | 144.3 | 5.7 | 9.3 |
| cleanup_nested `-sameclass 0` | 209.9 | 8.1 | 13.6 |
| ltrbound_denovo, 1,397 entries (per entry in both) | 190.1 | 2.2 | n/a |

**flanking_filter does not gain from batching.** One blast-rs call at
`-num_threads 4` is about 5-8 % slower than the script's own chunking (4
single-threaded blast-rs processes), and slightly slower than NCBI. The
search itself dominates: 4,500 sixty-base queries at word size 7 against
the 374 Mb genome return 4.2 M rows. Batched blast-rs took 446 s for that
set, where NCBI in 64-query chunks took 338 s. So the per-process cost the
patch removes is negligible here, and blast-rs's threaded scaling on this
workload is the open item. The batched path is kept for uniformity and
because it drops the KILL caps. On these numbers, the chunked path
(`EDTA_BLASTRS_BATCH=0`, which applies to all sites) or a per-site switch
is the faster choice for flanking_filter.

## Reference comparison (OSC run)

`compare_reference.sh` reruns each patched site on blast-rs from a
reference run's own inputs and diffs the reference outputs:

```bash
patch_edta_blastrs.sh --edta /path/to/EDTA-copy
compare_reference.sh --ref collected/ --edta /path/to/EDTA-copy --blast-rs /path/to/blast-rs/bin \
    --work /dev/shm/cmp --threads 4 --repeatmasker /path/to/RepeatMasker-dir   # [sites]
```

It was exercised here on a reference tree built from the local NCBI runs:
everything identical.

Files to collect from the OSC run (`/fs/scratch/PAS2387/kenji/curate_rice/runs/edta/`,
G = `RICE_GENOME_MSU7.fa.mod`). Keep the layout. Copy only after the step
has finished, and before `--overwrite`/reruns.

| Site | Inputs | Outputs that must match |
|---|---|---|
| (all flanking_filter) | `G` (the genome EDTA ran on; TIR/ and Helitron/ hold only a link to it) | |
| flanking_filter, TIR | `G.EDTA.raw/TIR/G.TIR.ext30.fa` | `G.EDTA.raw/TIR/G.TIR.ext30.fa.pass.fa`, `G.EDTA.raw/TIR/G.TIR.ext30.fa.cov0.9iden90.tabout` (rows compared sorted) |
| flanking_filter, Helitron | `G.EDTA.raw/Helitron/G.HelitronScanner.filtered.ext.fa` | `...filtered.ext.fa.pass.fa`, `...filtered.ext.fa.cov0.9iden90.tabout` |
| TE_purifier | `G.EDTA.combine/`: `G.LTR.raw.fa`, `G.TIR.intact.raw.fa`, `G.Helitron.intact.raw.fa`, `G.LTR.intact.raw.fa`, `G.TIR.intact.raw.fa.cln` | `G.EDTA.combine/<TE1>-<TE2>.fa` and `<TE1>-<TE2>.stat` (sorted) for the calls `G.LTR.raw.fa`-`G.TIR.intact.raw.fa`, `G.LTR.raw.fa.HQ`-`G.Helitron.intact.raw.fa`, `G.Helitron.intact.raw.fa`-`G.TIR.intact.raw.fa`, `G.TIR.intact.raw.fa`-`G.LTR.raw.fa`, `G.TIR.intact.raw.fa.HQ`-`G.Helitron.intact.raw.fa`, `G.LTR.intact.raw.fa`-`G.TIR.intact.raw.fa.cln` |
| cleanup_nested | `G.EDTA.final/G.EDTA.raw.fa.cln` | `G.EDTA.final/G.EDTA.raw.fa.cln.cln`, `G.EDTA.final/G.EDTA.raw.fa.cln.stat` |
| ltrbound_denovo (only with `--wholeelement 1`) | `G.EDTA.final/G.EDTA.TElib.fa` | `G.EDTA.final/G.EDTA.TElib.LTRbound` (sorted) |

Notes on the list:
- **cleanup_nested and ltrbound run in `G.EDTA.final/`, not
  `G.EDTA.combine/`.** EDTA.pl chdirs into `.final` before them
  (EDTA.pl:589). TE_purifier runs in `.combine` (EDTA_processK.pl:117).
- TE_purifier's two `.HQ` inputs (`G.LTR.raw.fa.HQ`, `G.TIR.intact.raw.fa.HQ`)
  are overwritten later in the run (`mv $LTR.HQ.HQ $LTR.HQ`).
  `compare_reference.sh` rebuilds them from the reference's own
  `G.LTR.raw.fa-G.TIR.intact.raw.fa.fa` and `G.TIR.intact.raw.fa-G.LTR.raw.fa.fa`
  with cleanup_tandem.pl, exactly as Purifier() does. The `-mindiff inf`
  call (Helitron.HQ vs LTR) runs no BLAST and is not compared.
- TE_purifier runs RepeatMasker first. The RepeatMasker `.out` of a TE1 can
  be overwritten later (`G.LTR.raw.fa.out` by the LINE-in-LTR step), so the
  comparison reruns that step with `--repeatmasker` (use the RepeatMasker,
  or MaskerAide wrapper, that the reference used).
- `-mindiff` values are EDTA's defaults (LTR 1, TIR 1, Helitron 1.5,
  LTR-intact 10). The OSC run's options must match these, or the script
  needs editing.
- The reference uses NCBI 2.16, blast-rs reproduces 2.17. Any difference
  must first be checked against 2.16-vs-2.17 changes.

## Harness and inputs

- `make_inputs.py`: builds the inputs listed above (fixed seed).
- `blast_equiv.py`: `perseq` (one process per query, N at a time), `batch`,
  `compare` (per-query row lists).
- `test_edta_blastrs.sh`: the local comparison (sites `inputs ffa ffb
  fftir ffhel te cn cn0 ltr`). It needs `RS_BIN`, `WORK`, and `MASKERAIDE`
  for TE_purifier's RepeatMasker step. `NO_NCBI=1` skips the NCBI arm of
  fftir/ffhel. Every heavy command runs under `taskset -c 0-3`.
- `compare_reference.sh`: the reference comparison above.

## Not verified

- Against the OSC NCBI 2.16 run: pending.
- Full-size inputs. The rice tests are subsets (1,000 TIR, 500 Helitron
  candidates; 500+500 TE_purifier entries; 800 cleanup_nested entries).
  Real libraries are larger: memory of the batched hit lists and Perl
  queues was not measured at that size.
- TE_purifier calls other than LTR vs TIR, cleanup_nested resume after a
  kill (`-overwrite 0` with a checkpoint), and `-maxcount`.
- A query that exceeds a KILL cap under NCBI: none occurred, so the
  documented difference (no cap, no megablast salvage, no `NA`) is
  reasoned from the code, not observed.
- The fallback paths of `purify_batched` / `blast_batched` (search failure,
  odd characters in IDs) were not triggered.
- An end-to-end EDTA run with the patch.
