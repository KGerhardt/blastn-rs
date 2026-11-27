# Databases larger than memory (nt)

Status: plan + first implementation on `feat/big-db` (2026-11-26). The switch
rule's constants are placeholders until the Anvil grid
(`anvil/big_db.sbatch`) measures them.

## Why

Every part of the default mode scans the whole database. While the database
stays in the page cache that costs CPU only (the parts rule keeps the scan at
most 5% of a part). When it does not, every part re-reads the database from
storage. NCBI nt (v5, 415 volumes, 133.6 M sequences, 4.96 Tbases; `.nsq`
1242 GB, `.nhr` 26 GB, `.nin` 1.6 GB) is 6.8x the memory available on an
Anvil node (264 GB total, 183 GB available), so a run of P parts reads
P x 1.24 TB.

Anvil measurement (job 22425904, a095, 16 threads, a 1 kb query with no
hits: read cost alone), 5-volume subsets of nt (15.0 GB `.nsq`, 59.8 Gbases):

| | cold wall | warm wall | user | sys (cold / warm) | peak RSS |
|---|---|---|---|---|---|
| sequential read (`cat`-like) | 10.4 GB/s | 10.9 GB/s | | | |
| blast-rs | 10.19 s | 4.38 s | 34-35 s | 39.6 / 7.9 s | 14.4 GB |
| stock blastn | 20.3 s | 3.04 s | 18.6 s | 57.4 / 9.2 s | 14.3 GB |

Two findings drive the design:

1. Cold cost is page-fault bound, not bandwidth bound: storage gives 10.4
   GB/s sequentially, the mmap fault path ~1.5 GB/s (blast-rs) and ~0.74 GB/s
   (stock). Full nt at 10 GB/s is ~124 s of reading; at the fault rate ~830 s.
2. Peak RSS is the database size: mapped file pages count in RSS, and under a
   Slurm cgroup page cache counts toward the job.

(The 0-hit run's user CPU is not a target: with hits, hit work dominates.)

## Loop orders

- **Query-major** (today): for each part, for each subject: scan. The database
  is read once per part.
- **Stretch-major** (new): the database is cut into *stretches* (consecutive
  searched OIDs, cut at subject boundaries, never inside a subject); for each
  stretch, every setup of every part in the query window scans it; the
  stretch's pages are then released. The database is read once per window.

Tiling: outer = query window (as today), middle = stretch (sized to stay
resident), inner = every setup's lookup over the stretch. Query-major is the
special case "one stretch = the whole database".

**The pass without barriers** (`prelim::scan_stretched`, 2026-11-26). The
first version ran each stretch as a step: every setup finished stretch k
before any started k + 1, and with fewer setups than threads the setups took
the stretch one after another, each over the threads. Core use fell with the
stretch count (Anvil, 16 threads, 14 setups: 92% at 7 stretches, 67% at
289, all of nt). Now the pass is one stream of items (stretch, setup, unit),
claimed in that order by every thread:
- an array or exact setup cuts each stretch into units for
  `ceil(threads / setups)` threads (it carries nothing across units, as in
  query-major), so fewer setups than threads still fill every thread; a
  hash setup's stretch is one item, and its stretches run one after another
  on its one word finder (a stretch claimed while the previous one runs is
  left to that thread: no thread waits on it);
- each setup commits its units in (stretch, unit) order through a small
  reorder buffer: the order a query-major scan commits them, so its lists
  are the same (cut subjects never cross a stretch);
- claims run at most `in_flight` stretches past the lowest unfinished one,
  `in_flight = min((budget / 4) / stretch_bytes - 1, max(IN_FLIGHT,
  threads))` (at least 1): the mapped pages, `in_flight + 1` stretches with
  the one read ahead, stay within the database's quarter of the budget. The
  default stretch is a twelfth of the budget, so `in_flight` = `IN_FLIGHT` =
  2; smaller stretches (few units each) get up to one per thread (uncapped,
  claims raced ahead of the releases and the page cache churned: 80 kB
  stretches, 5x slower). A stretch's first claim brings
  in the next, its last commit releases it.
Memory beyond the setups: word finders, at most `ceil(threads / setups) + 1`
kept per setup (`s_wf` bytes per query base of the setup: the diagonal
arrays, 8-16 B); the units of at most `IN_FLIGHT` stretches; results held
for their turn (about one item per thread).

Not changed: the query window (two cache-sized parts per thread). A larger
window would read the database fewer times (I/O only: every setup scans every
subject once either way) but holds more parts' prelim lists until the last
traceback, bounded per query, not by the budget. Open.

## Exactness

A setup's search over the subjects is a fold over the searched OIDs in order:
per unit, the scan and ungapped stage (state: the word finders' diagonal
arrays or hash), the gapped stage, and the commit of each finished subject to
the setup's HSP writer (collector heaps, culling, best-hit), plus the cut
subjects' pending chunks. Stretch-major keeps **each setup's whole state alive
across stretches** (lookups, kernels, word finders, writer, pending chunks)
and feeds it the stretches in OID order. So each setup sees exactly the
sequence of subjects, units and commits it sees in query-major, and its hit
lists are the same:

- units are cut per stretch instead of over the whole database. Unit
  boundaries are already output-independent (`BLAST_RS_UNIT_BASES`, the
  thread count changes them): array/exact word finders reset per unit; a hash
  word finder carries its state from unit to unit in order, and it keeps doing
  so across stretches because it is the same object;
- stretches are cut at subject boundaries, so a subject cut into pieces by
  `units` is completed inside its stretch (`Pending` is empty at each stretch
  end);
- the writer sees the subjects in OID order (units commit in order; the
  collector's unordered commit is already order-independent: its heaps keep
  each query's best lists under a total order, e-value, score, OID, so the set
  held is the same in any commit order).

No per-stretch hit lists and no merge are needed: the per-setup writer *is*
the merge. (Had stretches kept heaps of their own, merging them before the
traceback would still be exact for the collector: a list a stretch heap drops
is worse than `max` lists of that stretch under the total order, hence worse
than `max` lists overall. Culling and best-hit are order-dependent and would
not merge; the persistent writer avoids the question.)

After the last stretch each part finishes as today (split chunks merged with
`stream_merge`, traceback, emit in query order). The traceback reads its hit
subjects from the mapping again (random reads of hit subjects only).

Not stretched (query-major always): `-warts-and-all`'s batch chains (a batch's
size depends on the previous batch's extensions over the whole database, so
the next batch cannot start before a full pass), digest observers (they number
events in setup order), and `-subject` targets (always resident).

## Bringing database bytes in (every mode)

The cold cost is mmap page faults (~11 us per fault cold vs ~2.2 us warm;
3.65 M faults per 15 GB), not storage bandwidth. One path brings `.nsq` bytes
in for every cold access (`bigdb::bring_in`; [[one-engine]]): the default
mode's pre-read before the measured parts (`sizing::touch`, which used to
fault one byte per 4 kB page: the slow path itself) and a stretch-major
pass's read-ahead. Methods (`BLAST_RS_DB_READ`), in 8 MB pieces on the run's
threads:

- `fault`: one load per page (the old touch);
- `willneed`: `MADV_WILLNEED`, the kernel's asynchronous read-ahead;
- `pread`: large `pread`s through the page cache (the mapping then takes
  minor faults only);
- `populate`: `MADV_POPULATE_READ` (Linux 5.14+), the page tables filled in
  the kernel, no faults later; `pread` where unsupported.

Default `fault`, by the Anvil measurement (2026-11-26, pack 37d0d2f, 16
threads, 32 GB budget; one run per cell):
- all of nt (1.24 TB, 289 stretches, 500 16S records, megablast), one
  node: fault 4440 s (sys 1929 s, RSS 12.1 GB), pread 4820 s (sys 4198 s,
  9.2 GB); populate on another node 4894 s (sys 4443 s, 7.8 GB). With hits
  the read is not the bottleneck (about 0.28 GB/s of 10 GB/s storage); the
  read-ahead methods only add kernel work.
- cold 15 GB subsets, no hits: stretch-major fault 24.9 s vs 17.6-18.7 s
  for the others; query-major fault 10.2 s vs 17.8-22.9 s; the old binary
  19.3 s. Mixed, single runs on different subsets.
The other methods stay selectable (`BLAST_RS_DB_READ`). The grid's
read-method retiming (read_grid.sbatch) confirms or revisits this.

Loop order (same runs): query == stretch output at every size. Wall /
RSS, stretch vs query: 3 GB 61.6 s / 3.6 GB vs 53.1 s / 6.1 GB; 30 GB 699 s /
5.8 GB vs 686 s / 30.8 GB; 150 GB 1216 s / 6.0 GB vs 2194 s / 30.8 GB; 300 GB
1584 s / 6.5 GB vs 3677 s / 30.8 GB; all of nt 4440 s / 12.1 GB vs killed at
the budget after 30 s. The resident rule (`.nsq` <= budget / 2) picks the
faster order at every size measured. Stretch-major core use (user + sys
over threads x wall) falls with the stretch count: 92% (7), 83% (35), 75%
(70), 67% (289) -- the next target (full use at any stretch count).

Stretch-major: stretch k + 1 is brought in on a thread of its own while k is
scanned; a finished stretch is dropped from the mapping (`MADV_DONTNEED`) and
the page cache (`POSIX_FADV_DONTNEED`), so RSS stays at about two stretches
plus the setups' state (local, 1 GB db, 5 parts, 64 MB stretches: peak RSS
156 MB vs 1000 MB query-major, same output).

## When (selection by input properties only)

- **Memory budget**: the memory rule, 2 GB x threads for the whole run
  (`bigdb::MEM_PER_THREAD`, `BLAST_RS_MEM_PER_THREAD` overrides; the same
  rule the traceback sizes its pieces by). It INCLUDES working space: the
  database's mapped pages get a share (at most half when resident, at most a
  quarter in flight when stretch-major), working space the rest. Never a
  probed cgroup, Slurm or `MemAvailable` figure: on Anvil memory scales at
  2 GB per thread, and a job's memory is its threads'. Printed on the
  `timing db` line (`budget`, `per_thread`).
- **Resident**: the searched volumes' `.nsq` bytes (file sizes) at most half
  the budget (placeholder). Then query-major, as today, touch pre-read and
  A/B measurement included (wall time is king: the warm-up helps a cold
  resident database).
- **Not resident**: the touch pre-read and the A/B measurement scans are
  skipped (each would be a full read from storage), the parts are cut at the
  cache size, and the window's parts run stretch-major when there is more
  than one part. Stretch size: an eighth of the budget (two in flight)
  (placeholder).
- `BLAST_RS_DB_ORDER=query|stretch` forces an order; `BLAST_RS_STRETCH_BYTES`
  forces the stretch size (tests: many stretches, boundaries mid-volume).

The crossover (the Anvil grid: nt aliases over 1, 10, 50, 100, 415 volumes,
both orders forced, each read method) replaces the placeholders: query-major
while D fits memory and D c_warm << s b (`nt-scale` review), else stretch-major.

## Totals without reading sequences

The e-value totals come from the alias keys (`NSEQ`, `LENGTH`, `STATS_*`) or
each volume's `.nin` header (num_oids, total_len, max_len), never `.nsq`
(already so). Planning code that summed subject lengths (`units`, `db_units`,
timing lines) read each sequence's last `.nsq` byte (the exact length's
remainder): for nt a random read of the whole `.nsq` before the search. It now
uses the `.nin` span (`(amb - seq) x 4`, at most 3 bases over), which only
moves scheduling boundaries. Id-list filters and `FIRST_OID` / `LAST_OID`
keep their current behaviour (the filter scan reads exact lengths, as BLAST).

## Memory

Stretch-major holds every setup of the window at once (query-major holds the
setups of the parts in flight, about T):

  state ≈ Σ_setups (lookup + kernels + word finders + writer)
        ≈ s_q x U + H

with U the window's unmasked query bases, s_q the per-base state (table ~10
B/base, diagonal arrays 8-16 B per searched base, kernels a few B), H the
held prelim hit lists (at most the prelim hit list size per query). Pages:
≤ 2 stretches mapped. RSS ≈ 2 x stretch + s_q x U + H, instead of D + T x
(part state). The window is sized so the state stays within half the budget
(measured after the first window's setups are built).
