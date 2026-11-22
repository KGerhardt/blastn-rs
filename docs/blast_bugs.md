# BLAST bugs that blast-rs corrects

blast-rs reproduces NCBI BLAST (blastn 2.17) and RMBlast (rmblastn) exactly,
except for the behaviour listed here. Each entry is something BLAST does
wrong, with the reason it is wrong. blast-rs corrects all of them by default.
`-warts-and-all` reproduces them, so that blast-rs can be dropped into an
existing pipeline and give byte-identical output (see "Warts mode" at the
end). The code locations, gates and evidence behind each entry are in the
register in [decisions.md](decisions.md) ("Warts-and-all mode").

There are two kinds:

- **Objective bugs** (part 1): arithmetic, coordinate or bookkeeping errors,
  and options that are silently ignored. The output is wrong by any standard.
- **Computational shortcuts** (part 2): choices made for speed or
  convenience that make the result depend on how the program happens to
  store or schedule its work, rather than on the sequences. For each one, the
  entry gives the biological reason why the result must not depend on that.

## 1. Objective bugs

### 1.1 Effective search space overflow

The effective search space is computed as `eff_db × (qlen − adj)` in a
signed 64-bit integer, and the multiply wraps around for large databases
with long queries (nt-sized databases, or `-dbsize 1e15`). The space turns
negative, the score cutoff falls to 1 and every e-value prints as 0.0.

**Why it's wrong:** an e-value of 0.0 claims a hit could not have arisen by
chance. Here it comes from integer overflow, not from statistics, and the
cutoff of 1 lets any alignment through.
**blast-rs:** computes the exact product (128-bit), which equals BLAST's
wherever BLAST doesn't overflow.

### 1.2 DUST loses part of a masked interval

![DUST's back-only merge drops the front of a restart-pass interval](figures/dust_merge.png)

When DUST's restart pass saves an interval that starts before the last saved
one, BLAST only extends the last interval's end instead of merging the two,
so the start of the new interval is lost (about 1% of 3 kb queries at the
default `20 64 1`).

**Why it's wrong:** DUST found that stretch to be low complexity and meant to
mask it. Left unmasked, it seeds the spurious hits masking exists to prevent.
**blast-rs:** the proper union of all intervals DUST saves.

### 1.3 WindowMasker silently replaces every other mask

With `-window_masker_db` or `-window_masker_taxid`, BLAST discards DUST's
masks and the lowercase masks, even when `-lcase_masking` is given
explicitly. If WindowMasker then finds nothing, the query has no masks at
all.

**Why it's wrong:** options the user set are dropped without a message, and
adding a masker can unmask a query.
**blast-rs:** WindowMasker's masks are combined with every other masker's.

### 1.4 WindowMasker masks land mirrored with `-strand minus`

BLAST masks the reverse complement of the query range, then adds the
positions to the range start without flipping them back, so the masks land
at mirrored positions.

**Why it's wrong:** the masks cover the wrong bases.
**blast-rs:** the same masks as `-strand plus` and `both` get.

### 1.5 Masks on a split query's chunks are off by one

![Split-query masks: off by one (A) and -query_loc (B, section 1.6)](figures/split_query_masks.png)

When a long query is split into chunks, BLAST cuts the stored masks to each
chunk reading the chunk's inclusive end as exclusive and writing it back as
inclusive. Every mask ending inside a chunk grows by one base, and
neighbouring masks can then touch without being merged.

**Why it's wrong:** an off-by-one error; the masks no longer match what the
masker found (13 of 17 split test cases differ).
**blast-rs:** the exact intersection of each mask with the chunk.

### 1.6 Masks on a split query's chunks ignore `-query_loc`

With `-query_loc`, the stored masks are in the full record's coordinates but
are cut to each chunk without the `-query_loc` offset, so each chunk loses
the masks of its last `from` bases (lowercase masks there are lost for
good).

**Why it's wrong:** two coordinate systems are mixed, so masks are dropped
from places the masker marked. In one test case, 12,846 seeds survive under
BLAST's masks against 7,622 under the correct ones.
**blast-rs:** the exact intersection, in one coordinate system.

### 1.7 The best-hit list rebuild prunes nothing

With `-best_hit_overhang`/`-best_hit_score_edge`, when a query's list grows
past twice its target size BLAST rebuilds it. The rebuild is sized to the
whole list, so it removes nothing, and it re-imports the entries without
their overhang widening, so rebuilt entries are harder to remove and worse
at rejecting newcomers.

**Why it's wrong:** the rebuild doesn't do what it is for, and it changes the
filter's rule partway through, so the result depends on how many HSPs a query
happened to accumulate.
**blast-rs:** no rebuild; every entry keeps its widening.

### 1.8 Identity counts depend on which columns you ask for

In tabular output, nident, pident and mismatch come from different sources
depending on whether `qseq`, `sseq`, `positive`, `ppos` or `btop` is also
requested. Under `-db_hard_mask`, the same alignment then reports fewer
identities when no sequence column is requested.

**Why it's wrong:** "A reporting option should change what's reported, not
what was done inside the program." The score, e-value and extent of the
alignment were all computed against the masked subject, so the row should
describe that alignment whichever columns are shown.
**blast-rs:** the mask applies to every column: masked subject bases are
never identities, and print as `N` in `sseq`, `btop` and the other letter
columns (user, 2026-11-22: "the hard mask SHOULD be applied in all cases when
a user asks for it"; this reverses the 2026-11-11 choice of the real letters).
The counts then equal stock's own count without sequence columns, so the
common `-outfmt 6 std` output is unchanged from stock.

### 1.9 `-taxids` filters nothing when the taxonomy database is missing

Without `taxonomy4blast.sqlite3`, BLAST prints a warning, then adds none of
the requested taxids, and an empty filter lets everything through:
`-taxids 224325` on 16S returns 215 rows for one query instead of 1.

**Why it's wrong:** the user asked for a restricted search and gets the whole
database, with only a warning.
**blast-rs:** an error naming the missing file.

### 1.10 `gi|` entries in a `-seqidlist` are dropped on v5 databases

On a version 5 database, `gi|` entries in a `-seqidlist` are dropped without a
message, and a list left empty filters nothing: a list naming one gi returns
hits from 20 other subjects.

**Why it's wrong:** as 1.9, the requested filter is silently not applied.
**blast-rs:** gi entries match gis.

### 1.11 Query coverage per unique subject (qcovus) above 100%

When a leftover subject piece ends on a query gap, BLAST maps it to query
position −1 (`0xFFFFFFFF`). The bad range breaks the sort order of the range
collection, whose merges then lose or invent coverage. Values above 100% and
above qcovs appear (116% on 43 rows of one test case).

**Why it's wrong:** coverage cannot exceed 100%, nor exceed the coverage of
all HSPs together.
**blast-rs:** each piece maps to the query residues aligned inside it, in a
proper interval set (89% on those rows).

### 1.12 The wrong subject id with `-subject` and `-parse_deflines`

With a local `Subject_*` id, sseqid, sacc, saccver and sgi show the title's
first word, while sallseqid and sallacc keep the id: for `>Subject_77 foo`,
sseqid is `foo` and sallseqid is `Subject_77`.

**Why it's wrong:** the same row names the subject two different ways, and one
of them isn't an id.
**blast-rs:** the id in every column.

### 1.13 qlen and qcovs with `-query_loc` past the query's end

qlen and qcovs use the length of the `-query_loc` argument, while qcovhsp
uses the length actually searched. A 600-base query with `-query_loc
501-800` reports qlen 300, qcovs 33 and qcovhsp 100.

**Why it's wrong:** one row reports two different query lengths, and qlen
describes bases that don't exist.
**blast-rs:** the searched length for all three.

### 1.14 Database masks from the wrong algorithm (not reproduced)

With `-db_soft_mask`/`-db_hard_mask` on a multi-volume database where a
volume lacks the requested mask algorithm, BLAST caches the lookup before it
fails, and later sequences of that volume read a stale id: the masks of
whatever algorithm the volume has, or before any successful lookup an
uninitialised value.

**Why it's wrong:** sequences are masked by an algorithm the user didn't ask
for, or by uninitialised memory.
**blast-rs:** an error naming the volume that lacks the algorithm, in both
modes (searching that volume unmasked would also silently ignore the option
for part of the database). This is the one entry `-warts-and-all` does not
reproduce: the stale value depends on fetch history and uninitialised memory,
so there is no stable behaviour to match.

## 2. Computational shortcuts with no biological basis

### 2.1 A query's hits depend on its neighbours in the input file

![Two queries in one batch share a diagonal](figures/query_batching.png)

For speed, BLAST searches queries in batches: it concatenates a batch's
queries into one long sequence and scans the database once for all of them.
Its bookkeeping then works in the concatenated coordinates:

- **Shared diagonals:** BLAST extends a seed when a second seed lands on the
  same diagonal nearby. In concatenated coordinates, a seed near the end of
  query A and one near the start of query B can share a diagonal, so B gets
  an extension it would not get alone.
- **Shared structures:** the size and kind of the diagonal store, the
  containment trees of the gapped stage and traceback, the lookup table type
  and word width, and where long batches are split, are all decided by the
  batch as a whole.
- **Batch boundaries depend on earlier batches:** each batch's size is aimed
  from the previous batches' extension counts, so which queries share a batch
  depends on everything before them in the file, and in stock BLAST also on
  `-num_threads`.

**Why it makes no biological sense:** each query is a separate biological
question: where does this sequence match? Its answer cannot depend on which
unrelated sequences happen to sit next to it in the file, or on how many
threads ran. A shared diagonal across the boundary between two queries treats
the end of one molecule and the start of another as one continuous alignment,
which doesn't exist. Searching each query alone is the correct result; the
concatenation is a computational decision with no counterpart in the
biology. (Evidence, stock 2.17.0: no difference on 10 natural test cases,
but 37 rows gained on 2 queries of a set of 100-base fragments of one
transposable element, each gaining hits by pairing with the previous
fragment's seed.)
**blast-rs:** each query is searched as if alone, which equals stock BLAST
run with that query alone. Batching and threads are scheduling only and
never change hits.

### 2.2 Culling depends on how its tree happens to be shaped

![BLAST's culling tree: building, the path-only test, envelopment, and blast-rs's exact test](figures/culling_tree.png)

![The dominance test: overlap, score against length, and the score ratio needed](figures/dominance_test.png)

`-culling_limit` keeps, for each region of the query, only the hits that
aren't dominated by better ones. BLAST stores HSPs in a tree split at 20 per
leaf and tests a new HSP only against those on its path down the tree, not
against those stored below where it stops, even when they overlap it heavily.

**Why it makes no biological sense:** whether a strong alignment suppresses a
weaker one covering the same part of the query is a question about the two
alignments, their overlap and their scores. Where they sit in a storage tree
depends on insertion order and how many HSPs the query has, which has nothing
to do with the sequences. For a query region with many homologs (paralogs,
repeat copies), the reported set should be the best ones, not the ones that
happened to be stored on the same path.
**blast-rs:** every stored HSP that overlaps the new one is tested, in both
directions, with BLAST's own dominance test (`-culling-algo exact`, the
default; `-culling-algo blast` restores BLAST's tree, see 2.3).

### 2.3 Culling's envelopment shortcut skips the dominance test

When an HSP covers a tree node's whole range, BLAST charges it against every
HSP in that subtree without testing whether it actually dominates them. On
the test data, 7 of about 3,100 such markdowns hit HSPs it doesn't dominate,
and 5 of those dominate it instead (none of them changed the output there).

**The case for BLAST's rule, and it is a real one:** a long alignment is
evidence in its own right. A short perfect match to a conserved domain can
mislead against a full-length alignment that is only 50% identical but
shows the two sequences are homologous end to end. Letting the enveloping
alignment win expresses that preference.

**Why we still correct it:** BLAST doesn't apply that preference as a rule.
The markdown fires only when the long HSP happens to cover a whole tree
node, so whether length beats score depends on how the tree was split, not
on the alignments. Culling's own dominance test already weighs score against
length (it is what BLAST uses everywhere else), and covering a region is not
the same as being the better alignment there: a long, weak match running
through a repeat-rich region can envelop a short, high-scoring conserved exon.
So blast-rs applies the dominance test to every HSP.

This is the most debatable entry in this list, so BLAST's behaviour is one
option away: **`-culling-algo blast`** (with `-culling_limit`) culls with
BLAST's tree, envelopment markdown included, without turning on any other
`-warts-and-all` behaviour. The tree and the markdown are one algorithm in
BLAST, so this also brings back 2.2.
**blast-rs:** the dominance test for each HSP (`-culling-algo exact`, the
default).

### 2.4 `-subject_besthit` decides on preliminary alignments

BLAST runs the best-hit deconfliction once early, after each subject chunk,
on preliminary scores and extents: before traceback for gapped searches, and
on 2-bit scores before ambiguity codes are re-evaluated for ungapped ones.
An HSP can therefore be removed by one that later shrinks, loses score or is
deleted. Across 108 best-hit test cases, 20 change: 76 rows lost and 308
gained, of 152,722.

**Why it makes no biological sense:** the best hit for a region is a claim
about the real alignments. The preliminary versions are estimates that
traceback then corrects, so choosing between them early means choosing on
the wrong evidence. The choice should be made on the best evaluation
available.
**blast-rs:** best-hit deconfliction only in the final pass, on final scores.

### 2.5 E-values with filtered databases use approximate lengths

With `-gilist`/`-seqidlist` (or the negative lists), BLAST recounts the
database length over the sequences left, but approximates each length from
its packed size (bytes × 4 plus `oid & 3`) instead of reading it. On a
16S test the effective search space comes out 261,075 instead of 260,898,
and an e-value of 1.59e-31 instead of 1.58e-31.

**Why it makes no biological sense:** an e-value is the number of chance
hits expected in the sequences actually searched, so it depends on their
real total length. An estimate from the storage format shifts every
significance value by an amount unrelated to the sequences. The effect is
small, but the reported significance should be the one the statistics
define.
**blast-rs:** exact lengths.

## Warts mode

`-warts-and-all` reproduces every entry above except 1.14, for pipelines that
need byte-identical output to stock BLAST. Its contract: the output equals
stock BLAST under a stated parameterization that never depends on
`-num_threads`, so anyone can reproduce it with stock BLAST
(docs/plans/warts_convergence.md). Because 2.1's batch effects only ever add
or remove artefactual hits, the batching blast-rs states for warts mode is
chosen for speed; every hit that doesn't come from 2.1 is the same under any
batching.
