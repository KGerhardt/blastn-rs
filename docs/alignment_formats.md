# Alignment formats: one record, many formats

`src/alnfmt/` converts alignments between BLAST tabular (`-outfmt 6/7/10`),
PAF, SAM, and the per-alignment strings CIGAR (`M` and `=`/`X`), BTOP,
minimap2's `cs` and SAM's `MD`. The CLI is `alnconvert`
(`src/bin/alnconvert.rs`). FastGA's `.1aln` is out of scope.

Every format is parsed into one record, `alnfmt::Alignment`, and written
from it. A conversion is therefore *A → record → B*. Nothing is dropped
silently:

* a writer that needs something the record lacks fails with an `Error`
  that names it (`PAF needs the query length (give a qlen column or
  --query-fasta)`);
* `alnfmt::losses(fmt, records, output)` reads the output back and lists
  what differs from the input, with counts. `alnconvert` prints that
  list on stderr, and `--strict` turns it into an error. Output that cannot
  be read back at all (for example tabular columns without ids or
  coordinates) is reported as such.

The guiding rule is to be explicit: a two-letter SAM/PAF tag is used only
with its standard meaning, and any other quantity travels under an
explicit name.

## The record

| field | meaning |
|---|---|
| `qname`, `qlen` | query id; query length (optional) |
| `qstart`, `qend` | 0-based half-open, query **plus** strand |
| `sname`, `slen` | subject id; subject length (optional) |
| `sstart`, `send` | 0-based half-open, subject **forward** strand |
| `strand` | `Plus` / `Minus` |
| `edits` | optional edit script: runs of `M` `=` `X` `I` `D`, each with optional letters |
| `query` | optional whole query sequence (plus strand) |
| `score`, `evalue`, `bitscore` | raw score (integer); e-value and bit score as text, so BLAST's formatting is kept exactly |
| `extra` | ordered `(key, value)` pairs: BLAST tabular columns by name, `tag:XX` → `TYPE:value` for unknown SAM/PAF tags, `mapq` |

Roles and orientation follow minimap2 and SAM.

* The query is the read and the subject is the reference.
* The edit script runs along the subject's forward strand. On a minus
  strand alignment it uses the reverse complement of the query.
* `I` means query bases missing from the subject. `D` means subject bases
  missing from the query.
* This order is the **reverse** of BLAST's qseq/sseq/BTOP order on minus
  strand hits. Those three run along the query's plus strand and show the
  subject reverse-complemented.

Each edit run can carry its query letters and subject letters, stored in
edit-script order (query letters reverse-complemented on minus). Letters
are kept only where the source gives them:

| source | letters it gives |
|---|---|
| qseq/sseq | all |
| BTOP, short `cs` | letters at differences only |
| long `cs` (`=ACGT`) | all |
| SAM SEQ | query letters |
| `MD` | subject letters at `X` and `D` |
| a CIGAR | none |

Runs with different letter availability are not merged, so no known letter
is lost. `Alignment::resolve` turns `M` into `=`/`X` wherever both letters
are known. It is an error if a known `=` aligns different letters, or a
known `X` aligns identical ones. Letters are compared case-insensitively.

Adding sequences: `add_query_sequence` and `add_subject_sequence`. In the
CLI these are `--query-fasta` and `--subject-fasta`, with ids matched on
the first word of the FASTA defline, ignoring a `lcl|` prefix. Each call:

* sets or checks the length;
* fills in the letters, or checks the ones already present;
* resolves `M` into `=`/`X`.

So an `M` CIGAR plus both sequences gives the exact `=`/`X` script, BTOP
and qseq/sseq. Adding only one sequence gives that side's letters, so
`qseq` (or `sseq`) can be written from the query (or subject) FASTA alone.

The CLI converts FASTA sequences to upper case by default, as BLAST prints
them. `--keep-case` keeps the FASTA's letter case (soft-masking) through to
SEQ, qseq/sseq and long `cs` runs wherever those letters come from the
FASTA. Matches are still decided case-insensitively, so `--keep-case`
never changes `=`/`X`, BTOP or any count.

### Derived versus kept columns

Many BLAST columns can be computed from the record. `tabular::derive`
computes these:

* ids, `qlen`, `slen` and the four coordinates;
* `qseq`/`sseq`, `btop`, `cigar`, `cigar_eqx`;
* `length`, `nident`, `positive`, `mismatch`, `gaps`, `gapopen`;
* `pident` (`%.3f`) and `ppos` (`%.2f`), computed as in BLAST;
* `frames`, `qframe`, `sframe`, `sstrand`, `qcovhsp`;
* `evalue`, `bitscore`, `score`;
* the converter columns below.

### Converter columns (not blastn columns)

`alnconvert` and `tabular::Spec` also accept these columns in `--fields`
and `--out-fields`. Each `# Fields:` label is the column's own name.
blastn does not write them. They are computed from the record when the
alignment is known.

| column | meaning | needs |
|---|---|---|
| `NM_S` | SAM edit distance: mismatches + gap bases (SAM's `NM:i`) | `=`/`X` known |
| `NM_B` | stock BLAST `-outfmt 17`'s `NM:i`: gap columns only | an edit script |
| `PI_B` | stock BLAST `-outfmt 17`'s `PI:f`: identities ÷ non-gap columns × 100, `%.2f` | `=`/`X` known |

When a tabular row is read:

* A column whose value equals the derived value is not stored.
* Any other column is kept in `extra` under its own name, so it is written
  back exactly. This covers columns that cannot be derived (taxonomy,
  titles, `kdiv`, `qcovs`), and derived columns whose derived value
  disagrees with the given one.
* When writing, a kept value takes precedence over a derived one.

Rules for the gap counts:

* `gapopen` counts maximal `I` runs plus maximal `D` runs.
* `gaps` counts all `I` and `D` columns.
* `mismatch` counts `X` columns.

## BLAST tabular (`tabular::Spec`)

* Columns: the names and `# Fields:` labels from blast-rs
  `src/blastn/tabular.rs` `SPECS`, copied in `tabular::COLUMNS`. This
  includes the blast-rs extensions `cigar` (label `CIGAR`) and `cigar_eqx`
  (label `CIGAR (=/X)`).
* `Spec::parse` reads an `-outfmt` value:
  * an optional `6`, `7` or `10` (comma separated), then `delim=X`;
  * column names: `std` adds the 12 defaults and `-name` removes a column;
  * an **unknown name is an error**. BLAST ignores unknown names, but a
    converter should not misread columns.
* Input needs its column list, from `# Fields:` lines (these take
  precedence) or `--fields`. Otherwise reading fails. A row whose field
  count differs from the column list is an error.
* A row needs a query id (`qseqid`, `qaccver` or `qacc`; the first present
  becomes `qname`) and a subject id (`sseqid`, `saccver` or `sacc`). It
  also needs `qstart`, `qend`, `sstart` and `send`; missing ones are listed
  by name.
* Coordinates are 1-based inclusive, and `sstart > send` means minus
  strand. For a one-base subject span, `sstrand`, `sframe` or `frames`
  decides the strand, with plus as the fallback.
* The alignment comes from the richest column present, in this order:
  qseq+sseq, then btop, then cigar_eqx, then cigar. The other alignment
  columns are checked against it, and any disagreement is an error.
* With `-outfmt 7` output, each run of rows from one query gets
  `# Query: <qname>`, `# Fields: …` and `# N hits found` lines. BLAST's
  `# BLASTN …`, `# Database:` and `# BLAST processed` lines are not
  reproduced, because the record does not hold them. `# Query:` shows the
  id, not the full title.

## PAF

* Columns 1–12 follow minimap2:
  * column 10 (residue matches) is `nident`;
  * column 11 (block length) is `length`, the number of alignment columns;
  * column 12 is `mapq`, written as 255 unless a mapq was read.
* Writing PAF needs `qlen` and `slen`.
* Column 10 is taken from the first of these that is available:
  * a known or kept `nident`;
  * `length − mismatch − gaps`;
  * `round(pident × length / 100)`, which is exact for `length < 100000`
    because pident has 3 decimals;
  * otherwise an error.
* Tags:
  * `NM:i`: mismatches + gap columns (the SAM meaning, = `NM_S`).
  * `AS:i`: raw score.
  * `EV:f`: e-value text (BLAST's tabular formatting).
  * `BS:f`: bit score text.
  * There is no `PI:f`: percent identity is `pident=` in `zb:Z`.
  * `cg:Z`: the CIGAR, `=`/`X` when known, else `M`.
  * `cs:Z`: written when the letters at every difference are known. It
    uses the long form `=ACGT` for runs whose letters are known and `:n`
    otherwise. Difference letters are lower case, as minimap2 writes them,
    and are read back as upper case.
  * `zb:Z`: `pident=` (always, when it is known), then every other kept
    column under its explicit name (tabular and converter columns, e.g.
    `NM_B`), as `name=value` pairs joined by `;`. In values, `%`, `;`, `=`
    and non-printable bytes are escaped as `%XX`. On reading, a value the
    record reproduces exactly (such as a derived `pident`) is not stored
    twice.
  * Unknown tags are kept verbatim (`tag:XX`).
* PAF without `cg`/`cs` (for example from `-outfmt 6 std`) is allowed,
  because PAF coordinates are explicit.

## SAM

* QNAME is the query and RNAME the subject.
* POS is 1-based on the subject forward strand. FLAG 16 marks a minus
  strand alignment. The second and later alignments of a query get FLAG
  256 (secondary), counted in input order; BLAST's order is best first.
* MAPQ is 255. RNEXT, PNEXT and TLEN are `*`, `0` and `0`. QUAL is `*`.
* The CIGAR uses `=`/`X` when known, else `M`. It is clipped to the whole
  query:
  * plus strand: `qstart` bases in front, `qlen − qend` behind;
  * minus strand: the other way round.
* SEQ and clipping depend on what sequence is known:
  * the whole query is known: soft clips (`S`), and SEQ is the whole read;
  * only the aligned query letters are known: hard clips (`H`), and SEQ is
    the aligned part (in read orientation);
  * otherwise: `H`, and SEQ is `*`.
* Header: `@HD VN:1.6 SO:unsorted`, one `@SQ SN LN` per subject in order
  of first appearance (this needs `slen`), and `@PG ID:alnconvert`.
* Writing SAM needs `qlen`, `slen` and an edit script.
* Tags are the same as in PAF, plus `MD:Z` when the subject letters at
  `X`/`D` are known. `cs:Z` is written only when SEQ is `*`, because
  SEQ+MD already carry the letters. There is no `cg`.
* Reading:
  * `@SQ LN` gives `slen`;
  * unmapped records (FLAG 4) are skipped and reported as a note;
  * clips are allowed only at the ends; `N` and `P` are rejected;
  * SEQ gives the query letters, and the whole query when there are no
    hard clips;
  * `MD` splits `M` into `=`/`X`, as `samtools calmd` does.

### Stock BLAST `-outfmt 17`

Stock BLAST uses the *inverse* roles:

* RNAME is the query, and its `@SQ` line has the query length;
* QNAME is the subject, as `BL_ORD_ID:n` unless the database was built
  with parse_seqids;
* the CIGAR runs along the query.

Two of its tags have non-standard meanings. Measured on
`q/sars2.fa` × `db/viral`:

* `NM:i` counts **gap columns only**, not mismatches + gaps;
* `PI:f` is identities over the **non-gap** columns, with 2 decimals. For
  example 81.08 where tabular `pident` is 79.360;
* `BS:f` has more precision than tabular output.

`--from blast-sam` reads it and swaps the roles back. Its `NM` and `PI`
are kept under explicit names, `NM_B` and `PI_B`, and are written in
`zb:Z` (for example `zb:Z:pident=100.000;NM_B=0;PI_B=100.00`). They are
never written under their two-letter names. Recomputing them from the
alignment (the `NM_B`/`PI_B` columns) reproduces stock BLAST's values on
`sars2` × `viral`.

`EV:f` caveat: htslib stores `f` tags as 32-bit floats. After samtools
rewrites a file (for example `samtools calmd`), e-values print as `%g`
(`8.30e-13` becomes `8.3e-13`), and e-values below about 1e-38 become 0
(`2.37e-139` becomes `0`). This affects stock BLAST's own SAM in the same
way. The text written by `alnconvert` is exact until such a rewrite.
Accepted as a lossy conversion (user, 2026-11-11): e-values far below
1e-38 are zero for every practical purpose, and e-value cutoffs work by
order of magnitude and first significant digit, so no exact copy is
carried in `zb:Z`.

Plain `--from sam` refuses BLAST's SAM, which it recognises by
`@PG PN:blastn`. Writing BLAST's layout is not supported.

## Per-alignment strings (`strings`)

| string | order | needs |
|---|---|---|
| `cigar(r, false)` | subject forward, M | an edit script |
| `cigar(r, true)` (`cigar_eqx`) | subject forward, =/X | =/X known |
| `btop` | query plus | =/X and the letters at differences |
| qseq/sseq (`aligned_strings`) | query plus | every letter |
| `cs` | subject forward | =/X and the letters at differences |
| `md` | subject forward | =/X and subject letters at X/D |

Each has a parser: `parse_cigar`, `parse_btop(s, minus)`,
`parse_aligned(q, s, minus)`, `parse_cs`, `apply_md(edits, md)`. `alnconvert
--to cigar|cigar_eqx|btop` prints one string per alignment. These strings
cannot be *input* formats on their own, because they carry no coordinates.
Use them as tabular columns instead.

## Lossiness

✓ = carried exactly; – = the target cannot carry it (reported by `losses`);
(✓) = carried with a condition.

| information | tabular (needs the right columns) | PAF | SAM |
|---|---|---|---|
| ids | ✓ | ✓ | ✓ (SAM name character rules are not checked) |
| query/subject length | ✓ with `qlen`/`slen` | ✓ (required) | ✓ (qlen from clipping, slen from @SQ; required) |
| coordinates, strand | ✓ (strand of a one-base subject span needs `sstrand`/`sframe`) | ✓ | ✓ |
| M-only edit script | ✓ `cigar` | ✓ `cg` | ✓ CIGAR |
| =/X | ✓ `btop`, `cigar_eqx`, qseq/sseq | ✓ `cg` | ✓ CIGAR |
| letters at differences | ✓ `btop` or qseq/sseq | (✓) `cs` (case: read upper case) | (✓) SEQ + MD, or `cs` when SEQ is `*` |
| all aligned letters | ✓ qseq/sseq | ✓ long `cs` (matched letters once) | ✓ SEQ + MD (matched subject letters = query letters, so case is lost) |
| whole query sequence | – | – | ✓ SEQ with soft clips |
| score, e-value, bit score | ✓ | ✓ AS/EV/BS | ✓ AS/EV/BS |
| other BLAST columns | ✓ | ✓ `zb:Z` | ✓ `zb:Z` |
| other SAM/PAF tags | – | ✓ | ✓ |
| mapq | – | ✓ | ✓ |
| SAM FLAG bits other than 16 | – (regenerated) | – | regenerated (256 by order) |
| SAM QUAL, @PG/@RG headers | – | – | – (not part of the record) |
| BLAST `-outfmt 7` program/database lines | – | – | – |

When the input has no alignment (`-outfmt 6 std`), the following hold:

* writing SAM fails (there is no CIGAR);
* PAF is written without `cg`;
* tabular output can still give every kept column.

## Verification

* Unit tests: `cargo test --lib alnfmt`.
* Real data, stock BLAST 2.17 with columns
  `qseqid sseqid pident length mismatch gapopen qstart qend sstart send evalue bitscore qlen slen qseq sseq btop score nident gaps sstrand`:

| check | `q/sars2.fa` × `db/viral` (6 rows) | `trN.fa` × `db/chr21_sub` (213 rows, 90 minus-strand gapped) |
|---|---|---|
| tabular7 → PAF → tabular | identical | identical |
| tabular7 → SAM (hard clipped) → tabular | identical | identical |
| tabular7 → SAM with `--query-fasta` (soft clipped) → tabular | identical | identical |
| `cigar` only + both FASTAs → btop, qseq/sseq, nident, … | identical to stock | identical to stock |
| `samtools quickcheck`, `view`, `view -b` | pass | pass |
| `samtools calmd` against the subject FASTA: NM and MD | 0 differences, no warnings | 0 differences, no warnings |
| M-CIGAR SAM with SEQ, MD added by `samtools calmd`, read back | identical except EV text | identical except EV text |
| `paftools.js sam2paf` of our SAM vs our PAF (columns 1–12, `cg`, `NM`) | identical | identical |
| `paftools.js longcs2seq` (and `-q`) of our PAF vs the FASTA | identical | identical |
| `paftools.js view` of our PAF | runs, no errors | runs, no errors |

Tools: samtools 1.21, paftools.js from minimap2 2.28 (k8). `samtools
flagstat` on the trN SAM gives 5 primary and 208 secondary records.

Other checks:

* The `cigar`/`cigar_eqx` columns were re-derived from qseq/sseq by the
  rule above.
* Stock `-outfmt 17` read with `--from blast-sam` gives the same
  coordinates as stock tabular. With FASTA renamed to BLAST's
  `Query_1`/`BL_ORD_ID:n` ids, it also gives the same nident and gaps.
