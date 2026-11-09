# blastn `-subject` (two-sequence mode) in BLAST 2.17

Read from the RMBlast 2.17.1 source tree and checked against the stock
2.17.0 binary on 2026-11-09 (**[v]** = verified on the binary). Basis for
M1 step 3. In short: subjects become an **in-memory database** (dbscan
mode, `CLocalDbAdapter(subjects, opts, true)`), with the differences below.

## Reading (`ReadSequencesToBlast`, `CBlastFastaInputSource`)
- **CFastaReader flags:**
  - without `-parse_deflines`: `fNoParseID | fDLOptional | fAssumeNuc |
    fNoSplit | fHyphensIgnoreAndWarn | fDisableNoResidues | fQuickIDCheck`;
  - with it: `fParseRawID` replaces `fNoParseID | fDLOptional`.
- **Ids:**
  - every record gets `lcl|Subject_<n>`, n = 1, 2, … in file order,
    empty records included;
  - the whole defline is the title;
  - output uses the title's first token (split on space only), or
    `Subject_<n>` if the title is empty.
- **`-parse_deflines` duplicates:**
  - a repeated id resolves to the **first** record's data;
  - a longer second record is an error.
- **Residues:**
  - `ACGTUBDHKMRSVWYN` are kept, with U → T;
  - lower case becomes upper case and opens a mask run (used only with
    `-lcase_masking`);
  - `-` is dropped with a warning;
  - digits, `X * E F I J L O P Q Z`, `.` and other characters are dropped
    ("Ignoring invalid residues");
  - `;` ends a line, lines starting `!`, `#` or `;` are comments, and CRLF
    is fine;
  - `>?N` / `>?unk100` become runs of N.
- **First data line plausibility check** (first 70 characters):
  - letters and `*` count as good, digits and whitespace are neutral,
    everything else is bad;
  - the record fails if `bad >= good/3 && (len>3 || good==0 || bad>good)`,
    and the error is fatal.
- **Empty records** (stock):
  - a warning ("Subject sequence contains no data"); the record keeps its
    OID with length 0 and **counts in NumSeqs**, so e-values change;
  - RMBlast instead treats it as fatal (use stock as the oracle);
  - an average length of 0 is an error ("The average subject length is
    too short"), and so is an empty file.
- A record that doesn't start with `>` but looks like an accession is
  fetched from BLAST db or GenBank (network). blast-rs won't do that.

## `-subject_loc`
- 1-based and inclusive; it **cuts every subject** to the range, it does
  not mask.
- **Errors:** from == to, a value ≤ 0, from > to, or from greater than
  any record's length (fatal). A `to` past the end is clipped.
- **Coordinates:** the engine works relative to the range; output is
  mapped back to the full sequence, and `slen` is the full length.
- **Totals** use the range lengths.

## Encoding
- **Traceback (true codes):** blastna with the true IUPAC codes, framed by
  `0x0F` sentinels.
- **Preliminary search (2-bit packed):** `s_Ncbi4naToNcbi2na` resolves
  ambiguous bases:
  - a fresh `CRandom(seed = L)` per subject, where L is the (range) length;
  - N or gap → `GetRand() & 3`;
  - a 2- or 3-base code → the `(GetRand() % bitcount)`-th set bit, in
    A, C, G, T order;
  - the generator is used only at ambiguous positions;
  - **this differs from makeblastdb's substitution.**
- **CRandom** (lagged Fibonacci, 33 words, offset 12):
  - seeding: `st[0]=s`, `st[i]=1103515245*st[i-1]+12345`, then 330 draws
    discarded;
  - each draw: `r = st[RK] + st[RJ--]; st[RK--] = r`, wrapping at 32;
    `GetRand() = r >> 1`.
- **Packing:** 4 bases per byte with the first base in the high bits,
  `L/4+1` bytes, and the last byte's low 2 bits = `L%4`.
- **`-lcase_masking`:**
  - soft-masks subjects (and queries);
  - a subject's scan ranges are the complement of its mask runs;
  - mask ends are **inclusive**, so the last lower-case base of each run
    can still be scanned **[v]**;
  - extensions run through masked regions.
- **DUST** is never applied to subjects.

## Totals and statistics (`seqsrc_multiseq.cpp`)
- **Seqsrc values:**
  - `TotLen` = Σ length (range-cut, empty records 0);
  - `NumSeqs` = number of records, empty ones included;
  - `TotLenStats` = `NumSeqsStats` = 0;
  - Max = longest subject;
  - Min = shortest, but at least 10;
  - Avg = `(Uint4)(TotLen / NumSeqs)`.
- **Statistics:** the subjects are **one database**: db_length = TotLen,
  db_num_seqs = NumSeqs. `-dbsize` and `-searchsp` override them as in a
  database search.
- **Per-subject statistics** (`BLAST_OneSubjectUpdateParameters`) only
  under the env var `BL2SEQ_LEGACY`; not the default **[v]**.
- **Ties:** e-value, then score, then **higher OID first**.

## Strands, threads, batching
- **Strands:** subjects are plus strand only; the query has both.
- **Threads:** `-num_threads` is forced to 1 with a warning.
- **Batching:** the prelim chunk size is `max(NumSeqs/100, 1)`. Query
  batching uses TotLen; every query batch re-scans all subjects.
- **Long subjects:** more than 5 Mb are chunked as in a database search.

## Hooks for instrumentation
- `blast_engine.c` `BLAST_PreliminarySearchEngine`, in the OID loop just
  before `s_BlastSearchEngineCore`:
  - `seq_arg.seq` has `length`, `sequence` (packed), `sequence_start`
    (blastna) and `seq_ranges`;
  - per-context effective lengths and cutoffs are also available there.
- Scanned ranges per chunk: `s_BlastSearchEngineOneContext` after
  `s_GetNextSubjectChunk`.
