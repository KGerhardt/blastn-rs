# Plan: accession-shaped bare ids under `makeblastdb -parse_seqids`

Status: planned 2026-12-12, not started.

Goal: accept bare FASTA ids such as `Chr1`, `NC_000001.11` and `CM000663.2` under `-parse_seqids`. Today blast-rs refuses them. The databases written must be byte-identical to NCBI 2.17's. blastdbcmd and dustmasker must also print and look up these ids exactly as NCBI does. Any id we can't reproduce exactly stays refused with a specific message.

This work is not needed for RepeatModeler. BuildDatabase renames every header to `gi|N` before it calls makeblastdb, so this is general makeblastdb use.

Points marked **[verify]** come from reading the source; makeblastdb hasn't confirmed them yet. Phase 0 confirms them first.

NCBI 2.17 source:
- The full tarball is `blastn_rs_leftovers/reference/ncbi-blast-2.17.0+-src.tgz`.
- Files used here: `objects/seqloc/Seq_id.cpp`, `accguide2.txt`/`.inc`, `objtools/readers/fasta_reader_utils.cpp`, `objtools/blast/seqdb_writer/{build_db,writedb_impl,writedb_isam,writedb_volume}.cpp`.

## Done already (2026-12-12)

- Bare ids that have a character outside `[A-Za-z0-9_.]`, or no digit, are stored as local ids. The database is byte-identical to NCBI's.
- Bare `DB:TAG` ids are now stored as `gnl|DB|TAG`, as NCBI does. This applies when DB, upper-cased, is in `CSeq_id`'s `kSupportedRawDbtags`: ATGC, BCMHGSC, BERKELEY, CELERA, GSDB, HOOD, LANLCHGS, LRG, MIPS, NCBI_EXT_ACC, NCBI_GENOMES, NCBI_MITO, PGEC, PID, SGD, SHGC, SRA, TIGR, UOKNOR, UWGC, WASHU, WIBR, WUGSC.
  - DB keeps its written case, and a numeric TAG is stored as a number.
  - dbGSS and dbSTS are in NCBI's list but can never match, so they stay local.
  - An empty tag, or an all-digit tag with a leading zero, is refused.
  - Before this change these ids were silently stored as `lcl|DB:TAG`.
- **Open gap from that change:** blastdbcmd `-entry SRA:x1` / `LRG:5` (the bare colon forms) refuses, or answers "not found", where NCBI finds the entry. The `gnl|DB|TAG` form and the bare tag both work. Step 5 below fixes this.

## 1. What NCBI does with each kind of id

**How an id is parsed.** The record's Seq-id is parsed by `ParseIDs(PartialOK|AnyLocal|RawText)`. The .nhr defline is parsed again with `CSeq_id(tok, fParse_RawText|fParse_ValidLocal)`. Both go through `CSeq_id::Set`:
- With no type tag, `IdentifyAccession(tok)` decides the type.
- `e_not_set` (no type found) becomes General when the token matches the colon list above, and Local otherwise.
- PRF is stored as a name.
- PDB is split into molecule and chain.
- Every other type goes through `s_SplitVersion`. The version is everything after the first `.`, read with `StringToNonNegativeInt`: `01` becomes 1, while 0 or an overflow throws.

**`IdentifyAccession` with `RawText`.** It works on the part before the first `.`, upper-cased. If there is a version, it must be all digits, otherwise the result is unknown. Then:
1. No digit: unknown.
2. A letter after the first digit: only these hand-written shapes are recognised.
   - PDB: starts with a digit, no version, at least 4 characters, characters 1 to 3 alphanumeric. Either the length is 4, or the 5th character is one of `| - _`, the length is at most 17 and (if longer than 6) the 6th character is alphanumeric.
   - SWISS-PROT: 6 characters, or a 10-character shape.
   - PRF: 6 or 7 digits followed by 1 or 2 letters.
   - The WGS S/P flag: at least 4 letters, 2 digits, then S or P and at least 5 digits.
3. Starts with a digit: unknown. `RawGI` is off, so `1` and `22` are local.
4. Otherwise the guide is looked up by (number of letters before the first digit, number of digits).

**Nucleotide/protein mismatch (makeblastdb only).** In `build_db.cpp` (`AddSequences`) and `writedb_impl.cpp`, a non-local, non-GI id whose accession is protein-typed, in a nucleotide database, becomes a Local id. Its string is `GetSeqIdString(true)`: the accession upper-cased, plus `.ver`.
- SWISS-PROT and PRF are always protein.
- Wildcard rules such as `3+5 C?? embl_prot` make many contig names protein accessions.
- **[verify]** Bare `Ctg00002` should therefore become `lcl|CTG00002`, upper-cased.
- PDB is "seq" (either molecule), so it is not converted.

**.nhr encoding of a text id.**
- The layout is: choice tag, `30 80`, `a1 80 1a <len> <acc> 00 00`, then `a3 80 02 01 <v> 00 00` only if there is a version, then `00 00 00 00`.
- Tags: gb a4, emb a5, sp a7, ref a9, dbj ac, prf ad, pdb ae, tpg af, tpe b0, tpd b1, gpp b2.
- No name or release is written. The accession keeps its input case.

**ISAM string keys** (`x_AddTextId`): the accession lower-cased, plus the lower-cased `acc.ver` when there is a version. No `ref|…|` form is written.

**Duplicate check** (`writedb_volume.cpp`): the label is `GetLabel(eBoth, Version|UpperCase)`, so `NC_000001.1` and `nc_000001.1` are duplicates. `NC_000001` and `NC_000001.1` are both accepted.

**Probes.** These used NCBI dustmasker `-parse_seqids`, which uses the same reader flags. Bare id → record Seq-id:

| ids | result |
|---|---|
| Chr1 ChrUn ChrSy chr1 chrM chrUn_KI270302v1 chr1_KI270706v1_random 1 22 MT X 2L 2Lhet scaffold_12 contig1 ctg123 tig00000001 utg000001l HiC_scaffold_1 NODE_1_length_100_cov_5 k141_12345 LG01 Pt C01 HG00096 Chr1.1 NC_12345 N00001 NC_000001.1a | `lcl\|<id>` |
| NC_000001(.11) nc_000001.11 NW_003315947.1 NZ_CP012345.1 NT_123456.1 XM_123456.1 | `ref\|<acc>[.v]\|` (case kept) |
| NC_000001.01 | `ref\|NC_000001.1\|` |
| NC_000001.0, X12345.2147483648 | fatal "Could not construct seq-id" |
| CM000663.2 JAABCD010000001.1 AAAA01000001.1 U12345 MN908947.3 CP000001.1 utg12345 tig12345 L48736 | `gb\|` |
| A12345 X12345.2 AL123456.12 LR999999.1 Chr12345 ctg12345 Ctg00002 contig000000001 | `emb\|` |
| AB123456 AP000001.1 LC000001.1 E12345 BAC12345 | `dbj\|` |
| BK000001.1 / BN000001.1 | `tpg\|` / `tpe\|` (dustmasker adds `TPA: ` to the title) |
| GPC_000001234.1 | `gpp\|` |
| P12345 Q9H0H5 A0A023GPI8 | `sp\|` |
| 1ABC 1ABC_A 1ABC-B 1234_5 1000_A | `pdb\|` |
| 123456A 1234567AB | `prf\|\|<id>` |

## 2. Porting the accession guide

**Size.** `accguide2.inc` has 25,742 rules (about 2 MB):
- 1,743 prefix or wildcard rules;
- 2,578 `special` and 448 `special2` lines;
- 21,064 `:` range continuations.

`?` matches alphanumerics only, and a trailing `*` marks a prefix that has special cases. Specials can change the type (for example from embl to tpe), so none can be skipped.

**Embedding.** Use `include_str!` on an unmodified `accguide2.txt` (it is public domain) and parse it once, behind a `OnceLock`.
- Port `SAccGuide::AddRule`, `Find`, `x_AddSpecial` and `x_SplitSpecial` faithfully.
- Small specials: keep a per-prefix ordered list of (range set, value), including the `prev_small_special` behaviour.
- Big specials: a `BTreeMap` keyed by range end.
- Don't hand-write a Rust table: the overrides depend on order.

**Type table.** Generate name → (Seq-id choice, nuc/prot/seq) from the `NCBI_ACC` lines in `Seq_id.hpp` (209 of them) and from `sc_AccInfoArray`. A test asserts that every name the guide uses resolves.

**Also port** the hand-written PDB, SWISS-PROT, PRF and WGS-flag shapes, the colon list (done), and `s_SplitVersion`.

**Risk.** NCBI loads a newer `accguide2.txt` if one is in its data path. Refuse to run if `.ncbirc` names a data directory that contains one.

## 3. Code changes, in order

1. **New `src/db/accguide.rs`.** The loader, `identify(&str) -> AccInfo {choice, mol}`, and `parse_bare(tok)`, which returns Local / General / Text{choice, acc, ver} / Pdb / Prf / Error. Unit tests come from the probe table, plus the oracle test (section 4).
2. **`src/db/makeblastdb/ids.rs`.**
   - Add `WId::Text { choice, acc, ver: Option<u32> }`, with:
     - `fasta()` → `ref|acc[.v]|`
     - `label()` → `KIND|ACC_UPPER[.v]`
     - `string_keys()` → `[acc, acc.ver]`, lower-cased
     - its BER encoding
   - The bare path is: colon list → classifier.
     - `e_not_set` → Local.
     - Protein types → `Local(upper(acc)[.v])` **[verify]**.
     - Nucleotide and seq types → Text.
   - Refuse PDB, PRF, versions that are 0, have a leading zero or exceed i32::MAX, and ids longer than 50 characters.
   - Update the tests that currently expect `NC_000001.1` and `scaffold_12` to fail.
3. **`src/db/makeblastdb/mod.rs`.** Mostly unchanged, since it already uses `label()`, `string_keys()` and `header()`. Update the docs.
4. **`src/query/mask/dustmasker.rs`.**
   - `fasta_id` needs the raw type *without* the protein→local conversion (`emb|Ctg00002|`, `sp|P12345|`). Split `parse_token` into a classify layer and a makeblastdb-store layer.
   - tpg/tpe/tpd ids get the `TPA: ` title rule, or stay refused.
   - PDB and PRF stay refused.
5. **`src/db/fetch/lookup.rs`.** Replace `looks_like_accession`, `bare_pdb` and the CDD/SRA/TSA/GNOMON refusal with a port of the bare-id branch of `SeqDB_SimplifyAccession`:
   - parse with the classifier;
   - PDB with `_` → its lower-cased FASTA form;
   - a Local id containing `:` → through the colon list to `gnl|DB|tag` (this fixes the open gap above);
   - a numeric Local → `lcl|N`;
   - anything else → looked up as given.
   `fasta_string()` becomes the classifier's exact `AsFastaString`.
6. **Optional: `src/db/defline.rs`.** blastn `-parse_deflines` can drop its `bare_refseq` and `looks_like_accession` approximations.
7. **Messages.** Refusals name the reason, for example "-parse_seqids: the id 'X' is a PDB id …, which blast-rs does not support yet".

`extract.rs`, `seqid.rs` and `defline.rs` already print text ids; they need differential tests but no code changes.

## 4. Differential tests

**Phase 0.** Confirm each [verify] point with NCBI makeblastdb and blastdbcmd. Build with `-parse_seqids -blastdb_version 4`, then inspect with `blastdbcmd -entry all -outfmt '%a|%i|%g|%t'`, `strings .nsd` and `xxd .nhr`. Ids to check:
- `Ctg00002`, `p12345`, `Q9H0H5.2`
- `NC_000001.01`, `NC_000001.0`
- `nc_000001.11`
- the duplicate pairs `NC_1.1`/`nc_1.1` and `NC_1`/`NC_1.1`
- `1ABC_A`, `123456A`, `BK000001.1`, `N00001`

**Classifier oracle.**
- Generate 20,000 to 50,000 ids:
  - for every rule, random accessions of its shape, with case and version variants;
  - every special range's boundaries, ±1;
  - near misses for PDB, SWISS-PROT and PRF;
  - the genome corpora below.
- Run them through NCBI dustmasker (stdin; one process).
- Commit the result as `tests/data/accguide_oracle.tsv(.gz)`, with a unit test that compares against it. No NCBI binary is then needed at test time.

**Genome corpora**, one FASTA each:
- rice `Chr1..12`, `ChrUn`, `ChrSy`, `ChrC`, `ChrM`
- UCSC `chr*`, `chrUn_KI270302v1`, `chr1_KI270706v1_random`
- Ensembl `1..22`, `X`, `MT`, `KI270728.1`, `GL000009.2`
- Drosophila `2L`, `2LHet`
- assembler names: `scaffold_N`, `Scaf…`, `ctg…`, `tig…`, `utg…`, `ptg…l`, `contig…`, `NODE_…`, `k141_…`, `HiC_scaffold_N`
- RefSeq `NC_`, `NW_`, `NT_`, `NZ_`
- GenBank `CM`, `JA…`, `AAAA01…`, and WGS master records
- mixed and lower case
- versions 1, 12, 2147483647, 01 and 0
- edge lengths: 50/51 characters, and nucleotide-letter tails of 20/21
- duplicate pairs
- colon-list ids

**Tooling.**
- Run `mkdb_diff.sh FASTA -parse_seqids -blastdb_version 4` on each corpus. The expected result is OK, or REFUSED only for shapes we deliberately refuse.
- Add `acc_oracle.sh IDS`: it runs both dustmaskers with `-parse_seqids -outfmt fasta` and diffs the outputs.
- On OK, also compare blastdbcmd on both databases:
  - `%a %i %g %t`
  - the full FASTA
  - per-id `-entry` lookups with these variants: as given, lower and upper case, without the version, `.1`/`.9`, `ref|`/`gb|`/`emb|` forms, `lcl|`, `gnl|SRA|`
  - `-entry_batch`

## 5. What stays refused, risks, effort

**Refused at first:**
- PDB-shaped ids (note that `1000_A` and `1234_5` count as PDB)
- PRF ids
- versions that are 0, have a leading zero, or exceed i32::MAX
- `-dbtype prot`
- version 5 databases with `-parse_seqids`
- tpg/tpe/tpd in dustmasker, unless the TPA title rule passes the probes

**Risks:**
- The special-range semantics depend on order; the oracle covers this.
- The protein→local upper-casing (Phase 0 settles it).
- An external, newer `accguide2.txt`.

**Effort:** about 5–7 days.

| Step | Time |
|---|---|
| Phase 0 | 0.5 d |
| guide port and type table | 2 d |
| ids.rs and makeblastdb | 1 d |
| dustmasker | 0.5 d |
| lookups | 1 d |
| oracle and corpus diffs | 1–2 d |
