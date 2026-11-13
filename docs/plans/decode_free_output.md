# Output from encoded results: plan (against efe6eb3, 2026-11-13)

Goal: every output column is produced from what the search already holds
(HSP coordinates, scores, edit scripts, `num_ident`, the query record, the
target's packed bases and ambiguity runs). Characters are made strictly after
the run, and only for the columns that print them. Output stays
byte-identical to stock BLAST 2.17 and RMBlast (docs/decisions.md).

Companion plans: [decode_free_traceback.md](decode_free_traceback.md)
(`AmbRuns`, `Target::decode_into`, `SubjWins`) and the preliminary-stage
packed-kernel plan. This plan owns `output::tabular`'s `fmt` closure and
`Row`. The traceback plan's step 5 should be folded into step 4 here.

## 0. Short version

- **Default tabular (`std`) needs no sequence at all.** `length`, `gaps`
  and `gapopen` are functions of the edit script. `nident`, `pident` and
  `mismatch` equal the traceback's `num_ident`, except where a
  `-db_hard_mask` interval overlaps the HSP. Yet at efe6eb3 every HSP is
  decoded and expanded into three per-column vectors (`Row::new`).
  - Measured with a prototype on megablast 16S (8,026 rows):
    output 0.136 s → 0.038 s, i.e. 8.9% → 2.6% of the run, identical
    output.
- **RepeatMasker output cannot be character-free.** All 646 captured calls
  (alu 216, contigs 324, gator 106) use
  `-outfmt "6 score perc_sub perc_query_gap perc_db_gap qseqid qstart qend
  qlen sstrand sseqid sstart send slen kdiv cpg_kdiv transi transv
  cpg_sites qseq sseq"`. That includes `qseq sseq`, so every row's letters
  are needed. The win there is to compute the statistics once (the main
  engineer's change in flight) and to render letters straight into a
  reused buffer in printed order, with no column map.
  - Measured (prototype): alu output 0.69 s → 0.26 s, contigs 1.16 s →
    0.53 s, gator_slice 1.18 s → 0.53 s, identical output.
- **No new counts are needed in `TbHsp`.** Moving the RMBlast statistics
  into the traceback is not recommended (§3).
- **Subject access:** the renderer reads only `[s_off, s_end)` through the
  traceback plan's `Target::decode_into`, never a whole subject.
  - The window is already per HSP today.
  - The real waste at efe6eb3 is the whole ambiguity table being decoded
    into a `Vec` for every HSP (`SeqDb::blastna_window`, seqdb.rs:775).
- **`SubjectInfo`:**
  - Time is small (13-53 ms per RM call set).
  - Fix its memory (F9) by computing only the fields the columns need,
    evicting per batch (blastn), and sharing per-OID ids on the `Target`
    (rmblastn).

## 1. What each column needs (efe6eb3)

Sources at efe6eb3: `TabularWriter::batch` (tabular.rs:922-1132) builds, per
HSP, `tgt.blastna_window(oid, s_off, s_end)` (:1009) and
`Row::new` (:374).
- `Row::new` builds `qa`/`sa` (aligned letters, query on the plus
  strand), reversing and complementing both for minus-strand HSPs.
- It also builds `cols: Vec<(Option<u32>, Option<u32>)>`, 8 B per column.
- In all, about 10 B per alignment column, for every HSP of a list at
  once.

| columns | what they need | where it is | after this plan |
|---|---|---|---|
| qseqid qgi qacc qaccver | query ids | `QueryIds` | unchanged |
| qlen | searched length / `-query_loc` (W2) | record range | unchanged |
| sseqid sallseqid sgi sallgi sacc saccver sallacc stitle salltitles staxid staxids s*names | subject deflines (+ taxdb) | `SubjectInfo`, `TaxCols` | only the needed fields (step 7) |
| slen | subject length | `SubjectInfo.len` (forces a defline decode today) | `tgt.len` / `full_len`, no defline (step 7) |
| qstart qend sstart send sstrand frames qframe sframe qcovhsp evalue bitscore score | `TbHsp` coordinates and scores | `TbHsp` | unchanged |
| length gaps gapopen | edit script | `Row` (per-column scans) | `Shape` from the edit script, O(runs) (step 2) |
| cigar (`M`) | edit script | `Row::cigar(false)` (reads letters only to find gaps) | edit-script walk (step 2) |
| qcovs | each HSP's query range | `Row::q_range` (min/max over `cols`) | coordinates (step 2) |
| qcovus | subject ranges plus subject→query position map (W1 under warts) | `Row::cols`, linear `find` per piece | edit-script walker (step 2) |
| nident pident mismatch positive ppos | identity count | `Row::identities()`, or `h.num_ident` under `-warts-and-all` without sequence columns (:1031) | `h.num_ident`; letters only where a hard mask overlaps (step 3) |
| qseq sseq btop cigar_eqx | letters / per-column equality | `Row` | renderer (step 4) |
| kdiv cpg_kdiv transi transv cpg_sites perc_sub perc_query_gap perc_db_gap | letters: IUB classes, CpG adjacency on the subject, gap counts, a float sum in printed order | `rmblast_stats(&qa, &sa)`, called once per statistics column (:1039, :1108-1116) | once per row, from the rendered buffer (steps 1, 4) |
| alnfmt: SAM SEQ/MD, PAF `cg`, `cs`, BTOP, CIGAR (`alnconvert`) | parsed text (qseq/sseq/btop columns or `--query-fasta`/`--subject-fasta`) | `output::alnfmt` | unchanged: a text-to-text converter that never touches the search or the database. `blastn -outfmt 17` is refused at efe6eb3 ("only 6, 7, 10 and 20") |

**Why `num_ident` equals the printed identities** (checked by reading the
code; to be asserted by the check mode in step 3):
- The printed query letter is `BLASTNA[encode(residue)]`.
  - Residues are uppercase IUPAC: the blastn reader drops `-` and
    invalid characters (subjects.rs:93-113), and the rmblastn reader maps
    them to `N` (layer.rs:95).
  - So the letter is a bijection of the blastna code 0-14.
- The traceback's identities compare the unmasked query codes (`nomask`,
  which is `query.buf` before `hard_mask`, layer.rs:210-213, or the query
  itself under soft masking) with the subject codes of `blastna_search`.
  - Computed in `TbReplay::record` (list.rs:556-565), recomputed in
    `finish` for every trimmed or greedy HSP (list.rs:600-608), and in
    `reevaluate_ungapped_list` for `-ungapped`.
  - `purge_endpoints(.., true)` after that only deletes HSPs; it does not
    cut them.
  - The later filters (`tback_pipe`, `filter_list`) only drop HSPs.
- `blastna_search` = `blastna` + `apply_hard`.
  - Without `-db_hard_mask` the subject codes are the printed ones.
  - On a minus-strand HSP both sides are complemented: equality is
    preserved, and `iupac_complement(BLASTNA[x]) == BLASTNA[BLASTNA_COMPLEMENT[x]]`
    for x in 0..15.
- `-query_loc`: the traceback's query is `residues[range]`, and
  `Row::new` reads `res[lf + ..]` with `lf = range.start`. Same bases.
- So `num_ident == Row::identities()` for every printed HSP unless a
  `-db_hard_mask` interval (blastna 10, `B`) intersects `[s_off, s_end)`.

## 2. Measurements

Setup:
- Worktree `~/rmfast-work/plan-out` (detached at efe6eb3; uncommitted
  probes and prototype, saved as `~/rmfast-work/plan-out-data/proto.patch`).
- Build `~/rmfast-work/build/plan-out-target` (`--features devtools`).
- T=1, `nice -n 10`, load average 4-6 from the other agents, single runs.
- Output-phase probes (rdtsc-free `Instant` sums), printed under
  `BLAST_RS_TIMING` as `outprof`:
  - `subjectinfo`: `SubjectInfo::new` fill;
  - `decode`: `blastna_window`;
  - `row`: `Row::new`;
  - `stats`: `rmblast_stats`;
  - `cells`: everything else per row.
- Logs are in `~/rmfast-work/plan-out-data/*.err` (script `measure.sh`).

Baseline (efe6eb3 + probes):

| workload | wall | output | subjectinfo | decode | row | stats (calls) | cells | rows / aligned cols |
|---|---|---|---|---|---|---|---|---|
| alu callmany | 13.0 s | 0.69-0.78 s (5.3-6.0%) | 0.013 | 0.017-0.021 | 0.148-0.170 | 0.355-0.396 (698k = 8/row) | 0.114-0.130 | 87,272 / 10.4 M |
| contigs callmany | 20.9 s | 1.12-1.16 s (5.4%) | 0.021 | 0.027 | 0.248 | 0.612-0.631 (927k) | 0.153 | 115,906 / 19.1 M |
| gator_slice callmany | 94.3 s | 1.18 s (1.2%) | 0.053 | 0.025 | 0.279 | 0.651 (509k) | 0.106 | 63,670 / 17.3 M |
| megablast 16S_q × 16S, `-max_target_seqs 2000`, std | 1.52 s | 0.136 s (8.9%) | 0.014 | 0.010 | 0.079 | — | ~0.03 | 8,026 / 7.9 M |
| 16S-bn std / ALL40 / RM columns | 2.2 s | 0.017 / 0.029 / 0.057 s (0.8 / 1.3 / 2.6%) | 0.002 | 0.001 | 0.011-0.014 | 0.032 (RM cols) | | 1,015 / 1.2 M |
| chr21-bn-edta std / ALL40 | 4.5 s | ≤ 0.016 s | | | | | | 218 |
| zf-bn std / ALL40 | 6.2-6.5 s | 0.001-0.002 s | | | | | | 423 |

Notes:
- The traceback plan measured zf output at 0.904 s. In my zf runs it was
  0.001-0.002 s (warm page cache, T=1), so the difference was not
  investigated further. It is worth one cold-cache run with the
  `subjectinfo` probe before step 7.
- `BLAST_RS_TIMING` prints `total 0.000 s` on the `rmblastn::call` path
  (single_thread.md #10). Use the wall time from `/usr/bin/time`.

Prototype (`BLAST_RS_PROTO=1` in the worktree):
- `Row::new_fast` writes letters directly in printed order into
  preallocated `qa`/`sa`, without `cols`, with no reversal pass.
- `rmblast_stats` is called once per row.
- The no-letter path (`std`-like columns) skips `Row` entirely: length,
  gaps and gapopen come from the edit script, `nident` from `num_ident`.

| workload | output before → after | md5 |
|---|---|---|
| alu callmany | 0.693 → 0.264 s (row 0.148 → 0.061, stats 0.355 → 0.058) | identical (a877b8cf…) |
| contigs callmany | 1.156 → 0.526 s (row 0.251 → 0.137, stats 0.631 → 0.128) | identical (c8f07f66…) |
| gator_slice callmany | 1.175 → 0.531 s (row 0.279 → 0.181, stats 0.651 → 0.133) | identical (082cf95d…) |
| megablast 16S std, 8,026 rows | 0.136 → 0.038 s (row 0.079 → 0; decode 0.008 still counted) | identical (c9a7e28b…) |
| 16S-bn std / zf-bn std / chr21 std | 0.018 → 0.009 / unchanged / unchanged | identical |

**Measured vs estimated:**
- Everything in the two tables above is measured: single runs, noisy at
  ±10-20% between runs because of the other agents' load.
- The following are estimates:
  - the gains of steps 5-7;
  - the ambiguity-table cost on genome databases with many runs;
  - all memory figures;
  - whatever is labelled "est." below.

## 3. Which counts move into the traceback result

Neither default tabular nor RepeatMasker output needs a new count in
`TbHsp`:

- **std and every count column:**
  - `num_ident` is already there and correct (§1).
  - Length, gaps, gap opens, the query and subject ranges and the CIGAR
    are O(runs) functions of `TbHsp.edit` and the coordinates.
  - Store nothing new; add accessors (step 2).
- **Hard masks:** under `-db_hard_mask`, `num_ident` counts masked subject
  bases (`B`) as the traceback saw them.
  - Default behaviour since 2026-11-11 is "identities from the real
    letters always" (decisions.md, line 131).
  - For HSPs whose `[s_off, s_end)` intersects a hard interval, the
    output counts identities with the renderer's count-only pass over the
    HSP range (step 3).
  - Alternative: the traceback computes a second, unmasked count. That
    needs the unmasked subject inside the traceback, which the traceback
    plan's `decode_into(.., hard=true, ..)` no longer has. Rejected as
    more coupling for a rare option.
- **RMBlast statistics: not moved.**
  - (a) Every RepeatMasker call prints `qseq sseq`, so characters are
    rendered anyway, and the statistics cost one extra pass over the
    rendered bytes: 0.058 s per alu set, measured, about 0.4% of the run.
  - (b) The traceback would compute them for HSPs that the hit-list
    heap, culling and `max_target_seqs` later drop.
  - (c) `cpg_kdiv` sums +1.0, −1.0 and −0.9 terms in printed order
    (rmblast.rs:60-66, 88). A minus-strand traceback runs in the reverse
    order, and a different floating-point summation order can change a
    `%.2f` value. It would have to replay the printed order anyway.
  - If a caller ever asks for statistics without `qseq/sseq` (none does
    today), the renderer's count-only pass gives them from the HSP's own
    range.

## 4. Steps

Each step is small and separately gateable. Gate names:
- **quick** = `tests/gates/run_gates.py quick`: lib tests, including
  `tabular::tests` and `alnfmt::tests`; frontend; ka; e2e every 20th
  case; `check_cli alu_chr21_1M`.
- **full** = `run_gates.py full`: all cargo tests; conformance (stock
  NCBI vs ours under `-warts-and-all`, including qcovus W1 cases such as
  c0266); every e2e case (`tab/*` with ALL40, which has every outfmt
  column BLAST knows, `dbm/*` hard/soft masks with `nident`/`noseq`,
  `tab/*/hard/lcmix`, `tab/*/iupac/bact`, `tab/*/loc/locmix`,
  `tab/*/ug/trN`, `tab/*/minus/trN`, `pd/*`, `csv/*`); and
  `check_cli` on gator_slice, alu_chr21_1M and contigs_chr21_400x5k.
- **selfdiff** (new, proposed): the columns with no stock oracle
  (`cigar`, `cigar_eqx`, the 8 RMBlast columns under blastn,
  `-warts-and-all` variants) compared old vs new blast-rs. See the
  appendix.
- **OUTPUT_CHECK** (new, step 2): `BLAST_RS_OUTPUT_CHECK=1` makes `fmt`
  also build the efe6eb3 `Row` (kept as a reference behind
  `cfg(any(test, feature = "devtools"))`) and assert that every column
  string is equal. Run it over the e2e fixtures and the three call sets
  (as `BLAST_RS_WINDOW_CHECK` does for the traceback windows).

### Step 1 (in flight, main engineer): statistics once per row

- tabular.rs:1039 and 1108-1116: one `rmblast_stats` per row when any
  statistics column is requested.
- **Gate:** quick + `check_cli` on all three sets.
- **Effect (measured, as part of the prototype):** stats 0.355 → 0.058 s
  on alu and 0.631 → 0.128 s on contigs (−0.30 s / −0.50 s, about −2.3% /
  −2.4% of the run); gator 0.651 → 0.133 s (−0.52 s, −0.6%).
- All later steps rebase on this change, and on whatever else the main
  engineer changes in `fmt`, such as #9's direct cell writers.

### Step 2: alignment shape from the edit script; drop `Row::cols`

- **New `src/output/shape.rs`** (output layer: it reads `traceback::TbHsp`
  and `OP_*`), with functions on one HSP:
  - `length(h)`: Σ run lengths.
  - `gaps(h)`: Σ DEL + INS run lengths.
  - `gap_opens(h)`: runs of DEL and of INS, a run counted only when its
    op differs from the previous run's.
    - This equals `Row::gapopen`'s column rule, including two adjacent
      runs of the same op and adjacent DEL/INS runs.
    - It is the same in either direction, so minus-strand reversal does
      not matter.
  - `q_range(h, lf, ql)` and `s_range(h, so)`: from the coordinates.
    `Row::q_range` is min/max over the columns, which is exactly
    `[qs-1, qe-1]`.
  - `cigar_m(h, minus) -> impl Display`: the edit script merged into M/I/D
    runs, reversed when minus. `Row::cigar(false)` walks the subject
    forward, which is the HSP's own column order: forward for plus
    strand, reversed for minus.
  - `struct ColWalk` with `col_of_subject(spos)` and
    `query_at_subject(spos)` (−1 at a query gap), and
    `query_span(col_lo, col_hi) -> Option<(u32, u32)>`.
    - These are O(runs) walks over the edit script in context order,
      mapping to plus-strand query positions as `Row::new` does
      (`qpos`).
- **`tabular.rs`:**
  - `qcovs` takes the coordinate ranges.
  - `qcovus` takes `(&TbHsp, ColWalk)` instead of `&Row`. Port both
    branches (W1 warts and the default interval set) verbatim; only the
    column lookups change.
  - `Row::length/gaps/gapopen/cigar(false)` call `shape`.
  - `Row` loses `cols`.
- **Add the OUTPUT_CHECK mode** (the reference `Row` with `cols`) here, so
  later steps are checked against it.
- **Unit test (`output::shape`):** 10^5 random edit scripts (both
  strands, runs of every op, adjacent same-op runs, zero-length scripts),
  each compared with the reference `Row` on random letters: every count,
  both cigars, q/s ranges, and `query_at_subject`/`col_of_subject` at
  every subject position.
- **Gate:** quick; full (conformance for the qcovus W1 rows; e2e ALL40 for
  `qcovs`/`qcovus`/`gapopen`/`gaps`); selfdiff for `cigar`; OUTPUT_CHECK
  on the e2e fixtures.
- **Effect:**
  - Memory: `Row` goes from 10 to 2 B per column (est.).
  - Time: qcovus goes from O(cols) per piece lookup to O(runs). No
    measurable change on the call sets, which do not request qcovs or
    qcovus.

### Step 3: letter-free rows

- **`TabularWriter::new`:**
  - Replace `need_seq` with two flags:
    - `need_letters`: any of Qseq, Sseq, Btop, CigarEqx or the 8 RMBlast
      columns.
    - `ident_cols`: any of Nident, Pident, Mismatch, Positive, Ppos.
  - Keep BLAST's `-warts-and-all` source rule as its own flag,
    `warts_letters = warts && any(Qseq|Sseq|Positive|Ppos|Btop)`, which
    is today's `need_seq`. Under `-warts-and-all` without it, `nident`
    stays `h.num_ident` even with hard masks (BLAST's defect), as at
    :1031.
- **`fmt`:** per list, when the target has hard masks
  (`Target::Db(SeqDb { masks: Some(m), .. })` with `m.hard`), fetch
  `m.masks(oid)` once.
  - Per HSP: `hard_hit = intervals ∩ [s_off, s_end) ≠ ∅`, honouring
    `apply_hard`'s quirks (skip leading intervals ending at 0; stop at the
    first starting at or beyond the length).
  - Coordinate with the traceback plan's `DbMasks::hard_view(oid)` if it
    has landed (binary search).
- **Per HSP:**
  - If `need_letters`, render (step 4).
  - Else if `ident_cols && hard_hit && (!warts || warts_letters)`, run the
    renderer's count-only identities pass over the HSP's range, unmasked.
  - Else use no sequence at all: `nident = h.num_ident`, and
    `length/gaps/gapopen` from `shape`.
- **Gate:**
  - quick; full. The e2e `dbm/*` cases are the ones that matter: `6 std
    nident` and `7 std nident` with `-db_hard_mask`, ours and
    `-warts-and-all`.
  - OUTPUT_CHECK over e2e and the call sets, which asserts
    `num_ident == identities()` on every row without a hard-mask hit.
  - selfdiff for `cigar`.
- **Effect:**
  - Measured: megablast 16S std output 0.136 → 0.038 s (−72%; −6.3% of
    the run). The probe still counted 0.008 s of decode that this step
    removes.
  - Generally: no subject access and no per-HSP allocation for std
    output; output cost becomes O(rows), not O(aligned columns).
  - RM calls: no change (they need letters).

### Step 4: the post-run renderer

- **New `src/output/render.rs`:**
  ```rust
  /// One HSP's aligned letters in BLAST's printed order (query on its plus
  /// strand), into reused buffers. Reads the query record's residues and
  /// only the subject range [s_off, s_end).
  pub struct Rendered { pub qa: Vec<u8>, pub sa: Vec<u8>, sub: Vec<u8> }
  impl Rendered {
      pub fn render(&mut self, h: &TbHsp, res: &[u8], lf: usize, ql: usize, tgt: &Target, oid: usize);
      pub fn identities(&self) -> i32;              // == Row::identities
      pub fn btop(&self, out: &mut Vec<u8>);        // written, not returned
      pub fn cigar_eqx(&self, minus: bool, out: &mut Vec<u8>);
  }
  /// count-only pass (step 3's hard-mask case): identities over the HSP
  /// range on unmasked codes, no letters.
  pub fn identities_unmasked(h: &TbHsp, res: &[u8], lf: usize, ql: usize, tgt: &Target, oid: usize, buf: &mut Vec<u8>) -> i32;
  ```
- **Letters:**
  - Query: `QLETTER[256]` = `BLASTNA[encode(c)]`, built once.
  - Subject: `BLASTNA[code]`, or `BLASTNA[BLASTNA_COMPLEMENT[code]]` on a
    minus strand.
  - Each letter is written at index `k` (plus) or `n-1-k` (minus) of
    buffers presized to `shape::length(h)`. This is the prototype's
    `Row::new_fast`, measured identical on alu and contigs.
  - Subject codes come from `tgt.decode_into(oid, s_off, s_end, false,
    &mut sub)`, the traceback plan's step 1 (one LUT unpack plus the
    ambiguity runs inside the window by binary search). Until that lands,
    use `blastna_window` (same bytes).
  - `-subject` sets borrow `s[oid].blastna[s_off..s_end]` directly.
- **`fmt`:**
  - One `Rendered` per `fmt` job (a list), reused across its HSPs.
  - Rows are processed one at a time: render, then write the columns.
    There is no `Vec<Row>` per list. `qcovs`/`qcovus` are computed from
    `shape` before the loop.
  - The statistics are `rmblast_stats(&qa, &sa)` once per row, on the
    rendered bytes, so the summation order and the IUB tables are
    unchanged.
  - `qseq`/`sseq` use `out.extend_from_slice`, which also removes two
    `String` copies per row (#9).
- **Delete `Row`.** Move its tests (`cigars`) to `render`/`shape`; the
  reference `Row` stays only for OUTPUT_CHECK and the tests.
- **Gate:**
  - quick; full, with `check_cli` on all three sets as the primary RM
    gate. Minus strands are common there; IUPAC is present in Dfam
    consensi and in the query batches as N.
  - e2e `tab/*/iupac/bact`, `tab/*/minus/trN`, `tab/*/loc/locmix`,
    `tab/*/hard/lcmix`, and `-subject` cases, including `-subject_loc`
    (`so` ≠ 0).
  - selfdiff with all 60 columns plus `cigar_eqx`.
  - OUTPUT_CHECK on the call sets.
- **Effect:**
  - Measured (prototype, with step 1): alu output 0.693 → 0.264 s,
    contigs 1.156 → 0.526 s, gator_slice 1.175 → 0.531 s. Of that, the row part is 0.148 → 0.061 s
    (alu) and 0.251 → 0.137 s (contigs).
  - Est. a further ~0.02-0.04 s from writing `qseq/sseq` without `String`
    copies and from no `Vec<Row>`.
  - Memory: transient letters go from 10 B per column for a whole list to
    2 B per column of the longest HSP in a job. For example, a list of
    10^4 HSPs of 5 kb goes from about 500 MB to about 10 kB (est.).

### Step 5: subject reads without whole-table ambiguity decodes (shared with the traceback plan)

- At efe6eb3, `SeqDb::blastna_window` (seqdb.rs:775) calls
  `v.ambiguities(i)`, which decodes the subject's whole ambiguity table
  into a `Vec`, and applies every run, for each HSP.
- The traceback plan's step 1 (`AmbRuns` with `first_ending_after`, and
  `Target::decode_into`) fixes this for both consumers.
- This plan only switches `render` to it. No separate code: one-engine
  rule.
- **Gate:** the traceback plan's step 1 gates (random windows vs
  `SeqDb::blastna`); then this plan's quick, e2e iupac/amb cases, and
  `check_cli` (RM libraries such as 16S, shortcutlib and retrolib have
  runs).
- **Effect:**
  - alu decode 0.017 s → about 0.006 s (est., the traceback plan's
    2.5-3.6×).
  - Asymptotically, it removes O(HSPs × runs per subject). This is not
    visible in the corpus (zf has 104 runs over 84 subjects), but matters
    for assemblies with thousands of N-runs per chromosome (est.).

### Step 6: fused statistics (optional, measure first)

- Compute the RMBlast tallies inside the render loop from codes (a 16×16
  pair-class table, and CpG state on the subject's previous non-gap
  code), keeping the float accumulation in printed order: the render loop
  is already in printed order.
- **Effect:** at most the 0.058 s (alu) / 0.128 s (contigs) that the
  separate pass costs, i.e. ≤ 0.5% of the run (est.).
- **Risk:** low but nonzero; the gate is `check_cli` on all three sets
  plus selfdiff.
- Only do it if a profile after step 4 shows the pass is worth it.

### Step 7: `SubjectInfo` narrowed, bounded and shared (F9)

- **`tabular.rs` `SubjectInfo::new`:** take a `SubjectNeeds` bitset
  derived from `cols`, with three groups:
  - ids: seqid / acc / accver / gi;
  - all-ids: `sall*`;
  - titles and taxids.
  - Fields not needed stay empty.
  - `slen` uses `tgt.len(oid)`, or `full_len` for subjects, without a
    defline decode, when no other subject column is asked for.
  - RM needs only `seqid` (plus `slen`); std needs only `accver`.
- **blastn:**
  - Clear `subjects`/`names` after each `batch`: they are rebuilt per
    batch for that batch's OIDs, as the fill already is.
  - Or keep a bounded map (LRU of 64k entries).
  - Batches re-touching the same subjects pay a re-decode: measured
    subjectinfo 0.002-0.016 s per run here.
- **rmblastn:**
  - A per-OID `OnceLock<Arc<SubjectIds>>` on the shared `Target` that
    `Libraries` keeps. Shares the decode across calls; memory is bounded
    by library size (F9).
  - Depends on the main engineer's `rmblastn.rs`/`Libraries` edits
    (F10's filtered-key fix should come first, so a filtered target is
    not shared).
- **Gate:** quick; full (e2e `tab/*`, `pd/*` typed ids, `tax/*`, `csv/*`;
  conformance); `check_cli` on all three sets; OUTPUT_CHECK.
- **Effect:**
  - Time: small (13-53 ms per RM call set, measured).
  - Memory, from F9's estimate: 0.3-1 KB per distinct hit subject for the
    whole run, which becomes, per batch, only the needed fields. For std
    that is roughly 30-60 B per subject, held for one batch (est.).

### Step 8: remove what became dead

- Remove:
  - the reference `Row` outside `cfg(test/devtools)`;
  - `need_seq`;
  - `Target::blastna_window` and `SeqDb::blastna_window` once the
    traceback plan's step 5 has also moved off them (the traceback plan
    deletes them).
- `Subject::blastna` (the `-subject` set's full in-memory blastna) stays
  as long as the traceback reads it. Removing it is the traceback plan's
  call.
- **Gate:** full.
- **Effect:** code only.

## 5. Order and dependencies

1. Step 1: the main engineer, in flight in tabular.rs.
2. Steps 2 and 3: output only. They can start once step 1 is committed;
   they conflict textually with any `fmt` edits.
3. Step 4: needs 2 and 3. Uses `blastna_window` until the traceback
   plan's step 1 (`decode_into`) lands, then step 5 is a one-line switch.
4. The traceback plan's step 5 ("output strips") is replaced by this
   plan's step 4 plus step 5.
5. Step 6 is optional; step 7 is independent of 2-6, but its rmblastn
   part waits for the engineer's `rmblastn.rs`/`Libraries` work.
6. Step 8 comes last.

- **Preliminary-stage packed-kernel plan:** no interaction. Output never
  reads the 2-bit data with random substitutes; it reads ambiguity-correct
  codes through `decode_into`.
- **Layering:**
  - `output/` may use `traceback/` and `db/`.
  - `shape` and `render` live in `output/`.
  - Nothing in `traceback/` or `engine/` changes: `TbHsp` stays as it is.
- **Threads:** `fmt` already runs per list on the pool
  (`seq::sched::fill`), and a `Rendered` per job keeps it allocation-light.
  There is no shared state, so M9 efficiency is unaffected or better.

## 6. Risks

- **`-db_hard_mask` and identities:**
  - The traceback's `num_ident` sees masked bases as `B`.
  - Handled by the per-HSP overlap test (step 3) and gated by e2e `dbm/*`
    (ours and `-warts-and-all`).
  - Mistakes to avoid:
    - testing overlap on the searched range rather than the full-subject
      coordinates;
    - forgetting `apply_hard`'s quirks.
- **`-warts-and-all` source rule:**
  - BLAST takes the traceback's count unless qseq/sseq/positive/ppos/btop
    is requested.
  - Keep exactly today's condition. `cigar`/`cigar_eqx` and the RMBlast
    columns are not in BLAST's list. Today they do not switch the source
    (`need_seq` excludes them); keep that.
- **Lower-case and query hard masking** (`-lcase_masking`,
  `-soft_masking false`):
  - The traceback runs on the masked query, but identities use `nomask`,
    which equals the printed letters.
  - Covered by e2e `tab/*/hard/lcmix`. OUTPUT_CHECK asserts it per row.
- **`-query_loc`:** `lf`/`ql` offsets must be the same in shape, render
  and the walker. Covered by e2e `tab/*/loc/locmix` (including W2 qlen).
- **`-subject_loc`:** `so` offsets apply to the printed subject positions
  only; the renderer indexes the searched range. Covered by the e2e
  subject cases.
- **Ambiguities:**
  - `nident` counts equal IUPAC codes (R==R, N==N) as identities, both in
    the traceback and in the letters. The renderer must use true codes
    from the ambiguity runs, never the packed bytes alone (makeblastdb's
    random substitutes).
  - Gate: e2e `tab/*/iupac/bact`, e2e `amb_long`, `check_cli`.
- **Minus strand:**
  - The printed order is reversed and complemented.
  - `cigar`/`cigar_eqx` walk the subject forward.
  - qcovus maps through the context-order columns.
  - All are covered by the shape unit test against the reference `Row`,
    and by e2e `minus/trN` and the RM sets.
- **RMBlast float order:** keep `rmblast_stats` on printed-order bytes
  (steps 1 and 4). Step 6 must keep the order.
- **`-ungapped`:** a single SUB edit, `num_ident` from the re-evaluation.
  Covered by e2e `tab/*/ug/trN` and `dbm/*/ug`.
- **Greedy (megablast) traceback:** `num_ident` is set for all HSPs in
  `finish` (`extra_start = 0`). OUTPUT_CHECK on the megablast e2e cases.
- **Concurrency of edits:**
  - tabular.rs is being edited by the main engineer (statistics fix,
    possibly #9's cell writers).
  - The `rmblastn.rs` and `Libraries` changes affect step 7.
  - Plan against efe6eb3, and rebase each step.

## Appendix: selfdiff gate (proposed; not in the repo)

The columns stock BLAST does not have (`cigar`, `cigar_eqx`, RMBlast
columns under blastn) and the `-warts-and-all` variants of the rest are
gated old-vs-new.

Procedure:
- Copy the pre-change binaries once, e.g. `cp
  ~/rmfast-work/build/blast_rs-target/release/{blastn,rmblastn,callmany}
  ~/rmfast-work/build/output-baseline/`. `run_gates.py` rebuilds into
  `blast_rs-target`.
- Then compare `blastn` old vs new on the e2e fixtures with:
  - `-outfmt "6 <all 60 specifiers>"` (ALL40 + the 8 RMBlast columns +
    `positive ppos cigar cigar_eqx` + taxonomy);
  - for tasks blastn, megablast and dc-megablast;
  - with `-strand minus`, `-query_loc 101-2500`, `-ungapped`,
    `-db_hard_mask`/`-db_soft_mask`, `-soft_masking false -lcase_masking`,
    `-subject`/`-subject_loc`, and `-warts-and-all`.
- Plus `callmany` on the three RM sets (md5 of stdout).
- Also run every case with `BLAST_RS_OUTPUT_CHECK=1`.

Measurement scripts for re-running §2:
- `~/rmfast-work/plan-out-data/measure.sh <bindir> <tag>`;
- the prototype's patch is `~/rmfast-work/plan-out-data/proto.patch`
  (probes plus `BLAST_RS_PROTO`).
