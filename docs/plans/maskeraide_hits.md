# Typed rmblastn results for MaskerAide (`RmHit`): plan (2026-11-13)

Goal: `blast_rs::rmblastn` returns typed hit records to MaskerAide. These
replace the tabular text that blast-rs formats today and that MaskerAide
parses back (`ncbi::parse_tab`). MaskerAide's outputs (.cat, .out, .align,
.tbl, .masked) must stay byte-identical to stock RepeatMasker.

**Status (2026-11-13): the blast-rs side is done (phase 1).**
- Code: `src/repeatmasker/hits.rs` (`Dec2`, `RmAlignment`, `RmHits`, `write_tabular`) and `TabularWriter::hits_batch`, built from the same `output::render` coordinates, letters and statistics as the rows.
- Entry points: `rmblastn::call_hits`, `call_hits_in`, `call_hits_many` and `call_hits_each`, with one scheduler shared with the text calls.
- Gates on all 646 captured calls: G1 (`write_tabular` equals the captured output), the 18-column variant, and G2 (`btop()`, `query_segment()`, `len()`) all pass. Run them with `CALLCHECK=hits callcheck <run> 1 8`.
- Wall: alu `call_hits_many` 1.76–1.85 s against `call_many` 2.03–2.29 s (8 workers).
- The MaskerAide side (§6) is not started.

The original proposal follows.

Against:
- blast-rs: `develop` at b260474. The working tree also has uncommitted
  changes, including `output/tabular.rs` (the statistics-once-per-row step
  of [decode_free_output.md](decode_free_output.md)).
- MaskerAide (`~/rmfast-work/rs/rmpr`): `master` 998c733, which vendors
  blast-rs a8ed076 as a path dependency (`blast-rs/`, refreshed by
  `tools/update_blast_rs.sh`).
- MaskerAide `dev` 2d2f5b3: streaming M1–M4, BTOP alignments, no in-process
  blast-rs. See §6.

Companion plan: [decode_free_output.md](decode_free_output.md). Its step 4
renderer (`Rendered`) and step 6 (fused statistics) are the building blocks
here. This plan adds a second consumer of the same per-row computation.

## 0. Short version

- **How MaskerAide calls blast-rs today.** `master` calls
  `blast_rs::rmblastn::call(args, BLASTMAT, query, &BLAST_LIBS)` in process
  (`src/rmfast.rs` `inproc_call`, ~l.799). It gets the 20-column RM tabular
  bytes back and runs them through `ncbi::parse_tab`.
  - Every search goes this way: the stages, refinement, and the IS check.
    All set `alignments: true`.
  - `RMFAST_RMBLASTN=external` still runs an RMBlast binary and parses its
    stdout. That path must stay as the cross-check.
- **What MaskerAide reads (§2).** 16 of the 20 columns.
  - `transi` and `transv` are split but never read.
  - The `cpg_sites` column it reads is RMBlast's *transitions* count, because
    of RMBlast's column swap (verified on 2,000 captured rows, §2).
  - Seven fields are printed verbatim into the .cat: score, the three
    percentages, kdiv, cpg_kdiv and "cpg_sites". So each needs its exact
    text, or a number with a lossless formatting rule.
- **Where the alignment strings go (§3).** On `master`, rmblastn alignments
  live only in the driver, between `search()` and the .cat text writer
  (`output::cross_match_format`).
  - ProcessRepeats, `.align`, and cycles 5 and 7 read alignments that were
    re-parsed from that .cat text (`cat::parse_output`), so they are
    untouched by this change.
  - In the driver:
    - refinement needs only the ungapped query segment (option a);
    - excision splitting splices the strings (render there);
    - the .cat writer needs the rendered strings (option c).
- **Volume.** On the three captured RM runs:

  | run | rows | .cat records |
  |---|---|---|
  | alu_chr21_1M | 87,272 | 10,119 |
  | contigs_chr21_400x5k | 115,906 | 12,400 |
  | gator_slice | 63,670 | 8,270 |

  - qseq+sseq are 72–82% of the 29–49 MB of tabular text per run.
  - So roughly 9 in 10 rows never need letters: masklevel, contained and
    class filters drop them before `postProcessSearch`.
- **Proposal (§4).** `call_hits*` entry points take the same argv and return
  an `RmHits` value (all hits of one call).
  - Coordinates and counts are integers.
  - The five two-decimal values are a `Dec2` (hundredths, exact `%.2f` text,
    numerically equal to Perl's numify of that text).
  - Ids are `Arc<str>`, one per query and subject.
  - The alignment is a compact printed-order edit stream (`RmAlignment`,
    about 1 byte per mismatch or gap column) with renderers on demand.
  - The RMBlast statistics are computed by the same `rmblast_stats` over
    printed-order columns, so `cpg_kdiv`'s float sum order is unchanged.
- **Gates (§5).**
  - blast-rs: `RmHits::write_tabular` must equal `call`'s bytes, and the
    captured `.out.zst`, on every captured call of the three runs. The
    rendered alignment must also equal the `qseq`/`sseq` columns.
  - MaskerAide: `parse_tab(text)` and `from_rm_hits(hits)` must give equal
    `Hit`s, field for field. That is checked in-run by an env check, then
    end to end with `rmfast_compare.sh` and `prove_equal.sh`.

## 1. How MaskerAide calls blast-rs (verified by reading)

- `Cargo.toml`: `blast_rs = { path = "blast-rs" }`.
  - This is a copy of KGerhardt/blast-rs at a8ed076 (`blast-rs/BLAST_RS_COMMIT`).
  - It is refreshed by `tools/update_blast_rs.sh <checkout> [rev]`.
  - MaskerAide therefore gets the new API only after an `update_blast_rs.sh`
    to a blast-rs revision that has it.
- `src/rmfast.rs`:
  - `search()` (~l.701) builds `BlastParams` with `alignments: true` and
    `cores` (1 under `-pa > 1`), then `ncbi::cmdline`.
  - In process, it calls `inproc_call(&argv[1..], mdir, query)`, which calls
    `blast_rs::rmblastn::call` with the shared `static BLAST_LIBS: Libraries`.
    An `Err(e)` becomes status 1 with stderr `"BLAST query/options error: {e}"`.
  - On status 0 it calls `ncbi::parse_tab(w, &text, &Sv::st(matrix))`.
  - Otherwise it runs RepeatMasker's retry ladder (bandwidth → 14 → 1,
    minmatch + 1), then reports the error.
- Callers of `search()`:
  - `Stages::run_stage`: the stage searches, followed by `filter_contained`,
    `pre_mask_level_filter`, `mask_level_filter`, `filter_results`, then
    `pps`.
  - The refinement loop in `Stages::run` → `batch::refinement_output`.
  - The IS check in `run_batch` → `is::locate_is_elements`.
- The argv's `-outfmt` is always the 20-column list:
  `6 score perc_sub perc_query_gap perc_db_gap qseqid qstart qend qlen sstrand sseqid sstart send slen kdiv cpg_kdiv transi transv cpg_sites qseq sseq`.
  The 18-column variant exists in `ncbi::cmdline` (`alignments: false`), but
  no `master` caller uses it.

## 2. Every field MaskerAide reads from a row

`ncbi::parse_tab` (src/driver/ncbi.rs):
- It keeps lines that start with a digit, strips `\r`/`\n`, splits on tab,
  and drops trailing empty fields as Perl's `split` does.
- It keeps only rows with 18 or 20 fields.
- It stores each field into a `Hit` (src/model.rs; every field is a Perl
  scalar `Sv`).
- Then it stable-sorts by `qry_name` (string compare), then `qry_begin`
  (numeric).

`Sv::s(text)` is `Sv::Str(text, numify(text))`: the text is kept, and its
Perl numeric value is cached.

| col | name | → Hit field | kept as | read where / how |
|---|---|---|---|---|
| 0 | score | `score` | `Sv::s` text | numeric: `filters::mask_level_filter` (sort key), `filter_contained`, `filter_results` (many thresholds), `pre_mask_level_filter`, `is.rs` (`> 25`). **Text printed** in the .cat header by `output::cross_match_format`. |
| 1 | perc_sub | `perc_div` | `Sv::s` text | numeric: `filter_results` (`diverge = 100·div/(100−ins)`), `pps::post_process_search`, which **replaces** it with `fmt_f(adj,2)` (`%.2f` of the numified text). **Text printed verbatim** for refinement hits: `batch::refinement_output` → `cross_match_format` without pps. |
| 2 | perc_query_gap | `perc_del` | `Sv::s` text | numeric: `filter_results` (gaps). **Text printed** in every .cat header. |
| 3 | perc_db_gap | `perc_ins` | `Sv::s` text | numeric: `filter_results`, pps (`adj`). **Text printed** in every .cat header. |
| 4 | qseqid | `qry_name` | `Sv::s` text | string compare (sort, filters, masklevel domains); FastaDB lookup in pps (`set_substr`); excision map key; `ref(\d+)` index in refinement; IS report; `first_token` printed. |
| 5 | qstart | `qry_begin` | `Sv::s` text | numeric everywhere; **text printed** in the IS report (`report_lines`) before any rewrite. pps/filters/IS replace it with `arith()` values (`Sv::Int`/`Num`). |
| 6 | qend | `qry_end` | `Sv::s` text | as qstart; also `qry_left` = numify(qlen) − numify(qend). |
| 7 | qlen | — | numify only | only to compute `qry_left = Sv::Num(qlen − qend)`, printed `(n)` via Perl `%.15g`. |
| 8 | sstrand | `sbj_orient` | compared | `== "minus"` → `"C"` and swap sstart/send; plus → `""`. |
| 9 | sseqid | `sbj_name` | `Sv::s` text | `#` splitting (hit/class names), prefix and regex tests in filters, the refineable set lookup (pps), the refinement hash class, `first_token` printed. |
| 10, 11 | sstart, send | `sbj_begin`, `sbj_end` | `Sv::s` text, swapped on minus | numeric in filters; **text printed** (.cat header and the first alignment row's start). |
| 12 | slen | — | numify only | `sbj_left = Sv::Num(slen − numify(sbj_end))`, where `sbj_end` is the larger coordinate. |
| 13 | kdiv | `perc_raw_kimura_div` | `Sv::s` text | **text printed only**: "CpG sites = …, Kimura (unadjusted) = …". |
| 14 | cpg_kdiv | `perc_kimura_div` | `Sv::s` text | **text printed only**: "Kimura (with divCpGMod) = …". |
| 15 | transi | — | **never read** | split, ignored. |
| 16 | transv | — | **never read** | split, ignored. |
| 17 | cpg_sites | `cpg_sites` | `Sv::s` text | **text printed only**: "CpG sites = N". The value is RMBlast's transition count (see below). |
| 18, 19 | qseq, sseq | `query_seq`, `subj_seq` | `Sv::s` text | §3. |
| — | (caller) | `matrix_name` | `Sv::st(matrix)` | printed "Matrix = …". |

**Column swap (verified).** blast-rs's tabular writer reproduces RMBlast's
argument-order swap (tabular.rs, `Col::Transi => stats().3` etc.).
The printed columns are:
- `transi` = transversions;
- `transv` = CpG sites;
- `cpg_sites` = transitions.

I recomputed transitions, transversions and CpG sites from qseq/sseq for the
first 2,000 rows of the largest alu_chr21_1M call. All 2,000 match
`(f15, f16, f17) == (transversions, CpG sites, transitions)`.
- So MaskerAide's `cpg_sites`, and the .cat's "CpG sites = N", is the
  transition count.
- `RmHit` names the counts by their true meaning, and documents which one
  MaskerAide must use.

**Numeric semantics.**
- Every numeric read goes through `Sv::num()`, i.e. `perl::numify(text)`.
  That is Perl's leading-numeric-prefix rule, then Rust `parse::<f64>`,
  which is correctly rounded.
- No field is parsed as a Rust integer.
- Fields printed into the .cat are printed from the stored text (`cs()`),
  so their exact text is the contract.
- After pps, `perc_div`, `qry_begin`, `qry_end`, `qry_left`, `sbj_*` and `id`
  are rewritten; only the remaining original text survives.
- Downstream of the .cat, ProcessRepeats re-parses everything from that text
  (`cat::parse_output`), so it never sees an rmblastn row directly.

Text facts that a typed form must reproduce (from `tabular.rs`):
- score, qstart, qend, qlen, sstart, send, slen and the counts are Rust
  integer `to_string`.
- perc_* are `format!("{:.2}", f32_value as f64)`.
- kdiv and cpg_kdiv are `format!("{:.2}", f64)`; the no-unambiguous-column
  default is `100.00`.
- qlen is the `Qlen` column (`lf_cov`): the record length, since RM never
  uses `-query_loc`.

## 3. Every use of the alignment strings

Legend for the last column:
- **(a)**: coordinates plus the query sequence are enough.
- **(b)**: an encoded alignment plus the query and subject letters is enough
  (a column walk, no strings).
- **(c)**: needs rendered strings at that point.

### 3.1 Driver, on rmblastn hits: the only consumers this change affects on `master`

| where | what it does with qseq/sseq | serve by |
|---|---|---|
| `filters::*`, `is::locate_is_elements` | nothing | — (letters never needed: about 90% of rows end here) |
| `pps::add_to_refinement` (pps.rs ~l.373) | errors if the query string is empty. Takes the **query with `-` removed**, then removes `x/X/n/N` at excision-boundary offsets. | **(a)** It is exactly the plus-strand query residues `[qstart-1, qend)` as blast-rs normalizes them: uppercase IUPAC, U→T, anything else (the `x` sentinels) → `N`. Using blast-rs's residues avoids re-implementing that rule. MaskerAide's batch `SeqDb` must **not** be used: pps has already masked it with X/`x` at that point in the loop. |
| `pps::create_sub_elements` (from `fragment_annotations`, pps.rs ~l.215) | walks query columns counting non-gap letters; **splices** both strings at a column index into each sub-element; skips `num_x` columns; counts subject non-gap letters; tests the subject letter at the clip column for `-`. | (b) is possible (a column walk with slicing), but the slices are written to the .cat right after. **Render here, then splice strings** (dev does this via `World::set_alignment`). |
| `output::cross_match_format` (output.rs ~l.121), for pps outfiles and `batch::refinement_output` | prints 50-column blocks of both strings with a mutation line (`i`/`v`/`-`/`?`), and computes the crossmatch "Transitions / transversions" and "Gap_init rate / avg. gap size" lines from the strings. | **(c)** These are the .cat bytes. A streaming renderer could avoid a full `String`, but the letters are needed. |
| `batch::assemble_cat` | re-parses the batch's .tmp texts (`cat::parse_output`), sorts, re-prints | strings come from the text. Unaffected. |
| `batch::adjust_fragment_positions` | the same, on the batch .cat | unaffected. |
| `driver::check` (`canon_hit`, `--driver-check`) | SHA-1 of the strings | test harness: render. |

### 3.2 Downstream of the .cat on `master`: reads re-parsed strings, unaffected

| where | use | serve by (if the .cat hand-off were removed, as dev does) |
|---|---|---|
| `cat::parse_output` / `parse_cat_reader` | builds strings from alignment rows; reverse-complements for `C` query rows; `-source` mode clears them on the parent (`setAlignData(undef)`) | — |
| `c5::replace_rm_fragment_chain_with_refinement` | column walk on the refinement alignment (`is_gap`), **splices** substrings into derived hits | (b) for the walk; the derived hits need rendered or sliced alignments |
| `c7` Alu rescoring → `matrix::rescore_score(q, s, …)` | full-string pairwise rescoring | (b): a column iterator is enough |
| `.align`: `output::print_source_alignments` → `cross_match_format` | rendered output | (c) |
| `canon.rs` | digests (debug) | render |
| TRF (`driver/trf.rs`) | TRF alignments, not rmblastn | n/a |

**Edits and splices:** `create_sub_elements` (driver), `c5` (ProcessRepeats),
and `-source` clearing (parse). At each of these a rendered or sliced form
is needed anyway.

## 4. Proposed blast-rs API

### 4.1 Types (`src/repeatmasker/hits.rs`, re-exported from `rmblastn`)

```rust
/// One rmblastn call's hits, in tabular row order (query record order, then
/// hit-list order, then HSP order: the order `call`'s text has).
pub struct RmHits {
    pub queries: Vec<RmQuery>,
    pub subjects: Vec<RmSubject>,   // the subjects that have hits, first-seen order
    pub hits: Vec<RmHit>,
}

pub struct RmQuery {
    pub id: Arc<str>,        // the `qseqid` text, exactly as printed
    pub len: u32,            // the `qlen` column (searched length; W2 rule as tabular)
    residues: Arc<[u8]>,     // blast-rs's normalized residues (uppercase IUPAC, U→T, else N)
}

pub struct RmSubject {
    pub oid: u32,
    pub id: Arc<str>,        // the `sseqid` text (shared per OID; decode_free step 7)
    pub len: u32,            // `slen`
}

pub struct RmHit {
    pub query: u32,          // index into `queries`
    pub subject: u32,        // index into `subjects`
    pub score: i32,
    pub qstart: u32,         // 1-based, plus strand, qstart <= qend (the columns)
    pub qend: u32,
    pub minus: bool,         // `sstrand` == "minus"
    pub sstart: u32,         // as printed: sstart > send on the minus strand
    pub send: u32,
    pub perc_sub: Dec2,
    pub perc_query_gap: Dec2,
    pub perc_db_gap: Dec2,
    pub kdiv: Dec2,
    pub cpg_kdiv: Dec2,
    /// True meanings. The printed columns are swapped (RMBlast):
    /// `transi` = transversions, `transv` = cpg_sites, `cpg_sites` = transitions.
    pub transitions: u32,
    pub transversions: u32,
    pub cpg_sites: u32,
    /// None when the argv's -outfmt asks for no qseq/sseq/btop (MaskerAide's
    /// 18-column list), so the caller's existing switch carries over.
    pub aln: Option<RmAlignment>,
}
```

### 4.2 `Dec2`: two-decimal values without strings

```rust
/// A non-negative value as `%.2f` prints it, held as hundredths.
#[derive(Clone, Copy, PartialEq, Eq, PartialOrd, Ord, Debug)]
pub struct Dec2(pub u32);
impl Dec2 {
    /// Exactly the digits `format!("{:.2}", x)` prints (implemented by
    /// formatting into a stack buffer and reading the digits back, never by
    /// `(x*100).round()`, which double-rounds at ties).
    pub fn from_f64(x: f64) -> Dec2;
    /// == Perl numify of the text: n/100 is a correctly rounded division of
    /// two exact integers, i.e. the double nearest the decimal, which is what
    /// `str::parse::<f64>` (MaskerAide's numify) returns for that text.
    pub fn value(self) -> f64 { self.0 as f64 / 100.0 }
}
impl Display for Dec2 { /* "{}.{:02}", n/100, n%100 */ }
```

- The values are always finite and ≥ 0. qlen and dlen are > 0 for any HSP,
  and kdiv defaults to 100.00.
- `from_f64` asserts this in debug builds. The gate covers release.

### 4.3 `RmAlignment`: encoded, self-contained, rendered on demand

```rust
pub struct RmAlignment {
    query: Arc<[u8]>,     // the record's normalized residues (shared, no copy)
    q0: u32,              // qstart - 1
    ops: Box<[u8]>,       // printed-order column stream (below)
}
```

**Op stream.** One byte per op, in printed order (the query on its plus
strand; a minus-strand HSP already reversed, with its subject complemented):
- `00nnnnnn`: a run of n+1 identical columns. The letters are the query's.
- `01cccc..`: a mismatch column. The subject letter is BLASTNA code `cccc`;
  the query letter is the next residue.
- `10cccc..`: a query-gap column (`-` over the subject letter `cccc`).
- `11nnnnnn`: a run of n+1 subject-gap columns. The query letters are the
  next residues.

Runs longer than 64 repeat the byte. Size: about (mismatch + gap columns +
length/64) bytes. A 300 bp Alu at 15% divergence is about 55 B, against
600 B of qseq+sseq and about 200 B of BTOP text. dev's measurements put BTOP
text at 31–39% of the strings.

```rust
impl RmAlignment {
    pub fn columns(&self) -> impl Iterator<Item = (u8, u8)> + '_; // (q, s) letters, printed order
    pub fn render_into(&self, q: &mut Vec<u8>, s: &mut Vec<u8>);  // == qseq/sseq columns
    pub fn render(&self) -> (String, String);
    pub fn query_segment(&self) -> &[u8];                         // ungapped query, (a)
    pub fn len(&self) -> usize;                                    // alignment columns
    pub fn btop(&self, out: &mut Vec<u8>);                         // == the `btop` column
}
```

Why it is self-contained:
- The renderer needs no `Target` and no library FASTA. dev's `AlnRef` loads
  each library's FASTA into a process registry; this does not.
- The only shared state is the query record's residues, which blast-rs
  already holds. Moving them into an `Arc` at the end of the call costs no
  copy.
- Subject letters are stored only where they differ from the query's, or
  sit over a query gap.

### 4.4 Building a hit, and the statistics without rendering

The hits sink sits where `TabularWriter::batch`'s `fmt` is today. Per the
one-engine rule, the per-row computation becomes one function used by both
sinks:
- the coordinate transform: `qs/qe/ss/se`, `lf_cov`, `minus`;
- the ids;
- `rmblast_stats`.

**Phase 1 (identity by construction).**
- Render each HSP into reused buffers (decode_free step 4's `Rendered`).
- Call the unchanged `rmblast_stats(&qa, &sa)`.
- Encode `ops` from `qa/sa` in one pass.
- The transient letters are about 2 B per column of the longest HSP in a
  job, and no strings are kept.

**Phase 2 (no rendering; = decode_free step 6).**
- Build `ops` straight from the traceback edit script plus the subject codes
  of `[s_off, s_end)`. Subject codes are needed to tell `=` from `X` in SUB
  runs; `Target::decode_into` provides them.
- For a minus-strand HSP, walk the edit script backwards, complementing the
  codes, so the ops come out in printed order.
- Turn `rmblast_stats` into `rmblast_stats_cols(impl Iterator<Item=(u8,u8)>)`.
  - The tabular path passes `qa.iter().zip(sa)`; the hits path passes
    `aln.columns()`.
  - Both feed the same `(anc, der)` sequence in printed order. So
    `cpg_kdiv`'s float accumulator (+1.0, −1.0, −0.9 terms; rmblast.rs ~60–66)
    sees the same operations in the same order, and the `%.2f` cannot drift.
- The caveat from decode_free §3(c) applies unchanged: the statistics must
  never be computed in traceback order.

When `aln` is `None` (an 18-column argv), phase 2 still walks the columns to
produce the statistics; it just does not keep `ops`.

### 4.5 Entry points

```rust
pub fn call_hits(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries)
    -> Result<RmHits, String>;
pub fn call_hits_in(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries,
                    pool: &rayon::ThreadPool) -> Result<RmHits, String>;
pub fn call_hits_many(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool)
    -> Vec<Result<RmHits, String>>;
pub fn call_hits_each(calls: &[Call], libs: &Libraries, pool: &rayon::ThreadPool,
                      done: impl Fn(usize, Result<RmHits, String>) + Sync);
impl RmHits {
    /// The exact bytes `call` prints for these hits under `cols`: the gate,
    /// and a fallback for callers that want text.
    pub fn write_tabular(&self, cols: &[Col], out: &mut Vec<u8>);
}
```

Internals:
- `call_with` gains an output sink: `enum Sink<'a> { Tabular(&'a mut Vec<u8>), Hits(&'a mut HitsBuilder) }`.
- `call_each`'s scheduler becomes generic over the result type, so
  scheduling, longest-first order and helping stay one implementation. The
  existing `call*` functions are the `Tabular` instance.

Argument handling (same verdicts as `call`):
- The argv is resolved by the same `frontend::resolve_program(Rmblastn, ..)`,
  so option errors, and with them MaskerAide's retry ladder, are identical.
- `-outfmt` must still be valid. Its kind and column list choose only
  whether `aln` is kept.
- `-out` is refused, because the results are returned, not written.

## 5. Identity gates (blast-rs)

- **G1, hits ≡ text.** Extend `src/bin/callcheck.rs` with a fifth mode,
  `hits`. For every captured call of `alu_chr21_1M`, `contigs_chr21_400x5k`
  and `gator_slice` (646 calls; `.meta`, `blobs/<sha1>`, `.out.zst` under
  `~/rmfast-work/runs/<run>/oracle/engine/rmblastn/`):
  - `call_hits(args)` → `write_tabular(cols of args)` must equal the
    captured `.out.zst` byte for byte.
  - `write_tabular` renders from `ops`, never from kept strings, so it tests
    the encoding round trip, every `Dec2`, the id sharing and the row order.
  - Also run every call with `qseq sseq` removed from `-outfmt` (the 18-column
    list) against the 20-column output with the last two fields cut.
  - Run this alongside `tests/oracle/check_cli.sh` on the same three runs:
    `run_gates.py full` already runs `check_cli` there.
- **G2, column iterator ≡ rendered.** For every hit in G1:
  - `aln.columns()` must equal `zip(qseq, sseq)`;
  - `query_segment()` must equal qseq without `-`;
  - `btop()` must equal the `btop` column of the same call (`-outfmt` with
    `btop` appended, run through `call`).
  - The `btop` check is what keeps dev's stream format working (§6).
- **G3, phase 2 only.** `rmblast_stats_cols(aln.columns())` must equal
  `rmblast_stats(&qa, &sa)` exactly, by f64 bit pattern before formatting,
  on the three runs. Add the e2e `tab/*/minus/trN` and `tab/*/iupac/bact`
  cases with the 8 RMBlast columns (decode_free's selfdiff).
- **Unit tests:**
  - `Dec2::from_f64` vs `format!("{:.2}")` on random values, plus the ties
    x.xx5 that are exactly representable;
  - `value()` vs `str::parse` of `to_string()`;
  - op-stream edge cases: runs of 64 and 65; a gap at the first or last
    column; all-gap runs.

## 6. MaskerAide-side changes, and their gates

### 6.1 On `master` (in-process blast-rs; the .cat text is the hand-off)

The change stays inside the driver. Everything after the .cat text is
untouched.

1. **`tools/update_blast_rs.sh`** to a blast-rs revision with G1–G2 passing.
2. **`src/model.rs`.** Add `aln: Option<Arc<blast_rs::rmblastn::RmAlignment>>`
   to `Hit` and copy it in `set_from`/`clone_hit`. Add dev's accessors
   `World::alignment(id)` (stored strings, else rendered) and
   `World::set_alignment(id, q, s)` (stores text, drops `aln`). Port these
   verbatim from `dev:src/model.rs`.
3. **`src/driver/ncbi.rs`.** Add `from_rm_hits(w, &RmHits, matrix) -> Vec<Hid>`,
   mirroring `parse_tab` value for value:
   - `score`, `qry_begin`, `qry_end`, `sbj_begin`/`sbj_end` (swapped on
     minus), the three percentages, kdiv, cpg_kdiv and `cpg_sites :=
     transitions`: each `Sv::st(text)`.
   - `qry_left = Sv::Num(qlen − qend)` and `sbj_left = Sv::Num(slen − max(sstart, send))`.
   - `sbj_orient = Sv::s("C" | "")`; names `Sv::s(id)`.
   - `query_seq`/`subj_seq` empty, `aln = Some(..)`.
   - Then the same stable sort.
   - Building the same `Sv` kinds from typed values makes phase 1 identical
     by construction. A denser `Hit` (`Sv::Int`, `Dec2`) is a later, separate
     step: `Sv` equality and `canon()` distinguish kinds.
4. **`src/rmfast.rs`.**
   - `inproc_call` → `inproc_hits` calling `call_hits`. `Err` keeps today's
     status-1 path and message.
   - `search()` takes `from_rm_hits` when `g.eng.inproc`, and `parse_tab`
     otherwise. `RMFAST_TRACE` is unchanged.
5. **Alignment readers on driver hits** go through `World::alignment`:
   - `pps::create_sub_elements`: render, splice, `set_alignment`; as dev.
   - `pps::add_to_refinement`: `aln.query_segment()` (a), else the stored
     string with `-` removed.
   - `output::cross_match_format`: `w.alignment(h)` in place of
     `o.query_seq/subj_seq`.
   - `driver::check` digests: `w.alignment(h)`.
   - No other `master` code reads rmblastn alignments: `refinement_output`
     and the pps outfile both end in `cross_match_format`, and
     `assemble_cat` re-parses text.
6. **Optional:** `call_hits_each` for many calls at once. Not needed: the
   batch pool already runs one search per worker.

Gates, in order:
- **In-run differential check.** `RMFAST_HITS_CHECK=1`, after dev's
  `RMFAST_M4_CHECK` pattern: for every in-process search, also run `call`,
  then `parse_tab`. Assert:
  - the same hit count and order;
  - `canon_hit` equal for every hit, with `querySeq`/`subjSeq` digests taken
    through `World::alignment`;
  - every `Sv` kind equal.

  Run it on `alu_chr21_1M` (refinement: rows with `ref0` queries),
  `contigs_chr21_400x5k`, `gator_slice` (EDTA `-lib`), `A_chr21_2M` and
  `is_test` (IS path).
- **Driver checks.** `oracle/driver_check.py <run>`: the rmblastn jobs keep
  checking `parse_tab` on captured text against the Perl `search_exit`
  capture. Add a job kind `rmblastn_hits` that feeds the call's query blob
  and argv to `call_hits` → `from_rm_hits` → `canon_hit`, against the same
  capture.
- **End to end.** `oracle/rmfast_compare.sh <runs>` byte-compares
  .cat/.out/.align/.tbl/.masked with `runs/<run>/guard/`. Use runs with
  `-a` in their `rm_opts` (check each manifest), a cut-stage species
  run (excision splitting), `is_test`/`is_clip`, and the EDTA option set
  (`oracle/edta_opts_check.sh`). Then `tools/prove_equal.sh` against stock
  on the gator slice.
- **Cross-check.** The same runs with `RMFAST_RMBLASTN=external` (an RMBlast
  binary) must stay identical.

### 6.2 On `dev` (M1–M4 streaming), once it is rebased onto in-process blast-rs

dev already has the abstraction this needs:
- `World::alignment` with on-demand materialization;
- an `AlnRef { lib, subj, sstart, send, btop }`, materialized from BTOP and
  the library FASTA held in a process registry (`src/aln.rs`). It was
  verified on 2,890,004 captured hits;
- a text stream line `BTOP lib subj sstart send btop` between batches and
  ProcessRepeats.

With `RmHit`:
- Inside a batch, `Hit.aln` is the `RmAlignment` (no library registry needed
  for driver-side reads).
- At the stream boundary, the record is written with `aln.btop()`, which G2
  proves equal to the `btop` column, plus the subject reference.
  ProcessRepeats keeps materializing from dev's library registry. So the
  stream format and dev's verification carry over unchanged.
- Dropping the registry altogether would need the stream to carry subject
  letters. The `RmAlignment` op stream does, but its renderer needs the
  query residues. Writing `query_segment()` into the stream costs about as
  much as BTOP saves. That is an open measurement, not part of this plan.
- dev's M2 rule (no qseq/sseq when no consumer runs) maps to the 18-column
  argv, i.e. `aln: None`.

Gates: dev's own (`RMFAST_M4_CHECK=1`, `tools/mode_matrix.sh`, default ≡
`-legacy` via `prove_equal.sh` on the 12 option sets in
`docs/streaming-design.md`), plus `RMFAST_HITS_CHECK=1` as in §6.1.

## 7. What to expect

**Measured here.** Row counts and alignment bytes per run (§0). These are
counts of rows and `.cat` records, so "about 9 in 10 rows never need
letters" is approximate: the .cat also holds refinement and sub-element
records.

**Measured elsewhere.**
- decode_free_output.md: blast-rs output costs 0.69 / 1.16 / 1.18 s per call
  set (alu / contigs / gator), and 0.26 / 0.53 / 0.53 s with its renderer.
  Most of the rest is letters and strings, which the hits path drops for
  filtered rows.
- MaskerAide dev, on 38 Mb with external rmblastn: removing qseq/sseq cut
  rmfast's own CPU from 16.2 to 10.2 s (M2), and BTOP took 19.7 to 17.1 s
  (M3). So MaskerAide-side parse and string handling is a real cost, but it
  is small next to the search (rmblastn about 92% of CPU on the whole-gator
  run).

**Not measured.** MaskerAide's `parse_tab` cost on `master` in process. To
measure, time `search()` around `parse_tab` with `driver::usage` stages
before and after. Do that before claiming a number.

## 8. Risks and open points

- **The `cpg_sites` meaning swap.** `from_rm_hits` must map `cpg_sites :=
  transitions`. G1 cannot catch a MaskerAide-side mistake; the
  `RMFAST_HITS_CHECK` and end-to-end .cat comparisons can.
- **Sv kinds.** Phase 1 builds `Sv::Str` exactly as `parse_tab` does.
  Switching to `Sv::Int`/`Dec2`-backed values changes `PartialEq`/`canon()`
  and needs its own audit.
- **Query normalization for (a).** Use blast-rs's residues, never
  MaskerAide's batch `SeqDb`: it is masked in place during pps, and its case
  and `x` differ from the printed letters.
- **qseqid/sseqid text.** These are always taken from blast-rs (QueryIds,
  SubjectInfo), never re-derived by MaskerAide from its own headers. BLAST's
  id rules are blast-rs's to keep.
- **Retry ladder and errors.** `call_hits` must fail exactly where `call`
  does (same resolver). G1 includes any captured calls with non-zero status.
- **Coordination.** The statistics refactor and `Rendered` belong to the
  decode_free plan (steps 1, 4, 6). This plan should land after its step 4,
  or share its renderer from the start, not grow a second one.

## 9. Verified vs assumed

**Verified by reading the code:**
- §1, the whole call path on MaskerAide `master` and `dev`;
- every field use in §2, from `parse_tab` through filters, pps, IS,
  refinement, `cross_match_format` and `assemble_cat`;
- the alignment consumers in §3 (grep of `query_seq|subj_seq` over all of
  `src/`, then each site read);
- blast-rs `rmblastn.rs`, `tabular.rs` (`Row::new`, `fmt`, the column
  formats and the swap) and `rmblast.rs`;
- dev's `aln.rs`, `model.rs`, `ncbi.rs`, `pps.rs` diffs and
  `docs/streaming-design.md`.

**Verified by running (read-only, `nice -n 10`, data on ext4):**
- the column swap on 2,000 captured rows;
- the row, byte and .cat-record counts in §0.

**Assumed (to be confirmed by the gates):**
- the `Dec2` numify equality argument (sound by IEEE correct rounding; G1
  plus `RMFAST_HITS_CHECK` confirm it);
- the op-stream size estimate;
- that no MaskerAide code outside the sites listed reads rmblastn
  alignments (a grep-based audit);
- the cost figures quoted from other documents.
