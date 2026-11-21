# Alignment-bearing output: the `bb` tabular preset and on-demand pairwise (plan, 2026-11-21)

Status: steps 1-3 implemented (2026-11-21, see "Progress"); 4-5 open. User, 2026-11-21: "Mark these as a plan, we'll hit it later", then "work on incorporating the changes".
The BuckeyeBlast brief already claims both items ("defaults to the tabular output format …
supports visually inspectable alignments on demand"), so this plan makes that claim true.

Sources:
- a design study by an agent (2026-11-21, reading a9e8a24 plus the output branch; summarised below);
- docs/plans/output_spill.md (the final text pass, `-stream`, the session store).

## Goal
Any alignment view (CIGAR, PAF, SAM, qseq/sseq, `-outfmt 0` pairwise) can be produced after the
run, without searching again, from either:
- the results store (always written), or
- a plain tabular file in the new preset,

plus the query FASTA (and the database, for subject deflines in pairwise output).

## 1. Output preset `-outfmt bb`
- `bb` ≡ `-outfmt "6 std qlen slen score btop"`. The name is a placeholder until the project name settles.
- **It is a named preset, not a new number.** NCBI's codes run 0–21 (`eEndValue` 22,
  src/cli/frontend.rs, the range check in the outfmt parser), so a new number could collide with a
  future NCBI release. Optional numeric alias: something far outside the range (e.g. 100).
- **The first 12 columns are exactly `std`,** so every outfmt 6 parser reads the file unchanged.
- **What the extras buy:**

| target | from |
|---|---|
| CIGAR / cigar_eqx | `btop` + coordinates |
| PAF | `qlen`, `slen`; strand from `sstart` > `send`; nident from `btop`; `length`; MAPQ 255 |
| SAM | CIGAR with hard clips (`qlen`), NM (`btop`), AS:i (`score`), primary = rank 1 per query; QUAL `*` |
| qseq / sseq | `btop` + the query FASTA (identical columns: equal letters; mismatches and gaps carry both letters) |
| pairwise Identities, Positives, Gaps | derivable from `btop` |
| pairwise "Score = X bits (Y)" | `score` + `bitscore` |

- **Left out on purpose:**
  - `stitle`: long and repeated per row; the renderer reads deflines from the db (the store keeps `subject_oid`).
  - Query deflines: no tabular column exists; they come from the query FASTA or the `queries` table.
- **Cost:** `btop` ~2 B per mismatch + match-run digits + 2 B per gap column. Measured: 400 HiFi reads vs gator, 509 B/HSP raw, ~201 B/HSP zstd (~80% of the store); blastn-short ~3 B/HSP. The store already writes `btop` by default (src/output/store/schema.rs, core columns), so the preset changes only the text.

## 2. Reconstruction in `blastres`
- `blastres view <store|bb.tsv> -outfmt "6 … qseq sseq" [--query q.fa]`; `-outfmt sam|paf` (SAM SEQ filled when `--query` is given).
- Stream the query FASTA in step with the rows: rows come in query order, or through the order index. Memory is one query record plus one row; no index needed.
- **Read the query through blast-rs's own reader** and the letter mapping (src/output/tabular.rs), not raw text, or characters like U/X/digits differ.
- Check `btop`'s mismatch letters against the supplied sequence: this catches a wrong or edited query file for free.

## 3. Pairwise `-outfmt 0` on demand
- **Reverses "Pairwise -outfmt 0–4 is not targeted"** (docs/decisions.md, "Completion scope and organisation"). Update that row when this starts.
- Primary route: `blastres view -outfmt 0 [--db D] [--query Q]` from the store. Optionally also at run time, rendered from the store in the final pass like the default text.
- **Needs:**
  - a port of NCBI's pairwise formatting (`CDisplaySeqalign`, `CShowBlastDefline`): line wrapping, headers, defline display rules. This is the bulk of the work.
  - subject deflines, db title and date, read from the db by `subject_oid`;
  - per-query Lambda/K/H and effective search space, recomputed from the stored options;
  - queries with no hits ("No hits found"), from the query file or `-query-table`;
  - **query mask intervals** for lowercase display: a `mask` column on the `queries` table, `list<struct<u32 from, u32 to>>`, 8 B per interval, written only with `-query-table`, nothing allocated otherwise.
- **Check against stock before committing to identical output:**
  - which masks stock `-outfmt 0` shows (query lowercase; subject masks under `-db_soft_mask`);
  - stock rejects `-max_target_seqs` with formats 0–4, so those runs have no stock counterpart.

## 4. Footer: locating the inputs later
- **Add the canonical absolute query and db paths plus size and mtime** to the run metadata (src/output/store/mod.rs). A few hundred bytes per run, always written.
- Today the query path is stored as typed (e.g. `../tbcache/h400.fa`) without the working directory, and there is no fingerprint.

## Rejected
- **Re-running traceback instead of storing `btop`.** Not reproducible from coordinates: where scores tie, gap placement depends on the gapped start point (`q_gs`/`s_gs`, not stored) and the subject trimming (src/traceback/align_ex.rs). A banded re-alignment finds the same score but can place the gaps differently. Files written with `-btop` (btop explicitly dropped) cannot be reconstructed; refuse rather than re-align.

## Order
1. Footer paths and fingerprint (small).
2. The `bb` preset.
3. `blastres` qseq/sseq/SAM SEQ reconstruction.
4. Queries-table masks.
5. Pairwise port, gated against stock `-outfmt 0`.

Merge the output branch (feat/output-final-pass) first.

## Progress
- **2026-11-21, steps 1-3:**
  - **Footer:** `cwd`, `query.file` and `database.files` / `database.file`, each `{abs, size, mtime}` (`output::store::file_id`).
  - **`-outfmt bb`:** in `parse_outfmt`; `blastres view -outfmt bb` too.
  - **`blastres view`:**
    - `-query FASTA` (`results::view_with`, `ViewOptions`): qseq/sseq the file does not store are rebuilt from btop + query records. The records are read by the search's own reader (`rmblastn`: RMBlast's), with letters through the blastna encoding as the text writer prints them (U → T; X dropped as NCBI's reader drops it).
    - Without `-query`, the recorded query file is used only if its size and mtime still match; otherwise it errors.
    - btop's query letters are checked against the file.
    - SAM gets SEQ the same way, matched by query id within one run, and is omitted silently when no unchanged query file is available.
  - **Gate:** `tests/gates/store.sh` checks rebuilt qseq/sseq == the search's text, bb == its column list, and SAM == `alnconvert --query-fasta`: 313 identical, 0 differ. Also checked locally on lowercase/IUPAC/U/X queries (blastn, 1746 rows) and on the wrong/changed/missing query file errors.
