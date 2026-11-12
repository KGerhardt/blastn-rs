# Structural reorganisation: move-by-move plan

Planning only, written 2026-11-12 against `develop` @ 11ec92c. The target and
reasons are in docs/history/architecture_audit.md §3–4 and docs/decisions.md
("Completion scope and organisation"). This file gives the moves.

**Precondition: M8 is finished**, called `M8END` below. M8 deletes `search.rs`,
`LibIndex`, `NuclDb` and `ContextWords`, together with whatever only they use,
and folds `perf.rs` into the engine as a mode. Every line range below is at
11ec92c. M8 rewrites `engine.rs` and parts of `ungapped.rs`, `seed.rs`,
`gapped.rs` and `traceback.rs`, so the ranges will shift. Item names are the
anchors. At M8END, regenerate the ranges with:

```
git show M8END:<file> | grep -nE '^(pub(\([a-z]+\))? )?(fn|struct|enum|impl|mod|trait|type|const|static|macro_rules)|^impl|^#\[cfg\(test'
```

## 0. Mechanics (apply to every commit)

**Move with alias, then sweep paths.**
- Each move commit has three parts:
  - `git mv`;
  - update the `mod` lines;
  - leave a `#[doc(hidden)] pub use <new> as <old>;` at the old path, in `lib.rs` or the old parent `mod.rs`.
- Because of the alias, no caller changes in a move commit. Callers include bins, `tests/*.rs` and code inside the crate.
- In a file split, the new `mod.rs` does `pub use part::*;`, so `crate::gapped::X` keeps resolving.
- Items that were private but are now used across the split parts become `pub(crate)`. That visibility change is the only edit allowed inside a split commit.
- Path-sweep commits (§3, phase S) rewrite the `use` paths with a sed table and drop the aliases.
- Two aliases are permanent: `blast_rs::rmblastn` and `blast_rs::makeblastdb` (the public API).

**Public API pin.** Commit C0 adds `tests/api.rs`, a compile-only test that names:
- `blast_rs::rmblastn::{call, Libraries, version}`;
- `blast_rs::makeblastdb::{run, BuildTime}` and `BuildTime::now`.

Every commit after that must keep it compiling. Use auto-discovered test targets only, not explicit `[[test]]` entries: MaskerAide's `update_blast_rs.sh` doesn't copy `tests/`.

**Builds.** All builds run as `nice -n 10 cargo … -j 4`. Gates read the bins from `~/rmfast-work/build/blast_rs-target/release` (and `-target-fx` for `mask_gate`). Once C1 lands, the gate build is `--features devtools`. The user build stays plain `cargo build --release` (MaskerAide's configuration).

### Gate tiers

All times are estimates. A0 measures them, and the plan should be updated with the real numbers.

| Tier | Contents | Est. time | When |
|---|---|---|---|
| T0 | `cargo build --release` (lib + user bins = consumer config); `cargo build --release --features devtools --all-targets`; `cargo test --lib --features devtools` | 2–4 min | every commit |
| T0+k | T0 + `cargo test --release --test gapped_random --test xdrop_simd_random` | +1–2 min | commits touching `extend/`, `traceback/`, `query/layout` |
| T1 smoke | `run_gates.py quick`: e2e `--sample 20`, seed_scan `--sample 10`, `check_cli alu_chr21_1M` (216 calls, ~35 s) | 5–8 min | every 3–5 commits, and on every non-move commit |
| T2 full | everything below | ~1 h+ | at the checkpoints marked ★ |

T2 runs these, sequentially, never in parallel with another heavy job:
- `cargo test --release --features devtools,experiments,seed-fm`, which includes the integration tests;
- `e2e_gate.py` (1780 cases);
- `seed_scan_gate.py`;
- `qlayer_gate.py` (94), `params_gate.py`, `ka_gate.py`, `db_gate.py`, `subject_gate.py`;
- `dust_gate.py` (337), `mask_gate.py` (243, fx build), `winmask_gate.py` (193);
- `frontend.sh`, `conformance.sh` (445 + 4);
- `check_cli` 646 (`gator_slice` 106, `alu_chr21_1M` 216, `contigs_chr21_400x5k` 324), from `~/rmfast-work/oracle/blastprof`;
- `seed_fm_gate.sh`, only if `seed-fm` still compiles.

**Targeted gates.** Some commits add a gate on top of their tier: the gate named in that commit's row (for example `ka_gate` for scoring commits).

### A0 baseline (2026-11-12, at 8262f1e-equivalent code; sequential, niced, 4 jobs)

| Gate | Result | Wall |
|---|---|---|
| cargo test (integration) | ok | 36 s |
| qlayer | 94/94 | 201 s |
| params | 0 differ | 43 s |
| ka | 9639/9639 | 18 s |
| db | 0 differ | 44 s |
| subject | 0 differ | 29 s |
| dust | 337/337 | 158 s |
| mask (fx build) | 243/243 | 196 s |
| winmask | 193/193 | 8 s |
| frontend | 365 match, 17 departure, 17 not-ported | 31 s |
| conformance | run ours through `~/rmfast-work/build/blastrs-warts.sh` (`-warts-and-all`; plain blastn differs on 9 DUST cases by the corrected merge, as decided) | 36 s run |
| seed_scan | PASS | 225 s |
| e2e (stock cached) | 1938/1938 | 398 s |
| check_cli | 106 + 216 + 324 identical | 108 + 28 + 45 s |

Full T2 is about 27 min sequentially (not the estimated 1 h).

## 1. File mapping (every src file)

Legend:
- **M8✗**: deleted by M8, not moved.
- **M8?**: M8 must port it or delete it (it depends on something M8 deletes); flagged in §2.3.
- **→**: target path.

### 1.1 Library modules

| Current (lines @11ec92c) | Target | Notes |
|---|---|---|
| `lib.rs` 39 | `lib.rs` | New header (module map). `pub mod` for each layer. Permanent `pub use repeatmasker::rmblastn; pub use db::makeblastdb;`. Temporary aliases (§0). |
| `fasta.rs` 77 | `seq/fasta.rs` | the one reader |
| `packed.rs` 326 | `seq/packed.rs` | Takes `base_at` and `PAD` from `blastdb.rs` (see §2.3). `FastaReader` (206–263) is used only by perf/perf_scan: **M8?**, delete if unused. |
| `crandom.rs` 61 | `seq/crandom.rs` | |
| (new) | `seq/alphabet.rs` | See §2.2: tables from `query.rs` 8–14 and 61–67, `seqdb.rs` 198 and 759, `subjects.rs` 12–20, `matrix.rs` 20. |
| (new) | `seq/cmath.rs` | `c_int`, `nint`, `expm1`, `powi`, `gcd`, and the C number parsers `parse_int`/`parse_decimal`/`parse_hex_real`/`parse_real`/`parse_bool` (`blastn/args.rs` 320–441). |
| `blastdb.rs` 249 | — | **M8✗** (`NuclDb`). `PAD` (39) and `base_at` (247) are not legacy: see §2.3. |
| `seqdb.rs` 1063 | `db/seqdb.rs` | Its inline `chunk_tests` stay with it. |
| (M8 decoded view) | `db/view.rs` | The cached unpacked+padded view that replaces `NuclDb`. Also takes `engine.rs` 1176–1187 (`PAD`, `unpack_padded`) if M8 leaves them in the engine. |
| `subjects.rs` 296 | `db/subjects.rs` | Local `ncbi4na`/`NCBI4NA_TO_BLASTNA` (12–20) → `seq::alphabet`. |
| `defline.rs` 681 | `db/defline.rs` | |
| (new) | `db/seqid.rs` | From `blastn/tabular.rs`: `reader_title` 156, `first_token` 162, `split_defline` 183, `seqid_list` 266, `find_gi` 284, `acc` 288, `clean_title` 294, `titles` 317. |
| `dbfilter.rs` 331 | `db/filter.rs` | |
| `dbmask.rs` 444 | `db/mask.rs` | `OPTIONS_ERROR` is used by `bin/blastn.rs`. |
| `makeblastdb.rs` 791 | `db/makeblastdb/mod.rs` | `include!("makeblastdb_consts.rs")` (572) becomes `include!("consts.rs")`. **Public API.** |
| `makeblastdb_consts.rs` 71 | `db/makeblastdb/consts.rs` | |
| (from `engine.rs` 46–210) | `db/target.rs` | `Target` enum and accessors (`oids`, `len`, `is_empty`, `packed`, `soft`, `subject_chunks`, `blastna_search`, `blastna`, `totals`, `offset`). `Target::open(&Resolved)` (55–122) stays in `engine/target.rs` as a second `impl Target` block. |
| `query.rs` 202 | `query/layout.rs` | Contents: `Context`, `QCode`, `Query`, `from_seqs_strands`. Gains `Query::context_at` and `nomask` (§3 C10, C29). `read_fasta`/`read_fasta_titles`/`parse_fasta` (68–92) are legacy; after M8 only `bin/paramcheck` uses them (§2.3). `Query.packed`, `QCode::Packed` and `from_packed` are perf-only (**M8?**). `query/mod.rs` does `pub use layout::*`. |
| `blastn/query_layer.rs` 619 | `query/layer.rs` | Gains `Range` and `Strand` (`frontend.rs` 117–129) and `lookup_segments` (`scan.rs` 154–197). `LayerOptions::from_resolved` (173–183) and `read_for` (130–144) go to `cli/` as an `impl` block / free function. `revcomp` (532) → `seq::alphabet`. |
| `batch.rs` 175 | `query/batch.rs` | `c_int4` (72) → `cmath::c_int`; `parse_env_int` uses `cmath::parse_decimal`. |
| `mask/` (`mod` 170, `dust` 397, `winmask` 713, `longdust` 139, `tantan` 138, `ultra` 195) | `query/mask/` | Unchanged inside; `build.rs` is unaffected (it only uses vendor paths). |
| `matrix.rs` 97 | `scoring/matrix.rs` | `iupac_to_blastna` → alphabet (re-exported). |
| `nucl_ka.rs` 107 | `scoring/nucl_ka.rs` | `tools/gen_nucl_ka.py` docstring: `> src/scoring/nucl_ka.rs`. |
| `rmblast_ka.rs` 49 | `scoring/rmblast_ka.rs` | |
| `blastn/stats.rs` 621 | `scoring/ka.rs` | Gains `Karlin` (`traceback.rs` 671–678). `nint`/`expm1`/`powi`/`gcd` (21–87) → `cmath`. |
| `params.rs` 508 | `scoring/params.rs` | Drops `pub use crate::traceback::Karlin` (30). `c_int` (216) → `cmath`. `Scoring::from_core` (`impl` at 482–508) → `cli/options.rs`. |
| (from `traceback.rs`) | `scoring/complexity.rs` | `complexity_lambda` 33–73, `complexity_adjust` 765–799 |
| `seed.rs` 447 | `seed/lookup.rs` | Kept: `LutType`, `Extender`, `choose_lookup` 27–95; `Hit`?/`SeedParams` 166–210; `small_overflow_cells`, `query_words` 211–251; `extend_exact` 338–356; `CompressedQuery`, `s_byte`, `matches_*` 357–396; `extend_small*` 404–447. **M8✗**: `LibIndex`, `Block` 96–165, `find_hits`, `QueryWords`, `find_hits_block` 252–337. `context_of` (397) is replaced by `Query::context_at`. `seed/mod.rs` does `pub use lookup::*`. |
| `scan.rs` 539 | `seed/scan.rs` | `lookup_segments` → `query/layer.rs`. `blastdb::base_at` (424, 427) → `seq::packed::base_at`. |
| (M8 sparse table) | `seed/sparse.rs` | room for M8's sparse lookup |
| `seed_fm.rs` 322, `fmindex.rs` 222, `sais.rs` 209 | `seed/fm/{mod.rs, fmindex.rs, sais.rs}` | `#[cfg(feature = "seed-fm")]`. **M8?**: `seed_fm.rs` 33, 74 and 173 take `&NuclDb`. |
| `ungapped.rs` 800 | `extend/ungapped.rs` | Kept: `extend_exact` 46, `Profile`/`extend_profile` 94–154, `WordTable` 271, `SubjectView` 284, `NaWordParams`/`NaCutoffs`/`NaExtension` 300–342, `nucl_score_table`, `extend_approx*` 343–422, `DiagHash2`/`Diags2` 423–492, `WordFinder` 493–797. **M8✗**: `UngappedParams` 24 (if unused), `ContextWords` 165–186, `run_batch` 187–198, `Ungapped` 199–270. `context_at` 798 → `Query::context_at`. `Extension` (32) stays only if `gapped::InitHsp: From<&Extension>` still has callers. |
| `xdrop_simd.rs` 854 | `extend/xdrop_simd.rs` | Its internal `Block` (293) is unrelated to `seed::Block`. |
| `gapped.rs` 1435 | `extend/gapped/{mod,dp,tree,prelim,experiments}.rs` and `hits/merge.rs` | Split in §1.3 |
| `gapped_simd.rs` 1114 | `extend/gapped/lanes.rs` | `pub mod x86` (831) and `neon` (1037) stay inline. Imports `OP_*`/`Prelim`/`SCRIPT_*` from `extend/edit.rs`. |
| (M8 wave scheduler) | `extend/gapped/waves.rs` | room for M8's lane wave scheduler |
| `greedy.rs` 1043 | `extend/gapped/greedy.rs` | `gcd` (368) → `cmath`. Imports `Aligned` and `OP_*` from `extend/edit.rs`. |
| (new) | `extend/edit.rs` | From `traceback.rs`: `OP_*`/`SCRIPT_*`/`MININT` 16–28, `EditScript` 32, `Prelim` 83–100, `Aligned` 273–288 (breaks the `gapped_simd`/`greedy` → `traceback` cycle). |
| `traceback.rs` 1490 | `traceback/{mod,align_ex,list,lanes,experiments}.rs`, `hits/reevaluate.rs`, `scoring/{ka,complexity}.rs` | Split in §1.4 |
| `blastn/engine.rs` 1201 | `engine/{mod,target,observer,setup,prelim,tback,select}.rs`, `hits/*`, `db/target.rs` | Split in §1.5 |
| `blastn/engine/hspfilter.rs` 758 | `hits/hspfilter.rs` | `use super::{cmp_lists, sort_by_evalue, HitHeap, List, ListHsp}` → `use super::list::{…}`. `min_evalue` (32) → `list::best_evalue`. `sort_by_score` (26) stays as the one score sort. |
| `blastn/tabular.rs` 1220 | `output/tabular.rs` | Sequence-id helpers → `db/seqid.rs`. `LETTER`/`complement` (442–455) → alphabet. `mod rangecoll` (664) stays inline. Imports `QueryHits` from `hits`, `Target` from `db`. |
| `output.rs` 264 | `output/text.rs` and `output/rmblast.rs`; `HitList` → `hits/list.rs` | `tabular_evalue`, `tabular_bit_score`, `c_exp` (231–264) → `text.rs`. `rmblast_stats` (68–166) → `rmblast.rs`. **M8✗**: `order_hit_lists` + `evalue_cmp` (42–66), `format_row` (176–230), `first_token` (167) and `LETTER`/`complement` (24–34). Only `search`/`compat`/`perf` and the dead bins use them; verify at M8END. |
| `alnfmt/` (`mod` 634, `paf`, `sam`, `strings`, `tabular`, `tags`, `tests`) | `output/alnfmt/` | `complement` (471, keeps case) is not deduplicated (different semantics). |
| `blastn/args.rs` 598 | `cli/args.rs` | Number parsers → `cmath`, re-exported here. |
| `blastn/frontend.rs` 1151 | `cli/frontend.rs` | `gcd` (478) → `cmath`. `Range`/`Strand` re-exported from `query::layer`. |
| `blastn/options.rs` 301 | `cli/options.rs` | Gains `impl Scoring { from_core }` (or `CoreOptions::scoring()`). |
| `blastn/cli.rs` 47 | `cli/mod.rs` (`resolve_or_exit`, `digest`) | |
| `blastn/mod.rs` 13 | deleted in S-phase | Until then: alias module `pub use crate::{engine, cli, cli::{args, frontend, options}}; pub use crate::query::layer as query_layer; pub use crate::scoring::ka as stats; pub use crate::output::tabular;` |
| `rmblastn.rs` 187 | `repeatmasker/rmblastn.rs` | **Public API** (`call`, `Libraries`, `version`). **M8✗**: `call_legacy` 144–187, `Libraries.open` + `get`, `opt`/`out_path`/`query_path` if unused, `COLUMNS` 42. |
| `compat.rs` 211 | `repeatmasker/compat.rs` | **M8?** It uses `search::Library`/`search_call`. Port it onto `engine::run_on` or delete it (§5 Q1). |
| `search.rs` 421 | — | **M8✗** |
| `perf.rs` 995 | — | **M8✗**: folded into the engine as a mode (option on `RunOptions`/`CoreOptions` + `Diags2::Exact`). |
| `digest.rs` 238 | `devtools/digest.rs` | `#[cfg(feature = "devtools")]`. `mix` (10–20) → `engine/observer.rs` first (the engine uses it in production). |

### 1.2 Target `seq/alphabet.rs` contents

| Item | From |
|---|---|
| `BLASTNA_LETTERS` (`b"ACGTRYMKWSBDHVN-"`) | `query.rs:8` (`BLASTNA`), `output.rs:24`, `tabular.rs:442`, `bin/compat_run.rs:22` (`LETTER`) |
| `BLASTNA_COMPLEMENT`, `SENTINEL`, `AMBIGUOUS` | `query.rs` 10–14 (re-exported from `query`) |
| `encode` (IUPAC → blastna) | `query.rs:61` |
| `iupac_to_blastna` | `matrix.rs:20`: keep as a distinct fn (returns `usize`; check whether its semantics match `encode`, merge only if they do) |
| `NCBI4NA_TO_BLASTNA` | `seqdb.rs:759` (fn-local const), `subjects.rs:20`, (`blastdb.rs:36`, M8✗) |
| `NCBI4NA_IUPAC` | `seqdb.rs:198` |
| `ncbi4na` (IUPAC → ncbi4na) | `subjects.rs:12`; `makeblastdb.rs:107` returns `Option`: different contract, keep it separate |
| `iupac_complement` (blastna letters) | `output.rs:26`, `tabular.rs:444`, `mask/dust.rs:287` (dust also maps U→A; outputs never contain U; equivalent on their domain). **Not** `mask/winmask.rs:584` (ACGT only, by design) or `alnfmt/mod.rs:471` (keeps case). |
| `revcomp_blastna` | `query_layer.rs:532` |

### 1.3 `gapped.rs` split (11ec92c lines)

| Lines | Items | → |
|---|---|---|
| 1–29 | header | `extend/gapped/mod.rs` |
| 36–114 | `GappedParams`, `InitHsp`, `From<&Extension>`, `compare_init`, `Hsp`, `Try` | `mod.rs` |
| 680–715 | `cmp_start`, `cmp_end`, `cmp_score` | `mod.rs` |
| 115–283 | `MININT`, `Cell`, `Workspace`, `DpStats`, `CELLS_INIT`, `grow_cells`, `align` | `dp.rs` |
| 284–362 | `QSrc`, `packed_code`, `qsrc` | `dp.rs` (`QSrc::Packed` is perf-only, **M8?**) |
| 363–447 | `DpTask`, `dyn_prog_ref` | `dp.rs` |
| 448–632 | x86 `RowCtl`, `row_asm!`, asm row | `dp.rs` (or `dp/x86.rs` if `dp.rs` > 700 lines) |
| 633–679 | `dyn_prog` | `dp.rs` |
| 737–1067 | `Node`, `Tree`, `EMPTY`, `Dir`, `mid`, `contained`, `close`, `is_contained`, `Keep`, `common_endpoint`, `impl Tree` | `tree.rs` |
| 716–736 | `purge_common_endpoints`, `finish_prelim` | `hits/merge.rs` (purge) and `prelim.rs` (`finish_prelim`) |
| 1068–1176 | `Start`, `start_of`, `ungapped_hsps`, `replay`, `run_subject`, `reach` | `prelim.rs` |
| 1252–1296 | `run_subjects_simd` | `prelim.rs` (lane driver; M8 waves go beside it in `waves.rs`) |
| 1177–1251 | `GROUPS`, `groups`, `run_subject_grouped`, `run_subject_ref` | `experiments.rs`, `#[cfg(feature = "experiments")]` |
| 1297–1435 | `merge_two`, `HspCarrier`, `Split`, `merge_hsp_lists`, `append_hsp_lists`, `merge_subject_chunk` | `hits/merge.rs` |

### 1.4 `traceback.rs` split (11ec92c lines)

| Lines | Items | → |
|---|---|---|
| 1–15, 665–670 | header, uses | `traceback/mod.rs` |
| 16–32, 83–100, 273–288 | `OP_*`, `SCRIPT_*`, `MININT`, `EditScript`, `Prelim`, `Aligned` | `extend/edit.rs` (re-exported from `traceback`) |
| 33–73, 765–799 | `complexity_lambda`, `complexity_adjust` | `scoring/complexity.rs` |
| 671–678 | `Karlin` | `scoring/ka.rs` |
| 679–757 | `TbParams`, `TbHsp`, `TbTry`, `TbTryDone` | `traceback/mod.rs` |
| 758–764 | `c_int` | deleted → `cmath::c_int` |
| 74–82, 101–113, 114–272, 289–512 | `Cell`, `kstats` statics, `align_ex`, `gapped_alignment`, `tb_tasks`, `join`, `start_for_gapped`, `offsets_for_gapped`, `adjust_subject_range` | `traceback/align_ex.rs` |
| 800–1132, 1133–1159, 1203–1330 | identities, `cut_edit_script`, `purge_endpoints`, `reevaluate_with_ambiguities`, `Planned`/`plan`, `traceback_list[_nomask]`, `traceback_list_with[_nomask]` | `traceback/list.rs` (four variants → two in C29) |
| 1160–1202, tests 513–664 | `traceback_lists` + the lane-vs-scalar tests (they call `gapped_simd::run_tb`) | `traceback/lanes.rs` |
| 1331–1382 | `cmp_final`, `traceback_list_grouped`, `TB_GROUPS`/`TB_SPLIT_LISTS`/`TB_TIES` | `traceback/experiments.rs`, `cfg(experiments)` |
| 1383–1445, tests 1446–1490 | `reevaluate_ungapped[_list]` | `hits/reevaluate.rs` |

### 1.5 `blastn/engine.rs` split (11ec92c lines; M8 will change 706–1201)

| Lines | Items | → |
|---|---|---|
| 1–45 | header, uses | `engine/mod.rs` |
| 46–47, 55–122 | `DB_ERROR`, `Target::open` | `engine/target.rs` (`impl Target` on `db::Target`) |
| 48–54, 123–210 | `Target` enum + accessors | `db/target.rs` |
| 211–240 | `ChunkDigest`, `Observer`, `impl Observer for ()` | `engine/observer.rs` (+ `mix` from `digest.rs`) |
| 241–247 | `QueryHits` | `hits/list.rs` |
| 248–258, 681–705 | `RunOptions`, `BatchSink`, `run`, `run_with` | `engine/mod.rs` |
| 259–437 | `evalue_cmp`, `ListHsp`, `PHsp` (+ `HspCarrier` impl), `cmp_hsp_evalue`, `sort_by_evalue`, `List`, `best_evalue`, `cmp_lists`, `HitHeap` | `hits/list.rs` |
| 438–506, 665–672 | `subject_besthit`, `query_coverage`, `filter_list`, `prelim_hitlist_size` | `hits/filters.rs` |
| 507–587 | `Writer`, `tback_pipe` | `hits/writers.rs` |
| 588–664 | `stream_merge` (`BlastHSPStreamMerge`) | `hits/merge.rs` |
| 673–680, 1188–1201 | `GapSetup`, `build_lookup` | `engine/setup.rs` |
| 1162–1175 | `ChunkWork` | `engine/prelim.rs` |
| 1176–1187 | `PAD`, `unpack_padded` | `db/view.rs` (if M8 hasn't already moved them) |
| 706–1161 `run_on` | orchestration only, after extraction (C24b–d): 708–748 setup (refuse ids, `SearchSpace`, matrix load, `Scoring`, `Batcher`) → `setup.rs::Setup::new`; 749–785 batch + chunk-setup loop → `setup.rs` (`SetupPlan` iterator, later shared by qlayercheck/paramcheck); 786–1068 per-setup prelim (word finder, group phases A/B, per-subject tail, `U`) → `prelim.rs`; 1069–1133 traceback jobs → `tback.rs`; 1134–1161 final pipes/sort → `tback.rs` | `engine/mod.rs` |
| (new) | kernel selector (decisions.md "Kernel selection"; replaces `LANE_MAX` 855) | `engine/select.rs` |

### 1.6 Binaries

| Bin | Fate | Feature |
|---|---|---|
| `blastn`, `rmblastn`, `makeblastdb` | keep | none |
| `alnconvert` | keep (user-facing interop tool) | none |
| `seedscan`, `paramcheck`, `qlayercheck`, `dbcheck`, `dustcheck`, `winmaskcheck`, `kacheck` | keep their names (the gate scripts call them by name); `[[bin]] required-features = ["devtools"]`; merging into `blastrs-check` is optional (§5 Q4) | `devtools` |
| `seed_fm`, `spaced_probe` | keep if `seed_fm` is ported off `NuclDb` (**M8?**) | `seed-fm` + `devtools` |
| `params` 36 | delete (superseded by `paramcheck`) | — |
| `dbinfo` | **M8✗** (`NuclDb`) | — |
| `ungapped`, `seeds`, `tbench`, `gbench`, `ubench`, `ublocks`, `perf_scan` | **M8✗/M8?**: they use `search`/`NuclDb`/`LibIndex`/`Ungapped`/`perf`; port to the engine or delete | (`devtools`) |
| `compat_run` | follows `compat.rs` (§5 Q1) | `devtools` |

### 1.7 Cargo features (target)

```
kstats = []          # unchanged
tantan = []          # unchanged (GPL)
ultra = []           # unchanged
devtools = []        # devtools::digest, check bins, benches
experiments = []     # gapped/traceback grouped paths, run_subject_ref, TB_* / GROUPS atomics
seed-fm = []         # seed::fm and its bins
```

Rules:
- No `default` features: MaskerAide builds with none.
- `Diags2::Exact` is **not** an experiment once perf mode is an engine mode; it stays ungated.

## 2. Inversions and duplicates

### 2.1 Dependency inversions (lower → higher) at 11ec92c

| Edge | Where | Fix (commit) |
|---|---|---|
| `params` → `blastn::stats` | `params.rs:26` | Both in `scoring/` (C12); internal |
| `params` → `traceback::Karlin` | `params.rs:30`, `stats.rs` (`use crate::traceback::Karlin`) | `Karlin` → `scoring/ka.rs` (C13) |
| `params` → `blastn::options::CoreOptions` | `params.rs:482–508` `Scoring::from_core` | `impl` block → `cli/options.rs` (C14) |
| `batch` → `blastn::args::parse_decimal` | `batch.rs:102` | Parsers → `seq/cmath.rs` (C5) |
| `query_layer` → `frontend::{Range, Strand, Resolved}` | `query_layer.rs` 60–144, 173 | `Range`/`Strand` into `query/layer.rs`; `from_resolved`/`read_for` → `cli` (C11) |
| `query_layer` → `scan::lookup_segments` | `scan.rs:154` | → `query/layer.rs` (C11) |
| `packed` → `query::{BLASTNA_COMPLEMENT, encode}` | `packed.rs:7` | alphabet (C3) |
| `scan`/`ungapped`/`engine` → `blastdb::base_at`/`PAD` | `scan.rs:424,427`, `ungapped.rs:18,58,78,590`, `engine.rs:1176,1183` | `seq/packed.rs` (M8 when deleting `blastdb`; else C3) |
| `gapped_simd`/`greedy` → `traceback` (`OP_*`, `Prelim`, `SCRIPT_*`, `Aligned`) | `gapped_simd.rs:55`, `greedy.rs:392,740,770` | `extend/edit.rs` (C17) |
| `engine` → `tabular` (`reader_title`, `QueryIds`) and `tabular` → `engine` (`QueryHits`, `Target`) | `engine.rs:110,711`; `tabular.rs:19` | `reader_title` → `db/seqid.rs` (C7); `Target` → `db` (C8); `QueryHits` → `hits` (C20). Keep `QueryIds::all` (refuse ids) in output, called from `engine/setup.rs` (engine → output is allowed) |
| `engine` (production) → `digest::mix` | `engine.rs:31` | `mix` → `engine/observer.rs` (C24a) **before** `digest` is gated (C27) |
| `seqdb` ↔ `dbfilter`/`dbmask` | `seqdb.rs:548`, `dbfilter.rs:282,299`, `dbmask.rs:40` | Both in `db/`; acceptable |
| `traceback` ↔ `gapped` (`Tree`, `DpTask`, `qsrc`) | `traceback.rs:665` | traceback → extend is allowed; the cycle is gone after C17 |

Layer order once fixed:

```
seq < db, query < scoring < seed < extend < traceback < hits < output < engine < cli < repeatmasker
devtools: off to the side
```

### 2.2 Duplicates to merge (a single place each)

| Helper | Copies @11ec92c | Merge into | Gate |
|---|---|---|---|
| Context of a query offset | `ungapped.rs:798` `context_at`, `ungapped.rs:174` (`ContextWords`, M8✗), `seed.rs:397` `context_of`, `gapped.rs:1078` (`start_of`), `gapped.rs:1103` (`ungapped_hsps`), `bin/ubench.rs:75`, `bin/ublocks.rs:80` (dead bins) | `Query::context_at` (C10) | T0+k, T1 |
| `c_int` (`cvttsd2si`) | `params.rs:216`, `traceback.rs:758`, `batch.rs:72` (`c_int4`): identical bodies | `cmath::c_int` (C5) | T0, `params_gate`, `ka_gate` |
| `gcd` (`BLAST_Gcd`) | `stats.rs:72`, `frontend.rs:478`, `greedy.rs:368`: identical | `cmath::gcd` (C5) | T0, `frontend.sh`, `ka_gate` |
| ncbi4na → blastna | `seqdb.rs:759`, `subjects.rs:20` (`blastdb.rs:36` M8✗) | alphabet (C4) | `db_gate`, `subject_gate` |
| blastna letters / complement | `query.rs:8`, `output.rs:24/26`, `tabular.rs:442/444`, `dust.rs:287`, `query_layer.rs:532` | alphabet (C4); `winmask.rs:584` and `alnfmt` stay | `dust`/`mask`/`winmask` gates, T1 |
| best e-value fold (`i32::MAX`) | `engine.rs:336` `best_evalue`, `hspfilter.rs:32` `min_evalue`: identical. `output.rs:56` folds from `INFINITY` (M8✗) | `hits::list::best_evalue` (C22) | e2e full |
| `evalue_cmp` | `engine.rs:259`, `output.rs:42` (M8✗) | `hits::list` | — |
| Score sort | `hspfilter.rs:26` `sort_by_score` vs inline `sort_by(gapped::cmp_score)` in engine/traceback | `hits::list::sort_by_score` (C22) | e2e full |
| `first_token` | `tabular.rs:162`, `output.rs:167` (M8✗ if unused) | `db/seqid.rs` (C7) | conformance |
| FASTA readers | `fasta.rs`; `query.rs` 68–92 (only `paramcheck` after M8); `packed.rs:206` `FastaReader` (perf only) | `fasta.rs` only (C10b) | `params_gate` |
| Engine setup (space, BLASTMAT, `Scoring`, totals) | `engine.rs` 708–742, `bin/paramcheck.rs` 25–55, `bin/qlayercheck.rs` 22–40 | `engine/setup.rs` (C31) | `params_gate`, `qlayer_gate` |
| Batch/setup loop | `engine.rs` 747–785, `bin/qlayercheck.rs` 44–93 | `SetupPlan` (C31) | `qlayer_gate` |
| Digest hashing | `engine.rs` inline (~880–920 at 11ec92c), `bin/seedscan.rs` | behind `Observer` (M8 "next" list; otherwise C28b) | `seed_scan` full |
| `_nomask` variants | `traceback.rs` 1133/1139/1203/1209 | `nomask` inside `Query`; 2 functions (C29) | e2e full, `check_cli` |
| Error helper `bad()` | `matrix.rs:35`, `seqdb.rs:24` (`blastdb.rs:41` M8✗) | leave (trivial) | — |

### 2.3 Things M8 must handle (they depend on what it deletes)

| Item | Depends on | Required action |
|---|---|---|
| `base_at`, `PAD` | live in `blastdb.rs` | Used by `scan.rs`, `ungapped::WordFinder`, `engine.rs` and the `xdrop_simd` padding contract. Move them to `packed.rs` before deleting `blastdb.rs`. |
| `compat.rs`, `bin/compat_run` | `search::{Library, search_call}`, `output::HitList` | Port onto `engine::run_on` or delete (Q1) |
| `seed_fm.rs` (+ `bin/seed_fm`, `bin/spaced_probe`, `seed_fm_gate.sh`) | `NuclDb` (`seed_fm.rs` 33/74/173) | Port to `SeqDb`/`db::view`, or move it to the `seed-fm` branch (decisions.md says to keep it behind a flag) |
| `bin/ungapped` (rmblastn stage checker vs `rmblastn.digest`) | `search::Observer` | Re-express over `engine::Observer` (`T` lines) or retire it; `seed_scan_gate` covers blastn stages only |
| `bin/paramcheck` | `query::read_fasta`, `output::tabular_*` | Switch to `fasta::read_file` (it already imports it) so `query.rs` 68–92 can go |
| `gbench`, `ubench`, `ublocks`, `tbench`, `seeds`, `dbinfo`, `perf_scan` | legacy | Delete or port |
| `Query.packed`/`QCode::Packed`/`QSrc::Packed`/`from_packed`, `packed::FastaReader` | perf only | Delete if engine perf mode doesn't use them |
| `ungapped::Extension`, `InitHsp: From<&Extension>`, `seed::Hit`, `UngappedParams` | legacy | Delete if unused |
| experiments (`run_subject_grouped`, `traceback_list_grouped`, `run_subject_ref`, `GappedEngine`) | their only drivers were `search.rs`/`perf_scan`/`gbench` | They become driverless: Q3 |
| README "Performance mode (`perf`)" | `perf.rs` | Rewrite to the engine mode |

## 3. Commit sequence

Phase A touches `tests/` only and phase B docs only, so both can run before M8END. Phase B's src-comment sweep (B3) waits for M8END.

### Phase A: harness (tests/ only)

| # | Change | Paths that change | Gates |
|---|---|---|---|
| A0 | Baseline at M8END: run T2 sequentially, recording pass counts and wall time per gate. No commit (or commit the numbers into this file). | — | T2 ★ |
| A1 | Add `tests/blastn/gatelib.py`. Holds the paths: `HOME`, `CORPUS`, `BLAST_RS_BIN` (dir; default `~/rmfast-work/build/blast_rs-target/release`), `STOCK`, `RMB` and the `*.digest` oracles, `MATDIR`, and `SCRATCH` (default `~/rmfast-work/scratch/<gate>`). Also `--filter`/`--jobs`/`--sample N` (stride sample) parsing and the summary print. Not used yet. | new file | `py_compile` |
| A2 | Each gate imports gatelib. **Under `python3 -I` the script's dir is not on `sys.path`**, so load it by file path with `importlib.util.spec_from_file_location(…, dirname(__file__)/"gatelib.py")`, as `mask_gate.py:33` already does for `dust_gate`. One commit per script, or one commit for all; constants only. | gate headers | each gate with `--sample 5`, counts equal |
| A3 | Scratch off `/tmp/claude-1000`: `db_gate.py:30`, `ka_gate.py:23`, `params_gate.py:31`, `subject_gate.py:27` → `gatelib.SCRATCH` | | those 4 gates |
| A4 | `fixtures.py`: move the generated-query code out of `seed_scan_gate.py` (`fixture()`, `genome()`, writers). `e2e_gate.py` calls `fixtures.ensure(SG)` instead of requiring an earlier seed-gate run. Generated files must be byte-identical (sha256 of `~/rmfast-work/seed_scan_gate/*.fa` before and after). | `e2e_gate.py` docstring (line 11) | `seed_scan --sample 10`, e2e `--sample 20` |
| A5 | `git mv tests/blastn tests/gates` with renames: `e2e_gate.py`→`e2e.py`, `seed_scan_gate.py`→`seed_scan.py`, `params_gate`→`params`, `qlayer_gate`→`qlayer`, `db_gate`→`db`, `subject_gate`→`subject`, `ka_gate`→`ka`, `dust_gate`→`dust`, `mask_gate`→`mask`, `winmask_gate`→`winmask`. Edit: `mask.py` importlib target `dust_gate.py`→`dust.py`; usage docstrings `tests/blastn/X_gate.py` (`db_gate.py:4`, `seed_scan_gate.py:6`, …). `ka.py:25` (`../../tools`) keeps its depth, so no edit. | `tests/blastn/*` → `tests/gates/*` | T1 + `ka --quick`, `mask --sample` |
| A6 | `tests/gates/cases/`: `frontend.tsv`, `rmblastn_cases.tsv`, `matrix.tsv`, `conformance_departures.tsv`, `seed_fm_cases.tsv` + `gen_frontend.py`, `gen_matrix.py`, `gen_rmblastn_cases.py`. Edits: `frontend.sh:21` `$HERE/frontend.tsv`→`$HERE/cases/…`; `conformance.sh:25,28`; `seed_fm_gate.sh:41`; the generators' output paths and docstrings (`gen_frontend.py:2,8`, `gen_matrix.py:2,4`, `gen_rmblastn_cases.py:2,6`); `frontend_cmp.py:4` docstring. | | `frontend.sh`, `conformance.sh --sample` |
| A7 | `tests/corpus/`: `make_corpus.py`, `build_dbs.sh`, `build_m1_dbs.sh` (cross-references `build_dbs.sh:3`, `build_m1_dbs.sh:4`, `make_corpus.py:85`) | | dry `bash -n` |
| A8 | `tests/oracle/`: `git mv tests/gates/ka_oracle` → `tests/oracle/ka_oracle`; **copy in** `~/rmfast-work/build/instrument_{chunks,dbtotals,gapalign,na_ungapped,na_ungapped_trace,options,subjects,traceback}.py` and `~/rmfast-work/oracle/blastprof/check_cli.sh`. Fix `check_cli.sh`: `cd ${ORACLE:-~/rmfast-work/oracle/blastprof}` (relative `db/edta_gator.fa`); `/tmp/claude-1000/cli_$$` → `mktemp` under `$SCRATCH`; `RMBLASTN` default via `BLAST_RS_BIN`. Add `tests/oracle/README` (how `blastn.digest`/`rmblastn.digest`/`ka_harness` are built). Docstring refs: `db_gate.py:11–12`, `subject_gate.py:8` name the `instrument_*.py`. | | `check_cli alu_chr21_1M` = baseline |
| A9 | `tests/gates/run_gates.py`: builds once (`cargo build --release --features devtools` once C1 lands), runs named sets `quick` (T1) and `full` (T2) sequentially, `--only`, prints a pass-count table, and compares it to the A0 counts. | | `run_gates.py quick` |

### Phase B: docs

| # | Change | Gates |
|---|---|---|
| B1 | `git mv` into `docs/spec/`, `docs/research/`, `docs/history/` and `docs/plan.md` (map in §4.2). `PLAN.md` (root) → `docs/history/PLAN.md`. | none (docs) |
| B2 | Sweep links inside `docs/` and `README.md` (sed map from §4.2; old `tests/blastn/...` → new paths) | `grep` for dead `docs/…md` and `tests/blastn` references = 0 |
| B3 | (after M8END) Sweep the `docs/*.md` references in src comments (44 files under `src/`+`tests/`) and `tools/` | T0 |
| B4 | `docs/README.md` index (what each doc is; current vs history) | — |

### Phase C: src moves (from M8END; each row is one commit)

| # | Change | `use` path changes | Gates |
|---|---|---|---|
| C0 | Fix the stale headers (`lib.rs` 1–2, the Cargo `description`, `blastn/mod.rs`, `bin/blastn.rs` doc, `query_layer.rs` "Not here yet", `engine.rs` "Not yet … splitting"); add `tests/api.rs` (API pin) | none | T0 |
| C1 | Cargo: add features `devtools`, `experiments`, `seed-fm`; `[[bin]] name=… required-features=["devtools"]` for the 7 check bins (+ `seed_fm`/`spaced_probe`: `["seed-fm","devtools"]`); delete `bin/params.rs`. `run_gates.py` builds with `--features devtools` (`mask`: `devtools,tantan,ultra`; `seed_fm`: `seed-fm,devtools`). | none | T0, T1 |
| C2 | Create `seq/`; `git mv` `fasta.rs`, `packed.rs`, `crandom.rs`; aliases `pub use seq::{fasta, packed, crandom};` | none (aliases) | T0 |
| C3 | Add `seq/alphabet.rs` holding the moved tables from `query.rs` 8–14, 61 (re-exported by `query`) and `seqdb.rs:198`. `base_at`/`PAD` → `seq/packed.rs` (if M8 didn't). `packed.rs:7` imports from alphabet. | `packed.rs:7` | T0+k |
| C4 | Merge the alphabet duplicates (§2.2 rows: ncbi4na→blastna, letters/complement, revcomp) | `subjects.rs`, `seqdb.rs`, `output.rs`, `tabular.rs`, `dust.rs`, `query_layer.rs` | T0, `db`, `subject`, `dust`, `mask`, `winmask`, T1 |
| C5 | Add `seq/cmath.rs`: move `nint`/`expm1`/`powi`/`gcd` (`stats.rs` 21–87, re-exported) and the parsers (`args.rs` 320–441, re-exported); point `params.rs:216`, `traceback.rs:758`, `batch.rs:72`, `frontend.rs:478`, `greedy.rs:368` at it | `batch.rs:102` drops `blastn::args` | T0+k, `ka`, `params`, `frontend.sh` |
| C6 | Create `db/`; `git mv` `seqdb`, `subjects`, `defline`, `dbfilter`→`filter`, `dbmask`→`mask`, `makeblastdb.rs`→`db/makeblastdb/mod.rs` + `consts.rs` (edit `include!`); aliases incl. **permanent** `makeblastdb` | none | T0, `db`, `subject`, `tests/api.rs` |
| C7 | Add `db/seqid.rs` from `tabular.rs` (§1.1 row); `tabular` and `engine::Target::open` import it | `engine.rs:110`, `tabular.rs` | T0, `conformance.sh`, T1 |
| C8 | `db/target.rs`: `Target` + accessors; `Target::open` stays in `engine.rs` as an `impl` block; M8 view → `db/view.rs` | `rmblastn.rs:23`, `tabular.rs:19`, `bin/blastn.rs` via `engine::Target` alias | T0, T1 ★ (T2) |
| C9 | Create `query/`: `query.rs`→`query/layout.rs` (`pub use layout::*`); `blastn/query_layer.rs`→`query/layer.rs`; `batch.rs`→`query/batch.rs`; `mask/`→`query/mask/`; aliases (`query_layer` in `blastn/mod.rs`, `batch`/`mask` in `lib.rs`) | none | T0+k, `qlayer`, `dust` |
| C10 | `Query::context_at`; replace `ungapped.rs:798`, `seed.rs:397`, `gapped.rs:1078,1103` (and any M8 leftovers) | callers | T0+k, T1 |
| C10b | `bin/paramcheck` → `fasta::read_file` + `encode`; delete `query.rs` 68–92 (and `packed::FastaReader`, perf-only `Query.packed`/`QCode`/`QSrc::Packed` if M8 left them dead) | `paramcheck.rs:29` | T0, `params` |
| C11 | `Range`/`Strand` → `query/layer.rs` (re-exported by `frontend`); `LayerOptions::from_resolved` + `read_for` → `cli` (`impl` block in `frontend.rs`); `lookup_segments` → `query/layer.rs` (re-exported by `scan`) | `query_layer.rs:16`+`frontend::` uses | T0, `qlayer`, `seed_scan --sample`, T1 |
| C12 | Create `scoring/`: `git mv` `matrix`, `nucl_ka`, `rmblast_ka`, `params`; `blastn/stats.rs`→`scoring/ka.rs`; aliases (`blastn::stats`); fix the `gen_nucl_ka.py` docstring path | none | T0, `ka`, `params` |
| C13 | `Karlin` → `scoring/ka.rs`; `complexity_lambda`/`complexity_adjust` → `scoring/complexity.rs`; `traceback` re-exports `Karlin` for now; drop `params.rs:30` | `stats`/`params` imports | T0+k, `ka`, `params`, `check_cli` full (complexity is rmblastn-only) ★ |
| C14 | `Scoring::from_core` `impl` → `cli/options.rs` (currently `blastn/options.rs`) | `params.rs` drops `blastn::options` | T0, `params`, T1 |
| C15 | Create `seed/`: `seed.rs`→`seed/lookup.rs` (`pub use lookup::*`), `scan.rs`→`seed/scan.rs` (alias `scan`), M8 sparse table → `seed/sparse.rs`; `seed_fm`/`fmindex`/`sais` → `seed/fm/` under `cfg(feature="seed-fm")` (if ported) | `seed_fm`/`fmindex`/`sais` aliases cfg'd | T0, `seed_scan` full ★ |
| C16 | Create `extend/`: `ungapped.rs`, `xdrop_simd.rs` → `extend/`; `gapped.rs` → `extend/gapped/mod.rs`; `gapped_simd.rs` → `extend/gapped/lanes.rs`; `greedy.rs` → `extend/gapped/greedy.rs`; M8 waves → `extend/gapped/waves.rs`; aliases (`gapped_simd` = `extend::gapped::lanes`) | none | T0+k |
| C17 | `extend/edit.rs`: `OP_*`/`SCRIPT_*`/`EditScript`/`Prelim`/`Aligned` from `traceback.rs` (re-exported by `traceback`) | `lanes.rs:55`, `greedy.rs:392,740,770` | T0+k |
| C18 | Split `extend/gapped/mod.rs` → `dp.rs`, `tree.rs`, `prelim.rs`, `experiments.rs` (§1.3; merge parts stay in `gapped/merge_tmp.rs` until C21); `pub(crate)` widening only | none (glob re-export) | T0+k, T1 |
| C19 | `traceback.rs` → `traceback/mod.rs`; split `align_ex.rs`, `list.rs`, `lanes.rs`, `experiments.rs` (§1.4; `reevaluate` stays in `traceback/reevaluate_tmp.rs` until C21) | none | T0+k, T1 ★ (T2) |
| C20 | Create `hits/`: from `engine.rs` → `list.rs`, `filters.rs`, `writers.rs`, `merge.rs` (`stream_merge`); `blastn/engine/hspfilter.rs` → `hits/hspfilter.rs`; `output::HitList` + `QueryHits` → `hits/list.rs`; `pub(crate)` widening | `engine.rs` `use crate::hits::…`; `hspfilter` `super::` → `super::list::` | T0, T1 |
| C21 | `gapped` merge (1297–1435 + `purge_common_endpoints`) → `hits/merge.rs`; `traceback` `reevaluate_ungapped*` → `hits/reevaluate.rs`; aliases in `gapped`/`traceback` | none | T0+k, T1 |
| C22 | Merge `best_evalue`/`min_evalue`; route the inline `sort_by(cmp_score)` sites to `hits::list::sort_by_score` | `hspfilter`, `engine`, `traceback` | e2e full ★ |
| C23 | Create `output/`: `blastn/tabular.rs`→`output/tabular.rs`; `output.rs` remnants → `output/text.rs` + `output/rmblast.rs`; `alnfmt/`→`output/alnfmt/`; aliases (`blastn::tabular`, `output::*` re-exports, `alnfmt`) | none | T0, `conformance.sh`, T1 |
| C24a | `blastn/engine.rs` → `engine/mod.rs`; split items (no fn extraction): `target.rs` (`DB_ERROR`, `Target::open`), `observer.rs` (+ `mix` moved from `digest.rs`, re-exported by `digest`), `setup.rs` (`GapSetup`, `build_lookup`), `prelim.rs` (`ChunkWork`); alias `blastn::engine` | `seedscan.rs:15` stays via alias | T0, T1 |
| C24b | Extract `engine::setup::Setup::new` from `run_on` 708–748 (one function, no logic change) | — | T1 + e2e full + `check_cli` full ★ |
| C24c | Extract `prelim::run_setup` (786–1068) | — | same ★ |
| C24d | Extract `tback::traceback_batch` (1069–1161); `run_on` = orchestration; add an empty `select.rs` stub only if M8 left a selector to host | — | same + `seed_scan` full ★ |
| C25 | Create `cli/`: `git mv` `blastn/{args,frontend,options}.rs` → `cli/`, `blastn/cli.rs` → `cli/mod.rs` contents; `blastn/mod.rs` = alias module (§1.1) | none | T0, `frontend.sh` |
| C26 | Create `repeatmasker/`: `rmblastn.rs` → `repeatmasker/rmblastn.rs` (**permanent** alias `blast_rs::rmblastn`); `compat.rs` → `repeatmasker/compat.rs` if it survived M8 | none | T0, `tests/api.rs`, `check_cli alu` |
| C27 | `digest.rs` → `devtools/digest.rs` under `cfg(feature="devtools")`; check that plain `cargo build --release` (no features) still builds the lib | `seedscan` → `engine::observer::mix` | T0 (both builds), `seed_scan --sample` |
| C28 | Experiments: `cfg(feature="experiments")` on `gapped/experiments.rs` and `traceback/experiments.rs` (if Q3 = keep), else delete them | none | T0 with and without `experiments` |
| C28b | (only if M8 didn't) digest hashing and `GapSetup.cut` behind `Observer` (`O::ENABLED`) | engine | `seed_scan` full ★ |
| C29 | `nomask` into `Query` (from `QueryBatch.nomask`); 4 `traceback_list*` → 2 | `engine/tback.rs`, `traceback/list.rs` | T0+k, e2e full (perc_identity / hard-mask cases), `check_cli` full ★ |
| C30 | Engine setup shared: `qlayercheck` and `paramcheck` use `engine::setup` (`SetupPlan`; `Observer::setup(&BatchParams)` hook) | bins | `qlayer`, `params` |
| S1–S6 | Path sweep, one commit per layer (`seq`, `db`, `query`, `scoring`, `seed`+`extend`, rest): sed the old `crate::X`/`blast_rs::X` paths to new ones across `src/`, `src/bin/`, `tests/*.rs`, then drop that layer's aliases. Keep `rmblastn` and `makeblastdb`. Last: delete the `blastn/` alias module. | all | T0 each; T2 after S6 ★ |
| D1 | `docs/architecture.md` (current module map, layer order §2.1, features, bins); `lib.rs` header map; B3's sed for `src/<old>.rs` references in `docs/` (~80 refs: `blastn_plan` 16, `query_layer` 9, `seed_fm_findings` 9, …) | — | link check |

Checkpoint ★ = T2 (full). Never run two gates at once, and never run T2 alongside a build.

## 4. Bins, features, tests, docs: paths that break

### 4.1 Hard-coded paths (exhaustive for tests/ and tools/ @11ec92c)

| File:line | Path | Breaks at | Fix |
|---|---|---|---|
| `mask_gate.py:28,33` | `HERE/dust_gate.py` (importlib) | A5 | → `dust.py` |
| `frontend.sh:17,21,54,55` | `$HERE/frontend.tsv`, `$HERE/frontend_cmp.py` | A6 | `cases/` |
| `conformance.sh:22,25,28,41` | `$HERE/matrix.tsv`, `conformance_departures.tsv`, `run_case.sh` | A6 | `cases/` (`run_case.sh` stays beside it) |
| `seed_fm_gate.sh:13,24,41` | `$HERE/seed_fm_cases.tsv`, `seed_fm_query.py`; `target-seed-fm/release/seed_fm` (16) | A6, C1 | `cases/`; build `--features seed-fm,devtools` |
| `ka_gate.py:25` | `dirname(__file__)/../../tools` | not if depth kept | — |
| `e2e_gate.py:11,18` | needs `SEEDGATE` produced by the seed gate | A4 | `fixtures.ensure` |
| `db_gate.py:30`, `ka_gate.py:23`, `params_gate.py:31`, `subject_gate.py:27`, `check_cli.sh:18–22` | `/tmp/claude-1000/...` | A3/A8 | `gatelib.SCRATCH` / `mktemp` |
| every gate | `~/rmfast-work/build/blast_rs-target/release/<bin>` (`blast_rs-target-fx` for `mask_gate.py:29`) | C1 (bins need `devtools`) | `run_gates.py` builds with features; names unchanged |
| `check_cli.sh:7,9,16` | bin path; `~/rmfast-work/runs`; relative `db/edta_gator.fa` (cwd = blastprof) | A8 | `cd $ORACLE` |
| `build_m1_dbs.sh:4`, `make_corpus.py:85` | sibling `build_dbs.sh` | A7 | same dir, fine |
| docstrings `python3 -I tests/blastn/X.py` (`db_gate:4`, `seed_scan:6`, `ka:5`, `params:5`, …) | old dir/name | A5 | sed |
| `tools/gen_nucl_ka.py:2,6` | `> src/nucl_ka.rs` | C12 | `src/scoring/nucl_ka.rs` |
| `src/makeblastdb.rs:572` | `include!("makeblastdb_consts.rs")` | C6 | `include!("consts.rs")` |
| `src/traceback.rs:653` (test) | `$HOME/rmfast-work/src/RepeatMasker/Matrices/...` | moves with the tests | unchanged |
| `tests/gapped_random.rs:8,106,155`, `tests/xdrop_simd_random.rs:6` | `blast_rs::{gapped, gapped_simd, query, matrix, ungapped, xdrop_simd}` | S-phase | sweep (aliases keep them working until then) |
| 44 src/tests files | `docs/<name>.md` in comments | B1 | B3 sed |
| `~/rmfast-work/rs/rmpr/tools/update_blast_rs.sh` | copies `Cargo.toml Cargo.lock build.rs src vendor README.md` | never (internal moves) | none; API aliases kept, no explicit `[[test]]` |
| memory notes / `plan.md` that name `tests/blastn/...` and `src/blastn/engine.rs` | doc text | B2/D1 | sed |

### 4.2 Docs map (B1)

| Target | Files |
|---|---|
| `docs/` (top) | `README.md` (new, B4), `architecture.md` (new, D1), `decisions.md`, `plan.md` ← `plan.md`, `reorg_moves.md` (this file; → history when done) |
| `docs/spec/` | `blast_internals`, `seqdb_semantics`, `subject_mode`, `query_layer`, `query_split_plan` (D1–D6 still open), `scoring_stats`, `seed_order`, `gapped_extension`, `traceback_output`, `mask_ultra_windowmasker`, `alignment_formats` |
| `docs/research/` | `research`, `lowcomplexity_research`, `masking_accuracy_research`, `grlbwt_research`, `blast_threading_research`, `seed_fm_findings`, `seed_scan_findings` |
| `docs/history/` | `PLAN.md` (root), `design`, `profile`, `performance_mode`, `ungapped_plan`, `dust_compat_plan`, `completion_audit`, `architecture_audit`, `db_filters_plan`, `tabular_plan` (decisions.md links it for W1–W4: update the link) |

File names are kept, apart from `plan.md`, to keep the link sweep small.

## 5. Open questions (decisions needed)

1. **`compat.rs` + `compat_run`** (RepeatMasker 60 kb batches over `search`): port onto `engine::run_on` in M8, or delete? Nothing in MaskerAide uses it.
2. **FM seeder:** `seed_fm.rs` reads `NuclDb`. Port it to `SeqDb`/`db::view` before M8 deletes `NuclDb` (keeping it under `seed-fm`, as decisions.md says), or move it to the `seed-fm` branch?
3. **Experiments left without a driver** after M8 (grouped DP/traceback, `run_subject_ref`, `TB_*`/`GROUPS`): feature-gate them as decided, even though nothing calls them, or delete them?
4. **Check bins:** keep 7 separately named bins behind `devtools` (recommended: no script changes), or merge them into `blastrs-check <sub>`?
5. **`bin/ungapped`** (rmblastn stage-by-stage digest checker): re-express over `engine::Observer`, or accept `check_cli` + `seed_scan` as the only rmblastn gates?
6. **`check_cli.sh` and `instrument_*.py`:** copy them into `tests/oracle/` and keep the originals in `~/rmfast-work` until you remove them?

### 5.1 Decisions (user, 2026-11-12)

1. `compat.rs` + `compat_run`: **deleted** in M8 (no port).
2. FM seeder (`seed_fm.rs`, `fmindex.rs`, `sais.rs`, their bins): **deprecated**, moved out of the build to `attic/seed_fm/` (not a module, not compiled) with a README: the experiment has not worked yet (locate-dominated, slower than the scan; see docs/research/seed_fm_findings.md and decisions.md open topics).
3. Driverless experiments (grouped DP/traceback, `run_subject_ref`, `GROUPS`/`TB_*` counters): same treatment as 2, to `attic/` with a note that they have not worked yet.
4. Gate checkers: kept as separate bins behind the `devtools` feature.
5. `bin/ungapped`: dropped; check_cli + seed_scan_gate are the rmblastn gates (rebuildable on the engine observer if needed).
6. `check_cli.sh` + `instrument_*.py`: copied into `tests/oracle/`; originals in `~/rmfast-work` stay until the user removes them.

Harness (user): e2e gate caches stock outputs keyed by a hash of command line, env and input files; JOBS=4 + nice stay. Later: a small archive of real outputs from a few runs.
7. Perf mode (2026-11-12): folded into the engine in M8 as (a) an opt-in unsplit-query / exact-diagonal mode and (b) the library-indexed seeder (perf.rs `WordIndex`) as a second engine seeder, chosen by input sizes and gated identical to the scan seeder in that mode. Region streaming (warm-up windows) waits for M9, where it becomes a parallel unit.
