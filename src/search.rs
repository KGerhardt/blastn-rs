//! The whole rmblastn search as a library call: a library opened and
//! indexed once, parameters taken from rmblastn's command line, and
//! `search_call`, which gives exactly what one rmblastn invocation on those
//! query sequences would report, as structs rather than text
//! (`write_tabular` makes the text).
//!
//! One call runs the stages in order for each query batch (batches sized
//! by `CBatchSizeMixer`, as rmblastn does): seeding, the ungapped stage,
//! the gapped stage, the purge, traceback, and the final ordering. All
//! parameters are derived from the call's arguments and the library.
//!
//! An `Observer` sees each stage's intermediate results (the checker uses
//! it to compare them with BLAST's digests); `()` observes nothing and
//! compiles away.

use crate::{
    batch::{BatchSizeMixer, take_batch},
    blastdb::NuclDb,
    gapped::{self, GappedParams, Hsp, InitHsp, Try},
    gapped_simd,
    matrix::NuclMatrix,
    output::{self, HitList},
    params::{self, BatchParams, ContextParams, ScoreMode, Scoring, SearchSpace, TracebackParams},
    query::{BLASTNA_COMPLEMENT, Query},
    seed::{self, Hit, LibIndex, SeedParams},
    traceback::{self, TbHsp, TbParams, TbTry},
    ungapped::{self, Extension, UngappedParams},
};
use std::{collections::BTreeMap, io, path::Path};

/// A repeat library: the BLAST database, its seed index and its subject
/// IDs, built once and shared read-only by every search.
pub struct Library {
    pub db: NuclDb,
    idx: LibIndex,
    total_len: i64,
    ids: Vec<Vec<u8>>,
}

impl Library {
    /// Open the BLAST database `<prefix>.{nin,nsq,nhr}` and index it.
    pub fn open(prefix: impl AsRef<Path>) -> io::Result<Self> {
        Self::from_db(NuclDb::open(prefix)?)
    }

    pub fn from_db(db: NuclDb) -> io::Result<Self> {
        let idx = LibIndex::build(&db);
        let total_len = (0..db.num_seqs()).map(|i| db.len(i) as i64).sum();
        let ids = (0..db.num_seqs())
            .map(|i| db.title(i).map(|t| output::first_token(t).to_vec()))
            .collect::<io::Result<_>>()?;
        Ok(Library { db, idx, total_len, ids })
    }

    /// The subject's ID as rmblastn prints it (its title's first token).
    pub fn id(&self, oid: u32) -> &[u8] {
        &self.ids[oid as usize]
    }

    /// Total bases in the library.
    pub fn total_len(&self) -> i64 {
        self.total_len
    }
}

/// How the gapped stage runs its DPs (same results either way).
#[derive(Clone, Copy, Debug, Default, PartialEq, Eq)]
pub enum GappedEngine {
    /// many DPs at once in SIMD lanes
    #[default]
    Lanes,
    /// one DP at a time
    Scalar,
    /// experiment: one DP at a time, each subject's HSPs split into groups
    /// that can't interact (`gapped::run_subject_grouped`)
    Grouped,
}

/// A search's parameters, as rmblastn's command line gives them.
pub struct SearchParams {
    /// `-matrix` as given (RMBlast's statistics table is keyed by it)
    pub matrix_name: String,
    matrix: NuclMatrix,
    pub gap_open: i32,
    pub gap_extend: i32,
    pub word_size: usize,
    pub xdrop_ungap: i32,
    pub xdrop_gap: i32,
    pub xdrop_gap_final: i32,
    pub min_raw_gapped_score: i32,
    /// `-evalue`
    pub expect: f64,
    /// `-complexity_adjust`: (the matrix's lambda, its base frequencies)
    complexity: Option<(f64, [f64; 16])>,
    pub gapped_engine: GappedEngine,
    /// Experiment, not rmblastn's behaviour: track ungapped diagonals
    /// exactly instead of with BLAST's aliasing tables.
    pub exact_diagonals: bool,
}

impl SearchParams {
    /// From rmblastn's arguments (the options RepeatMasker passes), with
    /// `-matrix` read from `matrix_dir` (BLASTMAT). Input/output and
    /// threading options (`-db`, `-query`, `-out`, `-outfmt`, `-num_threads`,
    /// `-mt_mode`, `-num_alignments`) are accepted and ignored here (the
    /// `rmblastn` binary checks the ones that matter); options that would
    /// change the search in ways not ported are refused.
    pub fn from_rmblastn_args<S: AsRef<str>>(args: &[S], matrix_dir: impl AsRef<Path>) -> Result<Self, String> {
        let mut vals: BTreeMap<&str, &str> = BTreeMap::new();
        let mut complexity = false;
        let mut i = 0;
        while i < args.len() {
            // "-name value", or "-name=value" as one argument
            let (a, inline) = match args[i].as_ref().split_once('=') {
                Some((a, v)) => (a, Some(v)),
                None => (args[i].as_ref(), None),
            };
            match a {
                "-complexity_adjust" if inline.is_none() => complexity = true,
                "-matrix" | "-gapopen" | "-gapextend" | "-word_size" | "-xdrop_ungap" | "-xdrop_gap"
                | "-xdrop_gap_final" | "-min_raw_gapped_score" | "-evalue" | "-dust" | "-mask_level" | "-db"
                | "-query" | "-out" | "-outfmt" | "-num_threads" | "-mt_mode" | "-num_alignments" => {
                    let v = match inline {
                        Some(v) => v,
                        None => {
                            i += 1;
                            args.get(i).ok_or_else(|| format!("{a} needs a value"))?.as_ref()
                        }
                    };
                    vals.insert(a, v);
                }
                _ => return Err(format!("unsupported rmblastn option {}", args[i].as_ref())),
            }
            i += 1;
        }
        if let Some(d) = vals.get("-dust").filter(|&&d| d != "no") {
            return Err(format!("-dust {d} is not supported (only -dust no)"));
        }
        if let Some(m) = vals.get("-mask_level").filter(|&&m| m != "101") {
            return Err(format!("-mask_level {m} is not supported (only 101, off)"));
        }
        let need = |k: &str| vals.get(k).copied().ok_or_else(|| format!("{k} is required"));
        let int = |k: &str| need(k)?.parse::<i32>().map_err(|_| format!("bad {k}"));
        let matrix_name = need("-matrix")?.to_string();
        let matrix = NuclMatrix::read(matrix_dir.as_ref().join(&matrix_name))
            .map_err(|e| format!("matrix {matrix_name}: {e}"))?;
        let expect = match vals.get("-evalue") {
            Some(e) => e.parse().map_err(|_| "bad -evalue".to_string())?,
            None => 10.0,
        };
        let word_size = int("-word_size")?;
        if word_size < 4 {
            return Err("-word_size must be at least 4".into());
        }
        let complexity =
            complexity.then(|| (traceback::complexity_lambda(&matrix.m, &matrix.freqs), matrix.freqs));
        Ok(SearchParams {
            matrix_name,
            matrix,
            gap_open: int("-gapopen")?,
            gap_extend: int("-gapextend")?,
            word_size: word_size as usize,
            xdrop_ungap: int("-xdrop_ungap")?,
            xdrop_gap: int("-xdrop_gap")?,
            xdrop_gap_final: int("-xdrop_gap_final")?,
            min_raw_gapped_score: int("-min_raw_gapped_score")?,
            expect,
            complexity,
            gapped_engine: GappedEngine::default(),
            exact_diagonals: false,
        })
    }

    pub fn matrix(&self) -> &NuclMatrix {
        &self.matrix
    }

    pub fn complexity_adjust(&self) -> bool {
        self.complexity.is_some()
    }

    pub(crate) fn scoring(&self) -> Scoring<'_> {
        Scoring {
            mode: ScoreMode::Matrix { name: &self.matrix_name, matrix: &self.matrix, user_ka: None },
            gap_open: self.gap_open,
            gap_extend: self.gap_extend,
            gapped: true,
            xdrop_ungap: self.xdrop_ungap as f64,
            xdrop_gap: self.xdrop_gap as f64,
            xdrop_gap_final: self.xdrop_gap_final as f64,
            gap_trigger: 27.0,
            min_raw_gapped_score: self.min_raw_gapped_score,
            expect: self.expect,
        }
    }

    /// The batch's derived parameters for these query contexts.
    pub(crate) fn batch_params(&self, lib: &Library, contexts: &[params::ContextIn]) -> BatchParams {
        let space = SearchSpace::new(lib.total_len, lib.db.num_seqs() as i32);
        params::derive_batch(&self.scoring(), contexts, &space).expect("matrix scoring derives its parameters")
    }

    /// The gapped stage's parameters for a batch.
    pub(crate) fn gapped_params(&self, bp: &BatchParams) -> GappedParams {
        GappedParams { cutoff: bp.hit_cutoff.clone(),
                       ..GappedParams::new(&self.matrix.m, self.gap_open, self.gap_extend, bp.gap_x_dropoff, 0, 0) }
    }
}

/// Per-thread working memory, reused across calls.
#[derive(Default)]
pub struct Workspace {
    pub(crate) dp: gapped::Workspace,
    pub(crate) lanes: gapped_simd::Engine,
    seed_scratch: Vec<(u32, u32, u32, Hit)>,
    hits: Vec<Hit>,
    exts: Vec<Extension>,
}

impl Workspace {
    /// The lane engine's counters (vector steps, sweeps, re-centrings,
    /// evictions); zero unless built with the `kstats` feature.
    pub fn lane_counts(&self) -> (u64, u64, u64, u64) {
        self.lanes.counts
    }
}

/// One query batch's derived parameters, shown to an `Observer`.
pub struct BatchInfo<'a> {
    /// index of the batch's first query in the call
    pub first: usize,
    pub query: &'a Query,
    pub seed: &'a SeedParams,
    pub context: &'a ContextParams,
    pub ungapped: &'a UngappedParams,
    pub gapped: &'a GappedParams,
    pub traceback: &'a TbParams,
    pub stats: &'a TracebackParams,
}

/// Sees each stage's results, batch by batch. Seeding and the ungapped
/// stage run a block of subjects at a time, so `seeds` and `extensions`
/// come once per block (in subject order), then `ungapped_done`. Query
/// indices in `traced` are within the batch; `gapped` gets each subject's
/// initial HSPs in the order the stage sorted them.
#[allow(unused_variables)]
pub trait Observer {
    fn batch(&mut self, b: &BatchInfo) {}
    fn seeds(&mut self, hits: &[Hit]) {}
    fn extensions(&mut self, exts: &[Extension]) {}
    fn ungapped_done(&mut self) {}
    fn gapped(&mut self, oid: u32, inits: &[InitHsp], tries: &[Try], hsps: &[Hsp]) {}
    fn prelim(&mut self, oid: u32, list: &[Hsp]) {}
    fn traced(&mut self, oid: u32, query: u32, tries: &[TbTry], hsps: &[TbHsp]) {}
    fn batch_done(&mut self) {}
}

impl Observer for () {}

/// What one rmblastn call reports for `seqs` (blastna, as
/// `query::encode` makes them): for each query, its subjects' hit lists in
/// rmblastn's output order. Each HSP's `context` is 0 for the plus strand
/// and 1 for the minus strand, where its query coordinates are on the
/// reverse complement.
pub fn search_call(lib: &Library, p: &SearchParams, seqs: &[&[u8]]) -> Vec<Vec<HitList>> {
    search_call_with(lib, p, seqs, &mut Workspace::default(), &mut ())
}

pub fn search_call_with<O: Observer>(lib: &Library, p: &SearchParams, seqs: &[&[u8]], w: &mut Workspace,
                                     obs: &mut O) -> Vec<Vec<HitList>> {
    let mut out: Vec<Vec<HitList>> = seqs.iter().map(|_| Vec::new()).collect();
    let lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    let db = &lib.db;
    let mut mixer = BatchSizeMixer::for_db(lib.total_len);
    let mut size = mixer.batch_size(None);
    let mut next = 0;
    while next < seqs.len() {
        let first = next;
        next += take_batch(&lens[next..], size);
        let q = Query::from_seqs(&seqs[first..next]);
        let sp = SeedParams::for_query(&q, p.word_size);
        let bp = p.batch_params(lib, &params::query_contexts(&q));
        let up = UngappedParams { matrix: p.matrix.m, x_dropoff: bp.context.x_dropoff.clone(),
                                  cutoff: bp.context.cutoff.clone() };
        let gp = p.gapped_params(&bp);
        let tp = traceback_params(p, &gp, &bp);
        obs.batch(&BatchInfo { first, query: &q, seed: &sp, context: &bp.context, ungapped: &up, gapped: &gp,
                               traceback: &tp, stats: &bp.stats });

        // seeding and the ungapped stage, one block of subjects at a time;
        // only the saved extensions are kept
        let words = seed::QueryWords::new(&q, &sp);
        let table = ungapped::ContextWords { q: &q, word_size: sp.word_size, lut: sp.lut };
        let mut ug = ungapped::Ungapped::with_diagonals(&q, &sp, &up, &table, p.exact_diagonals);
        let mut by_oid: BTreeMap<u32, Vec<InitHsp>> = BTreeMap::new();
        let mut saved = 0usize;
        for block in lib.idx.blocks() {
            w.hits.clear();
            seed::find_hits_block(db, &lib.idx, &q, &sp, &words, block, &mut w.seed_scratch, &mut w.hits);
            obs.seeds(&w.hits);
            w.exts.clear();
            ug.run(db, block.oids.clone(), &w.hits, &mut w.exts);
            obs.extensions(&w.exts);
            for e in w.exts.iter().filter(|e| e.saved) {
                by_oid.entry(e.oid).or_default().push(InitHsp::from(e));
                saved += 1;
            }
        }
        obs.ungapped_done();

        // the gapped stage on each subject's saved extensions
        let oids: Vec<u32> = by_oid.keys().copied().collect();
        let mut subjects: Vec<(&[u8], Vec<InitHsp>)> =
            by_oid.into_iter().map(|(o, v)| (db.bases(o as usize), v)).collect();
        let results = match p.gapped_engine {
            GappedEngine::Scalar => subjects
                .iter_mut()
                .map(|(sb, inits)| gapped::run_subject::<false>(&mut w.dp, &gp, &q, sb, inits))
                .collect(),
            GappedEngine::Lanes => gapped::run_subjects_simd(&mut w.lanes, &mut w.dp, &gp, &q, &mut subjects),
            GappedEngine::Grouped => subjects
                .iter_mut()
                .map(|(sb, inits)| gapped::run_subject_grouped(&mut w.dp, &gp, &q, sb, inits))
                .collect(),
        };
        for ((oid, (_, inits)), (tries, hsps)) in oids.iter().zip(&subjects).zip(&results) {
            obs.gapped(*oid, inits, tries, hsps);
        }
        drop(subjects);

        // purge, then traceback per (query, subject) list: on the lane
        // engine, every list's DPs at once, then each list replayed
        let mut subjects: Vec<(u32, Vec<u8>, Vec<(u32, Vec<Hsp>)>)> = Vec::new();
        for (oid, (_, mut list)) in oids.iter().zip(results) {
            gapped::finish_prelim(&mut list, gp.cutoff[0]);
            obs.prelim(*oid, &list);
            if list.is_empty() {
                continue;
            }
            let mut queries: BTreeMap<u32, Vec<Hsp>> = BTreeMap::new();
            for h in &list {
                queries.entry(h.context as u32 / 2).or_default().push(*h);
            }
            subjects.push((*oid, db.blastna(*oid as usize), queries.into_iter().collect()));
        }
        let traced: Vec<(Vec<TbHsp>, Vec<TbTry>)> = match p.gapped_engine {
            GappedEngine::Lanes => {
                let jobs: Vec<(&[u8], &[Hsp])> = subjects.iter()
                    .flat_map(|(_, sb, qs)| qs.iter().map(move |(_, ql)| (&sb[..], &ql[..])))
                    .collect();
                traceback::traceback_lists(&mut w.lanes, &tp, &q, &jobs)
            }
            GappedEngine::Scalar => subjects.iter()
                .flat_map(|(_, sb, qs)| qs.iter().map(move |(_, ql)| (sb, ql)))
                .map(|(sb, ql)| traceback::traceback_list(&tp, &q, sb, ql))
                .collect(),
            GappedEngine::Grouped => subjects.iter()
                .flat_map(|(_, sb, qs)| qs.iter().map(move |(_, ql)| (sb, ql)))
                .map(|(sb, ql)| (traceback::traceback_list_grouped(&tp, &q, sb, ql), Vec::new()))
                .collect(),
        };
        let mut traced = traced.into_iter();
        for (oid, _, qs) in &subjects {
            for (qi, _) in qs {
                let (fin, tries) = traced.next().unwrap();
                obs.traced(*oid, *qi, &tries, &fin);
                out[first + *qi as usize].push(HitList { oid: *oid, hsps: fin });
            }
        }
        for lists in &mut out[first..next] {
            *lists = output::order_hit_lists(std::mem::take(lists));
            for h in lists.iter_mut().flat_map(|l| l.hsps.iter_mut()) {
                h.context &= 1;
            }
        }
        obs.batch_done();
        size = mixer.batch_size(Some(saved as i32));
    }
    out
}

/// Traceback's parameters for a batch.
pub(crate) fn traceback_params(p: &SearchParams, gp: &GappedParams, bp: &BatchParams) -> TbParams {
    let stats: &TracebackParams = &bp.stats;
    TbParams {
        m: p.matrix.m,
        gap_open: p.gap_open,
        gap_extend: p.gap_extend,
        x_dropoff: bp.gap_x_dropoff_final,
        cutoff: bp.hit_cutoff.clone(),
        min_diag_separation: gp.min_diag_separation,
        complexity: p.complexity,
        reward: 0,
        expect: p.expect,
        karlin: stats.karlin.clone(),
        eff_searchsp: stats.eff_searchsp.clone(),
        round_down: bp.round_down,
        greedy: None,
        percent_identity: 0.0,
    }
}

/// rmblastn's tabular output (RepeatMasker's `-outfmt 6 ...` columns) for
/// a call's results: `ids` are the queries' IDs (their FASTA deflines'
/// first tokens), `seqs` their bases (blastna).
pub fn write_tabular(out: &mut Vec<u8>, lib: &Library, ids: &[&[u8]], seqs: &[&[u8]], hits: &[Vec<HitList>]) {
    for ((qid, plus), lists) in ids.iter().zip(seqs).zip(hits) {
        if lists.is_empty() {
            continue;
        }
        let minus: Vec<u8> = plus.iter().rev().map(|&b| BLASTNA_COMPLEMENT[b as usize]).collect();
        for l in lists {
            let sb = lib.db.blastna(l.oid as usize);
            for h in &l.hsps {
                let m = h.context == 1;
                let q_ctx = if m { &minus[..] } else { plus };
                output::format_row(out, h, qid, q_ctx, 0, plus.len() as i32, m, lib.id(l.oid), &sb);
            }
        }
    }
}
