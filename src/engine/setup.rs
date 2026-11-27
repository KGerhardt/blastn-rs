//! Per-setup lookup table and gapped parameters, and the state shared by
//! all setups of a run.

#![allow(unused_imports)]
use super::*;

pub(crate) struct GapSetup {
    pub(crate) gp: GappedParams,
    pub(crate) cut: (i32, i32, u64),
}


/// Builds the setup's lookup table. `forced` fixes a contiguous table's type
/// and size for the whole run; otherwise the setup chooses its own.
pub(crate) fn build_lookup(q: &crate::query::Query, o: &crate::cli::options::CoreOptions, segs: &[(i64, i64)],
                           forced: Option<(LutType, usize)>, keep: &mut crate::seq::keep::Keep)
                           -> Result<Lookup, String> {
    let ws = o.word_size as usize;
    Ok(if o.mb_template_length > 0 {
        let len = o.mb_template_length as usize;
        let ts = match o.mb_template_type {
            2 => vec![Template::get(ws, len, 0), Template::get(ws, len, 1)],
            t => vec![Template::get(ws, len, t as u8)],
        };
        let ts: Vec<Template> = ts.into_iter().collect::<Option<_>>().ok_or("no such discontiguous template")?;
        Lookup::discontiguous_in(q, ws, ts, segs, keep)
    } else {
        Lookup::contiguous_in(q, ws, segs, forced, keep)
    })
}

/// Search space for the statistics, from the target totals and the
/// -dbsize and -searchsp options.
pub(crate) fn search_space(r: &Resolved, totals: &crate::db::seqdb::Totals) -> params::SearchSpace {
    params::SearchSpace {
        avg_subject_len: totals.avg_len as i64,
        dbsize: r.core.db_length,
        searchsp: r.core.searchsp_eff,
        warts_and_all: r.warts_and_all,
        ..params::SearchSpace::new(totals.used_total_length, totals.used_num_seqs)
    }
}

/// State shared by every setup of a run.
pub(crate) struct Run<'p> {
    pub(crate) lo: LayerOptions,
    pub(crate) space: params::SearchSpace,
    pub(crate) user_matrix: Option<(String, NuclMatrix)>,
    pub(crate) matrix: [[i32; 16]; 16],
    pub(crate) mega: bool,
    pub(crate) db_total: i64,
    pub(crate) chunk: i64,
    pub(crate) overlap: i64,
    /// The calling thread plus its helpers from the pool.
    pub(crate) th: crate::seq::pool::Threads<'p>,
    /// `th.count()`, used for unit and group sizes.
    pub(crate) threads: usize,
    /// Gapped and traceback DP buffers. They do not depend on the query, so
    /// every setup and traceback group reuses them.
    scratch: std::sync::Mutex<Vec<super::prelim::Scratch>>,
    /// One-time costs, excluded from the part-size measurement.
    pub(crate) once: super::sizing::Once,
    /// Decoded subjects for the traceback, shared across groups and parts.
    pub(crate) subjects: super::subjcache::SubjCache,
    /// Per-thread large buffers (lookup words and chains, query kernel
    /// copies) that the next setup on the same thread reuses.
    pub(crate) keep: crate::seq::keep::Slots,
}

/// A [`Run`]'s scratch buffers, returned to it on drop.
pub(crate) struct ScratchGuard<'r> {
    run: &'r Run<'r>,
    s: Option<super::prelim::Scratch>,
}

impl std::ops::Deref for ScratchGuard<'_> {
    type Target = super::prelim::Scratch;
    fn deref(&self) -> &Self::Target {
        self.s.as_ref().unwrap()
    }
}

impl std::ops::DerefMut for ScratchGuard<'_> {
    fn deref_mut(&mut self) -> &mut Self::Target {
        self.s.as_mut().unwrap()
    }
}

impl Drop for ScratchGuard<'_> {
    fn drop(&mut self) {
        if let (Some(s), Ok(mut v)) = (self.s.take(), self.run.scratch.lock()) {
            v.push(s);
        }
    }
}

impl<'p> Run<'p> {
    pub(crate) fn new(r: &Resolved, tgt: &Target, th: crate::seq::pool::Threads<'p>) -> Result<Self, String> {
        let o = &r.core;
        let lo = LayerOptions::from_resolved(r);
        let totals = tgt.totals();
        let space = search_space(r, &totals);
        let user_matrix = match &o.matrix {
            Some(name) if !name.is_empty() => {
                let dir = r.matrix_dir.clone().or_else(|| std::env::var("BLASTMAT").ok()).unwrap_or_else(|| ".".into());
                Some((name.clone(), NuclMatrix::read(std::path::Path::new(&dir).join(name)).map_err(|e| e.to_string())?))
            }
            _ => None,
        };
        let matrix = match &user_matrix {
            Some((_, m)) => m.m,
            None => RpMatrix::new(o.reward, o.penalty).m,
        };
        let mega = matches!(r.task, Task::Megablast | Task::DcMegablast);
        // BLAST's GetDbTotalLength casts the -subject total to int.
        let db_total = match tgt {
            Target::Db(_) => totals.total_length,
            Target::Subjects(_) => totals.total_length as i32 as i64,
        };
        let chunk = crate::query::batch::chunk_size(mega)?;
        let overlap = query_layer::overlap_size()?;
        let threads = th.count();
        let keep = crate::seq::keep::Slots::new(th.pool().map_or(1, |p| p.current_num_threads()));
        Ok(Run { lo, space, user_matrix, matrix, mega, db_total, chunk, overlap, th, threads, scratch: Default::default(),
                 once: Default::default(), subjects: super::subjcache::SubjCache::new(tgt, threads, r.subject_memory), keep })
    }

    /// Takes scratch buffers from the run's pool, or allocates new ones.
    pub(crate) fn scratch(&self) -> ScratchGuard<'_> {
        let s = self.scratch.lock().ok().and_then(|mut v| v.pop()).unwrap_or_default();
        ScratchGuard { run: self, s: Some(s) }
    }

    /// Calls `f` with `q`'s statistics contexts, in a buffer reused by this
    /// thread's next setup.
    pub(crate) fn with_contexts<R>(&self, q: &crate::query::Query, f: impl FnOnce(&[params::ContextIn]) -> R) -> R {
        let mut v = self.keep.get().take(q.contexts.len(), Vec::with_capacity);
        params::query_contexts_into(q, &mut v);
        let r = f(&v);
        self.keep.get().give(v);
        r
    }

    /// Maps `f` over `items` in order on the calling thread and its helpers.
    pub(crate) fn map<T: Sync, R: Send>(&self, items: &[T], f: impl Fn(&T) -> R + Sync) -> Vec<R> {
        crate::seq::sched::fill(self.th.pool(), self.th.helpers(), items.len(), |i| f(&items[i]))
    }

    pub(crate) fn scoring<'a>(&'a self, o: &'a crate::cli::options::CoreOptions) -> params::Scoring<'a> {
        params::Scoring::from_core(o, self.user_matrix.as_ref().map(|(n, m)| (n.as_str(), m)))
    }
}
