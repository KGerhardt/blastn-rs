//! Runs a search into a result file. Rows are built on the search threads
//! and written in completion order; the file's order index restores query
//! order. Used by `blastn` and `rmblastn` both for result files and for
//! text output, which is rendered from the kept file. With `-procs`, the
//! search runs in worker processes ([`crate::engine::procs`]) and this
//! process writes their batches.

use std::sync::Mutex;

use super::StoreSpec;
use super::writer::{StoreBatch, StoreRows, StoreWriter};
use crate::cli::frontend::Resolved;
use crate::engine::{self, QueryHits, RunOptions, Target};
use crate::query::window::QueryWindow;

/// A pool of row builders, one per search thread. They are made up front
/// because the writer that creates them lives on the writer thread.
pub(crate) struct Builders<'a> {
    free: Mutex<Vec<StoreRows<'a>>>,
}

impl<'a> Builders<'a> {
    /// For `threads` search threads and the caller.
    pub(crate) fn new(sw: &StoreWriter<'a>, threads: usize) -> Result<Self, String> {
        let free = (0..threads.max(1) + 1).map(|_| sw.rows()).collect::<Result<Vec<_>, String>>()?;
        Ok(Builders { free: Mutex::new(free) })
    }

    pub(crate) fn build(&self, tgt: &Target, recs: &QueryWindow, range: std::ops::Range<usize>, hits: &[QueryHits])
             -> Result<StoreBatch, String> {
        let mut b = self.free.lock().unwrap_or_else(|e| e.into_inner()).pop().ok_or("no free row builder")?;
        let r = b.build(tgt, recs, range, hits);
        self.free.lock().unwrap_or_else(|e| e.into_inner()).push(b);
        r
    }
}

/// Searches `r.query` into `sw`. Pass `tgt` if the target is already open,
/// as rmblastn does for its libraries; otherwise it is opened here.
pub fn search(r: &Resolved, tgt: Option<&Target>, mut sw: StoreWriter, spec: &StoreSpec) -> Result<(), String> {
    let cap = 2 * r.threads.max(1);
    if let Some(procs) = engine::procs::plan(r)? {
        let opened;
        let tgt = match tgt {
            Some(t) => t,
            None => {
                opened = Target::open(r)?;
                &opened
            }
        };
        let (hs, qs) = sw.schemas();
        let decode = |b: &[u8]| StoreBatch::decode(b, &hs, qs.as_ref());
        engine::procs::run_parent(r, tgt, &procs, &encode_spec(spec), &decode, &mut |t, b| sw.append(t, b))?;
        return sw.finish();
    }
    let builders = Builders::new(&sw, r.threads)?;
    let each = |t: &Target, recs: &QueryWindow, range: std::ops::Range<usize>, hits: &[QueryHits]| {
        builders.build(t, recs, range, hits)
    };
    match tgt {
        None => engine::run_drained(r, RunOptions::default(), &mut (), &each, &mut |t, b| sw.append(t, b), cap)?,
        Some(tgt) => {
            let th = crate::seq::pool::Threads::process(r.threads)?;
            engine::run_file_drained(r, tgt, th, RunOptions::default(), &mut (), &each, &mut |t, b| sw.append(t, b), cap)?
        }
    };
    sw.finish()
}

/// [`search`] with queries read from `src` instead of `r.query`, for
/// library callers with in-memory FASTA/FASTQ. `size` is its length if
/// known. Always runs in one process.
pub fn search_reader(r: &Resolved, tgt: Option<&Target>, mut sw: StoreWriter, src: Box<dyn std::io::Read + Send>,
                     size: Option<u64>) -> Result<(), String> {
    engine::procs::in_process(r)?;
    let cap = 2 * r.threads.max(1);
    let opened;
    let tgt = match tgt {
        Some(t) => t,
        None => {
            opened = Target::open(r)?;
            &opened
        }
    };
    let builders = Builders::new(&sw, r.threads)?;
    let each = |t: &Target, recs: &QueryWindow, range: std::ops::Range<usize>, hits: &[QueryHits]| {
        builders.build(t, recs, range, hits)
    };
    let th = crate::seq::pool::Threads::process(r.threads)?;
    engine::run_reader_drained(r, tgt, th, RunOptions::default(), src, size, &mut (), &each,
                               &mut |t, b| sw.append(t, b), cap)?;
    sw.finish()
}

/// Body of a `-procs` worker process. The parent sets its threads and
/// subject memory budget, and receives its batches.
pub fn worker(mut r: Resolved, tgt: Option<&Target>) -> Result<(), String> {
    // Open the target while the parent reads the start of the input.
    let opened;
    let tgt = match tgt {
        Some(t) => t,
        None => {
            opened = Target::open(&r)?;
            &opened
        }
    };
    let init = engine::procs::worker_init()?;
    r.threads = init.threads;
    r.subject_memory = Some(init.subject_bytes);
    let spec = decode_spec(&init.extra)?;
    let sw = StoreWriter::detached(&r, &spec)?;
    let builders = Builders::new(&sw, r.threads)?;
    let sender = sw.sender();
    let each = |t: &Target, recs: &QueryWindow, range: std::ops::Range<usize>, hits: &[QueryHits]| {
        let mut v = Vec::new();
        sender.send(builders.build(t, recs, range, hits)?, &mut v)?;
        Ok(v)
    };
    engine::procs::run_worker(&r, tgt, &init, &each)
}

/// The part of the request a worker needs. For Parquet the worker sends
/// encoded row groups, and the parent writes the file.
fn encode_spec(spec: &StoreSpec) -> Vec<u8> {
    let f = [super::Format::Parquet, super::Format::Arrow, super::Format::Sqlite].iter().position(|f| *f == spec.format);
    let mut v = vec![u8::from(spec.queries), f.unwrap() as u8];
    for c in &spec.columns {
        v.extend_from_slice(c.as_bytes());
        v.push(0);
    }
    v
}

fn decode_spec(b: &[u8]) -> Result<StoreSpec, String> {
    let [q, f, cols @ ..] = b else { return Err("worker: no output request".into()) };
    let format = *[super::Format::Parquet, super::Format::Arrow, super::Format::Sqlite].get(*f as usize)
        .ok_or("worker: an unknown output format")?;
    let columns = cols.split(|&c| c == 0).filter(|c| !c.is_empty())
        .map(|c| String::from_utf8_lossy(c).into_owned()).collect();
    Ok(StoreSpec { format, path: String::new(), columns, queries: *q != 0 })
}

#[cfg(test)]
mod tests {
    #[test]
    fn spec_round_trips() {
        let s = super::StoreSpec { format: super::super::Format::Parquet, path: String::new(),
                                   columns: vec!["std".into(), "qlen".into()], queries: true };
        assert_eq!(super::decode_spec(&super::encode_spec(&s)).unwrap(), s);
        let s = super::StoreSpec { format: super::super::Format::Sqlite, ..s };
        assert_eq!(super::decode_spec(&super::encode_spec(&s)).unwrap(), s);
    }
}
