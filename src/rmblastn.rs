//! One rmblastn call as RepeatMasker makes it, in process: its argument
//! vector and query FASTA in, its standard output (tabular rows) out,
//! byte-identical to RMBlast's `rmblastn`. Callers that run many searches
//! (MaskerAide, a separate tool) call it directly and keep opened
//! libraries in a [`Libraries`] cache.
//!
//! The search is the one engine (`blastn::engine`, task rmblastn) with
//! BLAST's front end; `BLAST_RS_LEGACY=1` selects the previous pipeline
//! (`search.rs`) while the two are compared (M8), with the support list
//! below.
//!
//! Supported: the options RepeatMasker passes (`-db -query -matrix -gapopen
//! -gapextend -word_size -xdrop_ungap -xdrop_gap -xdrop_gap_final
//! -min_raw_gapped_score -complexity_adjust -dust no -mask_level 101
//! -num_alignments -num_threads -mt_mode -outfmt`), plus `-evalue` and
//! `-out`; `-outfmt` must be one of RepeatMasker's two column lists.
//! Anything else is refused with an error rather than searched
//! differently. RepeatMasker retries a failed call with a larger word size
//! or smaller bandwidth; none of the refusals depend on those, so a refused
//! call fails on every retry.

use crate::{
    blastn::{engine::Target, frontend::Resolved},
    output::first_token,
    query::parse_fasta,
    search::{self, Library, SearchParams, Workspace},
};
use std::{
    cell::RefCell,
    collections::HashMap,
    path::{Path, PathBuf},
    sync::{Arc, Mutex},
};

/// What `rmblastn -version` prints: RepeatMasker reads the version after
/// "rmblastn:" and needs 2.13 or later for tabular output.
pub fn version() -> String {
    format!("rmblastn: 2.17.1+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"))
}

/// RepeatMasker's tabular columns, with and without the aligned sequences.
const COLUMNS: &str = "6 score perc_sub perc_query_gap perc_db_gap qseqid qstart qend qlen sstrand sseqid sstart send \
                       slen kdiv cpg_kdiv transi transv cpg_sites qseq sseq";

/// Opened libraries by `-db` path, shared by every call (and thread) that
/// names the same one. A database rebuilt at the same path (its `.nsq`
/// size or modification time changed) is opened again.
#[derive(Default)]
pub struct Libraries {
    open: Mutex<HashMap<(PathBuf, Option<(u64, std::time::SystemTime)>), Arc<Library>>>,
    targets: Mutex<HashMap<(String, Option<(u64, std::time::SystemTime)>), Arc<Target>>>,
}

fn stamp(prefix: &Path) -> Option<(u64, std::time::SystemTime)> {
    let mut nsq = prefix.as_os_str().to_owned();
    nsq.push(".nsq");
    std::fs::metadata(&nsq).ok().and_then(|m| Some((m.len(), m.modified().ok()?)))
}

impl Libraries {
    /// The engine's target for this call's `-db`, opened on first use.
    fn target(&self, r: &Resolved) -> Result<Arc<Target>, String> {
        let name = match &r.target {
            crate::blastn::frontend::Target::Db(n) => n.clone(),
            _ => return Err("-db is required".into()),
        };
        let key = (name.clone(), stamp(Path::new(&name)));
        if let Some(t) = self.targets.lock().unwrap().get(&key) {
            return Ok(t.clone());
        }
        let t = Arc::new(Target::open(r)?);
        Ok(self.targets.lock().unwrap().entry(key).or_insert(t).clone())
    }

    /// The library at `prefix`, opened and indexed on first use.
    pub fn get(&self, prefix: &Path) -> std::io::Result<Arc<Library>> {
        let key = (prefix.to_path_buf(), stamp(prefix));
        if let Some(l) = self.open.lock().unwrap().get(&key) {
            return Ok(l.clone());
        }
        // opened outside the lock (indexing takes a while); a concurrent
        // first use of the same library may open it twice, keeping one
        let l = Arc::new(Library::open(prefix)?);
        Ok(self.open.lock().unwrap().entry(key).or_insert(l).clone())
    }
}

thread_local! {
    static WORKSPACE: RefCell<Workspace> = RefCell::new(Workspace::default());
}

/// The value of option `name` ("-name value" or "-name=value").
fn opt<'a>(args: &'a [String], name: &str) -> Option<&'a str> {
    let mut it = args.iter();
    while let Some(a) = it.next() {
        if a == name {
            return it.next().map(|s| s.as_str());
        }
        if let Some(v) = a.strip_prefix(name).and_then(|r| r.strip_prefix('=')) {
            return Some(v);
        }
    }
    None
}

/// The call's output file (`-out`), if any; else its rows go to stdout.
pub fn out_path(args: &[String]) -> Option<&str> {
    opt(args, "-out")
}

/// The call's query: `Some(path)` for `-query <file>`, `None` for
/// standard input (`-query -` or no `-query`).
pub fn query_path(args: &[String]) -> Option<&str> {
    opt(args, "-query").filter(|&p| p != "-")
}

/// One call: `args` as rmblastn gets them (without the program name), the
/// matrix directory (`$BLASTMAT`), and the query FASTA text. Returns the
/// tabular rows, or the error rmblastn would exit on.
pub fn call(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<Vec<u8>, String> {
    if std::env::var_os("BLAST_RS_LEGACY").is_some() {
        return call_legacy(args, matrix_dir, query, libs);
    }
    use crate::blastn::{engine, frontend, query_layer, tabular};
    let mut r = frontend::resolve_program(frontend::Program::Rmblastn, args).map_err(|e| e.msg)?;
    r.matrix_dir = Some(matrix_dir.to_string_lossy().into_owned());
    let tgt = libs.target(&r)?;
    let recs = query_layer::read_bytes_rmblast(query, r.query_loc);
    let db_arg = match &r.target {
        frontend::Target::Db(n) => n.trim().to_string(),
        frontend::Target::Subject { path, .. } => format!("User specified sequence set (Input: {path})"),
    };
    let mut tw = tabular::TabularWriter::new(&r, &db_arg);
    let mut out = Vec::new();
    tw.start(&mut out);
    engine::run_on(&r, recs, &tgt, engine::RunOptions::default(), &mut (), &mut |t, recs, range, hits| {
        tw.batch(&mut out, t, recs, range, &hits)
    })?;
    tw.finish(&mut out);
    Ok(out)
}

/// The previous pipeline (`search.rs`), for comparison until it is deleted.
pub fn call_legacy(args: &[String], matrix_dir: &Path, query: &[u8], libs: &Libraries) -> Result<Vec<u8>, String> {
    let p = SearchParams::from_rmblastn_args(args, matrix_dir)?;
    let db = opt(args, "-db").ok_or("-db is required")?;
    let lib = libs.get(Path::new(db)).map_err(|e| format!("cannot open database {db}: {e}"))?;

    // output columns: RepeatMasker's list, or the same without qseq sseq
    let fmt = opt(args, "-outfmt").ok_or("-outfmt is required (RepeatMasker's tabular columns)")?;
    let fmt = fmt.split_whitespace().collect::<Vec<_>>().join(" ");
    let with_seqs = if fmt == COLUMNS {
        true
    } else if fmt == COLUMNS.strip_suffix(" qseq sseq").unwrap() {
        false
    } else {
        return Err(format!("-outfmt \"{fmt}\" is not supported (only RepeatMasker's column lists)"));
    };
    // hit lists are never pruned: refuse a limit that could prune
    // (rmblastn's default is 500)
    let limit: i64 = match opt(args, "-num_alignments") {
        Some(v) => v.parse().map_err(|_| format!("bad -num_alignments {v}"))?,
        None => 500,
    };
    if limit < lib.db.num_seqs() as i64 {
        return Err(format!("-num_alignments {limit} is below the database's {} sequences (hit-list pruning is not \
                            ported)", lib.db.num_seqs()));
    }

    let (titles, seqs) = parse_fasta(query);
    let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
    let ids: Vec<&[u8]> = titles.iter().map(|t| first_token(t)).collect();
    let hits = WORKSPACE.with_borrow_mut(|w| search::search_call_with(&lib, &p, &qs, w, &mut ()));
    let mut rows = Vec::new();
    search::write_tabular(&mut rows, &lib, &ids, &qs, &hits);
    if !with_seqs {
        // drop the last two columns of each row
        let mut cut = Vec::with_capacity(rows.len());
        for line in rows.split_inclusive(|&b| b == b'\n') {
            let tabs: Vec<usize> = line.iter().enumerate().filter(|(_, b)| **b == b'\t').map(|(i, _)| i).collect();
            cut.extend_from_slice(&line[..tabs[tabs.len() - 2]]);
            cut.push(b'\n');
        }
        rows = cut;
    }
    Ok(rows)
}
