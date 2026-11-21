//! `blastres view <store> -outfmt 0`: a search's result database as
//! BLAST's pairwise report (docs/plans/alignment_output.md §3), byte for
//! byte what stock `blastn -outfmt 0` writes for the same search.
//!
//! Nothing beyond the default store is read from the file: the rows (in
//! BLAST's order, by the order index) give the HSPs and btop the
//! alignments; everything else is recomputed from the run's metadata by
//! the search's own code:
//! - the options: the recorded command line, resolved again by the front
//!   end (relative paths taken from the recorded working directory);
//! - the query records (titles, lengths, letters) from the query file;
//! - the masks the report shows in lower case: `stored_masks`, the masks
//!   the search stores for each query (DUST and the other maskers, lower
//!   case under `-lcase_masking`);
//! - the per-query Karlin blocks and effective search space: the
//!   engine's `derive_batch` on the query laid out alone, which gives
//!   every query the values its search used (they depend only on the
//!   query, the options and the database totals, not on the batch);
//! - subject definition lines and lengths, the database's title, size and
//!   date from the database.

use arrow_array::cast::AsArray;
use arrow_array::types::{Float64Type, Int32Type, UInt32Type};
use arrow_array::{Array, RecordBatch};
use std::io::Write;

use super::Results;
use super::view::{QuerySeqs, ViewOptions, recorded_query};
use crate::cli::frontend::{Program, Resolved, Target as CliTarget};
use crate::db::target::Target;
use crate::output::pairwise::{self as pw, Hsp, Ka, QueryStats, RunFacts, Subject};
use crate::query::layer as ql;
use crate::scoring::params;

/// Options that change the report's layout, refused (not ported).
const LAYOUT_OPTIONS: &[&str] = &["-html", "-show_gis", "-sorthits", "-sorthsps"];
/// Options naming files, read relative to the search's working directory.
const PATH_OPTIONS: &[&str] = &["-gilist", "-seqidlist", "-negative_gilist", "-negative_seqidlist", "-taxidlist",
                                "-negative_taxidlist", "-window_masker_db", "-filtering_db"];

fn s(v: &serde_json::Value, k: &str) -> Option<String> {
    v.get(k).and_then(|x| x.as_str()).map(String::from)
}

/// The value of `-name` in `argv` (both `-name v` and `-name=v`) replaced
/// by `f(value)`.
fn rewrite(argv: &mut [String], name: &str, mut f: impl FnMut(&str) -> String) {
    let eq = format!("{name}=");
    let mut i = 0;
    while i < argv.len() {
        if argv[i] == name && i + 1 < argv.len() {
            argv[i + 1] = f(&argv[i + 1]);
            i += 1;
        } else if let Some(v) = argv[i].strip_prefix(&eq) {
            argv[i] = format!("{eq}{}", f(v));
        }
        i += 1;
    }
}

/// The run's options, resolved again from its recorded command line, with
/// the query file and database located for the view, and its
/// `-line_length` (alignment columns per line; tabular output ignores it).
fn resolve_run(run: &serde_json::Value, o: &ViewOptions) -> Result<(Resolved, usize), String> {
    if s(run, "source").as_deref() != Some("search") || s(run, "program").as_deref() != Some("blastn") {
        return Err("-outfmt 0 needs a blastn search's own result file (not an import, a merge or an rmblastn run)".into());
    }
    let given: Vec<String> = run
        .get("command_line")
        .and_then(|c| c.as_array())
        .ok_or("the file does not record the search's command line")?
        .iter()
        .filter_map(|x| x.as_str().map(String::from))
        .collect();
    if let Some(x) = given.iter().find(|a| LAYOUT_OPTIONS.iter().any(|l| a == l || a.starts_with(&format!("{l}=")))) {
        return Err(format!("-outfmt 0: the search was given {x}, a pairwise layout option blast-rs does not port"));
    }
    let mut argv = crate::output::store::split_search_args(&given)?.argv;
    let mut line = pw::ALIGN_LINE;
    rewrite(&mut argv, "-line_length", |v| {
        line = v.trim().parse().unwrap_or(0);
        v.to_string()
    });
    let cwd = s(run, "cwd").map(std::path::PathBuf::from);
    let here = |p: &str| -> String {
        match &cwd {
            Some(c) if std::path::Path::new(p).is_relative() && c.join(p).exists() => c.join(p).to_string_lossy().into_owned(),
            _ => p.to_string(),
        }
    };
    for name in PATH_OPTIONS {
        rewrite(&mut argv, name, &here);
    }
    let query = match &o.query {
        Some(q) => q.clone(),
        None => recorded_query(run)?,
    };
    rewrite(&mut argv, "-query", |_| query.clone());
    let db = match &o.db {
        Some(d) => d.clone(),
        None => {
            let d = run.get("database").cloned().unwrap_or_default();
            let name = s(&d, "db").ok_or("-outfmt 0 needs a database search (not -subject)")?;
            let first = d.get("files").and_then(|f| f.as_array()).and_then(|f| f.first()).and_then(|f| s(f, "abs"));
            match first {
                // the database's files as the search found them
                Some(abs) => {
                    let mut p = abs.clone();
                    for ext in [".00.nin", ".00.nsq", ".nal", ".nin", ".nsq"] {
                        if let Some(x) = abs.strip_suffix(ext) {
                            p = x.to_string();
                            break;
                        }
                    }
                    p
                }
                None => name,
            }
        }
    };
    rewrite(&mut argv, "-db", |_| db.clone());
    let r = crate::cli::frontend::resolve_program(Program::Blastn, &argv).map_err(|e| e.msg)?;
    if !matches!(r.target, CliTarget::Db(_)) {
        return Err("-outfmt 0 needs a database search: the -subject report is not ported".into());
    }
    if r.db_mask.is_some() {
        return Err("-outfmt 0: the report of a -db_soft_mask / -db_hard_mask search is not ported".into());
    }
    if r.core.matrix.as_deref().is_some_and(|m| !m.is_empty()) {
        return Err("-outfmt 0: the report of a -matrix search is not ported".into());
    }
    if line == 0 {
        return Err("-line_length: not a positive count".into());
    }
    Ok((r, line))
}

/// `CSeqDB::GetDate`: the volumes' dates, the latest when they differ.
fn db_date(db: &crate::db::seqdb::SeqDb) -> String {
    let parse = |d: &str| chrono::NaiveDateTime::parse_from_str(&d.split_whitespace().collect::<Vec<_>>().join(" "),
                                                                  "%b %d, %Y %I:%M %p").ok();
    let mut date = String::new();
    for v in &db.volumes {
        let d = String::from_utf8_lossy(&v.date).trim_end_matches('\0').to_string();
        if date.is_empty() {
            date = d;
        } else if d != date {
            if let (Some(a), Some(b)) = (parse(&date), parse(&d)) {
                if b > a {
                    date = d;
                }
            }
        }
    }
    date
}

/// One stored row.
struct Row {
    qi: u32,
    oid: u32,
    qstart: u32,
    qend: u32,
    sstart: u32,
    send: u32,
    minus: bool,
    score: i32,
    bits: f64,
    evalue: f64,
    btop: String,
}

fn rows(b: &RecordBatch) -> Result<Vec<Row>, String> {
    let col = |n: &str| b.column_by_name(n).ok_or_else(|| format!("-outfmt 0: the file has no {n} column"));
    let u = |n: &str| col(n).map(|a| a.as_primitive::<UInt32Type>().clone());
    let (qi, oid, qs, qe, ss, se) = (u("query_index")?, u("subject_oid")?, u("qstart")?, u("qend")?, u("sstart")?, u("send")?);
    let strand = col("sstrand")?.as_string::<i32>().clone();
    let score = col("score")?.as_primitive::<Int32Type>().clone();
    let bits = col("bitscore")?.as_primitive::<Float64Type>().clone();
    let ev = col("evalue")?.as_primitive::<Float64Type>().clone();
    let btop = col("btop")?.as_string::<i32>().clone();
    (0..b.num_rows())
        .map(|i| {
            if !btop.is_valid(i) {
                return Err("-outfmt 0 needs btop (the search was run with -btop dropped)".into());
            }
            Ok(Row { qi: qi.value(i), oid: oid.value(i), qstart: qs.value(i), qend: qe.value(i), sstart: ss.value(i),
                     send: se.value(i), minus: strand.value(i) == "minus", score: score.value(i), bits: bits.value(i),
                     evalue: ev.value(i), btop: btop.value(i).to_string() })
        })
        .collect()
}

/// BLAST's `-num_descriptions` / `-num_alignments` for a report of a run
/// whose hit list kept `hitlist` subjects per query: the options given,
/// else blastn's defaults (500 / 250) when those give this hit list, else
/// `-max_target_seqs hitlist`'s (both `hitlist`). Stock blastn searches
/// with a hit list of the larger of the two, and a different hit list can
/// find other subjects, so the larger must be the run's.
fn shown(o: &ViewOptions, hitlist: usize) -> Result<(usize, usize), String> {
    let (nd, na) = match (o.num_descriptions, o.num_alignments) {
        (None, None) if hitlist == 500 => (500, 250),
        (None, None) => (hitlist, hitlist),
        (d, a) => (d.unwrap_or(500), a.unwrap_or(250)),
    };
    if nd.max(na) != hitlist {
        return Err(format!(
            "-num_descriptions {nd} -num_alignments {na}: blastn -outfmt 0 searches with a hit list of {} subjects \
             per query, this run kept {hitlist} (its -max_target_seqs), and a different hit list can find other \
             subjects: search with -max_target_seqs {} for this report",
            nd.max(na),
            nd.max(na)
        ));
    }
    Ok((nd, na))
}

/// Renders the report.
pub(crate) fn render(res: &Results, out: &mut dyn Write, o: &ViewOptions) -> Result<(), String> {
    let runs = res.runs();
    let [run] = runs.as_slice() else {
        return Err("-outfmt 0 renders one search's file (this one holds several runs)".into());
    };
    let hits = res.ordered_hits()?.ok_or("-outfmt 0 needs a search's own result file (with its order index)")?;
    let (r, line) = resolve_run(run, o)?;
    let (nd, na) = shown(o, r.core.hitlist_size.max(0) as usize)?;
    let recs = crate::cli::frontend::read_for(&r)?;
    let ids = crate::output::tabular::QueryIds::all(&recs, r.parse_deflines)?;
    let seqs = QuerySeqs::from_records(&recs);
    let tgt = Target::open(&r)?;
    let Target::Db(db) = &tgt else { return Err("-outfmt 0 needs a database search".into()) };
    let space = crate::engine::search_space(&r, &tgt.totals());
    let scoring = params::Scoring::from_core(&r.core, None);
    let lo = ql::LayerOptions::from_resolved(&r);
    // the report's database lines read the database unfiltered
    let CliTarget::Db(name) = &r.target else { unreachable!() };
    let info = crate::db::seqdb::SeqDb::open(name.trim()).map_err(|e| format!("{name}: {e}"))?;
    let f = RunFacts {
        megablast: r.task == crate::cli::frontend::Task::Megablast,
        db_title: info.title(),
        db_seqs: info.num_seqs(),
        db_letters: info.total_length(),
        db_date: db_date(&info),
        reward: r.core.reward,
        penalty: r.core.penalty,
        gapped: r.core.gapped_calculation,
        gap_open: r.core.gap_open,
        gap_extend: r.core.gap_extend,
        window_size: r.core.window_size,
        num_descriptions: nd,
        num_alignments: na,
    };
    let w = |out: &mut dyn Write, b: &mut Vec<u8>| -> Result<(), String> {
        out.write_all(b).map_err(|e| e.to_string())?;
        b.clear();
        Ok(())
    };
    let mut buf = Vec::with_capacity(1 << 20);
    pw::prolog(&mut buf, &f);
    let mut stream = hits
        .flat_map(|b| -> Box<dyn Iterator<Item = Result<Row, String>>> {
            match b.and_then(|b| rows(&b)) {
                Ok(v) => Box::new(v.into_iter().map(Ok)),
                Err(e) => Box::new(std::iter::once(Err(e))),
            }
        })
        .peekable();
    for (i, rec) in recs.iter().enumerate() {
        if rec.range.is_none() {
            continue;
        }
        pw::query_head(&mut buf, ids[i].header.as_bytes(), rec.residues.len());
        // the query's rows, by subject
        let mut subjects: Vec<Subject> = Vec::new();
        let mut last_oid = None;
        while let Some(x) = stream.peek() {
            match x {
                Err(_) => return Err(stream.next().unwrap().err().unwrap()),
                Ok(row) if row.qi as usize == i => {}
                Ok(row) if (row.qi as usize) < i => return Err("hits rows are not in query order".into()),
                Ok(_) => break,
            }
            let row = stream.next().unwrap()?;
            let (qa, sa) = seqs.aligned(i, row.qstart, &row.btop)?;
            if last_oid != Some(row.oid) {
                last_oid = Some(row.oid);
                subjects.push(Subject { deflines: db.deflines(row.oid as usize)?, len: db.seq_len(row.oid as usize),
                                        hsps: Vec::new() });
            }
            subjects.last_mut().unwrap().hsps.push(Hsp {
                qstart: row.qstart, qend: row.qend, sstart: row.sstart, send: row.send, minus: row.minus,
                score: row.score, bits: row.bits, evalue: row.evalue, qa, sa,
            });
        }
        // the masks and statistics the search used for this query
        let masks = ql::stored_masks(rec, &lo)?;
        let qb = ql::build_masked(&[rec], std::slice::from_ref(&masks), &lo)?;
        let bp = params::derive_batch(&scoring, &params::query_contexts(&qb.query), &space)?;
        let ka = |k: &crate::scoring::ka::Karlin| Ka { lambda: k.lambda, k: k.k, h: k.h };
        let stats = match bp.context.valid.iter().position(|&v| v) {
            Some(c) => QueryStats {
                ungapped: bp.ungapped[c].as_ref().map(ka),
                gapped: if r.core.gapped_calculation { bp.stats.karlin[c].as_ref().map(ka) } else { None },
                searchsp: bp.stats.eff_searchsp[c] as i64,
            },
            None => QueryStats::default(),
        };
        if subjects.is_empty() {
            pw::no_hits(&mut buf);
        } else {
            pw::query_hits(&mut buf, &subjects, &masks, &f, line);
        }
        pw::query_foot(&mut buf, &stats);
        if buf.len() > 1 << 20 {
            w(out, &mut buf)?;
        }
    }
    if stream.next().is_some() {
        return Err("hits rows name query records the query file does not have".into());
    }
    seqs.check()?;
    pw::epilog(&mut buf, &f);
    w(out, &mut buf)
}
