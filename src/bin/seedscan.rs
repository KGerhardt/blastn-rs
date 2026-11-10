//! seedscan: BLAST's seeding for a blastn command line, by BLAST's own
//! algorithm (src/scan.rs), written as the seed columns of the
//! instrumented blastn's RMB_DIGEST lines.
//!
//!   seedscan <blastn options>     (e.g. -task blastn -query q.fa -db viral -dust no)
//!
//! stdout: `I` lines describing the table, then one line per BLAST word
//! finder call with seeds: `batch qlen oid seeds seed_hash`, numbered the
//! way the digest numbers them (a new batch whenever the OID does not
//! increase, so every chunk after a subject's first starts one).
//! stderr: timing.
//!
//! Scope (docs/seed_scan_findings.md): the query file as one batch (run
//! BLAST with BATCH_SIZE large), no query splitting. The query comes from
//! the query layer (src/blastn/query_layer.rs): -strand, -query_loc, DUST
//! and the other maskers, -lcase_masking, -soft_masking false; -subject
//! soft masking too.

use blast_rs::{
    blastn::frontend::{self, Target},
    digest::mix,
    fasta,
    blastn::query_layer,
    query::Query,
    scan::{Lookup, Template},
    seed::CompressedQuery,
    seqdb::{SeqDb, chunks},
    subjects,
};
use std::{env, process::exit, time::Instant};

fn die(msg: impl std::fmt::Display) -> ! {
    eprintln!("seedscan: {msg}");
    exit(2);
}

fn main() {
    let argv: Vec<String> = env::args().skip(1).collect();
    let res = frontend::resolve(&argv).unwrap_or_else(|r| die(r.msg));
    let o = &res.core;
    // the query batch: every record, through the query layer (-strand,
    // -query_loc, DUST and the other maskers, -lcase_masking, hard masking)
    let (recs, mut rep) = query_layer::read(&res.query, res.query_loc).unwrap_or_else(|e| die(e));
    let lo = query_layer::LayerOptions::from_resolved(&res);
    let kept: Vec<&query_layer::QueryRecord> = recs.iter().filter(|r| r.range.is_some()).collect();
    // the batch, or its chunks when it is split (each chunk its own setup,
    // lookup table and scan of the whole target)
    let mega = matches!(res.task, frontend::Task::Megablast | frontend::Task::DcMegablast);
    let lens: Vec<usize> = kept.iter().map(|x| x.len()).collect();
    let chunk = blast_rs::batch::chunk_size(mega).unwrap_or_else(|e| die(e));
    let overlap = query_layer::overlap_size().unwrap_or_else(|e| die(e));
    let setups = match query_layer::plan_chunks(&lens, chunk, overlap, o.gapped_calculation) {
        None => vec![query_layer::build(&kept, &lo).unwrap_or_else(|e| die(e))],
        Some(chunks) => {
            let stored: Vec<Vec<(u32, u32)>> =
                kept.iter().map(|x| query_layer::stored_masks(x, &lo)).collect::<Result<_, _>>().unwrap_or_else(|e| die(e));
            chunks.iter().map(|c| query_layer::build_chunk(&kept, &stored, c, &lo).unwrap_or_else(|e| die(e))).collect()
        }
    };
    // the target, loaded once
    enum Tgt {
        Db(SeqDb),
        Subj(Vec<subjects::Subject>),
    }
    let tgt = match &res.target {
        Target::Db(name) => Tgt::Db(SeqDb::open(name).unwrap_or_else(|e| die(e))),
        Target::Subject { path, range } => {
            let raw = fasta::read_file(path.as_ref()).unwrap_or_else(|e| die(e));
            let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| die(e));
            Tgt::Subj(subjects::build(&recs, range.map(|r| (r.from, r.to)), res.lcase_masking).unwrap_or_else(|e| die(e)))
        }
    };
    let (mut t_build, mut t_scan) = (std::time::Duration::ZERO, std::time::Duration::ZERO);
    let mut n_seeds = 0u64;
    let mut st = State { batch: -1, last_oid: -1, qlen: 0 };
    for (k, setup) in setups.into_iter().enumerate() {
        let q = setup.query;
        let segs = setup.segments;
        let t0 = Instant::now();
        let ws = o.word_size as usize;
        let lookup = if o.mb_template_length > 0 {
            let len = o.mb_template_length as usize;
            let ts = match o.mb_template_type {
                2 => vec![Template::get(ws, len, 0), Template::get(ws, len, 1)],
                t => vec![Template::get(ws, len, t as u8)],
            };
            let ts: Vec<Template> = ts.into_iter().map(|t| t.unwrap_or_else(|| die("no such template"))).collect();
            Lookup::discontiguous(&q, ws, ts, &segs)
        } else {
            Lookup::contiguous(&q, ws, &segs)
        };
        t_build += t0.elapsed();
        if k == 0 {
            let p = &lookup.plan;
            println!(
                "I\ttask={}\tword_size={}\ttable={:?}\tlut={}\tstep={}\tscanner={}\textender={}\tapprox={}\tmax_q_off={}\ttemplates={}",
                res.task.name(),
                p.word_size,
                p.table,
                p.lut,
                p.step,
                p.scanner,
                p.extender_name,
                p.approx,
                p.max_q_off,
                p.templates.iter().map(|t| t.name).collect::<Vec<_>>().join(",")
            );
        }
        let cq = CompressedQuery::new(&q);
        st.qlen = q.blast_len();
        st.last_oid = i64::MAX; // a new setup starts a new digest batch
        let t1 = Instant::now();
        match &tgt {
            Tgt::Db(db) => {
                for oid in (0..db.num_oids()).filter(|&o| db.included(o)) {
                    let (v, i) = db.locate(oid);
                    let len = v.seq_len(i);
                    n_seeds += subject(&lookup, &q, &cq, oid, v.packed(i), len, &[], &mut st);
                }
            }
            Tgt::Subj(subs) => {
                for (oid, s) in subs.iter().enumerate() {
                    n_seeds += subject(&lookup, &q, &cq, oid, &s.packed, s.len(), &s.seq_ranges, &mut st);
                }
            }
        }
        t_scan += t1.elapsed();
    }
    eprintln!("seedscan: build {:.3?} scan {:.3?} seeds {n_seeds}", t_build, t_scan);
}

struct State {
    batch: i64,
    last_oid: i64,
    qlen: usize,
}

/// One subject: each 5 Mb chunk is one word-finder call, with its own
/// digest line (`s_DgSubjectDone`). `soft`: the subject's scan ranges
/// when it is soft-masked (empty: unmasked).
#[allow(clippy::too_many_arguments)]
fn subject(lookup: &Lookup, q: &Query, cq: &CompressedQuery, oid: usize, packed: &[u8], len: usize, soft: &[(i32, i32)],
           st: &mut State) -> u64 {
    let mut total = 0;
    for c in chunks(len as i32, soft) {
        let (mut n, mut h) = (0u64, 0u64);
        let s = &packed[c.offset as usize / 4..];
        let ranges = (!soft.is_empty()).then_some(&c.ranges[..]);
        lookup.scan(q, cq, s, c.length as usize, ranges, |qo, so| {
            n += 1;
            h = mix(mix(mix(h, oid as u32), qo), so);
        });
        if oid as i64 <= st.last_oid || st.batch < 0 {
            st.batch += 1;
        }
        st.last_oid = oid as i64;
        if n > 0 {
            println!("{}\t{}\t{}\t{}\t{:016x}", st.batch, st.qlen, oid, n, h);
        }
        total += n;
    }
    total
}
