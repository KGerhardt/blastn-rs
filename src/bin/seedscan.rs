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
//! BLAST with BATCH_SIZE large), no query splitting, -dust no; -strand,
//! -lcase_masking (query masks and -subject soft masking) are handled.
//! DUST, -query_loc and -soft_masking false are refused.

use blast_rs::{
    blastn::frontend::{self, Strand, Target},
    digest::mix,
    fasta,
    query::{Query, encode},
    scan::{Lookup, Template, lookup_segments},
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
    if o.dust.is_some() || res.query_loc.is_some() || !o.mask_at_hash {
        die("DUST, -query_loc and -soft_masking false are not in scope (use -dust no)");
    }

    // the query batch: every record; -strand; lower-case runs as masks on
    // both strands (-lcase_masking)
    let raw = fasta::read_file(res.query.as_ref()).unwrap_or_else(|e| die(e));
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| die(e));
    let seqs: Vec<Vec<u8>> = recs.iter().map(|r| r.residues.iter().map(|&c| encode(c)).collect()).collect();
    let q = Query::from_seqs_strands(&seqs, res.strand != Strand::Minus, res.strand != Strand::Plus);
    let masks: Vec<Vec<(u32, u32)>> =
        recs.iter().map(|r| if res.lcase_masking { r.masks.clone() } else { Vec::new() }).collect();
    let segs = lookup_segments(&q, &masks);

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
    let t_build = t0.elapsed();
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

    let cq = CompressedQuery::new(&q);
    let qlen = q.blast_len();
    let mut st = State { batch: -1, last_oid: -1, qlen };
    let t1 = Instant::now();
    let mut n_seeds = 0u64;
    match &res.target {
        Target::Db(name) => {
            let db = SeqDb::open(name).unwrap_or_else(|e| die(e));
            for oid in (0..db.num_oids()).filter(|&o| db.included(o)) {
                let (v, i) = db.locate(oid);
                let len = v.seq_len(i);
                n_seeds += subject(&lookup, &q, &cq, oid, v.packed(i), len, &[], &mut st);
            }
        }
        Target::Subject { path, range } => {
            let raw = fasta::read_file(path.as_ref()).unwrap_or_else(|e| die(e));
            let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| die(e));
            let subs = subjects::build(&recs, range.map(|r| (r.from, r.to)), res.lcase_masking).unwrap_or_else(|e| die(e));
            for (oid, s) in subs.iter().enumerate() {
                n_seeds += subject(&lookup, &q, &cq, oid, &s.packed, s.len(), &s.seq_ranges, &mut st);
            }
        }
    }
    let t_scan = t1.elapsed();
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
