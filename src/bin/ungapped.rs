//! ungapped: run one rmblastn call through the crate's search
//! (`search::search_call_with`) and prove every stage identical to BLAST's,
//! given an RMB_DIGEST file of that call.
//!
//!   ungapped <db prefix> <query fasta> <digest.tsv> <BLASTMAT dir> <rmblastn args...>
//!
//! The parameters come from the call's own arguments (`-db` and `-query`
//! are ignored in favour of the first two arguments) and are checked
//! against the digest's P/M/G/EP/E lines; each stage's results are checked
//! against its lines: seeds and ungapped extensions per subject, the
//! gapped stage (sorted input, extensions, HSP list; G), the lists after
//! the purge (U), and traceback per (query, subject) list (T). With
//! BLAST_RS_EXPECT=<stock rmblastn output> the tabular output is compared
//! too; with BLAST_RS_GAPPED=scalar the gapped stage runs one DP at a time.

use blast_rs::{
    digest::{self, Digest, mix},
    gapped::{Hsp, InitHsp, Try},
    query::{read_fasta, read_fasta_titles},
    search::{self, BatchInfo, GappedEngine, Library, Observer, SearchParams},
    seed::Hit,
    traceback::{self, TbHsp, TbTry},
    ungapped::Extension,
};
use std::{collections::{BTreeMap, BTreeSet}, env, process::exit, time::{Duration, Instant}};

#[derive(Default, Debug, PartialEq, Eq)]
struct Subject {
    seeds: u64,
    seed_hash: u64,
    exts: u64,
    ext_hash: u64,
    saved: u64,
}

struct Check<'a> {
    dg: &'a Digest,
    b: u32,
    ok: bool,
    /// the first failing batch prints details; later ones only a status line
    failed_batch: Option<u32>,
    param_diffs: usize,
    // the current batch
    gp: (i32, i32, i32, i32, u64),
    ours: BTreeMap<u32, Subject>,
    hits: usize,
    exact_diagonals: bool,
    ext_diff_subjects: usize,
    b_exts: usize,
    b_saved: usize,
    gapped_seen: BTreeSet<u32>,
    n_u: usize,
    tb_seen: usize,
    bad: Vec<String>,
    // totals
    n_hits: usize,
    n_ext: usize,
    n_saved: usize,
    n_tries: usize,
    n_hsps: usize,
    gapped_subjects: usize,
    n_stream: usize,
    n_tb_lists: usize,
    n_tb_hsps: usize,
    // timing: the time between hooks goes to the stage the hook closes
    // (setup, seeding, ungapped, gapped, purge, traceback)
    last: Instant,
    time: [Duration; 6],
}

impl Check<'_> {
    fn close(&mut self, stage: usize) {
        self.time[stage] += self.last.elapsed();
    }
    fn reopen(&mut self) {
        self.last = Instant::now();
    }
    fn param_diff(&mut self, msg: String) {
        self.param_diffs += 1;
        if self.param_diffs <= 5 {
            println!("{msg}");
        }
    }
}

impl Observer for Check<'_> {
    fn batch(&mut self, bi: &BatchInfo) {
        self.close(0);
        let (b, q) = (self.b, bi.query);
        let dg = self.dg;
        // ungapped parameters: P and M lines
        let params: Vec<_> = dg.params.iter().filter(|p| p.batch == b).collect();
        let ctx_ok = params.len() == q.contexts.len()
            && params.iter().zip(&q.contexts).all(|(p, c)| p.query_offset as usize == c.start && p.query_length as usize == c.len);
        if !ctx_ok {
            self.bad.push("contexts differ from BLAST's P lines".into());
        }
        match dg.matrices.iter().find(|(mb, _)| *mb == b) {
            Some((_, m)) if (0..16).all(|i| m[16 * i..16 * i + 16] == bi.ungapped.matrix[i]) => {}
            Some(_) => self.param_diff(format!("batch {b}: derived matrix differs")),
            None => self.bad.push("no parameter lines in the digest".into()),
        }
        for (c, p) in params.iter().enumerate().take(q.contexts.len()) {
            if (bi.context.cutoff[c], bi.context.x_dropoff[c]) != (p.cutoff_score, p.x_dropoff) {
                self.param_diff(format!("batch {b} context {c} (len {}): derived cutoff {} xdrop {}, BLAST {} {}",
                                        q.contexts[c].len, bi.context.cutoff[c], bi.context.x_dropoff[c],
                                        p.cutoff_score, p.x_dropoff));
            }
        }
        let gp = bi.gapped;
        self.gp = (gp.x_dropoff, gp.gap_open, gp.gap_extend, gp.min_diag_separation,
                   gp.cutoff.iter().fold(0, |h, &c| mix(h, c as u32)));
        // traceback parameters: EP and E lines
        let tp = bi.traceback;
        if let Some(ep) = dg.tb_params.iter().find(|e| e.batch == b) {
            let lambda = tp.complexity.map(|(l, _)| l);
            if (tp.x_dropoff, tp.expect, tp.complexity.is_some(), ep.mask_level)
                != (ep.x_dropoff_final, ep.expect, ep.complexity, 101)
                || lambda.is_some_and(|l| l.to_bits() != ep.matrix_lambda.to_bits())
            {
                self.param_diff(format!("batch {b}: derived traceback parameters (xdrop {}, expect {}, complexity {lambda:?}) differ from EP {ep:?}",
                                        tp.x_dropoff, tp.expect));
            }
        }
        let ectx: Vec<_> = dg.tb_contexts.iter().filter(|e| e.batch == b).collect();
        if !ectx.is_empty() {
            let st = bi.stats;
            for (c, e) in ectx.iter().enumerate().take(q.contexts.len()) {
                let kb = st.karlin[c].map_or((0, 0, 0, 0), |k| (k.lambda.to_bits(), k.k.to_bits(), k.log_k.to_bits(), k.h.to_bits()));
                let theirs = (e.lambda.to_bits(), e.k.to_bits(), e.log_k.to_bits(), e.h.to_bits());
                if (kb, st.eff_searchsp[c], st.length_adjustment[c], st.karlin[c].is_some(), tp.cutoff[c])
                    != (theirs, e.eff_searchsp as i128, e.length_adjustment, e.valid, e.cutoff)
                {
                    self.param_diff(format!("batch {b} context {c}: derived traceback stats {:?} searchsp {} adj {} cutoff {}, BLAST {:?} {} {} {}",
                                            st.karlin[c], st.eff_searchsp[c], st.length_adjustment[c], tp.cutoff[c],
                                            (e.lambda, e.k, e.log_k, e.h), e.eff_searchsp, e.length_adjustment, e.cutoff));
                }
            }
        }
        print!("batch {b}\tqlen {} {:?}/{:?} lut {}", q.blast_len(), bi.seed.table, bi.seed.extender, bi.seed.lut);
        self.reopen();
    }

    fn seeds(&mut self, hits: &[Hit]) {
        self.close(1);
        self.hits += hits.len();
        self.n_hits += hits.len();
        for h in hits {
            let s = self.ours.entry(h.oid).or_default();
            s.seeds += 1;
            s.seed_hash = mix(mix(mix(s.seed_hash, h.oid), h.q_off), h.s_off);
        }
        self.reopen();
    }

    fn extensions(&mut self, exts: &[Extension]) {
        self.close(2);
        let saved = exts.iter().filter(|e| e.saved).count();
        (self.n_ext, self.n_saved, self.b_exts, self.b_saved) =
            (self.n_ext + exts.len(), self.n_saved + saved, self.b_exts + exts.len(), self.b_saved + saved);
        for e in exts {
            let s = self.ours.entry(e.oid).or_default();
            s.exts += 1;
            s.saved += e.saved as u64;
            let mut x = s.ext_hash;
            for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length, e.score] {
                x = mix(x, v as u32);
            }
            s.ext_hash = x;
        }
        self.reopen();
    }

    fn ungapped_done(&mut self) {
        self.close(2);
        let b = self.b;
        let theirs: BTreeMap<u32, Subject> = self.dg.lines.iter().filter(|l| l.batch == b)
            .map(|l| (l.oid, Subject { seeds: l.seeds, seed_hash: l.seed_hash, exts: l.exts, ext_hash: l.ext_hash,
                                       saved: l.saved }))
            .collect();
        let (mut bad_seed, mut bad_ext) = (Vec::new(), Vec::new());
        for oid in self.ours.keys().chain(theirs.keys()).collect::<BTreeSet<_>>() {
            let (x, y) = (self.ours.get(oid), theirs.get(oid));
            if x.map(|s| (s.seeds, s.seed_hash)) != y.map(|s| (s.seeds, s.seed_hash)) {
                bad_seed.push(*oid);
            } else if x.map(|s| (s.exts, s.ext_hash, s.saved)) != y.map(|s| (s.exts, s.ext_hash, s.saved)) {
                bad_ext.push((*oid, x.map(|s| (s.exts, s.saved)), y.map(|s| (s.exts, s.saved))));
            }
        }
        print!(": {} hits, {} extensions, {} saved", self.hits, self.b_exts, self.b_saved);
        if bad_seed.is_empty() && bad_ext.is_empty() {
            println!("  identical");
        } else {
            println!("  DIFFER: seeds in {} subjects, extensions in {}", bad_seed.len(), bad_ext.len());
            if self.failed_batch.is_none() {
                bad_seed.iter().take(3).for_each(|o| println!("    seeds differ, oid {o}"));
                bad_ext.iter().take(8).for_each(|(o, x, y)| println!("    oid {o}: ours (exts, saved) {x:?}, BLAST {y:?}"));
            }
            if self.exact_diagonals && bad_seed.is_empty() {
                // expected with exact diagonals; later stages still checked
                self.ext_diff_subjects += bad_ext.len();
            } else {
                self.bad.push("seeds or extensions differ".into());
            }
        }
        (self.hits, self.b_exts, self.b_saved) = (0, 0, 0);
        self.reopen();
    }

    fn gapped(&mut self, oid: u32, inits: &[InitHsp], tries: &[Try], hsps: &[Hsp]) {
        self.close(3);
        self.gapped_seen.insert(oid);
        (self.n_tries, self.n_hsps, self.gapped_subjects) =
            (self.n_tries + tries.len(), self.n_hsps + hsps.len(), self.gapped_subjects + 1);
        let b = self.b;
        match self.dg.gapped.iter().find(|g| g.batch == b && g.oid == oid) {
            None => self.bad.push(format!("oid {oid}: G line only on our side")),
            Some(g) => {
                if (g.x_dropoff, g.gap_open, g.gap_extend, g.min_diag_separation, g.cutoff_hash) != self.gp || g.greedy {
                    self.param_diff(format!("batch {b} oid {oid}: derived gapped parameters differ from the G line"));
                }
                let in_hash = inits.iter().fold(0, |h, i| [i.q_off, i.s_off, i.q_start, i.s_start, i.length, i.score]
                    .iter().fold(h, |h, &v| mix(h, v as u32)));
                let try_hash = tries.iter().fold(0, |h, t| [t.index, t.context, t.q_off, t.s_off, t.score, t.q_start,
                    t.q_stop, t.s_start, t.s_stop, t.saved as i32].iter().fold(h, |h, &v| mix(h, v as u32)));
                if (inits.len() as u64, in_hash) != (g.inits, g.in_hash) {
                    self.bad.push(format!("oid {oid}: sorted input differs ({} vs BLAST {})", inits.len(), g.inits));
                } else if (tries.len() as u64, try_hash) != (g.tries, g.try_hash) {
                    self.bad.push(format!("oid {oid}: gapped extensions differ ({} vs BLAST {})", tries.len(), g.tries));
                } else if (hsps.len() as u64, list_hash(hsps)) != (g.hsps, g.out_hash) {
                    self.bad.push(format!("oid {oid}: HSP list differs ({} vs BLAST {})", hsps.len(), g.hsps));
                }
            }
        }
        self.reopen();
    }

    fn prelim(&mut self, oid: u32, list: &[Hsp]) {
        self.close(4);
        if !self.dg.prelim.is_empty() {
            let b = self.b;
            let theirs = self.dg.prelim.iter().find(|u| u.batch == b && u.oid == oid).map(|u| (u.hsps, u.hash));
            let ours = (!list.is_empty()).then_some((list.len() as u64, list_hash(list)));
            if ours != theirs {
                self.bad.push(format!("oid {oid}: stream list differs ({:?} vs BLAST {:?})", ours.map(|o| o.0),
                                      theirs.map(|t| t.0)));
            }
        }
        self.n_u += !list.is_empty() as usize;
        self.reopen();
    }

    fn traced(&mut self, oid: u32, query: u32, tries: &[TbTry], fin: &[TbHsp]) {
        self.close(5);
        self.tb_seen += 1;
        self.n_tb_hsps += fin.len();
        let mut th = 0u64;
        for x in tries {
            th = mix(th, x.index as u32);
            match &x.done {
                None => th = mix(th, -1i32 as u32),
                Some(d) => {
                    for v in [d.kept as i32, d.q_start, d.s_start, d.shift, d.raw, d.score, d.a.q_start, d.a.q_stop,
                              d.a.s_start, d.a.s_stop] {
                        th = mix(th, v as u32);
                    }
                    th = mix_esp(th, if d.kept { Some(&d.a.edit) } else { None });
                }
            }
        }
        let mut fh = 0u64;
        for x in fin {
            for v in [x.context, x.score, x.q_off, x.q_end, x.s_off, x.s_end, x.q_gs, x.s_gs, x.num_ident] {
                fh = mix(fh, v as u32);
            }
            fh = mix_esp(fh, x.edit.as_ref());
            for d in [x.evalue, x.bit_score] {
                let bits = d.to_bits();
                fh = mix(mix(fh, bits as u32), (bits >> 32) as u32);
            }
        }
        let b = self.b;
        match self.dg.traced.iter().find(|t| t.batch == b && t.oid == oid && t.query_index == query) {
            None => self.bad.push(format!("oid {oid} query {query}: no T line")),
            Some(tt) => {
                if (tries.len() as u64, th) != (tt.tries, tt.try_hash) {
                    self.bad.push(format!("oid {oid} query {query}: traceback attempts differ ({} vs BLAST {})",
                                          tries.len(), tt.tries));
                } else if (fin.len() as u64, fh) != (tt.hsps, tt.hash) {
                    self.bad.push(format!("oid {oid} query {query}: traced list differs ({} vs BLAST {})", fin.len(),
                                          tt.hsps));
                }
            }
        }
        self.reopen();
    }

    fn batch_done(&mut self) {
        self.close(5);
        let (b, dg) = (self.b, self.dg);
        let theirs_g: BTreeSet<u32> = dg.gapped.iter().filter(|g| g.batch == b).map(|g| g.oid).collect();
        for oid in theirs_g.difference(&self.gapped_seen) {
            self.bad.push(format!("oid {oid}: G line only on BLAST's side"));
        }
        let theirs_u = dg.prelim.iter().filter(|u| u.batch == b).count();
        if !dg.prelim.is_empty() && self.n_u != theirs_u {
            self.bad.push(format!("{} subjects with stream lists vs BLAST {theirs_u}", self.n_u));
        }
        let theirs_t = dg.traced.iter().filter(|t| t.batch == b).count();
        if !dg.traced.is_empty() && self.tb_seen != theirs_t {
            self.bad.push(format!("{} traced lists vs BLAST {theirs_t}", self.tb_seen));
        }
        if self.bad.is_empty() {
            println!("gapped {b}\t{} subjects identical", theirs_g.len());
        } else {
            println!("gapped {b}\tDIFFER in {} subjects", self.bad.len());
            if self.failed_batch.is_none() {
                self.bad.iter().take(8).for_each(|x| println!("    {x}"));
                self.failed_batch = Some(b);
            }
            self.ok = false;
        }
        (self.n_stream, self.n_tb_lists) = (self.n_stream + self.n_u, self.n_tb_lists + self.tb_seen);
        self.ours.clear();
        self.gapped_seen.clear();
        self.bad.clear();
        (self.n_u, self.tb_seen) = (0, 0);
        self.b += 1;
        self.reopen();
    }
}

/// The hash the instrumentation gives a preliminary HSP list.
fn list_hash(l: &[Hsp]) -> u64 {
    l.iter().fold(0, |h, x| [x.context, x.score, x.q_off, x.q_end, x.s_off, x.s_end, x.q_gapped_start,
        x.s_gapped_start].iter().fold(h, |h, &v| mix(h, v as u32)))
}

/// Fold an edit script as the instrumentation does: -1 when absent, else
/// its size and (op, num) pairs.
fn mix_esp(h: u64, e: Option<&traceback::EditScript>) -> u64 {
    match e {
        None => mix(h, -1i32 as u32),
        Some(e) => e.iter().fold(mix(h, e.len() as u32), |h, &(op, n)| mix(mix(h, op as u32), n as u32)),
    }
}

fn main() {
    let a: Vec<String> = env::args().collect();
    if a.len() < 5 {
        eprintln!("usage: ungapped <db prefix> <query fasta> <digest.tsv> <BLASTMAT dir> <rmblastn args...>");
        exit(2);
    }
    let mut p = SearchParams::from_rmblastn_args(&a[5..], &a[4]).unwrap_or_else(|e| {
        eprintln!("rmblastn arguments: {e}");
        exit(2);
    });
    let scalar_gapped = matches!(env::var("BLAST_RS_GAPPED").as_deref(), Ok("scalar") | Ok("grouped"));
    if scalar_gapped {
        p.gapped_engine = if env::var("BLAST_RS_GAPPED").as_deref() == Ok("grouped") {
            GappedEngine::Grouped
        } else {
            GappedEngine::Scalar
        };
    }
    // BLAST_RS_DIAG=exact: exact diagonal tracking (an experiment; stages
    // will then differ from BLAST's where its tables forget or alias)
    p.exact_diagonals = env::var("BLAST_RS_DIAG").as_deref() == Ok("exact");
    let lib = Library::open(&a[1]).expect("open library");
    let seqs = read_fasta(&a[2]).expect("read query");
    let titles = read_fasta_titles(&a[2]).expect("read query titles");
    let dg = digest::read(&a[3]).expect("read digest");

    let mut ck = Check {
        dg: &dg, b: 0, ok: true, failed_batch: None, param_diffs: 0, gp: (0, 0, 0, 0, 0), ours: BTreeMap::new(),
        hits: 0, exact_diagonals: p.exact_diagonals, ext_diff_subjects: 0, b_exts: 0, b_saved: 0, gapped_seen: BTreeSet::new(), n_u: 0, tb_seen: 0, bad: Vec::new(), n_hits: 0, n_ext: 0, n_saved: 0,
        n_tries: 0, n_hsps: 0, gapped_subjects: 0, n_stream: 0, n_tb_lists: 0, n_tb_hsps: 0, last: Instant::now(),
        time: [Duration::ZERO; 6],
    };
    let mut ws = search::Workspace::default();
    let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
    let t = Instant::now();
    let hits = search::search_call_with(&lib, &p, &qs, &mut ws, &mut ck);
    let t_all = t.elapsed();
    let t_out = Instant::now();
    let ids: Vec<&[u8]> = titles.iter().map(|t| blast_rs::output::first_token(t)).collect();
    let mut out_rows = Vec::new();
    search::write_tabular(&mut out_rows, &lib, &ids, &qs, &hits);
    let t_out = t_out.elapsed();

    let mut ok = ck.ok;
    let batches_theirs = dg.lines.iter().map(|l| l.batch).chain(dg.tb_params.iter().map(|e| e.batch)).max();
    if batches_theirs.is_some_and(|m| m >= ck.b) {
        println!("  BLAST has lines for batch {} we never ran", batches_theirs.unwrap());
        ok = false;
    }
    let tm = |i: usize| ck.time[i];
    println!("totals\t{} hits, {} extensions, {} saved; seeding {:.1?}, ungapped {:.1?}", ck.n_hits, ck.n_ext,
             ck.n_saved, tm(1), tm(2));
    let (te, ts): (u64, u64) = dg.lines.iter().fold((0, 0), |(e, s), l| (e + l.exts, s + l.saved));
    println!("blast\t{te} extensions, {ts} saved; {} subjects' extensions differ", ck.ext_diff_subjects);
    println!("stream\t{} subjects with HSP lists after the purge, sort and reap{}", ck.n_stream,
             if dg.prelim.is_empty() { " (no U lines in this digest: not checked)" } else { "" });
    // BLAST_RS_EXPECT=<stock rmblastn output>: compare our rows with it
    if let Some(path) = env::var("BLAST_RS_EXPECT").ok().filter(|p| !p.is_empty()) {
        let want = std::fs::read(&path).expect("read expected output");
        let (ours, theirs): (Vec<&[u8]>, Vec<&[u8]>) =
            (out_rows.split(|&c| c == b'\n').collect(), want.split(|&c| c == b'\n').collect());
        let (mut exact, mut rounding, mut differ) = (0usize, 0usize, Vec::new());
        let n_ours = ours.len() - (ours.last() == Some(&&b""[..])) as usize;
        let n_theirs = theirs.len() - (theirs.last() == Some(&&b""[..])) as usize;
        for (i, (x, y)) in ours[..n_ours].iter().zip(&theirs[..n_theirs]).enumerate() {
            if x == y {
                exact += 1;
                continue;
            }
            let (fx, fy): (Vec<&[u8]>, Vec<&[u8]>) = (x.split(|&c| c == b'\t').collect(), y.split(|&c| c == b'\t').collect());
            let decimal = [1usize, 2, 3, 13, 14]; // perc_sub, perc_query_gap, perc_db_gap, kdiv, cpg_kdiv
            let close = fx.len() == fy.len() && fx.iter().zip(&fy).enumerate().all(|(k, (a, b))| {
                a == b || (decimal.contains(&k) && {
                    let p = |v: &[u8]| std::str::from_utf8(v).ok().and_then(|t| t.parse::<f64>().ok());
                    matches!((p(a), p(b)), (Some(u), Some(v)) if (u - v).abs() <= 0.0100001)
                })
            });
            if close { rounding += 1 } else { differ.push(i) }
        }
        println!("output\t{n_ours} rows vs rmblastn {n_theirs}: {exact} identical, {rounding} differ only by a last-digit rounding (0.01 in a 2-decimal field), {} differ",
                 differ.len());
        for &i in differ.iter().take(3) {
            println!("  row {}:\n    ours   {}\n    theirs {}", i + 1, String::from_utf8_lossy(&ours[i][..ours[i].len().min(200)]),
                     String::from_utf8_lossy(&theirs[i][..theirs[i].len().min(200)]));
        }
        ok &= differ.is_empty() && n_ours == n_theirs;
    }
    println!("traceback\t{} lists, {} final HSPs; {:.1?}{}", ck.n_tb_lists, ck.n_tb_hsps, tm(5),
             if dg.traced.is_empty() { " (no T lines in this digest: not checked)" } else { "" });
    println!("gapped\t{} subjects, {} gapped extensions, {} HSPs; {:.1?} ({})", ck.gapped_subjects, ck.n_tries,
             ck.n_hsps, tm(3), if scalar_gapped { "scalar" } else { blast_rs::gapped_simd::backend() });
    println!("time\tcall {t_all:.2?} (setup {:.1?}, purge {:.1?}; checks excluded from stages), output {t_out:.1?}",
             tm(0), tm(4));
    if !scalar_gapped {
        if blast_rs::gapped_simd::COUNTING {
            let c = ws.lane_counts();
            println!("lanes\t{} vector steps, {} sweeps ({:.1} steps/sweep), {} recentres, {} evictions",
                     c.0, c.1, c.0 as f64 / c.1.max(1) as f64, c.2, c.3);
        } else {
            println!("lanes\tcounters off (build with --features kstats)");
        }
    }
    println!("params\t{} parameter differences from BLAST's", ck.param_diffs);
    ok &= ck.param_diffs == 0;
    println!("RESULT\t{}", if ok { "identical (every stage, every subject)" } else { "DIFFERENT" });
    exit(if ok { 0 } else { 1 });
}
