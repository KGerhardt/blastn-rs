//! ungapped: run seeding and the ungapped stage for one rmblastn call and
//! prove both identical to BLAST's, given an RMB_DIGEST file with parameter
//! lines.
//!
//!   ungapped <db prefix> <query fasta> <word_size> <digest.tsv>
//!            [--params <BLASTMAT dir> <matrix> <gapopen> <gapextend> <xdrop_ungap> <min_raw_gapped_score> [<xdrop_gap>]]
//!
//! Without --params the matrix and each context's cutoff and X-drop come
//! from the digest (BLAST's values). With --params they are derived from the
//! call's arguments (`params`, `matrix`), checked against the digest, and
//! used for the run. Batching uses this stage's own saved-extension counts.
//!
//! When the digest has G lines, the gapped stage (`gapped`, SIMD lanes; with
//! BLAST_RS_GAPPED=scalar one DP at a time) runs on each subject's saved
//! extensions and is checked too: the sorted input, every
//! gapped extension and the HSP list. Its parameters come from the G lines,
//! or with --params (and xdrop_gap) from the call's arguments.

use blast_rs::{
    batch::{BatchSizeMixer, take_batch},
    blastdb::NuclDb,
    digest::{self, Line, mix},
    gapped::{self, GappedParams, InitHsp},
    output,
    traceback,
    query::{Query, read_fasta},
    matrix::NuclMatrix,
    params::{self, Scoring},
    seed::{self, LibIndex, SeedParams},
    ungapped::{self, UngappedParams},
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

fn main() {
    let a: Vec<String> = env::args().collect();
    if !(a.len() == 5 || ((a.len() == 12 || a.len() == 13) && a[5] == "--params")) {
        eprintln!("usage: ungapped <db prefix> <query fasta> <word_size> <digest.tsv> [--params <BLASTMAT dir> <matrix> <gapopen> <gapextend> <xdrop_ungap> <min_raw_gapped_score> [<xdrop_gap>]]");
        exit(2);
    }
    let xdrop_gap: Option<i32> = a.get(12).map(|v| v.parse().expect("xdrop_gap"));
    let derived = (a.len() >= 12).then(|| {
        let n = |i: usize| a[i].parse::<i32>().expect("number");
        let m = NuclMatrix::read(format!("{}/{}", a[6], a[7])).expect("read matrix");
        (a[7].clone(), m, n(8), n(9), n(10), n(11))
    });
    let word_size: usize = a[3].parse().expect("word_size");
    let db = NuclDb::open(&a[1]).expect("open db");
    let idx = LibIndex::build(&db);
    let seqs = read_fasta(&a[2]).expect("read query");
    let titles = blast_rs::query::read_fasta_titles(&a[2]).expect("read query titles");
    // the tabular output, built batch by batch (with --params and T lines)
    let mut out_rows: Vec<u8> = Vec::new();
    let lens: Vec<usize> = seqs.iter().map(|s| s.len()).collect();
    let db_len: usize = (0..db.num_seqs()).map(|i| db.len(i)).sum();
    let avg_len = (db_len / db.num_seqs().max(1)) as i64;
    let mut param_diffs = 0usize;
    let dg = digest::read(&a[4]).expect("read digest");

    let mut by_batch: BTreeMap<u32, Vec<&Line>> = BTreeMap::new();
    for l in &dg.lines {
        by_batch.entry(l.batch).or_default().push(l);
    }

    let mut mixer = BatchSizeMixer::for_db(db_len as i64);
    let mut size = mixer.batch_size(None);
    let (mut next, mut b, mut ok) = (0, 0u32, true);
    let (mut t_seed, mut t_ext, mut n_hits, mut n_ext, mut n_saved) = (Duration::ZERO, Duration::ZERO, 0, 0, 0);
    let (mut t_gap, mut n_tries, mut n_hsps, mut gapped_subjects) = (Duration::ZERO, 0usize, 0usize, 0usize);
    let mut n_stream = 0usize;
    let (mut n_tb_lists, mut n_tb_hsps, mut t_tb) = (0usize, 0usize, Duration::ZERO);
    let mut ws = gapped::Workspace::default();
    let mut eng = blast_rs::gapped_simd::Engine::default();
    // BLAST_RS_GAPPED=scalar: the one-at-a-time DP instead of SIMD lanes
    let scalar_gapped = env::var("BLAST_RS_GAPPED").as_deref() == Ok("scalar");
    while next < seqs.len() {
        let n = take_batch(&lens[next..], size);
        let batch_first = next;
        let q = Query::from_seqs(&seqs[next..next + n]);
        next += n;
        let sp = SeedParams::for_query(&q, word_size);

        // BLAST's parameters for this batch
        let params: Vec<_> = dg.params.iter().filter(|p| p.batch == b).collect();
        let Some((_, m)) = dg.matrices.iter().find(|(mb, _)| *mb == b) else {
            println!("batch {b}: no parameter lines in the digest (old binary?)");
            exit(1);
        };
        let ctx_ok = params.len() == q.contexts.len()
            && params.iter().zip(&q.contexts).all(|(p, c)| p.query_offset as usize == c.start && p.query_length as usize == c.len);
        if !ctx_ok {
            println!("batch {b}: contexts differ from BLAST's P lines");
            ok = false;
            break;
        }
        let mut matrix = [[0i32; 16]; 16];
        for i in 0..16 {
            matrix[i].copy_from_slice(&m[16 * i..16 * i + 16]);
        }
        let mut up = UngappedParams {
            matrix,
            x_dropoff: params.iter().map(|p| p.x_dropoff).collect(),
            cutoff: params.iter().map(|p| p.cutoff_score).collect(),
        };
        if let Some((name, nm, go, ge, xu, mrg)) = &derived {
            let sc = Scoring { matrix_name: name, matrix: nm, gap_open: *go, gap_extend: *ge,
                               xdrop_ungap: *xu, min_raw_gapped_score: *mrg };
            let cp = params::derive(&sc, &q, avg_len);
            if nm.m != up.matrix {
                param_diffs += 1;
                println!("batch {b}: derived matrix differs");
            }
            for (c, p) in params.iter().enumerate() {
                if (cp.cutoff[c], cp.x_dropoff[c]) != (p.cutoff_score, p.x_dropoff) {
                    param_diffs += 1;
                    if param_diffs <= 5 {
                        println!("batch {b} context {c} (len {}): derived cutoff {} xdrop {}, BLAST {} {}",
                                 q.contexts[c].len, cp.cutoff[c], cp.x_dropoff[c], p.cutoff_score, p.x_dropoff);
                    }
                }
            }
            up = UngappedParams { matrix: nm.m, x_dropoff: cp.x_dropoff, cutoff: cp.cutoff };
        }

        let t = Instant::now();
        let hits = seed::find_hits(&db, &idx, &q, &sp);
        t_seed += t.elapsed();
        let t = Instant::now();
        let exts = ungapped::run_batch(&db, &q, &sp, &up, &hits);
        t_ext += t.elapsed();
        let saved = exts.iter().filter(|e| e.saved).count();
        (n_hits, n_ext, n_saved) = (n_hits + hits.len(), n_ext + exts.len(), n_saved + saved);

        let mut ours: BTreeMap<u32, Subject> = BTreeMap::new();
        for h in &hits {
            let s = ours.entry(h.oid).or_default();
            s.seeds += 1;
            s.seed_hash = mix(mix(mix(s.seed_hash, h.oid), h.q_off), h.s_off);
        }
        for e in &exts {
            let s = ours.entry(e.oid).or_default();
            s.exts += 1;
            s.saved += e.saved as u64;
            let mut x = s.ext_hash;
            for v in [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length, e.score] {
                x = mix(x, v as u32);
            }
            s.ext_hash = x;
        }
        let theirs: BTreeMap<u32, Subject> = by_batch.get(&b).map_or(BTreeMap::new(), |v| {
            v.iter().map(|l| (l.oid, Subject { seeds: l.seeds, seed_hash: l.seed_hash, exts: l.exts,
                                               ext_hash: l.ext_hash, saved: l.saved })).collect()
        });
        let mut bad_seed = Vec::new();
        let mut bad_ext = Vec::new();
        for oid in ours.keys().chain(theirs.keys()).collect::<BTreeSet<_>>() {
            let (x, y) = (ours.get(oid), theirs.get(oid));
            let (xs, ys) = (x.map(|s| (s.seeds, s.seed_hash)), y.map(|s| (s.seeds, s.seed_hash)));
            if xs != ys {
                bad_seed.push(*oid);
            } else if x.map(|s| (s.exts, s.ext_hash, s.saved)) != y.map(|s| (s.exts, s.ext_hash, s.saved)) {
                bad_ext.push((*oid, x.map(|s| (s.exts, s.saved)), y.map(|s| (s.exts, s.saved))));
            }
        }
        print!("batch {b}\tqlen {} {:?}/{:?} lut {}: {} hits, {} extensions, {} saved (cutoffs {:?}, xdrop {:?})",
               q.blast_len(), sp.table, sp.extender, sp.lut, hits.len(), exts.len(), saved,
               up.cutoff.iter().collect::<BTreeSet<_>>(), up.x_dropoff.iter().collect::<BTreeSet<_>>());
        if bad_seed.is_empty() && bad_ext.is_empty() {
            println!("  identical");
        } else {
            println!("  DIFFER: seeds in {} subjects, extensions in {}", bad_seed.len(), bad_ext.len());
            bad_seed.iter().take(3).for_each(|o| println!("    seeds differ, oid {o}"));
            bad_ext.iter().take(8).for_each(|(o, x, y)| println!("    oid {o}: ours (exts, saved) {x:?}, BLAST {y:?}"));
            ok = false;
            break;
        }

        // gapped stage, per subject with saved extensions
        let theirs_g: BTreeMap<u32, &digest::Gapped> = dg.gapped.iter().filter(|g| g.batch == b).map(|g| (g.oid, g)).collect();
        if let Some(g0) = theirs_g.values().next() {
            let gp = match (&derived, xdrop_gap) {
                (Some((_, _, go, ge, _, mrg)), Some(xg)) => {
                    let gp = GappedParams::new(&up.matrix, *go, *ge, xg, *mrg, q.contexts.len());
                    let ch = gp.cutoff.iter().fold(0, |h, &c| mix(h, c as u32));
                    for g in theirs_g.values() {
                        if (g.x_dropoff, g.gap_open, g.gap_extend, g.min_diag_separation, g.greedy, g.cutoff_hash)
                            != (gp.x_dropoff, gp.gap_open, gp.gap_extend, gp.min_diag_separation, false, ch) {
                            param_diffs += 1;
                            println!("batch {b} oid {}: derived gapped parameters differ from the G line", g.oid);
                            break;
                        }
                    }
                    gp
                }
                _ => {
                    if g0.greedy || g0.cutoff_lo != g0.cutoff_hi {
                        println!("batch {b}: greedy or per-context gapped cutoffs; not supported");
                        exit(1);
                    }
                    GappedParams { min_diag_separation: g0.min_diag_separation,
                                   ..GappedParams::new(&up.matrix, g0.gap_open, g0.gap_extend, g0.x_dropoff, g0.cutoff_lo, q.contexts.len()) }
                }
            };
            let mut by_oid: BTreeMap<u32, Vec<InitHsp>> = BTreeMap::new();
            for e in exts.iter().filter(|e| e.saved) {
                by_oid.entry(e.oid).or_default().push(InitHsp::from(e));
            }
            let mut bad = Vec::new();
            let oids: BTreeSet<u32> = by_oid.keys().chain(theirs_g.keys()).copied().collect();
            let both: Vec<u32> = oids.iter().copied().filter(|o| by_oid.contains_key(o) && theirs_g.contains_key(o)).collect();
            for oid in oids.iter().filter(|o| !both.contains(o)) {
                bad.push(format!("oid {oid}: G line only on one side"));
            }
            let mut subjects: Vec<(&[u8], Vec<InitHsp>)> =
                both.iter().map(|o| (db.bases(*o as usize), by_oid.remove(o).unwrap())).collect();
            let t = Instant::now();
            let results = if scalar_gapped {
                subjects.iter_mut().map(|(sb, inits)| gapped::run_subject::<false>(&mut ws, &gp, &q, sb, inits)).collect()
            } else {
                gapped::run_subjects_simd(&mut eng, &mut ws, &gp, &q, &mut subjects)
            };
            t_gap += t.elapsed();
            // the lists as written to the HSP stream (U lines)
            let theirs_u: BTreeMap<u32, &digest::Prelim> = dg.prelim.iter().filter(|u| u.batch == b).map(|u| (u.oid, u)).collect();
            let mut n_u = 0usize;
            // traceback parameters from the batch's EP / E lines
            let ep = dg.tb_params.iter().find(|e| e.batch == b);
            let ectx: Vec<&digest::TbContext> = dg.tb_contexts.iter().filter(|e| e.batch == b).collect();
            let theirs_t: BTreeMap<(u32, u32), &digest::Traced> =
                dg.traced.iter().filter(|t| t.batch == b).map(|t| ((t.oid, t.query_index), t)).collect();
            // step B: traceback statistics derived from the call, checked
            // against the E lines, then used
            let derived_tb = derived.as_ref().map(|(name, nm, go, ge, xu, mrg)| {
                let sc = Scoring { matrix_name: name, matrix: nm, gap_open: *go, gap_extend: *ge, xdrop_ungap: *xu,
                                   min_raw_gapped_score: *mrg };
                let valid = params::derive(&sc, &q, avg_len).valid;
                params::derive_traceback(&sc, &q, &valid, db_len as i64, db.num_seqs() as i32)
            });
            if let Some(d) = &derived_tb {
                if ectx.len() == q.contexts.len() {
                    for (c, e) in ectx.iter().enumerate() {
                        let kb = d.karlin[c].map(|k| (k.lambda.to_bits(), k.k.to_bits(), k.log_k.to_bits(), k.h.to_bits()))
                            .unwrap_or((0f64.to_bits(), 0f64.to_bits(), 0f64.to_bits(), 0f64.to_bits()));
                        let theirs = (e.lambda.to_bits(), e.k.to_bits(), e.log_k.to_bits(), e.h.to_bits());
                        if (kb, d.eff_searchsp[c], d.length_adjustment[c], d.karlin[c].is_some())
                            != (theirs, e.eff_searchsp, e.length_adjustment, e.valid) {
                            param_diffs += 1;
                            if param_diffs <= 5 {
                                println!("batch {b} context {c}: derived traceback stats {:?} searchsp {} adj {}, BLAST {:?} {} {}",
                                         d.karlin[c], d.eff_searchsp[c], d.length_adjustment[c],
                                         (e.lambda, e.k, e.log_k, e.h), e.eff_searchsp, e.length_adjustment);
                            }
                        }
                    }
                }
            }
            let tbp = match (ep, &derived) {
                (Some(ep), Some((_, nm, ..))) if ectx.len() == q.contexts.len() => Some(traceback::TbParams {
                    m: up.matrix,
                    gap_open: gp.gap_open,
                    gap_extend: gp.gap_extend,
                    x_dropoff: ep.x_dropoff_final,
                    cutoff: ectx.iter().map(|e| e.cutoff).collect(),
                    min_diag_separation: gp.min_diag_separation,
                    complexity: ep.complexity.then(|| (traceback::complexity_lambda(&nm.m, &nm.freqs), nm.freqs)),
                    reward: 0,
                    expect: ep.expect,
                    karlin: derived_tb.as_ref().unwrap().karlin.clone(),
                    eff_searchsp: derived_tb.as_ref().unwrap().eff_searchsp.clone(),
                }),
                _ => None,
            };
            if let (Some(ep), Some(t)) = (ep, &tbp) {
                if let Some((lambda, _)) = t.complexity {
                    if lambda.to_bits() != ep.matrix_lambda.to_bits() {
                        bad.push(format!("complexity lambda {lambda} vs BLAST {}", ep.matrix_lambda));
                    }
                }
            }
            let mut tb_seen = 0usize;
            let mut by_query: BTreeMap<u32, Vec<output::HitList>> = BTreeMap::new();
            for (oid, (_, hsps)) in both.iter().zip(&results) {
                let mut list = hsps.clone();
                gapped::finish_prelim(&mut list, gp.cutoff[0]);
                if let Some(tp) = &tbp {
                    if !list.is_empty() {
                        let sb = db.blastna(*oid as usize);
                        let mut queries: BTreeMap<u32, Vec<gapped::Hsp>> = BTreeMap::new();
                        for h in &list {
                            queries.entry(h.context as u32 / 2).or_default().push(*h);
                        }
                        for (qi, ql) in &queries {
                            let t = Instant::now();
                            let (fin, tries) = traceback::traceback_list(tp, &q, &sb, ql);
                            by_query.entry(*qi).or_default().push(output::HitList { oid: *oid, hsps: fin.clone() });
                            t_tb += t.elapsed();
                            n_tb_hsps += fin.len();
                            tb_seen += 1;
                            let mut th = 0u64;
                            for x in &tries {
                                th = mix(th, x.index as u32);
                                match &x.done {
                                    None => th = mix(th, -1i32 as u32),
                                    Some(d) => {
                                        for v in [d.kept as i32, d.q_start, d.s_start, d.shift, d.raw, d.score, d.a.q_start,
                                                  d.a.q_stop, d.a.s_start, d.a.s_stop] {
                                            th = mix(th, v as u32);
                                        }
                                        th = mix_esp(th, if d.kept { Some(&d.a.edit) } else { None });
                                    }
                                }
                            }
                            let mut fh = 0u64;
                            for x in &fin {
                                for v in [x.context, x.score, x.q_off, x.q_end, x.s_off, x.s_end, x.q_gs, x.s_gs, x.num_ident] {
                                    fh = mix(fh, v as u32);
                                }
                                fh = mix_esp(fh, x.edit.as_ref());
                                for d in [x.evalue, x.bit_score] {
                                    let bits = d.to_bits();
                                    fh = mix(mix(fh, bits as u32), (bits >> 32) as u32);
                                }
                            }
                            match theirs_t.get(&(*oid, *qi)) {
                                None => bad.push(format!("oid {oid} query {qi}: no T line")),
                                Some(tt) => {
                                    if (tries.len() as u64, th) != (tt.tries, tt.try_hash) {
                                        bad.push(format!("oid {oid} query {qi}: traceback attempts differ ({} vs BLAST {})",
                                                         tries.len(), tt.tries));
                                    } else if (fin.len() as u64, fh) != (tt.hsps, tt.hash) {
                                        bad.push(format!("oid {oid} query {qi}: traced list differs ({} vs BLAST {})",
                                                         fin.len(), tt.hsps));
                                    }
                                }
                            }
                        }
                    }
                }
                if !dg.prelim.is_empty() {
                    let hash = list.iter().fold(0, |h, x| [x.context, x.score, x.q_off, x.q_end, x.s_off, x.s_end,
                        x.q_gapped_start, x.s_gapped_start].iter().fold(h, |h, &v| mix(h, v as u32)));
                    let ours = (!list.is_empty()).then_some((list.len() as u64, hash));
                    if ours != theirs_u.get(oid).map(|u| (u.hsps, u.hash)) {
                        bad.push(format!("oid {oid}: stream list differs ({:?} vs BLAST {:?})", ours.map(|o| o.0),
                                         theirs_u.get(oid).map(|u| u.hsps)));
                    }
                }
                n_u += !list.is_empty() as usize;
            }
            if !dg.prelim.is_empty() && n_u != theirs_u.len() {
                bad.push(format!("{} subjects with stream lists vs BLAST {}", n_u, theirs_u.len()));
            }
            n_stream += n_u;
            // the batch's rows, query by query
            for (qi, lists) in by_query {
                let qg = batch_first + qi as usize;
                let qid = output::first_token(&titles[qg]).to_vec();
                for l in output::order_hit_lists(lists) {
                    let sb = db.blastna(l.oid as usize);
                    let sid = output::first_token(db.title(l.oid as usize).expect("subject title")).to_vec();
                    for h in &l.hsps {
                        let c = &q.contexts[h.context as usize];
                        let q_ctx = &q.buf[c.start + 1..c.start + 1 + c.len];
                        output::format_row(&mut out_rows, h, &qid, q_ctx, c.len as i32, h.context % 2 == 1, &sid, &sb);
                    }
                }
            }
            if tbp.is_some() && tb_seen != theirs_t.len() {
                bad.push(format!("{tb_seen} traced lists vs BLAST {}", theirs_t.len()));
            }
            n_tb_lists += tb_seen;
            for ((oid, (_, inits)), (tries, hsps)) in both.iter().zip(&subjects).zip(&results) {
                let g = theirs_g[oid];
                (n_tries, n_hsps, gapped_subjects) = (n_tries + tries.len(), n_hsps + hsps.len(), gapped_subjects + 1);
                let in_hash = inits.iter().fold(0, |h, i| [i.q_off, i.s_off, i.q_start, i.s_start, i.length, i.score]
                    .iter().fold(h, |h, &v| mix(h, v as u32)));
                let try_hash = tries.iter().fold(0, |h, t| [t.index, t.context, t.q_off, t.s_off, t.score, t.q_start,
                    t.q_stop, t.s_start, t.s_stop, t.saved as i32].iter().fold(h, |h, &v| mix(h, v as u32)));
                let out_hash = hsps.iter().fold(0, |h, x| [x.context, x.score, x.q_off, x.q_end, x.s_off, x.s_end,
                    x.q_gapped_start, x.s_gapped_start].iter().fold(h, |h, &v| mix(h, v as u32)));
                if (inits.len() as u64, in_hash) != (g.inits, g.in_hash) {
                    bad.push(format!("oid {oid}: sorted input differs ({} vs BLAST {})", inits.len(), g.inits));
                } else if (tries.len() as u64, try_hash) != (g.tries, g.try_hash) {
                    bad.push(format!("oid {oid}: gapped extensions differ ({} vs BLAST {})", tries.len(), g.tries));
                } else if (hsps.len() as u64, out_hash) != (g.hsps, g.out_hash) {
                    bad.push(format!("oid {oid}: HSP list differs ({} vs BLAST {})", hsps.len(), g.hsps));
                }
            }
            if bad.is_empty() {
                println!("gapped {b}\t{} subjects identical", theirs_g.len());
            } else {
                println!("gapped {b}\tDIFFER in {} subjects", bad.len());
                bad.iter().take(8).for_each(|x| println!("    {x}"));
                ok = false;
                break;
            }
        }
        size = mixer.batch_size(Some(saved as i32));
        b += 1;
    }
    if ok && by_batch.keys().any(|&k| k >= b) {
        println!("  BLAST has lines for batch {} we never ran", by_batch.keys().last().unwrap());
        ok = false;
    }
    println!("totals\t{n_hits} hits, {n_ext} extensions, {n_saved} saved; seeding {t_seed:.1?}, ungapped {t_ext:.1?}");
    println!("stream\t{n_stream} subjects with HSP lists after the purge, sort and reap{}",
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
    println!("traceback\t{n_tb_lists} lists, {n_tb_hsps} final HSPs; {t_tb:.1?}{}",
             if dg.traced.is_empty() || derived.is_none() { " (needs T lines and --params: not checked)" } else { "" });
    println!("gapped\t{gapped_subjects} subjects, {n_tries} gapped extensions, {n_hsps} HSPs; {t_gap:.1?} ({})",
             if scalar_gapped { "scalar" } else { blast_rs::gapped_simd::backend() });
    if !scalar_gapped {
        if blast_rs::gapped_simd::COUNTING {
            let c = eng.counts;
            println!("lanes\t{} vector steps, {} sweeps ({:.1} steps/sweep), {} recentres, {} evictions",
                     c.0, c.1, c.0 as f64 / c.1.max(1) as f64, c.2, c.3);
        } else {
            println!("lanes\tcounters off (build with --features kstats)");
        }
    }
    if derived.is_some() {
        println!("params\t{param_diffs} parameter differences from BLAST's");
        ok &= param_diffs == 0;
    }
    println!("RESULT\t{}", if ok { "identical (seeds and extensions, every subject)" } else { "DIFFERENT" });
    exit(if ok { 0 } else { 1 });
}

/// Fold an edit script as the instrumentation does: -1 when absent, else
/// its size and (op, num) pairs.
fn mix_esp(h: u64, e: Option<&traceback::EditScript>) -> u64 {
    match e {
        None => mix(h, -1i32 as u32),
        Some(e) => e.iter().fold(mix(h, e.len() as u32), |h, &(op, n)| mix(mix(h, op as u32), n as u32)),
    }
}
