//! ubench: measure the ungapped stage on one single-batch call.
//!
//!   ubench <db prefix> <query fasta> <word_size> <digest.tsv>
//!
//! Times the whole stage, the X-drop kernel alone over the extensions BLAST
//! performs, and the kernel over every seed (full speculation), and reports
//! how far the left and right walks go.

use blast_rs::{
    blastdb::{NuclDb, base_at},
    digest,
    query::{Query, read_fasta},
    seed::{self, LibIndex, SeedParams},
    ungapped::{self, UngappedParams},
};
use std::{env, hint::black_box, time::Instant};

/// Steps (bases scored, including the one that stops it) of each pass.
fn walk(q: &Query, packed: &[u8], s_len: usize, m: &[[i32; 16]; 16], q_off: usize, s_off: usize, x: i32) -> (usize, usize) {
    let x = -x;
    let (mut score, mut sum) = (0i32, 0i32);
    let low = s_off.saturating_sub(q_off);
    let mut left = 0;
    let mut k = 1;
    while s_off >= low + k {
        left += 1;
        sum += m[q.buf[q_off + 1 - k] as usize][base_at(packed, s_off - k) as usize];
        if sum > 0 { score += sum; sum = 0; } else if sum < x { break; }
        k += 1;
    }
    let q_avail = q.blast_len() - q_off;
    let end = if q_avail < s_len - s_off { s_off + q_avail } else { s_len };
    let (mut right, mut x_cur) = (0, x);
    sum = 0;
    for (i, s) in (s_off..end).enumerate() {
        right += 1;
        sum += m[q.buf[q_off + i + 1] as usize][base_at(packed, s) as usize];
        if sum > 0 { score += sum; x_cur = if -score > x { -score } else { x }; sum = 0; } else if sum < x_cur { break; }
    }
    (left, right)
}

fn pct(v: &mut [usize], ps: &[f64]) -> Vec<usize> {
    v.sort_unstable();
    ps.iter().map(|p| v[((v.len() - 1) as f64 * p) as usize]).collect()
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let w: usize = a[3].parse().unwrap();
    let db = NuclDb::open(&a[1]).unwrap();
    let idx = LibIndex::build(&db);
    let q = Query::from_seqs(&read_fasta(&a[2]).unwrap());
    let dg = digest::read(&a[4]).unwrap();
    let mut matrix = [[0i32; 16]; 16];
    let m0 = &dg.matrices[0].1;
    for i in 0..16 { matrix[i].copy_from_slice(&m0[16 * i..16 * i + 16]); }
    let ps: Vec<_> = dg.params.iter().filter(|p| p.batch == 0).collect();
    let up = UngappedParams {
        matrix,
        x_dropoff: ps.iter().map(|p| p.x_dropoff).collect(),
        cutoff: ps.iter().map(|p| p.cutoff_score).collect(),
    };
    let sp = SeedParams::for_query(&q, w);
    let t = Instant::now();
    let hits = seed::find_hits(&db, &idx, &q, &sp);
    println!("seeding\t{} hits in {:.2?}", hits.len(), t.elapsed());

    let t = Instant::now();
    let exts = ungapped::run_batch(&db, &q, &sp, &up, &hits);
    let t_stage = t.elapsed();
    println!("stage\t{} extensions ({} saved) in {:.2?} = {:.0} ns/extension",
             exts.len(), exts.iter().filter(|e| e.saved).count(), t_stage, t_stage.as_nanos() as f64 / exts.len() as f64);

    let ctx = |q_off: usize| q.contexts.partition_point(|c| c.start <= q_off) - 1;
    let t = Instant::now();
    let mut acc = 0i64;
    for e in &exts {
        let o = e.oid as usize;
        let r = ungapped::extend_exact(&q, db.packed(o), db.len(o), &up.matrix, e.q_off as usize, e.s_off as usize,
                                       up.x_dropoff[ctx(e.q_off as usize)]);
        acc += r.3 as i64;
    }
    let t_kernel = t.elapsed();
    black_box(acc);
    println!("kernel\tBLAST's extensions only: {:.2?} = {:.0} ns/extension ({:.0}% of the stage)",
             t_kernel, t_kernel.as_nanos() as f64 / exts.len() as f64, 100.0 * t_kernel.as_secs_f64() / t_stage.as_secs_f64());

    let prof = ungapped::Profile::new(&q, &up.matrix);
    let t = Instant::now();
    for e in &exts {
        let o = e.oid as usize;
        let r = ungapped::extend_profile(&prof, db.bases(o), e.q_off as usize, e.s_off as usize,
                                         up.x_dropoff[ctx(e.q_off as usize)]);
        acc += r.3 as i64;
    }
    let t_prof = t.elapsed();
    black_box(acc);
    println!("profile	BLAST's extensions only: {:.2?} = {:.0} ns/extension", t_prof, t_prof.as_nanos() as f64 / exts.len() as f64);
    let mut mismatches = 0;
    for h in &hits {
        let o = h.oid as usize;
        let x = up.x_dropoff[ctx(h.q_off as usize)];
        let a = ungapped::extend_exact(&q, db.packed(o), db.len(o), &up.matrix, h.q_off as usize, h.s_off as usize, x);
        let b = ungapped::extend_profile(&prof, db.bases(o), h.q_off as usize, h.s_off as usize, x);
        mismatches += (a != b) as usize;
    }
    println!("check\tprofile vs reference kernel on every seed: {mismatches} mismatches");
    // UBENCH_KERNEL=avx2|sse41|neon picks a backend (default: the best here)
    use blast_rs::xdrop_simd::{Kernel, SimdQuery};
    let simd = match std::env::var("UBENCH_KERNEL").as_deref() {
        Ok("avx2") => SimdQuery::new_with(Kernel::Avx2, &q.buf, q.blast_len(), &up.matrix, &up.x_dropoff),
        Ok("sse41") => SimdQuery::new_with(Kernel::Sse41, &q.buf, q.blast_len(), &up.matrix, &up.x_dropoff),
        Ok("neon") => SimdQuery::new_with(Kernel::Neon, &q.buf, q.blast_len(), &up.matrix, &up.x_dropoff),
        _ => SimdQuery::new(&q.buf, q.blast_len(), &up.matrix, &up.x_dropoff),
    };
    if let Some(v) = &simd {
        println!("kernel	{:?}", v.kernel());
    }
    match &simd {
        None => println!("simd\tnot eligible for this batch"),
        Some(v) => {
            let t = Instant::now();
            for e in &exts {
                let o = e.oid as usize;
                let (buf, s0) = db.bases_padded(o);
                let r = v.extend(buf, s0, db.len(o), e.q_off as usize, e.s_off as usize, up.x_dropoff[ctx(e.q_off as usize)]);
                acc += r.3 as i64;
            }
            let t_simd = t.elapsed();
            black_box(acc);
            println!("simd\tBLAST's extensions only: {:.2?} = {:.0} ns/extension ({:.1}x the profile kernel)",
                     t_simd, t_simd.as_nanos() as f64 / exts.len() as f64, t_prof.as_secs_f64() / t_simd.as_secs_f64());
            let (mut bad, mut shown) = (0, 0);
            for h in &hits {
                let o = h.oid as usize;
                let x = up.x_dropoff[ctx(h.q_off as usize)];
                let a = ungapped::extend_exact(&q, db.packed(o), db.len(o), &up.matrix, h.q_off as usize, h.s_off as usize, x);
                let (buf, s0) = db.bases_padded(o);
                let b = v.extend(buf, s0, db.len(o), h.q_off as usize, h.s_off as usize, x);
                if a != b {
                    bad += 1;
                    if shown < 5 {
                        shown += 1;
                        println!("  seed {h:?}: reference {a:?}, simd {b:?}");
                    }
                }
            }
            println!("check\tsimd vs reference kernel on every seed: {bad} mismatches");
            #[cfg(feature = "kstats")]
            {
                use std::sync::atomic::Ordering::Relaxed;
                let k: Vec<u64> = blast_rs::xdrop_simd::KSTATS.iter().map(|c| c.load(Relaxed)).collect();
                let e = k[6] as f64;
                println!("blocks per extension (all kernel calls, {} extensions):", k[6]);
                println!("  left : quiet {:.2}  fast stop {:.2}  exact {:.2}", k[0] as f64 / e, k[1] as f64 / e, k[2] as f64 / e);
                println!("  right: quiet {:.2}  fast stop {:.2}  exact {:.2}", k[3] as f64 / e, k[4] as f64 / e, k[5] as f64 / e);
            }
        }
    }

    let t = Instant::now();
    for h in &hits {
        let o = h.oid as usize;
        let r = ungapped::extend_exact(&q, db.packed(o), db.len(o), &up.matrix, h.q_off as usize, h.s_off as usize,
                                       up.x_dropoff[ctx(h.q_off as usize)]);
        acc += r.3 as i64;
    }
    black_box(acc);
    println!("kernel\tevery seed (speculation): {:.2?}", t.elapsed());

    let (mut l, mut r, mut tot) = (Vec::new(), Vec::new(), Vec::new());
    for e in &exts {
        let o = e.oid as usize;
        let (a, b) = walk(&q, db.packed(o), db.len(o), &up.matrix, e.q_off as usize, e.s_off as usize,
                          up.x_dropoff[ctx(e.q_off as usize)]);
        l.push(a); r.push(b); tot.push(a + b);
    }
    let steps: usize = tot.iter().sum();
    println!("steps\t{} total, {:.1} per extension; {:.2} ns/step in the kernel",
             steps, steps as f64 / exts.len() as f64, t_kernel.as_nanos() as f64 / steps as f64);
    let p = [0.1, 0.25, 0.5, 0.75, 0.9, 0.99, 0.999];
    println!("left\tp10/25/50/75/90/99/99.9 = {:?}", pct(&mut l, &p));
    println!("right\tp10/25/50/75/90/99/99.9 = {:?}", pct(&mut r, &p));
    for b in [8, 16, 32, 64] {
        let within = |v: &[usize]| v.iter().filter(|&&x| x <= b).count() as f64 / v.len() as f64 * 100.0;
        println!("within {b:>2}\tleft {:.1}%  right {:.1}%", within(&l), within(&r));
    }
}
