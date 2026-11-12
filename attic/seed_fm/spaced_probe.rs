//! spaced_probe: cost of finding discontiguous-megablast template matches
//! (spaced seeds) with an FM-index (backtracking over don't-care
//! positions) versus a sorted index keyed by the template's bases.
//! A measurement prototype for docs/research/seed_fm_findings.md, not a seeder: it
//! counts matching (query window, subject position) pairs both ways and
//! checks the two counts agree.
//!
//!   spaced_probe <db prefix> <query fasta> <template, e.g. 101101100101101101>

use blast_rs::{blastdb::NuclDb, fmindex::{Fm, Stats}, query::{Query, read_fasta}, seed_fm::{FmDb, Layout}};
use std::{env, time::Instant};

fn main() {
    let a: Vec<String> = env::args().collect();
    let db = NuclDb::open(&a[1]).expect("db");
    let q = Query::from_seqs(&read_fasta(&a[2]).expect("query"));
    let tmpl: Vec<bool> = a[3].bytes().map(|b| b == b'1').collect();
    let span = tmpl.len();
    let care: Vec<usize> = (0..span).filter(|&i| tmpl[i]).collect();
    let weight = care.len();
    let bases: usize = (0..db.num_seqs()).map(|i| db.len(i)).sum();

    // query windows: (template key, start), unambiguous over the whole span
    let mut words: Vec<u64> = Vec::new();
    for c in &q.contexts {
        for s in c.start..(c.start + c.len + 1).saturating_sub(span) {
            if (0..span).all(|k| q.at(s + k) < 4) {
                words.push(care.iter().fold(0u64, |k, &i| k << 2 | q.at(s + i) as u64));
            }
        }
    }
    words.sort_unstable();
    let uniq = { let mut w = words.clone(); w.dedup(); w };
    println!("template {} (weight {weight}, span {span}); {} query windows, {} distinct keys; db {bases} bases",
             a[3], words.len(), uniq.len());

    // FM-index (per-5Mb-pack, as the contiguous seeder uses)
    let t = Instant::now();
    let idx = FmDb::build(&db, Layout::Pack(5_000_000), 32, 4);
    let t_fm_build = t.elapsed();
    let t = Instant::now();
    let (mut nodes, mut hits, mut st) = (0u64, 0u64, Stats::default());
    for b in &idx.blocks {
        for &key in &uniq {
            let mult = words.partition_point(|&w| w <= key) - words.partition_point(|&w| w < key);
            hits += mult as u64 * dfs(&b.fm, &tmpl, &care, key, span, 0, 0, b.fm.rows() as u32, &mut nodes, &mut st);
        }
    }
    let t_fm = t.elapsed();
    println!("fm\tbuild {t_fm_build:.1?}, {} B; search {t_fm:.1?}: {nodes} LF steps (intervals visited), {} rows located, {hits} window×position matches",
             idx.bytes(), st.located);

    // sorted index keyed by template bases: (key << 32 | pos) per position,
    // over the same chunks
    let t = Instant::now();
    let mut keys: Vec<u64> = Vec::with_capacity(bases);
    let mut gpos = 0u64;
    for c in &idx.chunks {
        let s = &db.bases(c.oid as usize)[c.offset as usize..(c.offset + c.len) as usize];
        for p in 0..(s.len() + 1).saturating_sub(span) {
            let k = care.iter().fold(0u64, |k, &i| k << 2 | s[p + i] as u64);
            keys.push(k << 32 | (gpos + p as u64));
        }
        gpos += s.len() as u64;
    }
    keys.sort_unstable();
    let t_sort_build = t.elapsed();
    let t = Instant::now();
    let mut hits2 = 0u64;
    let shift = 32;
    for &key in &uniq {
        let mult = words.partition_point(|&w| w <= key) - words.partition_point(|&w| w < key);
        let lo = keys.partition_point(|&e| e >> shift < key);
        let hi = keys.partition_point(|&e| e >> shift <= key);
        hits2 += (mult * (hi - lo)) as u64;
    }
    let t_sorted = t.elapsed();
    println!("sorted\tbuild {t_sort_build:.1?}, {} B; lookup {t_sorted:.1?}: {hits2} matches", keys.len() * 8);
    assert_eq!(hits, hits2, "FM and sorted index disagree");
}

/// Backward search of the template from its right end; don't-care
/// positions branch into every base with a non-empty interval. Returns
/// the number of text positions matching.
#[allow(clippy::too_many_arguments)]
fn dfs(fm: &Fm, tmpl: &[bool], care: &[usize], key: u64, span: usize, depth: usize, l: u32, r: u32,
       nodes: &mut u64, st: &mut Stats) -> u64 {
    if depth == span {
        // locate cost is the same as for contiguous seeds; count rows only
        st.located += (r - l) as u64;
        return (r - l) as u64;
    }
    let i = span - 1 - depth;
    let weight = care.len();
    let mut total = 0;
    let mut go = |c: usize, total: &mut u64| {
        let (nl, nr) = if depth == 0 { fm.base_rows(c) } else { *nodes += 1; fm.step(c, l, r) };
        if nl < nr {
            *total += dfs(fm, tmpl, care, key, span, depth + 1, nl, nr, nodes, st);
        }
    };
    if tmpl[i] {
        let k = care.iter().position(|&x| x == i).unwrap();
        let c = (key >> (2 * (weight - 1 - k)) & 3) as usize;
        go(c, &mut total);
    } else {
        for c in 0..4 {
            go(c, &mut total);
        }
    }
    total
}
