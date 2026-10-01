//! tbench: traceback's work on one rmblastn call (compatibility mode): its
//! time, how many HSPs traceback skips as contained (what running every DP
//! speculatively would waste), and, built with `--features kstats`, the
//! shape of every ALIGN_EX DP.
//!
//!   tbench <db prefix> <query fasta> <BLASTMAT dir> <rmblastn args...>

use blast_rs::{
    query::read_fasta,
    search::{self, Library, Observer, SearchParams},
    traceback::{TbHsp, TbTry},
};
use std::{env, time::{Duration, Instant}};

#[derive(Default)]
struct Tb {
    lists: usize,
    tried: usize,
    skipped: usize,
    final_hsps: usize,
    last: Option<Instant>,
    time: Duration,
}

impl Observer for Tb {
    fn prelim(&mut self, _: u32, _: &[blast_rs::gapped::Hsp]) {
        self.last = Some(Instant::now());
    }
    fn traced(&mut self, _: u32, _: u32, tries: &[TbTry], hsps: &[TbHsp]) {
        if let Some(t) = self.last.take() {
            self.time += t.elapsed();
        }
        self.lists += 1;
        self.tried += tries.iter().filter(|t| t.done.is_some()).count();
        self.skipped += tries.iter().filter(|t| t.done.is_none()).count();
        self.final_hsps += hsps.len();
        self.last = Some(Instant::now());
    }
}

#[cfg(feature = "kstats")]
fn pct<T: Copy + Ord>(v: &mut [T]) -> Vec<T> {
    v.sort_unstable();
    [0.1, 0.5, 0.9, 0.99, 1.0].iter().map(|&p| v[((v.len() - 1) as f64 * p) as usize]).collect()
}

fn main() {
    let a: Vec<String> = env::args().collect();
    let p = SearchParams::from_rmblastn_args(&a[4..], &a[3]).expect("rmblastn arguments");
    let lib = Library::open(&a[1]).expect("open library");
    let seqs = read_fasta(&a[2]).expect("read query");
    let qs: Vec<&[u8]> = seqs.iter().map(|s| &s[..]).collect();
    let mut tb = Tb::default();
    let t = Instant::now();
    search::search_call_with(&lib, &p, &qs, &mut search::Workspace::default(), &mut tb);
    println!("call {:.2?}; traceback ~{:.2?} over {} lists: {} DPs run, {} HSPs skipped as contained ({:.1}% of attempts), {} final HSPs",
             t.elapsed(), tb.time, tb.lists, tb.tried, tb.skipped,
             100.0 * tb.skipped as f64 / (tb.tried + tb.skipped).max(1) as f64, tb.final_hsps);
    #[cfg(feature = "kstats")]
    {
        let mut v = blast_rs::traceback::TB_SHAPES.lock().unwrap().clone();
        let cells: u64 = v.iter().map(|x| x.1 as u64).sum();
        println!("ALIGN_EX calls {} (two per DP), cells {cells}; percentiles 10/50/90/99/max:", v.len());
        println!("  rows        {:?}", pct(&mut v.iter().map(|x| x.0).collect::<Vec<_>>()));
        println!("  cells       {:?}", pct(&mut v.iter().map(|x| x.1).collect::<Vec<_>>()));
        println!("  widest row  {:?}", pct(&mut v.iter().map(|x| x.2).collect::<Vec<_>>()));
        println!("  best score  {:?}", pct(&mut v.iter().map(|x| x.3).collect::<Vec<_>>()));
        let over = v.iter().filter(|x| x.3 > 32000).count();
        println!("  best score over 32000: {over} calls; cells per row {:.1}", cells as f64 / v.iter().map(|x| x.0 as u64).sum::<u64>() as f64);
        let amb = &blast_rs::traceback::TB_AMB;
        println!("  calls reaching an ambiguous query row: {}; such rows {}",
                 amb.0.load(std::sync::atomic::Ordering::Relaxed), amb.1.load(std::sync::atomic::Ordering::Relaxed));
        v.clear();
    }
}
