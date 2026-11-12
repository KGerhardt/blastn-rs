//! Measurement for the M9 design (docs/parallel_proposals/README.md item
//! 4): with `BLAST_RS_HASHSTAT=<unit bases>` (0: one unit per subject
//! chunk), a shadow word finder runs every unit of consecutive subject
//! chunks speculatively (BLAST's diagonal hash as if earlier units had
//! left unlimited stale cells) next to the real one. Per unit: whether the
//! per-bucket count rule fails (some bucket took more old cells than the
//! real chain had), whether any hash lookup returned something else (what
//! op-log replay validation checks), and whether the unit's ungapped
//! results differ (a recompute is really needed). Output never changes.
//!
//! For setups on the diagonal array or exact table (M9 T0), each unit's
//! shadow word finder is built fresh at the unit start instead: the claim
//! is that these containers carry nothing a later unit reads, so the
//! "results differ" counter must stay 0.

use crate::extend::ungapped::{NaExtension, SubjectView, WordFinder};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// (units, units starting a setup, count rule fails, reads differ,
/// results differ; the same four for units after the first of a setup;
/// then for array/exact setups: units, results differ)
pub static COUNTS: [AtomicU64; 10] = [const { AtomicU64::new(0) }; 10];

pub struct Stat<'a> {
    spec: WordFinder<'a>,
    /// array/exact setups: a fresh word finder per unit
    fresh: Option<(Box<dyn Fn() -> WordFinder<'a> + 'a>, bool)>,
    unit_bases: u64,
    acc: u64,
    open: bool,
    first: bool,
    started: bool,
    l: Vec<u32>,
    out_real: u64,
    out_spec: u64,
    real_reads: u64,
}

fn fold(h: u64, e: Option<NaExtension>) -> u64 {
    let v = e.map_or(0x9E37u64, |e| {
        [e.q_off, e.s_off, e.saved as i32, e.q_start, e.s_start, e.length, e.score]
            .iter()
            .fold(0u64, |x, &y| (x ^ y as u32 as u64).wrapping_mul(0x0000_0100_0000_01B3))
    });
    (h ^ v).wrapping_mul(0x0000_0100_0000_01B3).rotate_left(5)
}

impl<'a> Stat<'a> {
    pub fn new(wf: &mut WordFinder<'a>, mk: impl Fn() -> WordFinder<'a> + 'a) -> Option<Self> {
        let unit_bases: u64 = std::env::var("BLAST_RS_HASHSTAT").ok()?.parse().ok()?;
        let mk: Box<dyn Fn() -> WordFinder<'a> + 'a> = Box::new(mk);
        let mut spec = mk();
        let fresh = if wf.hash_mode() {
            wf.count_reads();
            spec.count_reads();
            None
        } else {
            let exact = wf.exact_mode();
            if exact {
                spec.exact_diagonals();
            }
            Some((mk, exact))
        };
        Some(Stat { spec, fresh, unit_bases, acc: 0, open: false, first: true, started: false, l: Vec::new(),
                    out_real: 0, out_spec: 0, real_reads: 0 })
    }

    pub fn chunk_start(&mut self, wf: &mut WordFinder<'a>, len: u64) {
        if !self.open || self.acc >= self.unit_bases {
            self.close();
            self.first = !self.started;
            self.started = true;
            if let Some((mk, exact)) = &self.fresh {
                // a word finder built now: an empty table at the start offset
                self.spec = mk();
                if *exact {
                    self.spec.exact_diagonals();
                }
            } else {
                self.l = wf.chain_lengths();
                wf.reset_reads();
                self.spec.spec_unit();
                self.spec.reset_reads();
            }
            (self.out_real, self.out_spec, self.acc, self.real_reads, self.open) = (0, 0, 0, 0, true);
        }
        self.acc += len;
    }

    pub fn seed(&mut self, view: &SubjectView, qo: u32, so: u32, range: u32, real: Option<NaExtension>) {
        let e2 = self.spec.hit(view, qo, so, range);
        self.out_real = fold(self.out_real, real);
        self.out_spec = fold(self.out_spec, e2);
    }

    pub fn chunk_end(&mut self, wf: &WordFinder<'a>, len: i32) {
        self.spec.subject_done_len(len);
        self.real_reads = wf.reads();
    }

    fn close(&mut self) {
        if !self.open {
            return;
        }
        self.open = false;
        if self.fresh.is_some() {
            COUNTS[8].fetch_add(1, Relaxed);
            COUNTS[9].fetch_add((self.out_real != self.out_spec) as u64, Relaxed);
            return;
        }
        let taken = self.spec.spec_taken();
        let count_fail = taken.iter().zip(&self.l).any(|(u, l)| u > l);
        let read_diff = self.real_reads != self.spec.reads();
        let out_diff = self.out_real != self.out_spec;
        let base = if self.first { 0 } else { 4 };
        COUNTS[base].fetch_add(1, Relaxed);
        COUNTS[base + 1].fetch_add(count_fail as u64, Relaxed);
        COUNTS[base + 2].fetch_add(read_diff as u64, Relaxed);
        COUNTS[base + 3].fetch_add(out_diff as u64, Relaxed);
    }
}

impl Drop for Stat<'_> {
    fn drop(&mut self) {
        self.close();
    }
}

/// The counters on stderr when `BLAST_RS_HASHSTAT` is set.
pub fn report() {
    if std::env::var_os("BLAST_RS_HASHSTAT").is_none() {
        return;
    }
    let c: Vec<u64> = COUNTS.iter().map(|x| x.load(Relaxed)).collect();
    eprintln!("hashstat first-units {} count-fail {} read-diff {} out-diff {} | later-units {} count-fail {} \
               read-diff {} out-diff {}", c[0], c[1], c[2], c[3], c[4], c[5], c[6], c[7]);
    eprintln!("freshstat (array/exact) units {} out-diff {}", c[8], c[9]);
}
