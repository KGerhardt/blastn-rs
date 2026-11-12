//! Measurement for the M9 design (docs/parallel_proposals/README.md item
//! 4): with `BLAST_RS_HASHSTAT=<unit bases>` (0: one unit per subject
//! chunk), a shadow word finder runs every unit of consecutive subject
//! chunks speculatively (BLAST's diagonal hash as if earlier units had
//! left unlimited stale cells) next to the real one. Per unit: whether the
//! per-bucket count rule fails (some bucket took more old cells than the
//! real chain had), whether any hash lookup returned something else (what
//! op-log replay validation checks), and whether the unit's ungapped
//! results differ (a recompute is really needed). Output never changes.

use crate::extend::ungapped::{NaExtension, SubjectView, WordFinder};
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// (units, units starting a setup, count rule fails, reads differ,
/// results differ; the same four for units after the first of a setup)
pub static COUNTS: [AtomicU64; 8] = [const { AtomicU64::new(0) }; 8];

pub struct Stat<'a> {
    spec: WordFinder<'a>,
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
    pub fn new(wf: &mut WordFinder<'a>, mk: impl FnOnce() -> WordFinder<'a>) -> Option<Self> {
        let unit_bases: u64 = std::env::var("BLAST_RS_HASHSTAT").ok()?.parse().ok()?;
        if !wf.hash_mode() {
            return None;
        }
        wf.count_reads();
        let mut spec = mk();
        spec.count_reads();
        Some(Stat { spec, unit_bases, acc: 0, open: false, first: true, started: false, l: Vec::new(),
                    out_real: 0, out_spec: 0, real_reads: 0 })
    }

    pub fn chunk_start(&mut self, wf: &mut WordFinder<'a>, len: u64) {
        if !self.open || self.acc >= self.unit_bases {
            self.close();
            self.first = !self.started;
            self.started = true;
            self.l = wf.chain_lengths();
            wf.reset_reads();
            self.spec.spec_unit();
            self.spec.reset_reads();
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
}
