//! The search target, either a BLAST database or a -subject set, and the
//! sequence data the engine reads from it.

use crate::db::seqdb::{Chunk, SeqDb, Totals, chunks};
use crate::db::subjects::{self, Subject};

pub enum Target {
    Db(SeqDb),
    Subjects(Vec<Subject>),
}

impl Target {
    /// The OIDs searched, in order.
    pub fn oids(&self) -> std::borrow::Cow<'_, [usize]> {
        match self {
            Target::Db(db) => std::borrow::Cow::Borrowed(db.searched_oids()),
            Target::Subjects(s) => std::borrow::Cow::Owned((0..s.len()).collect()),
        }
    }

    pub fn len(&self, oid: usize) -> usize {
        match self {
            Target::Db(db) => db.seq_len(oid),
            Target::Subjects(s) => s[oid].len(),
        }
    }

    /// Approximate length for work planning, never for anything that affects
    /// output. For a database it comes from the .nin offsets alone and may be
    /// up to 4 bases over, which avoids touching the last .nsq byte of every
    /// subject.
    pub fn plan_len(&self, oid: usize) -> usize {
        match self {
            Target::Db(db) => db.span_len(oid),
            Target::Subjects(s) => s[oid].len(),
        }
    }

    pub fn is_empty(&self, oid: usize) -> bool {
        self.len(oid) == 0
    }

    pub fn packed(&self, oid: usize) -> &[u8] {
        match self {
            Target::Db(db) => {
                let (v, i) = db.locate(oid);
                v.packed(i)
            }
            Target::Subjects(s) => &s[oid].packed,
        }
    }

    /// Scan ranges of a soft-masked subject. Empty when unmasked.
    pub fn soft(&self, oid: usize) -> &[(i32, i32)] {
        match self {
            Target::Db(_) => &[],
            Target::Subjects(s) => &s[oid].seq_ranges,
        }
    }

    /// The subject's chunks with their merge overlaps, and whether the scan
    /// takes the masked path (`subject->mask_type`).
    pub fn subject_chunks(&self, oid: usize) -> (Vec<(Chunk, i32)>, bool) {
        if let Target::Db(SeqDb { masks: Some(m), .. }) = self {
            return (m.chunks(oid, self.len(oid) as i32), true);
        }
        let soft = self.soft(oid);
        (crate::db::mask::with_overlaps(chunks(self.len(oid) as i32, soft)), !soft.is_empty())
    }

    /// [`Target::blastna`] with hard-masked bases replaced, as fetched for
    /// ungapped re-evaluation and traceback.
    pub fn blastna_search(&self, oid: usize) -> Vec<u8> {
        let mut s = self.blastna(oid);
        if let Target::Db(SeqDb { masks: Some(m), .. }) = self {
            m.apply_hard(oid, &mut s);
        }
        s
    }

    /// Sorted, disjoint runs that override a database subject's packed bases
    /// in [`Target::blastna_search`]. These are the ambiguity runs as
    /// [`SeqDb::blastna`] writes them, then hard-mask intervals as 10. Empty
    /// for -subject sets.
    pub fn subject_runs(&self, oid: usize, runs: &mut Vec<(u32, u32, u8)>) {
        runs.clear();
        runs.extend_from_slice(&self.runs_shared(oid, true));
    }

    /// [`Target::subject_runs`] with `hard`, else [`Target::amb_runs`],
    /// cached in `SeqDb::run_cache` and shared by all threads. Rebuilding
    /// them per call cost a genome's whole ambiguity tables per traceback
    /// group.
    pub fn runs_shared(&self, oid: usize, hard: bool) -> std::sync::Arc<[(u32, u32, u8)]> {
        let Target::Db(db) = self else { return std::sync::Arc::from(&[][..]) };
        // without hard masks both lists are the same, so cache one entry
        let hard = hard && db.masks.as_ref().is_some_and(|m| m.hard);
        let key = (oid as u32, hard);
        if let Some(r) = db.run_cache.read().unwrap_or_else(|e| e.into_inner()).get(&key) {
            return r.clone();
        }
        let mut v = Vec::new();
        if hard { self.build_subject_runs(oid, &mut v) } else { self.build_amb_runs(oid, &mut v) }
        let a: std::sync::Arc<[(u32, u32, u8)]> = v.into();
        db.run_cache.write().unwrap_or_else(|e| e.into_inner()).entry(key).or_insert(a).clone()
    }

    fn build_subject_runs(&self, oid: usize, runs: &mut Vec<(u32, u32, u8)>) {
        self.build_amb_runs(oid, runs);
        let Target::Db(db) = self else { return };
        let n = self.len(oid) as u32;
        if let Some(m) = &db.masks
            && m.hard
        {
            let ms = m.masks(oid);
            let mut k = 0;
            while k < ms.len() && ms[k].1 == 0 {
                k += 1;
            }
            while k < ms.len() && ms[k].0 < n {
                crate::seq::packed::paint(runs, ms[k].0, ms[k].1.min(n), 10);
                k += 1;
            }
        }
    }

    /// A database subject's ambiguity runs as blastna codes, sorted and
    /// disjoint, as [`SeqDb::blastna`] writes them. Empty for -subject sets.
    pub fn amb_runs(&self, oid: usize, runs: &mut Vec<(u32, u32, u8)>) {
        runs.clear();
        runs.extend_from_slice(&self.runs_shared(oid, false));
    }

    fn build_amb_runs(&self, oid: usize, runs: &mut Vec<(u32, u32, u8)>) {
        runs.clear();
        let Target::Db(db) = self else { return };
        let (v, i) = db.locate(oid);
        let n = v.seq_len(i) as u32;
        for (pos, len, code) in v.ambiguities(i) {
            let (a, b) = (pos.min(n), pos.saturating_add(len).min(n));
            crate::seq::packed::paint(runs, a, b, crate::seq::alphabet::NCBI4NA_TO_BLASTNA[code as usize]);
        }
    }

    /// [`Target::blastna_window`] into `buf`, using precomputed
    /// [`Target::amb_runs`].
    pub fn window_into(&self, oid: usize, from: usize, to: usize, runs: &[(u32, u32, u8)], buf: &mut Vec<u8>) {
        buf.clear();
        // clamped as blastna_window clamps
        let n = match self {
            Target::Db(db) => db.seq_len(oid),
            Target::Subjects(s) => s[oid].blastna.len(),
        };
        let (from, to) = (from.min(n), to.min(n).max(from.min(n)));
        buf.push(15);
        match self {
            Target::Db(_) => {
                crate::seq::packed::unpack_into(self.packed(oid), from, to, buf);
                let mut r = runs.partition_point(|r| r.1 as usize <= from);
                while r < runs.len() && (runs[r].0 as usize) < to {
                    let (a, b) = ((runs[r].0 as usize).max(from), (runs[r].1 as usize).min(to));
                    buf[a - from + 1..b - from + 1].fill(runs[r].2);
                    r += 1;
                }
            }
            Target::Subjects(s) => buf.extend_from_slice(&s[oid].blastna[from..to]),
        }
        buf.push(15);
    }

    /// Sets hard-masked bases in a [`Target::window_into`] window to
    /// [`crate::output::render::MASKED`], so the printed alignment and its
    /// identity counts match what the search aligned against. BLAST prints
    /// the real bases instead; this is the default here. No-op without hard
    /// masks.
    pub fn hard_mask_window(&self, oid: usize, from: usize, buf: &mut [u8]) {
        let Target::Db(db) = self else { return };
        let Some(m) = db.masks.as_ref().filter(|m| m.hard) else { return };
        let from = from.min(db.seq_len(oid));
        let to = from + buf.len().saturating_sub(2);
        for (a, b) in m.masks(oid) {
            let (a, b) = ((a as usize).max(from), (b as usize).min(to));
            if a < b {
                buf[a - from + 1..b - from + 1].fill(crate::output::render::MASKED);
            }
        }
    }

    /// True under -db_hard_mask, where the traceback's identity count can
    /// differ from the printed letters.
    pub fn hard_masked(&self) -> bool {
        matches!(self, Target::Db(SeqDb { masks: Some(m), .. }) if m.hard)
    }

    /// Appends [`Target::blastna_search`] to `ar`, decoded only inside the
    /// windows `ar.ranges` (sorted, disjoint, within `0..len + 2`; see
    /// [`crate::seq::packed::sb_windows`]). Every traceback read must fall
    /// inside a window. A read outside panics or fails the lanes' range
    /// assertion.
    pub fn decode_windows(&self, oid: usize, ar: &mut crate::seq::packed::SubjArena) {
        let n = self.len(oid);
        let wins = std::mem::take(&mut ar.ranges);
        let runs = self.runs_shared(oid, true);
        ar.push(n);
        for &(lo, hi) in &wins {
            let (lo, hi) = (lo.min(n + 2), hi.min(n + 2));
            ar.window(lo);
            let base = ar.buf.len();
            if lo == 0 {
                ar.buf.push(15);
            }
            // subject positions a..b
            let (a, b) = (lo.max(1) - 1, (hi.max(1) - 1).min(n));
            if a < b {
                match self {
                    Target::Db(_) => crate::seq::packed::unpack_into(self.packed(oid), a, b, &mut ar.buf),
                    Target::Subjects(s) => ar.buf.extend_from_slice(&s[oid].blastna[a..b]),
                }
                // the runs overlapping a..b; position k at base + k + 1 - lo
                let mut r = runs.partition_point(|r| r.1 as usize <= a);
                while r < runs.len() && (runs[r].0 as usize) < b {
                    let (ra, rb) = ((runs[r].0 as usize).max(a), (runs[r].1 as usize).min(b));
                    ar.buf[base + ra + 1 - lo..base + rb + 1 - lo].fill(runs[r].2);
                    r += 1;
                }
            }
            if hi == n + 2 && lo < hi {
                ar.buf.push(15);
            }
            debug_assert_eq!(ar.buf.len() - base, hi.saturating_sub(lo));
        }
        ar.ranges = wins;
    }

    /// [`Target::blastna`] for positions `from..to` (clamped), between
    /// sentinels. Position k is `window[k - from + 1]`.
    pub fn blastna_window(&self, oid: usize, from: usize, to: usize) -> Vec<u8> {
        match self {
            Target::Db(db) => db.blastna_window(oid, from, to),
            Target::Subjects(s) => {
                let b = &s[oid].blastna;
                let (from, to) = (from.min(b.len()), to.min(b.len()).max(from.min(b.len())));
                let mut v = Vec::with_capacity(to - from + 2);
                v.push(15);
                v.extend_from_slice(&b[from..to]);
                v.push(15);
                v
            }
        }
    }

    /// blastna with the true ambiguity codes, between two sentinels.
    pub fn blastna(&self, oid: usize) -> Vec<u8> {
        match self {
            Target::Db(db) => db.blastna(oid),
            Target::Subjects(s) => {
                let mut v = Vec::with_capacity(s[oid].blastna.len() + 2);
                v.push(15);
                v.extend_from_slice(&s[oid].blastna);
                v.push(15);
                v
            }
        }
    }

    pub fn totals(&self) -> Totals {
        match self {
            Target::Db(db) => db.totals(),
            Target::Subjects(s) => subjects::totals(s),
        }
    }

    /// Offset of the searched range in the full subject (-subject_loc).
    pub fn offset(&self, oid: usize) -> i32 {
        match self {
            Target::Db(_) => 0,
            Target::Subjects(s) => s[oid].offset as i32,
        }
    }
}

#[cfg(test)]
mod window_tests {
    use super::*;
    use crate::seq::packed::{SubjArena, sb_windows};

    /// Random window sets over the local test databases must decode the same
    /// bytes as the whole subject, also through `Subj::view`. Missing
    /// databases (or BLASTN_RS_TESTDATA unset) are skipped.
    #[test]
    fn decode_windows_matches_whole_subject() {
        let Ok(td) = std::env::var("BLASTN_RS_TESTDATA") else {
            eprintln!("BLASTN_RS_TESTDATA not set; skipping");
            return;
        };
        let c = format!("{td}/blastn-corpus");
        let dbs: [(String, Option<&str>); 4] = [
            (format!("{c}/db_amb/amb"), None),
            (format!("{c}/db_amb/amb_dust"), Some("11")),
            (format!("{c}/db16S/16S_ribosomal_RNA"), None),
            (format!("{c}/db_big/zf"), None),
        ];
        let mut x = 0x2545_f491_4f6c_dd1du64;
        let mut rnd = |n: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % n.max(1)
        };
        let mut ar = SubjArena::default();
        let mut tested = 0;
        for (path, hard) in &dbs {
            let Ok(mut db) = SeqDb::open(path) else { continue };
            if let Some(a) = hard {
                let arg = crate::db::mask::DbMaskArg { algo: a.to_string(), hard: true };
                db.masks = crate::db::mask::DbMasks::open(&db, &arg).unwrap();
                assert!(db.masks.is_some(), "{path}: no mask {a}");
            }
            let tgt = Target::Db(db);
            let oids = tgt.oids().into_owned();
            // only a few zf chromosomes, since whole decodes are 50+ MB each
            let pick: Vec<usize> = if oids.len() > 1000 || path.ends_with("zf") {
                (0..if path.ends_with("zf") { 3 } else { 300 }).map(|_| oids[rnd(oids.len() as u64) as usize]).collect()
            } else {
                oids
            };
            for oid in pick {
                let n = tgt.len(oid);
                let whole = tgt.blastna_search(oid);
                for _ in 0..4 {
                    let mut r: Vec<(usize, usize)> = (0..1 + rnd(6))
                        .map(|_| {
                            let a = rnd(n as u64 + 1) as usize;
                            let m = 1 + rnd(20_000);
                            (a, a + rnd(m) as usize)
                        })
                        .collect();
                    if rnd(4) == 0 {
                        r.push((0, n));
                    }
                    let mut w = Vec::new();
                    sb_windows(&mut r, n, rnd(2000) as usize, &mut w);
                    ar.clear();
                    ar.ranges = w.clone();
                    tgt.decode_windows(oid, &mut ar);
                    let s = ar.subj(0);
                    assert_eq!(s.s_len as usize, n);
                    assert_eq!(s.n_wins(), w.len());
                    for (k, &(lo, hi)) in w.iter().enumerate() {
                        let v = s.win(k);
                        assert_eq!(v.lo as usize, lo);
                        assert_eq!(v.buf, &whole[lo..hi], "{path} oid {oid} window {lo}..{hi}");
                        for _ in 0..8 {
                            let p = (lo + rnd((hi - lo) as u64) as usize) as i32;
                            assert_eq!(s.view(p).sb(p), whole[p as usize]);
                        }
                    }
                    tested += 1;
                }
            }
        }
        eprintln!("decode_windows_matches_whole_subject: {tested} window sets");
    }
}
