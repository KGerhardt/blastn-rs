//! What a search runs against: a BLAST database or a `-subject` set, and
//! what the engine reads from either (OIDs, lengths, packed and blastna
//! bases, soft-mask ranges, chunks, totals). Opening one from the command
//! line is `blastn::engine` (`Target::open`).

use crate::db::seqdb::{Chunk, SeqDb, Totals, chunks};
use crate::db::subjects::{self, Subject};

/// What the engine searches: a database or a `-subject` set.
pub enum Target {
    Db(SeqDb),
    Subjects(Vec<Subject>),
}

impl Target {
    /// The OIDs searched, in order (a database's list is built once and
    /// shared by every search of it).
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

    /// The subject's scan ranges when it is soft-masked (empty: unmasked).
    pub fn soft(&self, oid: usize) -> &[(i32, i32)] {
        match self {
            Target::Db(_) => &[],
            Target::Subjects(s) => &s[oid].seq_ranges,
        }
    }

    /// The subject's chunks with each one's merge overlap, and whether the
    /// scan takes the masked path (`subject->mask_type`; every subject of a
    /// database search with `-db_soft_mask` / `-db_hard_mask`).
    pub fn subject_chunks(&self, oid: usize) -> (Vec<(Chunk, i32)>, bool) {
        if let Target::Db(SeqDb { masks: Some(m), .. }) = self {
            return (m.chunks(oid, self.len(oid) as i32), true);
        }
        let soft = self.soft(oid);
        (crate::db::mask::with_overlaps(chunks(self.len(oid) as i32, soft)), !soft.is_empty())
    }

    /// The subject as the search fetches it for the ungapped re-evaluation
    /// and the traceback: [`Target::blastna`], hard-masked bases replaced
    /// (`-db_hard_mask`).
    pub fn blastna_search(&self, oid: usize) -> Vec<u8> {
        let mut s = self.blastna(oid);
        if let Target::Db(SeqDb { masks: Some(m), .. }) = self {
            m.apply_hard(oid, &mut s);
        }
        s
    }

    /// The runs that override a database subject's packed bases in
    /// [`Target::blastna_search`], into `runs` (sorted, disjoint): its
    /// ambiguity runs as blastna codes, applied in list order and clipped to
    /// the sequence as [`SeqDb::blastna`] writes them, then the hard-mask
    /// intervals as 10 (`-db_hard_mask`, as `DbMasks::apply_hard` writes
    /// them). Empty for `-subject` sets (their bytes are read).
    pub fn subject_runs(&self, oid: usize, runs: &mut Vec<(u32, u32, u8)>) {
        runs.clear();
        let Target::Db(db) = self else { return };
        let (v, i) = db.locate(oid);
        let n = v.seq_len(i) as u32;
        for (pos, len, code) in v.ambiguities(i) {
            let (a, b) = (pos.min(n), pos.saturating_add(len).min(n));
            crate::seq::packed::paint(runs, a, b, crate::seq::alphabet::NCBI4NA_TO_BLASTNA[code as usize]);
        }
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

    /// The subject as the traceback reads it ([`Target::blastna_search`]),
    /// decoded only inside the sb windows `ar.ranges` (sorted, disjoint,
    /// within `0..len + 2`; see [`crate::seq::packed::sb_windows`]) and
    /// appended to `ar` as its next subject: the packed bytes unpacked
    /// through a table, the override runs ([`Target::subject_runs`], built
    /// once here) laid over them. Every read the traceback makes must fall
    /// inside a window (docs/parallel_proposals/decode_ranges.md §2.2); one
    /// outside panics (slice bounds) or fails the lanes' range assertion.
    pub fn decode_windows(&self, oid: usize, ar: &mut crate::seq::packed::SubjArena) {
        let n = self.len(oid);
        let wins = std::mem::take(&mut ar.ranges);
        let mut runs = std::mem::take(&mut ar.runs);
        self.subject_runs(oid, &mut runs);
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
        ar.runs = runs;
    }

    /// [`Target::blastna`] for positions `from..to` only (clamped),
    /// between sentinels: position k is `window[k - from + 1]`.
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

    /// The searched range's offset in the full subject (`-subject_loc`).
    pub fn offset(&self, oid: usize) -> i32 {
        match self {
            Target::Db(_) => 0,
            Target::Subjects(s) => s[oid].offset as i32,
        }
    }
}
