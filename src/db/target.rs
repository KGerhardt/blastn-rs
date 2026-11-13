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

    /// The subject as the traceback reads it ([`Target::blastna_search`]),
    /// decoded only inside `windows` (subject positions, half-open; sorted
    /// or not): a full-length buffer allocated zeroed and untouched (fresh
    /// pages cost no memory until written) with the windows filled in, so
    /// the traceback's indexing is unchanged. Every read the traceback makes
    /// must fall inside a window (docs/parallel_proposals/decode_ranges.md
    /// §2.2); `poison` fills the rest with N first (check mode: an escaped
    /// read then changes scores).
    pub fn blastna_search_windows(&self, oid: usize, windows: &[(usize, usize)], poison: bool) -> Vec<u8> {
        let n = self.len(oid);
        let mut s = vec![0u8; n + 2];
        if poison {
            s.fill(14);
        }
        s[0] = 15;
        s[n + 1] = 15;
        for &(a, b) in windows {
            let (a, b) = (a.min(n), b.min(n));
            if a < b {
                let w = self.blastna_window(oid, a, b);
                s[a + 1..b + 1].copy_from_slice(&w[1..w.len() - 1]);
            }
        }
        if let Target::Db(SeqDb { masks: Some(m), .. }) = self {
            m.apply_hard(oid, &mut s);
        }
        s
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
