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
    pub fn oids(&self) -> Vec<usize> {
        match self {
            Target::Db(db) => (0..db.num_oids()).filter(|&o| db.included(o)).collect(),
            Target::Subjects(s) => (0..s.len()).collect(),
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
