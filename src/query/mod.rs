//! Queries: the blastna layout BLAST searches (`layout`, re-exported here),
//! reading and setting up a batch (`layer`: records, masks, contexts,
//! splitting long queries), windows of records read as the run goes
//! (`window`), the batch-size chain (`batch`), and the maskers
//! (`mask`).

pub mod batch;
pub mod layer;
pub mod layout;
pub mod mask;
pub mod window;

pub use layout::*;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Strand {
    Both,
    Plus,
    Minus,
}

/// A 0-based, inclusive range (`-query_loc`, `-subject_loc`).
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Range {
    pub from: u32,
    pub to: u32,
}
