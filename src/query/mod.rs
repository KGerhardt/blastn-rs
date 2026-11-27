//! Query handling: the blastna layout, batch setup and splitting of long
//! queries, streaming windows of records, batch sizing and the maskers.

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

/// 0-based inclusive range, as given by -query_loc and -subject_loc.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Range {
    pub from: u32,
    pub to: u32,
}
