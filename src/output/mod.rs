//! Output: tabular `-outfmt 6/7/10/20` (`tabular`: every column, comment
//! blocks, taxonomy), RMBlast's statistics columns (`rmblast`), BLAST's
//! number formatting (`text`), and the alignment-format converter
//! (`alnfmt`: SAM, PAF, CIGAR).

pub mod alnfmt;
mod html_entities;
pub mod pairwise;
pub mod render;
pub mod rmblast;
#[cfg(feature = "store")]
pub mod store;
pub mod tabular;
pub mod text;

pub use crate::hits::HitList;
pub use rmblast::{rmblast_stats, RmStats};
pub use text::{tabular_bit_score, tabular_evalue};
