//! Output: tabular `-outfmt 6/7/10/20` (`tabular`: every column, comment
//! blocks, taxonomy), RMBlast's statistics columns (`rmblast`), BLAST's
//! number formatting (`text`), and the alignment-format converter
//! (`alnfmt`: SAM, PAF, CIGAR).

pub mod alnfmt;
pub mod render;
pub mod rmblast;
pub mod tabular;
pub mod text;

pub use crate::hits::HitList;
pub use rmblast::rmblast_stats;
pub use text::{tabular_bit_score, tabular_evalue};
