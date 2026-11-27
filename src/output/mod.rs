//! Output writers: BLAST tabular and pairwise text, RMBlast's statistics
//! columns, database result files, and conversion to SAM, PAF and CIGAR.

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
