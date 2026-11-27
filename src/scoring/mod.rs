//! Scoring matrices, Karlin-Altschul statistics and the per-batch search
//! parameters derived from them (cutoffs, X-drops, effective lengths,
//! e-values and bit scores).

pub mod complexity;
pub mod ka;
pub mod matrix;
pub mod nucl_ka;
pub mod params;
pub mod rmblast_ka;
