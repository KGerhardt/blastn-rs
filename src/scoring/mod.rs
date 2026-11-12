//! Scoring and statistics: matrices (reward/penalty and RMBlast's),
//! Karlin–Altschul parameters (`ka`: computed; `nucl_ka`, `rmblast_ka`:
//! BLAST's tables), and the per-batch parameter derivation (`params`:
//! cutoffs, X-drops, effective lengths, e-values, bit scores).

pub mod complexity;
pub mod ka;
pub mod matrix;
pub mod nucl_ka;
pub mod params;
pub mod rmblast_ka;
