//! Sequences: the one FASTA reader, 2-bit packed bases, BLAST's random
//! generator (ambiguity → base).

pub mod alphabet;
pub mod cmath;
pub mod crandom;
pub mod fasta;
pub mod packed;
pub mod keep;
pub mod pool;
pub(crate) mod sched;
