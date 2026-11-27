//! Sequence input and storage: the FASTA reader, 2-bit packed bases, and
//! BLAST's random generator for resolving ambiguity codes.

pub mod alphabet;
pub mod cmath;
pub mod crandom;
pub mod fasta;
pub mod packed;
pub mod keep;
pub mod pool;
pub(crate) mod sched;
