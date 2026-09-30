//! blast_rs: a Rust re-engineering of rmblastn, one stage at a time.
//! See PLAN.md and docs/.

pub mod batch;
pub mod blastdb;
pub mod digest;
pub mod gapped;
pub mod gapped_simd;
pub mod matrix;
pub mod params;
pub mod query;
pub mod rmblast_ka;
pub mod seed;
pub mod ungapped;
// AVX2 only so far (a portable rewrite is pending); elsewhere unused
#[cfg_attr(not(target_arch = "x86_64"), allow(dead_code))]
pub mod xdrop_simd;
