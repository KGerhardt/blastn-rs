//! blast_rs: a Rust re-engineering of rmblastn, one stage at a time.
//! See PLAN.md and docs/.

pub mod alnfmt;
pub mod batch;
pub mod blastdb;
pub mod blastn;
pub mod compat;
pub mod crandom;
pub mod dbmask;
pub mod defline;
pub mod digest;
pub mod fasta;
pub mod gapped;
pub mod gapped_simd;
pub mod greedy;
pub mod makeblastdb;
pub mod mask;
pub mod matrix;
pub mod nucl_ka;
pub mod output;
pub mod packed;
pub mod params;
pub mod perf;
pub mod query;
pub mod rmblast_ka;
pub mod rmblastn;
pub mod search;
pub mod seqdb;
pub mod subjects;
pub mod scan;
pub mod seed;
pub mod seed_fm;
pub mod fmindex;
pub mod sais;
pub mod traceback;
pub mod ungapped;
pub mod xdrop_simd;
