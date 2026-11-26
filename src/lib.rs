//! blast_rs: NCBI BLAST 2.17's blastn and RMBlast's rmblastn in Rust, one
//! search engine for every task, byte-identical to BLAST (docs/plan.md,
//! docs/decisions.md; the documents are indexed in docs/README.md).
//!
//! Public API used by other tools (kept stable; pinned by tests/api.rs):
//! [`rmblastn::call`], [`rmblastn::Libraries`], [`rmblastn::version`],
//! [`makeblastdb::run`].

pub mod alloc;
pub mod cli;
pub mod db;
#[cfg(feature = "devtools")]
pub mod devtools;
pub mod engine;
pub mod extend;
pub mod hits;
pub mod kstats;
pub mod output;
pub mod query;
pub mod repeatmasker;
#[cfg(feature = "store")]
pub mod results;
pub mod scoring;
/// One library entry for every search (blastn tasks, rmblastn).
#[cfg(feature = "store")]
pub mod search;
pub mod seed;
pub mod seq;
pub mod traceback;

// the stable public paths (MaskerAide)
pub use db::makeblastdb;
/// The rayon a caller builds its pool with for `rmblastn::call_in`.
pub use rayon;
pub use repeatmasker::rmblastn;
