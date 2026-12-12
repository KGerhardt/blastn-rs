//! blast_rs: NCBI BLAST 2.17's blastn and RMBlast's rmblastn in Rust. All
//! tasks share one search engine, and output matches BLAST's.
//!
//! The stable API used by other tools is [`rmblastn::call`],
//! [`rmblastn::Libraries`], [`rmblastn::version`] and [`makeblastdb::run`]
//! (covered by tests/api.rs).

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
/// Library entry point for all searches.
#[cfg(feature = "store")]
pub mod search;
pub mod seed;
pub mod seq;
pub mod traceback;

// Stable public paths used by MaskerAide.
pub use db::makeblastdb;
/// Re-exported so callers of `rmblastn::call_in` build their pool with the same rayon.
pub use rayon;
pub use repeatmasker::rmblastn;

/// The error for a feature that needs SQLite in a build without it.
#[cfg(not(feature = "sqlite"))]
pub(crate) fn no_sqlite(what: &str) -> String {
    format!("{what} needs SQLite, and this build of blast-rs has none (Cargo feature \"sqlite\")")
}
