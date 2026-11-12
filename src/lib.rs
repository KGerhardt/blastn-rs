//! blast_rs: NCBI BLAST 2.17's blastn and RMBlast's rmblastn in Rust, one
//! search engine for every task, byte-identical to BLAST (docs/plan.md,
//! docs/decisions.md; the documents are indexed in docs/README.md).
//!
//! Public API used by other tools (kept stable; pinned by tests/api.rs):
//! [`rmblastn::call`], [`rmblastn::Libraries`], [`rmblastn::version`],
//! [`makeblastdb::run`].

pub mod blastn;
pub mod cli;
pub mod db;
#[cfg(feature = "devtools")]
pub mod devtools;
pub mod engine;
pub mod extend;
pub mod hits;
pub mod output;
pub mod query;
pub mod repeatmasker;
pub mod scoring;
pub mod seed;
pub mod seq;
pub mod traceback;

// the stable public paths (MaskerAide)
pub use db::makeblastdb;
pub use repeatmasker::rmblastn;

// old paths, until the path sweep (docs/reorg_moves.md S1-S6)
pub use db::{defline, filter as dbfilter, mask as dbmask, seqdb, subjects};
pub use seq::{crandom, fasta, packed};
#[cfg(feature = "devtools")]
pub use devtools::digest;
pub use query::{batch, mask};
pub use scoring::{matrix, nucl_ka, params, rmblast_ka};
pub use seed::scan;
pub use extend::gapped::{self as gapped, greedy, lanes as gapped_simd};
pub use extend::{ungapped, xdrop_simd};
pub use output::alnfmt;
