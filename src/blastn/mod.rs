//! General `blastn` mode (docs/blastn_plan.md): BLAST 2.17's blastn for
//! every nucleotide task, with byte-identical tabular output. Built
//! milestone by milestone; so far the front end (M0.6), shared with the
//! `rmblastn` program (task rmblastn, RMBlast's options).

pub mod args;
pub mod cli;
pub mod engine;
pub mod frontend;
pub mod options;
pub mod query_layer;
pub mod stats;
pub mod tabular;
