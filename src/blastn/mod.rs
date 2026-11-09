//! General `blastn` mode (docs/blastn_plan.md): BLAST 2.17's blastn for
//! every nucleotide task, with byte-identical tabular output. Built
//! milestone by milestone; so far the front end (M0.6).

pub mod args;
pub mod frontend;
pub mod options;
