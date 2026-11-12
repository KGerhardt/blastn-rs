//! blastn (docs/plan.md): BLAST 2.17's blastn for every nucleotide task
//! and RMBlast's rmblastn (task rmblastn), byte-identical: the front end
//! (`args`, `frontend`, `options`, `cli`), the query layer, statistics, the
//! search engine and the tabular output.

pub mod args;
pub mod cli;
pub mod frontend;
pub mod options;

// old path, until the path sweep
pub use crate::query::layer as query_layer;
pub use crate::scoring::ka as stats;
pub use crate::output::tabular;
pub use crate::engine;
