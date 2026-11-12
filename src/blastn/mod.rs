//! The old `blastn::` paths, kept until the path sweep
//! (docs/reorg_moves.md S1-S6): the command line is `cli`, the query layer
//! `query::layer`, statistics `scoring::ka`, the engine `engine`, tabular
//! output `output::tabular`.

pub use crate::cli::{self, args, frontend, options};
pub use crate::engine;
pub use crate::output::tabular;
pub use crate::query::layer as query_layer;
pub use crate::scoring::ka as stats;
