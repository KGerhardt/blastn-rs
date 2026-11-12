//! Seeding: BLAST's lookup table rules and word extension (`lookup`,
//! re-exported here), the query table and the ordered subject scan
//! (`scan`), and the table's sparse storage (`sparse`).

pub mod lookup;
pub mod scan;
pub mod sparse;

pub use lookup::*;
