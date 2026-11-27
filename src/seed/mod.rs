//! Seeding: lookup table rules and word extension, the query table and
//! subject scan, and the table's sparse storage.

pub mod lookup;
pub mod scan;
pub mod sparse;

pub use lookup::*;
