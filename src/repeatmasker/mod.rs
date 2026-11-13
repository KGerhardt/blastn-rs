//! RepeatMasker's side: one rmblastn call as RepeatMasker makes it
//! (`rmblastn::call`, the API MaskerAide uses; `blast_rs::rmblastn` is its
//! stable path).

pub mod hits;
pub mod rmblastn;
