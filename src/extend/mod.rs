//! Extension: the ungapped stage (`ungapped`: BLAST's word finder and
//! diagonal state; `xdrop_simd`: its SIMD X-drop kernel) and the gapped
//! stage (`gapped`: the X-drop DP, the containment tree, the wave
//! scheduler, the SIMD lanes and the greedy aligner).

pub mod edit;
pub mod gapped;
pub mod ungapped;
pub mod xdrop_simd;
