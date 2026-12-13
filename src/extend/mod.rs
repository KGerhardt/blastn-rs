//! Hit extension. `ungapped` is the word finder and diagonal state, with
//! its SIMD X-drop kernel in `xdrop_simd`. `gapped` holds the X-drop DP,
//! the containment tree, the SIMD lanes and the greedy aligner.

pub mod edit;
pub mod gapped;
pub mod ungapped;
pub mod xdrop_mask;
pub mod xdrop_simd;
