//! The preliminary stage's per-chunk work: one subject chunk's seeds,
//! initial HSPs and unpacked bases, between the scan and the gapped waves.

#![allow(unused_imports)]
use super::*;

/// One subject chunk between the two phases of a group (`run_on`).
pub(crate) struct ChunkWork {
    pub(crate) offset: i32,
    pub(crate) overlap: i32,
    pub(crate) clen: usize,
    pub(crate) unpacked: Option<Vec<u8>>,
    pub(crate) inits: Vec<InitHsp>,
    pub(crate) digest: Option<ChunkDigest>,
    pub(crate) had_inits: bool,
    /// the gapped DPs ran in the group's lanes
    pub(crate) in_lanes: bool,
}

/// Readable padding around an unpacked subject chunk (the SIMD ungapped
/// kernel reads fixed-width blocks past both ends).
pub(crate) const PAD: usize = crate::packed::PAD;

/// A subject chunk's 2-bit bases unpacked to one byte each, with `PAD`
/// zero bytes before and after.
pub(crate) fn unpack_padded(packed: &[u8], len: usize) -> Vec<u8> {
    let mut v = Vec::with_capacity(len + 2 * PAD);
    v.resize(PAD, 0);
    v.extend((0..len).map(|i| crate::packed::base_at(packed, i)));
    v.resize(len + 2 * PAD, 0);
    v
}

