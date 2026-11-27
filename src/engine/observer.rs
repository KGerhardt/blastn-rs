//! Hooks for observing each engine stage, used by tests to compare stage
//! outputs, and the hash they are folded with.

#![allow(unused_imports)]
use super::*;

/// Folds `v` into `h` with the splitmix64 finalizer.
#[inline]
pub fn mix(h: u64, v: u32) -> u64 {
    let mut h = h ^ v as u64;
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58476d1ce4e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d049bb133111eb);
    h ^ (h >> 31)
}

/// Seed and ungapped extension digest of one subject chunk.
#[derive(Clone, Debug)]
pub struct ChunkDigest {
    pub batch: i64,
    pub qlen: usize,
    pub oid: usize,
    pub seeds: u64,
    pub seed_hash: u64,
    pub exts: u64,
    pub ext_hash: u64,
    pub saved: u64,
}

/// Per-stage callbacks. All default to no-ops.
#[allow(unused_variables)]
pub trait Observer {
    /// When false, the engine skips computing the per-chunk digests.
    const DIGESTS: bool = false;
    fn lookup(&mut self, plan: &crate::seed::scan::Plan) {}
    fn chunk(&mut self, d: &ChunkDigest) {}
    /// Prelim gapped stage of one subject chunk.
    fn gapped(&mut self, oid: usize, inits: &[InitHsp], tries: &[gapped::Try], hsps: &[Hsp], gp: &GappedParams,
              cut: (i32, i32, u64)) {
    }
    /// A subject's prelim HSP list as written to the hit-list stream.
    fn prelim(&mut self, oid: u32, list: &[Hsp]) {}
    fn traced(&mut self, oid: u32, query: u32, tries: &[TbTry], hsps: &[TbHsp]) {}
}

impl Observer for () {}

/// `O::DIGESTS` for an `impl Observer` argument.
pub(crate) fn digests<O: Observer>(_: &O) -> bool {
    O::DIGESTS
}

