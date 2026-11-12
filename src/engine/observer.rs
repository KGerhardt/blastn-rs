//! What the engine reports while it runs: per-stage outputs for the digest
//! gates (`Observer`), and the hash they fold with.

#![allow(unused_imports)]
use super::*;

/// One fold: `h = mix(h ^ v)`, mix being the splitmix64 finalizer.
#[inline]
pub fn mix(h: u64, v: u32) -> u64 {
    let mut h = h ^ v as u64;
    h ^= h >> 30;
    h = h.wrapping_mul(0xbf58476d1ce4e5b9);
    h ^= h >> 27;
    h = h.wrapping_mul(0x94d049bb133111eb);
    h ^ (h >> 31)
}

/// One subject chunk's word-finder digest (the RMB_DIGEST subject line).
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

/// Stage outputs for the digest gates.
#[allow(unused_variables)]
pub trait Observer {
    /// whether this observer reads the per-chunk seed/extension digests
    /// (`chunk`); when false the engine doesn't compute them
    const DIGESTS: bool = false;
    /// a setup's lookup table (per batch, or per chunk of a split batch)
    fn lookup(&mut self, plan: &crate::seed::scan::Plan) {}
    fn chunk(&mut self, d: &ChunkDigest) {}
    /// the prelim gapped stage of one subject chunk: inits sorted, tries,
    /// HSPs, and the parameters
    fn gapped(&mut self, oid: usize, inits: &[InitHsp], tries: &[gapped::Try], hsps: &[Hsp], gp: &GappedParams,
              cut: (i32, i32, u64)) {
    }
    /// a subject's prelim list as written to the hit-list stream (`U`)
    fn prelim(&mut self, oid: u32, list: &[Hsp]) {}
    fn traced(&mut self, oid: u32, query: u32, tries: &[TbTry], hsps: &[TbHsp]) {}
}

impl Observer for () {}

/// `O::DIGESTS` for an `impl Observer` argument (constant per instantiation).
pub(crate) fn digests<O: Observer>(_: &O) -> bool {
    O::DIGESTS
}

