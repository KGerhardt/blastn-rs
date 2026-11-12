//! 2-bit packed bases as BLAST databases store them (4 per byte, the first
//! base in the high bits), and the padding contract of unpacked subjects.

/// Padding around each unpacked sequence, in bytes (readable on both sides:
/// the SIMD ungapped kernel and the gapped lanes read past the ends).
pub const PAD: usize = 64;

/// Base `pos` (0..=3) of a 2-bit packed sequence (4 bases per byte, first
/// base in the high bits).
#[inline]
pub fn base_at(packed: &[u8], pos: usize) -> u8 {
    (packed[pos / 4] >> (6 - 2 * (pos % 4))) & 3
}
