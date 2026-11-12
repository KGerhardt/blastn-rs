//! Nucleotide alphabets and their tables: blastna (the search's codes),
//! NCBI4na (database ambiguity codes), IUPAC letters.

/// blastna: A C G T R Y M K W S B D H V N, then the gap code.
pub const BLASTNA: &[u8; 16] = b"ACGTRYMKWSBDHVN-";
/// complement of each blastna code
pub const BLASTNA_COMPLEMENT: [u8; 16] = [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 13, 12, 11, 10, 14, 15];
/// separates contexts (BLAST's kNuclSentinel)
pub const SENTINEL: u8 = 15;
/// codes above 3 are ambiguous (BLAST2NA_MASK)
pub const AMBIGUOUS: u8 = 0xfc;
/// NCBI4na code to IUPAC letter
pub const NCBI4NA_IUPAC: &[u8; 16] = b"-ACMGRSVTWYHKDBN";
/// NCBI4na code to blastna (`SeqDB_ncbina8_to_blastna8`)
pub const NCBI4NA_TO_BLASTNA: [u8; 16] = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];

/// An IUPAC letter in blastna (anything else is N).
pub fn encode(c: u8) -> u8 {
    let c = c.to_ascii_uppercase();
    let c = if c == b'U' { b'T' } else { c };
    BLASTNA.iter().position(|&b| b == c).map_or(14, |i| i as u8)
}

/// The IUPAC letter's complement (W, S, N and anything else unchanged);
/// for output columns. (`mask/dust.rs` keeps its own: it also maps U.)
pub fn iupac_complement(c: u8) -> u8 {
    match c {
        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C',
        b'R' => b'Y', b'Y' => b'R', b'M' => b'K', b'K' => b'M',
        b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
        other => other,
    }
}
