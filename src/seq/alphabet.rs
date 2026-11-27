//! Nucleotide alphabets: blastna (used by the search), NCBI4na (database
//! ambiguity codes) and IUPAC letters.

/// blastna: A C G T R Y M K W S B D H V N, then the gap code.
pub const BLASTNA: &[u8; 16] = b"ACGTRYMKWSBDHVN-";
pub const BLASTNA_COMPLEMENT: [u8; 16] = [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 13, 12, 11, 10, 14, 15];
/// Separates contexts (BLAST's kNuclSentinel).
pub const SENTINEL: u8 = 15;
/// Codes above 3 are ambiguous (BLAST2NA_MASK).
pub const AMBIGUOUS: u8 = 0xfc;
pub const NCBI4NA_IUPAC: &[u8; 16] = b"-ACMGRSVTWYHKDBN";
/// NCBI4na to blastna, as SeqDB_ncbina8_to_blastna8.
pub const NCBI4NA_TO_BLASTNA: [u8; 16] = [15, 0, 1, 6, 2, 4, 9, 13, 3, 8, 5, 12, 7, 11, 10, 14];

/// Encodes an IUPAC letter as blastna. U reads as T, anything unknown as N.
pub fn encode(c: u8) -> u8 {
    let c = c.to_ascii_uppercase();
    let c = if c == b'U' { b'T' } else { c };
    BLASTNA.iter().position(|&b| b == c).map_or(14, |i| i as u8)
}

/// Complements an IUPAC letter. W, S, N and unknown letters are unchanged.
/// mask/dust.rs has its own version because it also maps U.
pub fn iupac_complement(c: u8) -> u8 {
    match c {
        b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C',
        b'R' => b'Y', b'Y' => b'R', b'M' => b'K', b'K' => b'M',
        b'B' => b'V', b'V' => b'B', b'D' => b'H', b'H' => b'D',
        other => other,
    }
}
