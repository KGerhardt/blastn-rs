//! -subject sequences, built into an in-memory database as BLAST 2.17 does
//! (see docs/spec/subject_mode.md). Covers NCBI's nucleotide FASTA rules,
//! -subject_loc, lower-case masks, and the 2-bit and blastna encodings. In
//! the 2-bit sequence, ambiguous bases are resolved by `CRandom` seeded with
//! the length.

use crate::seq::fasta::RawRecord;
use crate::seq::crandom::CRandom;

/// ncbi4na code of an upper-case IUPAC letter.
fn ncbi4na(c: u8) -> u8 {
    match c {
        b'A' => 1, b'C' => 2, b'M' => 3, b'G' => 4, b'R' => 5, b'S' => 6, b'V' => 7, b'T' | b'U' => 8,
        b'W' => 9, b'Y' => 10, b'H' => 11, b'K' => 12, b'D' => 13, b'B' => 14, _ => 15,
    }
}

use crate::seq::alphabet::NCBI4NA_TO_BLASTNA;

/// One sequence after NCBI's nucleotide FASTA rules are applied.
#[derive(Clone, Debug, Default, PartialEq, Eq)]
pub struct NuclRecord {
    /// Ids are not parsed.
    pub defline: Vec<u8>,
    /// Upper-case IUPAC.
    pub residues: Vec<u8>,
    /// Lower-case runs as inclusive `[from, to]`.
    pub masks: Vec<(u32, u32)>,
}

/// Warnings and the fatal error as NCBI's reader produces them.
#[derive(Debug, Default)]
pub struct ReadReport {
    pub warnings: Vec<String>,
}

/// `CFastaReader::CheckDataLine`, applied while the record has no residues yet.
fn plausible(line: &[u8]) -> bool {
    let (mut good, mut bad) = (0usize, 0usize);
    let check = &line[..line.len().min(70)];
    for &c in check {
        if c.is_ascii_alphabetic() || c == b'*' {
            good += 1;
        } else if c == b'-' || c.is_ascii_whitespace() || c.is_ascii_digit() {
        } else if c == b';' {
            break;
        } else {
            bad += 1;
        }
    }
    !(bad >= good / 3 && (check.len() > 3 || good == 0 || bad > good))
}

/// Upper-case letters that [`NuclReader`] keeps unchanged.
static UPPER_RESIDUE: [bool; 256] = {
    let mut t = [false; 256];
    let s = b"ABCDGHKMNRSTUVWY";
    let mut i = 0;
    while i < s.len() {
        t[s[i] as usize] = true;
        i += 1;
    }
    t
};

/// Number of Ns a `>?N` or `>?unkN` gap line stands for.
fn gap_line(defline: &[u8]) -> Option<usize> {
    let rest = defline.strip_prefix(b"?")?;
    let rest = rest.strip_prefix(b"unk").unwrap_or(rest);
    let n = std::str::from_utf8(rest).ok()?.trim();
    n.parse().ok()
}

/// NCBI's nucleotide FASTA rules (`CFastaReader` with `fAssumeNuc |
/// fHyphensIgnoreAndWarn | fNoSplit`, ids not parsed). Gap lines are merged
/// into the preceding record.
pub fn ncbi_nucleotide(raw: &[RawRecord], report: &mut ReadReport) -> Result<Vec<NuclRecord>, String> {
    let mut rd = NuclReader::default();
    let mut out = Vec::new();
    for r in raw {
        out.extend(rd.push(r, report)?);
    }
    out.extend(rd.finish());
    Ok(out)
}

/// [`ncbi_nucleotide`] for streamed input, one raw record at a time. A
/// record is complete when the next non-gap record starts or input ends.
#[derive(Default)]
pub struct NuclReader {
    line_no: usize,
    cur: Option<NuclRecord>,
}

impl NuclReader {
    /// Feeds the next raw record and returns the record it completes, if any.
    pub fn push(&mut self, r: &RawRecord, report: &mut ReadReport) -> Result<Option<NuclRecord>, String> {
        self.push_parts(&r.defline, r.lines.iter().map(|l| l.as_slice()), 0, Some(report))
    }

    /// [`Self::push`] on a record given as defline and sequence lines.
    /// `hint` is the approximate residue count. Without a `report` no
    /// warnings are made.
    pub fn push_parts<'l>(&mut self, defline: &[u8], lines: impl Iterator<Item = &'l [u8]>, hint: usize,
                          mut report: Option<&mut ReadReport>) -> Result<Option<NuclRecord>, String> {
        let line_no = &mut self.line_no;
        let mut done = None;
        *line_no += 1;
        if let (Some(n), Some(cur)) = (gap_line(defline), self.cur.as_mut()) {
            // gap inside the current record
            cur.residues.extend(std::iter::repeat_n(b'N', n));
        } else {
            done = self.cur.replace(NuclRecord { defline: defline.to_vec(), residues: Vec::with_capacity(hint),
                                                 masks: Vec::new() });
        }
        let cur = self.cur.as_mut().unwrap();
        let mut open_mask: Option<u32> = None;
        for line in lines {
            *line_no += 1;
            if matches!(line.first(), Some(b'!' | b'#' | b';')) {
                continue; // comment line
            }
            // A blank or white-space-only line adds nothing, even before the
            // first residue (NCBI 2.17 reads `>x\n\n  \nACGT` as x).
            if line.iter().all(u8::is_ascii_whitespace) {
                continue;
            }
            if cur.residues.is_empty() && !plausible(line) {
                return Err(format!(
                    "CFastaReader: Near line {line_no}, there's a line that doesn't look like plausible data, but it's \
                     not marked as defline or comment."
                ));
            }
            // fast path for lines of upper-case residues only
            if open_mask.is_none() && line.iter().all(|&c| UPPER_RESIDUE[c as usize]) {
                cur.residues.extend_from_slice(line);
                continue;
            }
            let (mut bad, mut hyphen) = (Vec::new(), false);
            for (pos, &c) in line.iter().enumerate() {
                let at = cur.residues.len() as u32;
                match c {
                    b'A' | b'B' | b'C' | b'D' | b'G' | b'H' | b'K' | b'M' | b'N' | b'R' | b'S' | b'T' | b'U' | b'V'
                    | b'W' | b'Y' => {
                        if let Some(s) = open_mask.take() {
                            cur.masks.push((s, at - 1));
                        }
                        cur.residues.push(c);
                    }
                    b'a' | b'b' | b'c' | b'd' | b'g' | b'h' | b'k' | b'm' | b'n' | b'r' | b's' | b't' | b'u' | b'v'
                    | b'w' | b'y' => {
                        open_mask.get_or_insert(at);
                        cur.residues.push(c.to_ascii_uppercase());
                    }
                    b'-' => hyphen = true,
                    b';' => break,
                    b'\t' | b'\n' | 0x0b | 0x0c | b'\r' | b' ' => {}
                    _ => bad.push(pos),
                }
            }
            let Some(report) = report.as_deref_mut() else { continue };
            if hyphen {
                report.warnings.push(format!(
                    "CFastaReader: Hyphens are invalid and will be ignored around line {line_no}"
                ));
            }
            if !bad.is_empty() {
                report.warnings.push(format!(
                    "FASTA-Reader: Ignoring invalid residues at position(s): On line {line_no}: {}",
                    bad.iter().map(|p| (p + 1).to_string()).collect::<Vec<_>>().join(", ")
                ));
            }
        }
        if let Some(s) = open_mask.take() {
            cur.masks.push((s, cur.residues.len() as u32 - 1));
        }
        Ok(done)
    }

    /// False for a gap line that will be merged into the current record.
    pub fn starts_record(&self, defline: &[u8]) -> bool {
        self.cur.is_none() || gap_line(defline).is_none()
    }

    /// Call at end of input to get the last record.
    pub fn finish(&mut self) -> Option<NuclRecord> {
        self.cur.take()
    }
}

#[derive(Clone, Debug)]
pub struct Subject {
    pub defline: Vec<u8>,
    /// Length before -subject_loc.
    pub full_len: u32,
    /// Start of the searched range in the full sequence.
    pub offset: u32,
    /// One byte per base of the searched range.
    pub blastna: Vec<u8>,
    /// Four bases per byte, first base in the high bits. There are
    /// `len/4 + 1` bytes and the last byte's low two bits hold `len % 4`.
    pub packed: Vec<u8>,
    /// Scan ranges from lower-case masks (-lcase_masking). Empty means the
    /// whole subject.
    pub seq_ranges: Vec<(i32, i32)>,
}

impl Subject {
    pub fn len(&self) -> usize {
        self.blastna.len()
    }
    pub fn is_empty(&self) -> bool {
        self.blastna.is_empty()
    }
}

/// `CBlastSeqVectorOM::GetCompressedPlusStrand` (`s_Ncbi4naToNcbi2na`).
/// Ambiguous bases are replaced by random choices from a generator seeded
/// with the subject's (range) length, so the draw order matters.
fn pack(codes4: &[u8]) -> Vec<u8> {
    let n = codes4.len();
    let mut rng = CRandom::new(n as u32);
    let mut packed = vec![0u8; n / 4 + 1];
    for (i, &c) in codes4.iter().enumerate() {
        let b = match c {
            1 => 0,
            2 => 1,
            4 => 2,
            8 => 3,
            0 | 15 => (rng.get() & 3) as u8,
            _ => {
                let bits = c.count_ones();
                let pick = rng.get() % bits;
                (0..4u8).filter(|k| c & (1 << k) != 0).nth(pick as usize).unwrap()
            }
        };
        packed[i / 4] |= b << (6 - 2 * (i % 4));
    }
    packed[n / 4] |= (n % 4) as u8;
    packed
}

/// Scan ranges as `BlastSeqBlkSetSeqRanges` makes them from a subject's
/// masks. BLAST's mask list holds every lower-case run twice and its pairs
/// are read shifted by one, so for runs `[a_i, b_i]` the ranges are
/// `(0, a0), (b0, a0), (b0, a1), (b1, a1), …, (b_{n-1}, len)`.
fn mask_ranges(masks: &[(u32, u32)], len: usize) -> Vec<(i32, i32)> {
    if masks.is_empty() {
        return Vec::new();
    }
    let doubled: Vec<(u32, u32)> = masks.iter().flat_map(|&m| [m, m]).collect();
    let mut r = vec![(0, doubled[0].0 as i32)];
    for w in doubled.windows(2) {
        r.push((w[0].1 as i32, w[1].0 as i32));
    }
    r.push((doubled.last().unwrap().1 as i32, len as i32));
    r
}

/// Builds the subjects. `loc` is the -subject_loc range, 0-based and
/// inclusive, applied to every subject.
pub fn build(recs: &[NuclRecord], loc: Option<(u32, u32)>, lcase_masking: bool) -> Result<Vec<Subject>, String> {
    let mut out = Vec::with_capacity(recs.len());
    for r in recs {
        let full_len = r.residues.len() as u32;
        let (offset, end) = match loc {
            None => (0, full_len),
            Some((from, to)) => {
                if full_len > 0 && from > full_len {
                    return Err("Invalid from coordinate (greater than sequence length)".into());
                }
                (from.min(full_len), (to + 1).min(full_len).max(from.min(full_len)))
            }
        };
        let range = &r.residues[offset as usize..end as usize];
        let codes4: Vec<u8> = range.iter().map(|&c| ncbi4na(c)).collect();
        let blastna = codes4.iter().map(|&c| NCBI4NA_TO_BLASTNA[c as usize]).collect();
        let packed = pack(&codes4);
        let len = range.len();
        let seq_ranges = if lcase_masking {
            // clip and shift masks to the range (s_SeqLoc2MaskedSubjRanges)
            let m: Vec<(u32, u32)> = r
                .masks
                .iter()
                .filter(|&&(_, to)| to >= offset)
                .map(|&(from, to)| (from.saturating_sub(offset), (to - offset).min(len.max(1) as u32 - 1)))
                .filter(|&(from, _)| (from as usize) < len)
                .collect();
            mask_ranges(&m, len)
        } else {
            Vec::new()
        };
        out.push(Subject { defline: r.defline.clone(), full_len, offset, blastna, packed, seq_ranges });
    }
    Ok(out)
}

/// Database totals for a subject set, as seqsrc_multiseq.cpp reports them.
pub fn totals(subjects: &[Subject]) -> crate::db::seqdb::Totals {
    let total_length: i64 = subjects.iter().map(|s| s.len() as i64).sum();
    let num_seqs = subjects.len() as i32;
    let max_len = subjects.iter().map(|s| s.len()).max().unwrap_or(0) as i32;
    let min_len = (subjects.iter().map(|s| s.len()).min().unwrap_or(0) as i32).max(crate::db::seqdb::SEQSRC_MINLENGTH);
    crate::db::seqdb::Totals {
        total_length,
        total_length_stats: 0,
        num_seqs,
        num_seqs_stats: 0,
        max_len,
        min_len,
        avg_len: (total_length / num_seqs.max(1) as i64) as i32,
        used_total_length: total_length,
        used_num_seqs: num_seqs,
    }
}

/// FNV-1a 64, matching the hash in tests/oracle/instrument_subjects.py.
pub fn fnv1a(bytes: &[u8]) -> u64 {
    let mut h: u64 = 0xcbf29ce484222325;
    for &b in bytes {
        h ^= b as u64;
        h = h.wrapping_mul(0x100000001b3);
    }
    h
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranges() {
        assert_eq!(mask_ranges(&[(12, 19)], 28), vec![(0, 12), (19, 12), (19, 28)]);
        assert_eq!(mask_ranges(&[(8, 11), (20, 23)], 34), vec![(0, 8), (11, 8), (11, 20), (23, 20), (23, 34)]);
    }

    #[test]
    fn residues() {
        let raw = crate::seq::fasta::read_bytes(b">a t\nACgt\nnN-X1;zz\nAC\n>?5\nGG\n").unwrap();
        let mut rep = ReadReport::default();
        let r = ncbi_nucleotide(&raw, &mut rep).unwrap();
        assert_eq!(r.len(), 1);
        assert_eq!(r[0].residues, b"ACGTNNACNNNNNGG");
        assert_eq!(r[0].masks, vec![(2, 4)]);
        assert_eq!(rep.warnings.len(), 2);
    }
}
