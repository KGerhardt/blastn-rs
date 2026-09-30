//! The query as BLAST lays it out for blastn: every query contributes a plus
//! and a minus strand context, concatenated in blastna with a sentinel byte
//! before the first context and after each one. `q_off` k is `buf[k + 1]`.

use std::{fs, io, path::Path};

/// blastna: A C G T R Y M K W S B D H V N, then the gap code.
const BLASTNA: &[u8; 16] = b"ACGTRYMKWSBDHVN-";
/// complement of each blastna code
pub const BLASTNA_COMPLEMENT: [u8; 16] = [3, 2, 1, 0, 5, 4, 7, 6, 8, 9, 13, 12, 11, 10, 14, 15];
/// separates contexts (BLAST's kNuclSentinel)
pub const SENTINEL: u8 = 15;
/// codes above 3 are ambiguous (BLAST2NA_MASK)
pub const AMBIGUOUS: u8 = 0xfc;

pub struct Context {
    /// q_off of the context's first base
    pub start: usize,
    pub len: usize,
}

pub struct Query {
    /// leading sentinel, then each context followed by a sentinel
    pub buf: Vec<u8>,
    pub contexts: Vec<Context>,
}

/// An IUPAC letter in blastna (anything else is N).
pub fn encode(c: u8) -> u8 {
    let c = c.to_ascii_uppercase();
    let c = if c == b'U' { b'T' } else { c };
    BLASTNA.iter().position(|&b| b == c).map_or(14, |i| i as u8)
}

/// Each sequence of a FASTA file, in blastna.
pub fn read_fasta(path: impl AsRef<Path>) -> io::Result<Vec<Vec<u8>>> {
    let text = fs::read(path)?;
    let mut seqs: Vec<Vec<u8>> = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.first() == Some(&b'>') {
            seqs.push(Vec::new());
        } else if let Some(s) = seqs.last_mut() {
            s.extend(line.iter().filter(|b| !b.is_ascii_whitespace()).map(|&b| encode(b)));
        }
    }
    Ok(seqs)
}

/// Each sequence's title: its FASTA defline without the `>`.
pub fn read_fasta_titles(path: impl AsRef<Path>) -> io::Result<Vec<Vec<u8>>> {
    let text = fs::read(path)?;
    Ok(text.split(|&b| b == b'\n')
        .filter(|l| l.first() == Some(&b'>'))
        .map(|l| l[1..].strip_suffix(b"\r").unwrap_or(&l[1..]).to_vec())
        .collect())
}

impl Query {
    pub fn from_fasta(path: impl AsRef<Path>) -> io::Result<Self> {
        Ok(Self::from_seqs(&read_fasta(path)?))
    }

    pub fn from_seqs<S: AsRef<[u8]>>(seqs: &[S]) -> Self {
        let mut buf = vec![SENTINEL];
        let mut contexts = Vec::new();
        for s in seqs {
            let s = s.as_ref();
            contexts.push(Context { start: buf.len() - 1, len: s.len() });
            buf.extend_from_slice(s);
            buf.push(SENTINEL);
            contexts.push(Context { start: buf.len() - 1, len: s.len() });
            buf.extend(s.iter().rev().map(|&b| BLASTNA_COMPLEMENT[b as usize]));
            buf.push(SENTINEL);
        }
        Query { buf, contexts }
    }

    /// BLAST's `query->length`: the contexts and the sentinels between them
    pub fn blast_len(&self) -> usize {
        self.buf.len() - 2
    }

    /// blastna code at q_off
    #[inline]
    pub fn at(&self, q_off: usize) -> u8 {
        self.buf[q_off + 1]
    }
}
