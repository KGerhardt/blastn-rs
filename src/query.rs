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

/// Fast access to a query's codes near one place (`Query::coder`).
pub enum QCode<'a> {
    Bytes(&'a [u8]),
    Packed { q: &'a Query, seq: &'a crate::packed::PackedSeq, len: isize, lo: isize, hi: isize },
}

impl QCode<'_> {
    /// `Query::code(p)`
    #[inline(always)]
    pub fn get(&self, p: usize) -> u8 {
        match *self {
            QCode::Bytes(b) => b[p],
            QCode::Packed { q, seq, len, lo, hi } => {
                let pi = p as isize;
                if pi >= lo && pi < hi {
                    if pi <= len {
                        seq.base2_at(p - 1)
                    } else {
                        3 - seq.base2_at((len - 1 - (pi - len - 2)) as usize)
                    }
                } else {
                    q.code(p)
                }
            }
        }
    }
}

pub struct Query {
    /// leading sentinel, then each context followed by a sentinel (empty
    /// for a packed query)
    pub buf: Vec<u8>,
    pub contexts: Vec<Context>,
    /// a single sequence held 2-bit packed instead of `buf`: same layout
    /// (plus strand, then its reverse complement), decoded on request
    pub packed: Option<std::sync::Arc<crate::packed::PackedSeq>>,
}

/// An IUPAC letter in blastna (anything else is N).
pub fn encode(c: u8) -> u8 {
    let c = c.to_ascii_uppercase();
    let c = if c == b'U' { b'T' } else { c };
    BLASTNA.iter().position(|&b| b == c).map_or(14, |i| i as u8)
}

/// Each sequence of a FASTA file, in blastna.
pub fn read_fasta(path: impl AsRef<Path>) -> io::Result<Vec<Vec<u8>>> {
    Ok(parse_fasta(&fs::read(path)?).1)
}

/// Each sequence's title: its FASTA defline without the `>`.
pub fn read_fasta_titles(path: impl AsRef<Path>) -> io::Result<Vec<Vec<u8>>> {
    Ok(parse_fasta(&fs::read(path)?).0)
}

/// FASTA text's (titles, sequences): each title its defline without the
/// `>`, each sequence in blastna.
pub fn parse_fasta(text: &[u8]) -> (Vec<Vec<u8>>, Vec<Vec<u8>>) {
    let (mut titles, mut seqs): (Vec<Vec<u8>>, Vec<Vec<u8>>) = (Vec::new(), Vec::new());
    for line in text.split(|&b| b == b'\n') {
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if line.first() == Some(&b'>') {
            titles.push(line[1..].to_vec());
            seqs.push(Vec::new());
        } else if let Some(s) = seqs.last_mut() {
            s.extend(line.iter().filter(|b| !b.is_ascii_whitespace()).map(|&b| encode(b)));
        }
    }
    (titles, seqs)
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
        Query { buf, contexts, packed: None }
    }

    /// As blastn lays out a batch with `-strand` (docs/query_layer.md §2):
    /// two contexts per query, the unused strand's of length 0, which
    /// takes no sentinel and shares its offset with the next context.
    pub fn from_seqs_strands<S: AsRef<[u8]>>(seqs: &[S], plus: bool, minus: bool) -> Self {
        let mut buf = vec![SENTINEL];
        let mut contexts = Vec::new();
        for s in seqs {
            let s = s.as_ref();
            for (on, rev) in [(plus, false), (minus, true)] {
                let start = buf.len() - 1;
                if !on || s.is_empty() {
                    contexts.push(Context { start, len: 0 });
                    continue;
                }
                contexts.push(Context { start, len: s.len() });
                if rev {
                    buf.extend(s.iter().rev().map(|&b| BLASTNA_COMPLEMENT[b as usize]));
                } else {
                    buf.extend_from_slice(s);
                }
                buf.push(SENTINEL);
            }
        }
        Query { buf, contexts, packed: None }
    }

    /// One sequence as a query, held packed: contexts as `from_seqs` lays
    /// them out (plus at 0, minus at len + 1), bases decoded on request.
    pub fn from_packed(seq: std::sync::Arc<crate::packed::PackedSeq>) -> Self {
        let len = seq.len();
        let contexts = vec![Context { start: 0, len }, Context { start: len + 1, len }];
        Query { buf: Vec::new(), contexts, packed: Some(seq) }
    }

    /// BLAST's `query->length`: the contexts and the sentinels between them
    pub fn blast_len(&self) -> usize {
        match &self.packed {
            Some(s) => 2 * s.len() + 1,
            None => self.buf.len() - 2,
        }
    }

    /// The code at buffer index `p` (q_off p - 1): sentinels at 0 and after
    /// each context; works for packed queries too.
    #[inline]
    pub fn code(&self, p: usize) -> u8 {
        match &self.packed {
            None => self.buf[p],
            Some(s) => {
                let len = s.len();
                if p == 0 || p == len + 1 || p >= 2 * len + 2 {
                    SENTINEL
                } else if p <= len {
                    s.code(p - 1)
                } else {
                    BLASTNA_COMPLEMENT[s.code(len - 1 - (p - len - 2)) as usize]
                }
            }
        }
    }

    /// A fast accessor for buffer indexes near `around` (`QCode::get`): for
    /// a packed query, the run-free stretch around it decodes from the
    /// 2-bit data alone.
    pub fn coder(&self, around: usize) -> QCode<'_> {
        match &self.packed {
            None => QCode::Bytes(&self.buf),
            Some(seq) => {
                let len = seq.len() as isize;
                let p = around as isize;
                let (lo, hi) = if p >= 1 && p <= len {
                    let (lo, hi) = seq.clean_around((p - 1) as usize);
                    (lo as isize + 1, hi as isize + 1)
                } else if p >= len + 2 && p <= 2 * len + 1 {
                    let (lo, hi) = seq.clean_around((len - 1 - (p - len - 2)) as usize);
                    (len + 2 + len - hi as isize, len + 2 + len - lo as isize)
                } else {
                    (0, 0)
                };
                QCode::Packed { q: self, seq, len, lo, hi }
            }
        }
    }

    /// blastna code at q_off
    #[inline]
    pub fn at(&self, q_off: usize) -> u8 {
        self.code(q_off + 1)
    }
}
