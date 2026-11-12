//! The query as BLAST lays it out for blastn: every query contributes a plus
//! and a minus strand context, concatenated in blastna with a sentinel byte
//! before the first context and after each one. `q_off` k is `buf[k + 1]`.

use std::{fs, io, path::Path};

pub use crate::seq::alphabet::{AMBIGUOUS, BLASTNA_COMPLEMENT, SENTINEL, encode};

pub struct Context {
    /// q_off of the context's first base
    pub start: usize,
    pub len: usize,
}

/// Fast access to a query's codes (`Query::coder`).
pub struct QCode<'a>(&'a [u8]);

impl QCode<'_> {
    /// `Query::code(p)`
    #[inline(always)]
    pub fn get(&self, p: usize) -> u8 {
        self.0[p]
    }
}

pub struct Query {
    /// leading sentinel, then each context followed by a sentinel
    pub buf: Vec<u8>,
    pub contexts: Vec<Context>,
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
        Query { buf, contexts }
    }

    /// As blastn lays out a batch with `-strand` (docs/spec/query_layer.md §2):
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
        Query { buf, contexts }
    }

    /// The context holding query offset `q_off` (`BSearchContextInfo`).
    #[inline]
    pub fn context_at(&self, q_off: usize) -> usize {
        self.contexts.partition_point(|c| c.start <= q_off) - 1
    }

    /// BLAST's `query->length`: the contexts and the sentinels between them
    pub fn blast_len(&self) -> usize {
        self.buf.len() - 2
    }

    /// The code at buffer index `p` (q_off p - 1): sentinels at 0 and after
    /// each context.
    #[inline]
    pub fn code(&self, p: usize) -> u8 {
        self.buf[p]
    }

    /// A fast accessor for buffer indexes (`QCode::get`).
    pub fn coder(&self, _around: usize) -> QCode<'_> {
        QCode(&self.buf)
    }

    /// blastna code at q_off
    #[inline]
    pub fn at(&self, q_off: usize) -> u8 {
        self.code(q_off + 1)
    }
}
