//! The concatenated query as BLAST lays it out for blastn. Each query adds a
//! plus and a minus strand context in blastna, with a sentinel before the
//! first context and after each one. Query offset k is buf[k + 1].

pub use crate::seq::alphabet::{AMBIGUOUS, BLASTNA_COMPLEMENT, SENTINEL, encode};

#[derive(Clone, Copy, Debug)]
pub struct Context {
    /// Query offset of the first base.
    pub start: usize,
    pub len: usize,
}

pub struct QCode<'a>(&'a [u8]);

impl QCode<'_> {
    #[inline(always)]
    pub fn get(&self, p: usize) -> u8 {
        self.0[p]
    }
}

pub struct Query {
    pub buf: Vec<u8>,
    pub contexts: Vec<Context>,
}

impl Query {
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

    /// Layout for -strand. Each query still gets two contexts; an unused
    /// strand has length 0, no sentinel, and shares its offset with the next
    /// context, as in blastn.
    pub fn from_seqs_strands<S: AsRef<[u8]>>(seqs: &[S], plus: bool, minus: bool) -> Self {
        Self::from_seqs_strands_in(seqs, plus, minus, &mut crate::seq::keep::Keep::default())
    }

    /// Like `from_seqs_strands`, reusing buffers from `keep`.
    pub fn from_seqs_strands_in<S: AsRef<[u8]>>(seqs: &[S], plus: bool, minus: bool,
                                                keep: &mut crate::seq::keep::Keep) -> Self {
        let strands = usize::from(plus) + usize::from(minus);
        let need = 1 + seqs.iter().map(|s| s.as_ref().len()).filter(|&n| n > 0).map(|n| strands * (n + 1)).sum::<usize>();
        let mut buf = keep.take(need, Vec::with_capacity);
        buf.push(SENTINEL);
        let mut contexts = keep.take(2 * seqs.len(), Vec::with_capacity);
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

    pub fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        keep.give(self.buf);
        keep.give(self.contexts);
    }

    /// Context containing `q_off` (BLAST's `BSearchContextInfo`).
    #[inline]
    pub fn context_at(&self, q_off: usize) -> usize {
        self.contexts.partition_point(|c| c.start <= q_off) - 1
    }

    /// First offset and stand-alone `query->length` of the query owning
    /// `ctx`, as BLAST's interval trees expect.
    pub fn query_frame(&self, ctx: usize) -> (i32, i32) {
        let k = ctx / 2;
        let base = self.contexts[2 * k].start;
        let next = self.contexts.get(2 * k + 2).map_or(self.buf.len() - 1, |c| c.start);
        (base as i32, (next - base - 1) as i32)
    }

    /// BLAST's `query->length`, which counts the inner sentinels.
    pub fn blast_len(&self) -> usize {
        self.buf.len() - 2
    }

    /// Code at buffer index `p`, i.e. query offset p - 1.
    #[inline]
    pub fn code(&self, p: usize) -> u8 {
        self.buf[p]
    }

    pub fn coder(&self, _around: usize) -> QCode<'_> {
        QCode(&self.buf)
    }

    #[inline]
    pub fn at(&self, q_off: usize) -> u8 {
        self.code(q_off + 1)
    }
}
