//! The lookup table's storage: sparse chains over the word codes.

/// Sparse CSR over the word codes: only codes with a non-empty chain have
/// a head, so building costs the query's words plus one bit per code.
/// `pv` has one bit per code, set when its chain is not empty (BLAST's PV
/// array, exact here; it keeps the probe in cache); `rank[w]` counts the
/// set bits before word `w` of `pv`, so a present code's head index is
/// `rank[w]` plus the set bits below it in its word, and its chain is
/// `offs[heads[i]..heads[i + 1]]`.
pub(crate) struct Chains {
    pub(crate) pv: Vec<u64>,
    rank: Vec<u32>,
    heads: Vec<u32>,
    pub(crate) offs: Vec<u32>,
}

impl Chains {
    /// From sorted `code << 32 | q_off` words over `bits`-bit codes: each
    /// chain's offsets ascending, or descending when `newest_first`.
    pub(crate) fn new(words: &[u64], bits: usize, newest_first: bool) -> Self {
        let n = 1usize << bits;
        let mut pv = vec![0u64; n.div_ceil(64)];
        let mut heads = Vec::new();
        let mut offs: Vec<u32> = words.iter().map(|&w| w as u32).collect();
        let mut i = 0;
        while i < words.len() {
            let code = (words[i] >> 32) as usize;
            let mut j = i + 1;
            while j < words.len() && (words[j] >> 32) as usize == code {
                j += 1;
            }
            pv[code >> 6] |= 1 << (code & 63);
            heads.push(i as u32);
            if newest_first {
                offs[i..j].reverse();
            }
            i = j;
        }
        heads.push(words.len() as u32);
        let mut rank = Vec::with_capacity(pv.len());
        let mut c = 0u32;
        for &x in &pv {
            rank.push(c);
            c += x.count_ones();
        }
        Chains { pv, rank, heads, offs }
    }

    #[inline(always)]
    pub(crate) fn present(&self, code: usize) -> bool {
        self.pv[code >> 6] >> (code & 63) & 1 != 0
    }

    /// The chain of a code `present` says is listed.
    #[inline(always)]
    pub(crate) fn chain(&self, code: usize) -> &[u32] {
        let w = code >> 6;
        let below = self.pv[w] & ((1u64 << (code & 63)) - 1);
        let i = self.rank[w] as usize + below.count_ones() as usize;
        &self.offs[self.heads[i] as usize..self.heads[i + 1] as usize]
    }

    /// Any code's chain (empty when not listed).
    pub(crate) fn get(&self, code: usize) -> &[u32] {
        if self.present(code) { self.chain(code) } else { &[] }
    }

    /// The raw arrays (pv, rank, heads, offs), for scans that pipeline
    /// the chain lookup (`chain` = offs[heads[i]..heads[i + 1]] with
    /// i = rank[code >> 6] + set bits of pv[code >> 6] below the code).
    #[inline(always)]
    pub(crate) fn parts(&self) -> (&[u64], &[u32], &[u32], &[u32]) {
        (&self.pv, &self.rank, &self.heads, &self.offs)
    }
}
