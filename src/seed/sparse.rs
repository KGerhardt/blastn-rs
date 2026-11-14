//! The lookup table's storage: sparse chains over the word codes.

/// Prefetch the cache line holding `p` into L1 (no-op off x86_64). Never
/// dereferences: `p` may point anywhere, so callers may use wrapping
/// pointer arithmetic for addresses that could fall outside a buffer.
#[inline(always)]
pub(crate) fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetch is a hint and never faults
    unsafe {
        core::arch::x86_64::_mm_prefetch(p as *const i8, core::arch::x86_64::_MM_HINT_T0)
    };
    #[cfg(not(target_arch = "x86_64"))]
    let _ = p;
}

/// This core's L2 cache size in bytes, read once at run time: Linux sysfs
/// (the level-2 data or unified cache of cpu0), else x86 CPUID leaf
/// 0x8000_0006 (Intel and AMD); `None` when neither says.
pub(crate) fn l2_bytes() -> Option<usize> {
    static L2: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    *L2.get_or_init(|| sysfs_l2().or_else(cpuid_l2))
}

fn sysfs_l2() -> Option<usize> {
    let dir = "/sys/devices/system/cpu/cpu0/cache";
    for k in 0..8 {
        let rd = |f: &str| std::fs::read_to_string(format!("{dir}/index{k}/{f}")).ok().map(|s| s.trim().to_string());
        let Some(level) = rd("level") else { break };
        if level != "2" || rd("type").is_some_and(|t| t == "Instruction") {
            continue;
        }
        let size = rd("size")?;
        let (num, mul) = match size.strip_suffix('K') {
            Some(n) => (n, 1 << 10),
            None => match size.strip_suffix('M') {
                Some(n) => (n, 1 << 20),
                None => (size.as_str(), 1),
            },
        };
        return num.parse::<usize>().ok().map(|n| n * mul).filter(|&n| n > 0);
    }
    None
}

fn cpuid_l2() -> Option<usize> {
    #[cfg(target_arch = "x86_64")]
    {
        use core::arch::x86_64::__cpuid;
        let max_ext = __cpuid(0x8000_0000).eax;
        if max_ext >= 0x8000_0006 {
            let kb = (__cpuid(0x8000_0006).ecx >> 16) as usize;
            if kb > 0 {
                return Some(kb << 10);
            }
        }
    }
    None
}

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
        let (a, b) = self.range(self.head_index(code));
        &self.offs[a..b]
    }

    /// The head index of a code `present` says is listed: its chain is
    /// `offs[range(i)]`.
    #[inline(always)]
    pub(crate) fn head_index(&self, code: usize) -> usize {
        let w = code >> 6;
        let below = self.pv[w] & ((1u64 << (code & 63)) - 1);
        self.rank[w] as usize + below.count_ones() as usize
    }

    /// The chain bounds of head index `i` (`offs[a..b]`).
    #[inline(always)]
    pub(crate) fn range(&self, i: usize) -> (usize, usize) {
        (self.heads[i] as usize, self.heads[i + 1] as usize)
    }

    /// Prefetch the PV word of `code`.
    #[inline(always)]
    pub(crate) fn pf_pv(&self, code: usize) {
        prefetch(self.pv.as_ptr().wrapping_add(code >> 6));
    }

    /// Prefetch the rank word of `code` (read with its PV word by
    /// `head_index`).
    #[inline(always)]
    pub(crate) fn pf_rank(&self, code: usize) {
        prefetch(self.rank.as_ptr().wrapping_add(code >> 6));
    }

    /// Prefetch head `i` (its chain's start; the end, head `i + 1`, is
    /// nearly always on the same line).
    #[inline(always)]
    pub(crate) fn pf_head(&self, i: usize) {
        prefetch(self.heads.as_ptr().wrapping_add(i));
    }

    /// Prefetch chain entry `a`.
    #[inline(always)]
    pub(crate) fn pf_offs(&self, a: usize) {
        prefetch(self.offs.as_ptr().wrapping_add(a));
    }

    /// Bytes the table occupies (PV, rank, heads, offsets): what a scan
    /// probe can touch.
    pub(crate) fn footprint(&self) -> usize {
        8 * self.pv.len() + 4 * (self.rank.len() + self.heads.len() + self.offs.len())
    }

    /// Any code's chain (empty when not listed).
    pub(crate) fn get(&self, code: usize) -> &[u32] {
        if self.present(code) { self.chain(code) } else { &[] }
    }
}
