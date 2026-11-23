//! The lookup table's storage: sparse chains over the word codes.

/// Prefetch the cache line holding `p` into L1: `prefetcht0` on x86_64,
/// `prfm pldl1keep` on aarch64, nothing elsewhere. Never dereferences
/// and never faults on either (both are hints), so `p` may point
/// anywhere and callers may use wrapping pointer arithmetic for addresses
/// that could fall outside a buffer.
#[inline(always)]
pub(crate) fn prefetch<T>(p: *const T) {
    #[cfg(target_arch = "x86_64")]
    // SAFETY: prefetch is a hint and never faults
    unsafe {
        core::arch::x86_64::_mm_prefetch(p as *const i8, core::arch::x86_64::_MM_HINT_T0)
    };
    #[cfg(target_arch = "aarch64")]
    // SAFETY: PRFM is a hint: no memory access, no fault on any address
    unsafe {
        core::arch::asm!("prfm pldl1keep, [{0}]", in(reg) p, options(nostack, readonly, preserves_flags))
    };
    #[cfg(not(any(target_arch = "x86_64", target_arch = "aarch64")))]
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
        // `__cpuid` is safe on recent Rust but unsafe on older toolchains
        // (Anvil's); the block keeps both compiling.
        // SAFETY: CPUID is always available on x86_64.
        #[allow(unused_unsafe)]
        let max_ext = unsafe { __cpuid(0x8000_0000) }.eax;
        if max_ext >= 0x8000_0006 {
            #[allow(unused_unsafe)]
            let kb = (unsafe { __cpuid(0x8000_0006) }.ecx >> 16) as usize;
            if kb > 0 {
                return Some(kb << 10);
            }
        }
    }
    None
}

/// The transparent huge page size (Linux: `hpage_pmd_size`, read once);
/// `None` elsewhere or when THP is unavailable.
fn huge_page_bytes() -> Option<usize> {
    static HP: std::sync::OnceLock<Option<usize>> = std::sync::OnceLock::new();
    *HP.get_or_init(|| {
        if !cfg!(target_os = "linux") {
            return None;
        }
        let rd = |f: &str| std::fs::read_to_string(format!("/sys/kernel/mm/transparent_hugepage/{f}")).ok();
        if rd("enabled").is_some_and(|e| e.contains("[never]")) {
            return None;
        }
        rd("hpage_pmd_size")?.trim().parse().ok().filter(|&n: &usize| n.is_power_of_two())
    })
}

#[cfg(target_os = "linux")]
unsafe extern "C" {
    fn madvise(addr: *mut std::ffi::c_void, len: usize, advice: i32) -> i32;
}

/// An empty vector with room for `n` elements whose pages are advised as
/// huge (`MADV_HUGEPAGE`) before anything touches them, when it spans at
/// least two huge pages: the scan's random reads into big tables then
/// miss the TLB far less. One huge page of extra capacity makes sure a
/// whole aligned run lies inside; untouched capacity costs no memory.
/// Elsewhere (or for small vectors) a plain `Vec::with_capacity`.
pub(crate) fn huge_vec<T>(n: usize) -> Vec<T> {
    let size = std::mem::size_of::<T>().max(1);
    let Some(hp) = huge_page_bytes().filter(|&hp| n * size >= 2 * hp) else {
        return Vec::with_capacity(n);
    };
    let mut v: Vec<T> = Vec::with_capacity(n + hp / size);
    #[cfg(target_os = "linux")]
    {
        let a = v.as_mut_ptr() as usize;
        let (lo, hi) = ((a + hp - 1) & !(hp - 1), (a + v.capacity() * size) & !(hp - 1));
        if hi > lo {
            // SAFETY: [lo, hi) lies inside the allocation; advice only
            unsafe { madvise(lo as *mut std::ffi::c_void, hi - lo, 14 /* MADV_HUGEPAGE */) };
        }
    }
    v
}


/// `v` as twice as many u32s (native order).
#[inline(always)]
fn u32s(v: &[u64]) -> &[u32] {
    // SAFETY: u64 storage is aligned for u32 and every bit pattern is a
    // valid u32; the length covers exactly the same bytes
    unsafe { std::slice::from_raw_parts(v.as_ptr() as *const u32, 2 * v.len()) }
}

/// [`u32s`], mutable.
#[inline(always)]
fn u32s_mut(v: &mut [u64]) -> &mut [u32] {
    // SAFETY: as `u32s`; the borrow is exclusive
    unsafe { std::slice::from_raw_parts_mut(v.as_mut_ptr() as *mut u32, 2 * v.len()) }
}

/// Sparse CSR over the word codes: only codes with a non-empty chain have
/// a head, so building costs the query's words plus one bit per code.
/// `pv` has one bit per code, set when its chain is not empty (BLAST's PV
/// array, exact here; it keeps the probe in cache); `rank[w]` counts the
/// set bits before word `w` of `pv`, so a present code's head index is
/// `rank[w]` plus the set bits below it in its word, and its chain is
/// `offs[heads[i]..heads[i + 1]]`. `offs` and then `heads` are stored as
/// u32s in one u64 buffer (`ho`), so the buffer the words' radix sort
/// used serves as the chains' storage (one buffer of 8 bytes per word
/// fewer kept per thread, `seq::keep`).
pub(crate) struct Chains {
    pub(crate) pv: Vec<u64>,
    rank: Vec<u32>,
    /// `n_offs` offsets, then `n_heads` heads, as u32s
    ho: Vec<u64>,
    n_offs: usize,
    n_heads: usize,
}

impl Chains {
    /// From sorted `code << 32 | q_off` words over `bits`-bit codes: each
    /// chain's offsets ascending, or descending when `newest_first`.
    /// The arrays come from `keep` ([`Self::recycle`] hands them back).
    pub(crate) fn new_in(words: &[u64], bits: usize, newest_first: bool, keep: &mut crate::seq::keep::Keep) -> Self {
        let n = 1usize << bits;
        let mut pv = keep.take(n.div_ceil(64), huge_vec::<u64>);
        pv.resize(n.div_ceil(64), 0);
        let nw = words.len();
        // offsets (nw) and heads (at most nw + 1) as u32s: nw + 1 u64s
        let mut ho = keep.take(nw + 1, huge_vec::<u64>);
        ho.resize(nw + 1, 0);
        let mut nh = 0usize;
        {
            let hw = u32s_mut(&mut ho);
            let (offs, heads) = hw.split_at_mut(nw);
            for (o, &w) in offs.iter_mut().zip(words) {
                *o = w as u32;
            }
            let mut i = 0;
            while i < nw {
                let code = (words[i] >> 32) as usize;
                let mut j = i + 1;
                while j < nw && (words[j] >> 32) as usize == code {
                    j += 1;
                }
                pv[code >> 6] |= 1 << (code & 63);
                heads[nh] = i as u32;
                nh += 1;
                if newest_first {
                    offs[i..j].reverse();
                }
                i = j;
            }
            heads[nh] = nw as u32;
            nh += 1;
        }
        let mut rank = keep.take(pv.len(), huge_vec::<u32>);
        let mut c = 0u32;
        for &x in &pv {
            rank.push(c);
            c += x.count_ones();
        }
        Chains { pv, rank, ho, n_offs: nw, n_heads: nh }
    }

    /// The chains' offsets.
    #[inline(always)]
    pub(crate) fn offs(&self) -> &[u32] {
        &u32s(&self.ho)[..self.n_offs]
    }

    #[inline(always)]
    fn heads(&self) -> &[u32] {
        &u32s(&self.ho)[self.n_offs..self.n_offs + self.n_heads]
    }

    #[inline(always)]
    pub(crate) fn present(&self, code: usize) -> bool {
        self.pv[code >> 6] >> (code & 63) & 1 != 0
    }

    /// The chain of a code `present` says is listed.
    #[inline(always)]
    pub(crate) fn chain(&self, code: usize) -> &[u32] {
        let (a, b) = self.range(self.head_index(code));
        &self.offs()[a..b]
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
        let h = self.heads();
        (h[i] as usize, h[i + 1] as usize)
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
        prefetch(self.heads().as_ptr().wrapping_add(i));
    }

    /// Prefetch chain entry `a`.
    #[inline(always)]
    pub(crate) fn pf_offs(&self, a: usize) {
        prefetch(self.offs().as_ptr().wrapping_add(a));
    }

    /// Hand the arrays to `keep`.
    pub(crate) fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        keep.give(self.pv);
        keep.give(self.rank);
        keep.give(self.ho);
    }

    /// Bytes the table occupies (PV, rank, heads, offsets): what a scan
    /// probe can touch.
    pub(crate) fn footprint(&self) -> usize {
        8 * self.pv.len() + 4 * (self.rank.len() + self.n_heads + self.n_offs)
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
        (&self.pv, &self.rank, self.heads(), self.offs())
    }
}
