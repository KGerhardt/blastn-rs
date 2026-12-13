//! Sparse storage for the lookup table chains, plus cache helpers.

/// Prefetches the line holding `p` into L1. It is only a hint and never
/// faults, so `p` may point outside any buffer.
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

/// L2 cache size in bytes from Linux sysfs or x86 CPUID, cached.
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
        // `__cpuid` is safe on recent Rust but unsafe on older toolchains;
        // this compiles on both.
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

/// Transparent huge page size on Linux, `None` when THP is unavailable.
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

/// `Vec::with_capacity` that asks for huge pages (MADV_HUGEPAGE) when the
/// vector spans at least two of them, which cuts TLB misses on random table
/// reads. One extra huge page of capacity ensures an aligned run fits;
/// untouched capacity costs no memory.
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


/// Sparse CSR over word codes. Only codes with a chain get a head, so the
/// cost is the query's words plus one bit per code.
///
/// `pv` has one bit per present code, like BLAST's PV array. `rank[w]`
/// counts set bits before word `w`, so a code's head index is `rank[w]` plus
/// the set bits below it in its word, and its chain is
/// `offs[heads[i]..heads[i + 1]]`.
pub(crate) struct Chains {
    pub(crate) pv: Vec<u64>,
    rank: Vec<u32>,
    heads: Vec<u32>,
    offs: Vec<u32>,
}

impl Chains {
    /// Builds from sorted `code << 32 | q_off` words. Chains are ascending, or
    /// descending with `newest_first` (megablast order).
    pub(crate) fn new_in(words: &[u64], bits: usize, newest_first: bool, keep: &mut crate::seq::keep::Keep) -> Self {
        let n = 1usize << bits;
        let mut pv = keep.take(n.div_ceil(64), huge_vec::<u64>);
        pv.resize(n.div_ceil(64), 0);
        let mut offs = keep.take(words.len(), huge_vec::<u32>);
        offs.extend(words.iter().map(|&w| w as u32));
        let mut heads = keep.take(words.len() + 1, huge_vec::<u32>);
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
        let mut rank = keep.take(pv.len(), huge_vec::<u32>);
        let mut c = 0u32;
        for &x in &pv {
            rank.push(c);
            c += x.count_ones();
        }
        Chains { pv, rank, heads, offs }
    }

    /// From (code, chain) lists in ascending code order, each non-empty,
    /// keeping each chain's order.
    pub(crate) fn from_lists(bits: usize, lists: &[(usize, Vec<u32>)]) -> Self {
        let n = 1usize << bits;
        let mut pv = vec![0u64; n.div_ceil(64)];
        let mut heads = Vec::with_capacity(lists.len() + 1);
        let mut offs = Vec::new();
        for (code, l) in lists {
            debug_assert!(!l.is_empty());
            pv[code >> 6] |= 1 << (code & 63);
            heads.push(offs.len() as u32);
            offs.extend_from_slice(l);
        }
        heads.push(offs.len() as u32);
        let mut rank = Vec::with_capacity(pv.len());
        let mut c = 0u32;
        for &x in &pv {
            rank.push(c);
            c += x.count_ones();
        }
        Chains { pv, rank, heads, offs }
    }

    #[inline(always)]
    pub(crate) fn offs(&self) -> &[u32] {
        &self.offs
    }

    #[inline(always)]
    fn heads(&self) -> &[u32] {
        &self.heads
    }

    #[inline(always)]
    pub(crate) fn present(&self, code: usize) -> bool {
        self.pv[code >> 6] >> (code & 63) & 1 != 0
    }

    /// Only valid for a code that is `present`.
    #[inline(always)]
    pub(crate) fn chain(&self, code: usize) -> &[u32] {
        let (a, b) = self.range(self.head_index(code));
        &self.offs()[a..b]
    }

    /// Only valid for a code that is `present`.
    #[inline(always)]
    pub(crate) fn head_index(&self, code: usize) -> usize {
        let w = code >> 6;
        let below = self.pv[w] & ((1u64 << (code & 63)) - 1);
        self.rank[w] as usize + below.count_ones() as usize
    }

    #[inline(always)]
    pub(crate) fn range(&self, i: usize) -> (usize, usize) {
        let h = self.heads();
        (h[i] as usize, h[i + 1] as usize)
    }

    #[inline(always)]
    pub(crate) fn pf_pv(&self, code: usize) {
        prefetch(self.pv.as_ptr().wrapping_add(code >> 6));
    }

    #[inline(always)]
    pub(crate) fn pf_rank(&self, code: usize) {
        prefetch(self.rank.as_ptr().wrapping_add(code >> 6));
    }

    /// Head `i + 1` is nearly always on the same cache line.
    #[inline(always)]
    pub(crate) fn pf_head(&self, i: usize) {
        prefetch(self.heads().as_ptr().wrapping_add(i));
    }

    #[inline(always)]
    pub(crate) fn pf_offs(&self, a: usize) {
        prefetch(self.offs().as_ptr().wrapping_add(a));
    }

    pub(crate) fn recycle(self, keep: &mut crate::seq::keep::Keep) {
        keep.give(self.pv);
        keep.give(self.rank);
        keep.give(self.heads);
        keep.give(self.offs);
    }

    /// Bytes a scan probe can touch.
    pub(crate) fn footprint(&self) -> usize {
        8 * self.pv.len() + 4 * (self.rank.len() + self.heads.len() + self.offs.len())
    }

    /// Empty when the code is not present.
    pub(crate) fn get(&self, code: usize) -> &[u32] {
        if self.present(code) { self.chain(code) } else { &[] }
    }

    /// (pv, rank, heads, offs), for scans that pipeline the chain lookup.
    #[inline(always)]
    pub(crate) fn parts(&self) -> (&[u64], &[u32], &[u32], &[u32]) {
        (&self.pv, &self.rank, self.heads(), self.offs())
    }
}
