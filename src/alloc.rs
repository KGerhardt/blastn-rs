//! The memory allocator of the binaries (build features; neither changes a
//! result). jemalloc is the default: the Anvil allocator grid (2026-11-17,
//! w01/w02/w07-w10, T 16-64) had it 1.10x faster than plain glibc on the
//! geometric mean, with peak RSS often half or less (w01 T64 9.7 vs 24.5 GB).
//!
//! glibc's malloc stalls threaded runs on kernels without per-VMA page-fault
//! locks (Anvil, EL8 4.18): growing an arena's heap (`mprotect`), trimming it
//! and mapping large blocks take the process's mmap lock for writing, and
//! every other thread's page faults wait behind it. w07 at 64 threads spent
//! 17% of its thread time in uninterruptible sleep that way (Anvil job
//! 22277497; 141 -> 99 s with the settings below as GLIBC_TUNABLES).
//!
//! - feature `mallopt`: [`startup`] sets glibc malloc to never trim, a fixed
//!   32 MiB mmap threshold and a 256 MiB top pad (glibc on Linux only;
//!   `BLAST_RS_MALLOPT=0` leaves glibc's defaults).
//! - feature `jemalloc` (default): jemalloc is the global allocator of the
//!   binaries ([`binary_allocator!`] in each `src/bin`; it keeps its mappings
//!   and returns memory with madvise; runtime settings through
//!   `_RJEM_MALLOC_CONF`). The library never installs an allocator, so a
//!   library user keeps its own.
//! - feature `mimalloc`: mimalloc instead (takes precedence when both are
//!   on: `--features mimalloc` alone suffices; under measurement).

/// The binaries' global allocator: one invocation at the top of each binary.
#[macro_export]
macro_rules! binary_allocator {
    () => {
        #[cfg(feature = "mimalloc")]
        #[global_allocator]
        static GLOBAL: mimalloc::MiMalloc = mimalloc::MiMalloc;
        #[cfg(all(feature = "jemalloc", not(feature = "mimalloc")))]
        #[global_allocator]
        static GLOBAL: tikv_jemallocator::Jemalloc = tikv_jemallocator::Jemalloc;
    };
}

/// The allocator settings, first thing in a binary's `main` (before any
/// thread starts).
pub fn startup() {
    #[cfg(all(feature = "mallopt", not(feature = "jemalloc"), not(feature = "mimalloc"), target_os = "linux", target_env = "gnu"))]
    {
        if std::env::var_os("BLAST_RS_MALLOPT").is_some_and(|v| v == "0") {
            return;
        }
        // SAFETY: mallopt only changes glibc malloc parameters; called
        // before any other thread exists. -1 = never trim (mallopt(3)).
        unsafe {
            libc::mallopt(libc::M_TRIM_THRESHOLD, -1);
            libc::mallopt(libc::M_MMAP_THRESHOLD, 32 << 20);
            libc::mallopt(libc::M_TOP_PAD, 256 << 20);
        }
    }
}

/// The allocator this binary was built with (for version and timing output).
pub fn name() -> &'static str {
    if cfg!(feature = "mimalloc") {
        "mimalloc"
    } else if cfg!(feature = "jemalloc") {
        "jemalloc"
    } else if cfg!(all(feature = "mallopt", target_os = "linux", target_env = "gnu")) {
        if std::env::var_os("BLAST_RS_MALLOPT").is_some_and(|v| v == "0") { "glibc" } else { "glibc+mallopt" }
    } else {
        "system"
    }
}
