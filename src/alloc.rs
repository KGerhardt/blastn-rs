//! The memory allocator of the binaries (build features, both off by default
//! while they are measured; neither changes a result).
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
//! - feature `jemalloc`: jemalloc is the global allocator (it keeps its
//!   mappings and returns memory with madvise; runtime settings through
//!   `_RJEM_MALLOC_CONF`). A library user of blast_rs gets it only by
//!   enabling the feature.

#[cfg(feature = "jemalloc")]
#[global_allocator]
static GLOBAL: tikv_jemallocator::Jemalloc = tikv_jemallocator::Jemalloc;

/// The allocator settings, first thing in a binary's `main` (before any
/// thread starts).
pub fn startup() {
    #[cfg(all(feature = "mallopt", not(feature = "jemalloc"), target_os = "linux", target_env = "gnu"))]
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
    if cfg!(feature = "jemalloc") {
        "jemalloc"
    } else if cfg!(all(feature = "mallopt", target_os = "linux", target_env = "gnu")) {
        if std::env::var_os("BLAST_RS_MALLOPT").is_some_and(|v| v == "0") { "glibc" } else { "glibc+mallopt" }
    } else {
        "system"
    }
}
