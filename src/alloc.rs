//! Allocator choice for the binaries, set by build features. None of them
//! changes results. The library never installs an allocator.
//!
//! jemalloc is the default. It was faster than glibc malloc in threaded runs
//! and often used half the peak memory or less. On kernels without per-VMA
//! page-fault locks (e.g. EL8 4.18), glibc's heap growth and trimming take
//! the mmap lock for writing and stall page faults in every other thread.
//!
//! - `mallopt`: [`startup`] tells glibc malloc never to trim, with a 32 MiB
//!   mmap threshold and a 256 MiB top pad. BLAST_RS_MALLOPT=0 disables it.
//! - `jemalloc` (default): installed by `binary_allocator!` in each binary.
//!   Runtime settings go through _RJEM_MALLOC_CONF.
//! - `mimalloc`: takes precedence over jemalloc when both are enabled.

/// Sets the global allocator. Invoke once at the top of each binary.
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

/// Applies allocator settings. Call first in `main`, before any thread starts.
pub fn startup() {
    #[cfg(all(feature = "mallopt", not(feature = "jemalloc"), not(feature = "mimalloc"), target_os = "linux", target_env = "gnu"))]
    {
        if std::env::var_os("BLAST_RS_MALLOPT").is_some_and(|v| v == "0") {
            return;
        }
        // SAFETY: mallopt only changes glibc malloc parameters and runs
        // before any other thread exists. A trim threshold of -1 disables trimming.
        unsafe {
            libc::mallopt(libc::M_TRIM_THRESHOLD, -1);
            libc::mallopt(libc::M_MMAP_THRESHOLD, 32 << 20);
            libc::mallopt(libc::M_TOP_PAD, 256 << 20);
        }
    }
}

/// Name of the allocator in use, for version and timing output.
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
