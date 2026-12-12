//! Compiles the vendored maskers. longdust is always built; tantan (GPL-3)
//! and ULTRA (C++11) only with `--features tantan` / `--features ultra`.

/// With GCC, -fPIC allows symbol interposition, which blocks inlining across
/// the vendored functions and slows ULTRA noticeably. Clang already behaves
/// like -fno-semantic-interposition.
fn fast(b: &mut cc::Build) -> &mut cc::Build {
    b.flag_if_supported("-fno-semantic-interposition")
}

/// Intel's compilers (icc, icpc, icx, icpx; the default `CC` on some HPC
/// systems, e.g. through an `intel` module) call their own runtime from the
/// code they generate: `__intel_sse2_strrchr`, `_intel_fast_memcpy` and the
/// like, in libirc, and SVML's vector math in libsvml. A Rust link does not
/// add those libraries, so the binaries fail to link with undefined
/// `__intel_*` symbols. That covers every C dependency built with the same
/// `CC`, such as the bundled SQLite, not only the code below. When the C
/// compiler is Intel's, link its static runtime libraries. They are named
/// as files (`-l:libirc.a`): with an import-style link they come after every
/// crate on the link line, so GNU ld resolves them for all of those crates,
/// and the binaries do not depend on Intel's shared libraries at run time.
/// Other compilers are left alone.
fn intel_runtime() {
    for v in ["CC", "CXX", "TARGET_CC", "TARGET_CXX"] {
        println!("cargo:rerun-if-env-changed={v}");
    }
    if let Ok(t) = std::env::var("TARGET") {
        println!("cargo:rerun-if-env-changed=CC_{t}");
        println!("cargo:rerun-if-env-changed=CC_{}", t.replace('-', "_"));
    }
    let cc = cc::Build::new().get_compiler();
    let path = cc.path();
    let name = path.file_name().and_then(|n| n.to_str()).unwrap_or("");
    let named = ["icc", "icpc", "icx", "icpx"].iter().any(|n| name.starts_with(n));
    let version = std::process::Command::new(path).arg("--version").output()
        .map(|o| String::from_utf8_lossy(&o.stdout).to_string()).unwrap_or_default();
    if !named && !version.contains("Intel") {
        return;
    }
    let mut found = Vec::new();
    for lib in ["libirc.a", "libsvml.a"] {
        let Ok(o) = std::process::Command::new(path).arg(format!("-print-file-name={lib}")).output() else { continue };
        let p = std::path::PathBuf::from(String::from_utf8_lossy(&o.stdout).trim());
        // An unknown file is printed back as its bare name.
        if p.is_absolute() && p.is_file() {
            println!("cargo:rustc-link-search=native={}", p.parent().unwrap().display());
            println!("cargo:rustc-link-lib=dylib:+verbatim={lib}");
            found.push(lib);
        }
    }
    if found.is_empty() {
        println!("cargo:warning=C compiler {} is Intel's, but it reports no libirc.a; \
                  if linking fails with undefined __intel_* symbols, set CC=gcc (or cc, clang)", path.display());
    } else {
        println!("cargo:warning=C compiler {} is Intel's: linking its runtime ({})", path.display(), found.join(", "));
    }
}

fn main() {
    println!("cargo:rerun-if-changed=vendor");
    println!("cargo:rerun-if-changed=build.rs");
    intel_runtime();
    fast(&mut cc::Build::new())
        .files(["vendor/longdust/longdust.c", "vendor/longdust/kalloc.c"])
        .include("vendor/longdust")
        .opt_level(3)
        .warnings(false)
        .compile("blastrs_longdust");

    if std::env::var_os("CARGO_FEATURE_TANTAN").is_some() {
        fast(&mut cc::Build::new())
            .cpp(true)
            .std("c++11")
            .opt_level(3)
            .warnings(false)
            .include("vendor/tantan")
            .files([
                "vendor/tantan/tantan.cc",
                "vendor/tantan/LambdaCalculator.cc",
                "vendor/tantan/cbrc_linalg.cc",
                "vendor/tantan/mcf_alphabet.cc",
                "vendor/tantan/mcf_score_matrix.cc",
                "vendor/tantan/tantan_shim.cc",
            ])
            .compile("blastrs_tantan");
    }

    if std::env::var_os("CARGO_FEATURE_ULTRA").is_some() {
        let mut b = cc::Build::new();
        fast(&mut b);
        b.cpp(true).std("c++11").opt_level(3).warnings(false).include("vendor/ULTRA");
        let mut files: Vec<_> = std::fs::read_dir("vendor/ULTRA")
            .unwrap()
            .map(|e| e.unwrap().path())
            .filter(|p| p.extension().is_some_and(|x| x == "cpp"))
            .collect();
        files.sort();
        b.files(files);
        b.compile("blastrs_ultra");
        println!("cargo:rustc-link-lib=pthread");
    }
}
