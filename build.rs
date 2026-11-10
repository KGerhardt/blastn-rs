//! Compiles the vendored maskers (vendor/README.md): longdust always (C,
//! MIT); tantan (`--features tantan`, GPL-3) and ULTRA (`--features ultra`,
//! C++11, BSD-3) only on request.

fn main() {
    println!("cargo:rerun-if-changed=vendor");
    cc::Build::new()
        .files(["vendor/longdust/longdust.c", "vendor/longdust/kalloc.c"])
        .include("vendor/longdust")
        .opt_level(3)
        .warnings(false)
        .compile("blastrs_longdust");

    if std::env::var_os("CARGO_FEATURE_TANTAN").is_some() {
        cc::Build::new()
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
