//! The public API other tools (MaskerAide) build against: compiles only
//! while every item keeps its path and signature. Nothing runs.

#[allow(dead_code)]
fn pinned() {
    let call: fn(&[String], &std::path::Path, &[u8], &blast_rs::rmblastn::Libraries) -> Result<Vec<u8>, String> =
        blast_rs::rmblastn::call;
    let call_in: fn(&[String], &std::path::Path, &[u8], &blast_rs::rmblastn::Libraries, &blast_rs::rayon::ThreadPool)
        -> Result<Vec<u8>, String> = blast_rs::rmblastn::call_in;
    let call_many: fn(&[blast_rs::rmblastn::Call], &blast_rs::rmblastn::Libraries, &blast_rs::rayon::ThreadPool)
        -> Vec<Result<Vec<u8>, String>> = blast_rs::rmblastn::call_many;
    let call_each: fn(&[blast_rs::rmblastn::Call], &blast_rs::rmblastn::Libraries, &blast_rs::rayon::ThreadPool,
                      &(dyn Fn(usize, Result<Vec<u8>, String>) + Sync)) = |c, l, p, d| blast_rs::rmblastn::call_each(c, l, p, d);
    let one = blast_rs::rmblastn::Call { args: &[], matrix_dir: std::path::Path::new("."), query: b"" };
    let version: fn() -> String = blast_rs::rmblastn::version;
    let libs = blast_rs::rmblastn::Libraries::default();
    let run: fn(&[String], blast_rs::makeblastdb::BuildTime) -> Result<String, String> = blast_rs::makeblastdb::run;
    let now: fn() -> blast_rs::makeblastdb::BuildTime = blast_rs::makeblastdb::BuildTime::now;
    let _ = (call, call_in, call_many, call_each, one, version, libs, run, now);
}

#[test]
fn api_compiles() {}
