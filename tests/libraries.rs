//! `rmblastn::Libraries` caches opened targets per database *and* filter
//! options: calls on one `-db` with and without `-seqidlist` must each get
//! their own target, in either order (F10, docs/critique/memory_sharing.md).
//!
//! Needs the workstation corpus (`~/rmfast-work/blastn-corpus`, the
//! `-parse_seqids` database `viral_ps`) and RepeatMasker's matrices; skips
//! with a note when they are absent.

use blast_rs::rmblastn::{call, Libraries};
use std::path::PathBuf;

#[test]
fn filters_are_part_of_the_cache_key() {
    let home = std::env::var("HOME").unwrap_or_default();
    let corpus = PathBuf::from(&home).join("rmfast-work/blastn-corpus");
    let mats = PathBuf::from(&home).join("rmfast-work/src/RepeatMasker/Matrices/ncbi/nt");
    let db = corpus.join("db/viral_ps");
    if !db.with_extension("nsq").exists() || !mats.join("14p41g.matrix").exists() {
        eprintln!("skipped: corpus or RepeatMasker matrices not found");
        return;
    }
    let dir = std::env::temp_dir().join(format!("blast_rs_libkey_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let ids = dir.join("ids.txt");
    std::fs::write(&ids, "NC_006273.2\n").unwrap();
    let query = std::fs::read(corpus.join("q/viral_q.fa")).unwrap();
    let base: Vec<String> = ["-db", db.to_str().unwrap(), "-gapopen", "12", "-gapextend", "2", "-word_size", "15",
                             "-matrix", "14p41g.matrix", "-dust", "no", "-outfmt", "6"]
        .iter()
        .map(|s| s.to_string())
        .collect();
    let mut filtered = base.clone();
    filtered.extend(["-seqidlist".to_string(), ids.to_str().unwrap().to_string()]);

    let fresh = |args: &[String]| call(args, &mats, &query, &Libraries::default()).unwrap();
    let (want_all, want_one) = (fresh(&base), fresh(&filtered));
    assert_ne!(want_all, want_one, "the id list must filter something");

    for first_filtered in [false, true] {
        let libs = Libraries::default();
        let order: [&Vec<String>; 2] = if first_filtered { [&filtered, &base] } else { [&base, &filtered] };
        for args in order {
            let got = call(args, &mats, &query, &libs).unwrap();
            let want = if args.len() == filtered.len() { &want_one } else { &want_all };
            assert!(got == *want, "shared Libraries gave another target's result (filtered first: {first_filtered})");
        }
    }
    let _ = std::fs::remove_dir_all(&dir);
}
