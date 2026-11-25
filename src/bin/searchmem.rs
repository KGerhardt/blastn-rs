//! searchmem MODE GENOME.fa DB MATRIX_DIR THREADS [OUT_DIR]: mode 3's memory
//! (docs/plans/library_api.md S4 gate). The genome is read into memory,
//! cut into RepeatMasker-style fragments (60 kb, 2 kb overlap) and searched
//! with RepeatMasker's rmblastn settings (20p43g) against DB:
//! - `search`: borrowed fragments (`QueryRef`s into the genome buffer)
//!   through `rmblastn::search`, hits counted and dropped as they arrive;
//! - `blob`: the fragments written out as one FASTA text and passed to
//!   `call_hits` (what a caller does without `search`), hits kept until the
//!   call returns.
//!
//! Prints the genome's size, the hits and the process's peak RSS (VmHWM)
//! and the RSS before the search (the genome loaded), so the search's own
//! peak is their difference. Run each mode in its own process.

use blast_rs::rmblastn;
use std::path::Path;

fn rss(field: &str) -> u64 {
    let s = std::fs::read_to_string("/proc/self/status").unwrap_or_default();
    s.lines()
        .find(|l| l.starts_with(field))
        .and_then(|l| l.split_whitespace().nth(1))
        .and_then(|v| v.parse::<u64>().ok())
        .unwrap_or(0)
}

fn main() {
    let a: Vec<String> = std::env::args().collect();
    if a.len() < 6 {
        eprintln!("usage: searchmem search|blob GENOME.fa DB MATRIX_DIR THREADS [OUT_DIR]");
        std::process::exit(2);
    }
    blast_rs::seq::pool::pin_global();
    let (mode, genome, db, mdir, threads) = (&a[1], &a[2], &a[3], Path::new(&a[4]), &a[5]);
    let out_dir = a.get(6).map_or_else(std::env::temp_dir, std::path::PathBuf::from);
    // the genome: (name, residues), one contiguous buffer per sequence
    let text = std::fs::read(genome).expect("genome");
    let mut seqs: Vec<(String, Vec<u8>)> = Vec::new();
    for line in text.split(|&b| b == b'\n') {
        match line.strip_prefix(b">") {
            Some(t) => {
                let name = String::from_utf8_lossy(t.split(|c| c.is_ascii_whitespace()).next().unwrap_or(b"")).into_owned();
                seqs.push((name, Vec::new()));
            }
            None => {
                if let Some(s) = seqs.last_mut() {
                    s.1.extend_from_slice(line.strip_suffix(b"\r").unwrap_or(line));
                }
            }
        }
    }
    drop(text);
    // RepeatMasker's fragments: 60 kb, 2 kb overlap (titles name:start-end)
    let (frag, overlap) = (60_000usize, 2_000usize);
    let mut frags: Vec<(String, &[u8])> = Vec::new();
    for (name, s) in &seqs {
        let mut at = 0;
        while at < s.len() {
            let end = (at + frag).min(s.len());
            frags.push((format!("{name}:{}-{end}", at + 1), &s[at..end]));
            if end == s.len() {
                break;
            }
            at = end - overlap;
        }
    }
    let bases: usize = seqs.iter().map(|s| s.1.len()).sum();
    let args: Vec<String> = [
        "-db", db.as_str(), "-num_threads", threads.as_str(), "-num_alignments", "9999999", "-gapopen", "24",
        "-gapextend", "6", "-mask_level", "101", "-complexity_adjust", "-word_size", "8", "-xdrop_ungap", "450",
        "-xdrop_gap_final", "225", "-xdrop_gap", "112", "-min_raw_gapped_score", "225", "-dust", "no", "-matrix",
        "20p43g.matrix", "-outfmt",
        "6 score perc_sub perc_query_gap perc_db_gap qseqid qstart qend qlen sstrand sseqid sstart send slen kdiv cpg_kdiv transi transv cpg_sites qseq sseq",
    ]
    .iter()
    .map(|s| s.to_string())
    .collect();
    let libs = rmblastn::Libraries::default();
    let before = rss("VmRSS:");
    let t = std::time::Instant::now();
    let hits = match mode.as_str() {
        "search" => {
            let kept = out_dir.join(format!("searchmem_{}.parquet", std::process::id()));
            let refs = frags.iter().map(|(t, r)| rmblastn::QueryRef { title: t.as_bytes(), residues: r });
            let mut n = 0usize;
            rmblastn::search(&args, mdir, &libs, None, refs, &kept.to_string_lossy(), |_, _, h| {
                n += h.hits.len();
                Ok(())
            })
            .expect("search");
            let _ = std::fs::remove_file(&kept);
            n
        }
        m if m.starts_with("concurrent") => {
            // K calls at once on one shared pool, each over a contiguous
            // share of the fragments (mode 3 pipelined: one call per stage
            // and matrix running side by side)
            let k: usize = m.trim_start_matches("concurrent").parse().unwrap_or(2).max(1);
            let pool = blast_rs::rayon::ThreadPoolBuilder::new().num_threads(threads.parse().unwrap()).build().unwrap();
            let per = frags.len().div_ceil(k);
            let t0 = std::time::Instant::now();
            let res: Vec<(usize, f64, f64)> = std::thread::scope(|s| {
                let hs: Vec<_> = frags
                    .chunks(per)
                    .enumerate()
                    .map(|(i, share)| {
                        let (args, libs, pool, out_dir) = (&args, &libs, &pool, &out_dir);
                        s.spawn(move || {
                            let kept = out_dir.join(format!("searchmem_{}_{i}.parquet", std::process::id()));
                            let refs = share.iter().map(|(t, r)| rmblastn::QueryRef { title: t.as_bytes(), residues: r });
                            let (mut n, mut first) = (0usize, None);
                            rmblastn::search(args, mdir, libs, Some(pool), refs, &kept.to_string_lossy(), |_, _, h| {
                                first.get_or_insert_with(|| t0.elapsed().as_secs_f64());
                                n += h.hits.len();
                                Ok(())
                            })
                            .expect("search");
                            let _ = std::fs::remove_file(&kept);
                            (n, first.unwrap_or(f64::NAN), t0.elapsed().as_secs_f64())
                        })
                    })
                    .collect();
                hs.into_iter().map(|h| h.join().unwrap()).collect()
            });
            for (i, (n, first, end)) in res.iter().enumerate() {
                println!("  call {i}: {n} hits, first result at {first:.2} s, done at {end:.2} s");
            }
            res.iter().map(|r| r.0).sum()
        }
        "blob" => {
            let mut q = Vec::new();
            for (t, r) in &frags {
                q.push(b'>');
                q.extend_from_slice(t.as_bytes());
                q.push(b'\n');
                for l in r.chunks(60) {
                    q.extend_from_slice(l);
                    q.push(b'\n');
                }
            }
            let h = rmblastn::call_hits(&args, mdir, &q, &libs).expect("call_hits");
            h.hits.len()
        }
        _ => panic!("mode: search or blob"),
    };
    println!("{mode}: {} fragments, {:.1} Mb, {hits} hits, {:.1} s; RSS before {:.0} MB, peak {:.0} MB, search's own {:.0} MB",
             frags.len(), bases as f64 / 1e6, t.elapsed().as_secs_f64(), before as f64 / 1024.0,
             rss("VmHWM:") as f64 / 1024.0, (rss("VmHWM:").saturating_sub(before)) as f64 / 1024.0);
}
