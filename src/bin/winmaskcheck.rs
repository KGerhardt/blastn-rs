//! winmaskcheck: the WindowMasker masks blastn computes for each query, one
//! row per interval (tests/blastn/winmask_gate.py compares them with
//! `blastn -window_masker_db … -outfmt 11` and `windowmasker -ustat`):
//!
//!   Query_<n>  from  to        (0-based, inclusive, full-query coordinates)
//!
//! Usage: winmaskcheck -query F (-window_masker_db FILE | -window_masker_taxid N)
//!                     [-query_loc FROM-TO] [-strand plus|minus|both] [-warts-and-all]
//!                     [-any-format]
//!
//! As blastn, it refuses ascii/oascii counts unless `-any-format` is given
//! (the `windowmasker` application reads every format). The masks are those of
//! the plus strand of the range; with `-warts-and-all -strand minus`, blastn's
//! mirrored minus-strand masks instead (`WindowMasker::mask_query_blast`).

use blast_rs::query::mask::winmask::{self, WindowMasker};
use blast_rs::{seq::fasta, db::subjects};
use std::io::Write;
use std::path::PathBuf;

fn fail(e: String) -> ! {
    eprintln!("BLAST query/options error: {e}");
    std::process::exit(1);
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let (mut query, mut db, mut taxid, mut loc, mut any) = (None, None, None, None, false);
    let (mut minus, mut warts) = (false, false);
    let mut it = args.iter();
    while let Some(a) = it.next() {
        let mut val = || it.next().cloned().unwrap_or_else(|| fail(format!("{a} needs a value")));
        match a.as_str() {
            "-query" => query = Some(val()),
            "-window_masker_db" => db = Some(val()),
            "-window_masker_taxid" => taxid = Some(val().parse::<i64>().unwrap_or_else(|_| fail("bad taxid".into()))),
            "-query_loc" => {
                let v = val();
                let (f, t) = v.split_once('-').unwrap_or_else(|| fail("bad -query_loc".into()));
                let p = |x: &str| x.parse::<usize>().unwrap_or_else(|_| fail("bad -query_loc".into()));
                // 1-based inclusive, as blastn's -query_loc
                loc = Some((p(f).saturating_sub(1), p(t).saturating_sub(1)));
            }
            "-strand" => minus = val() == "minus",
            "-warts-and-all" => warts = true,
            "-any-format" => any = true,
            _ => fail(format!("unknown argument {a}")),
        }
    }
    let path: PathBuf = match (db, taxid) {
        (Some(d), None) => {
            let p = PathBuf::from(d);
            let st = winmask::WmStats::open(&p).unwrap_or_else(|e| fail(e));
            if !any && !st.format().blastn_accepts() {
                fail(winmask::BLASTN_FORMAT_REFUSAL.into());
            }
            p
        }
        (None, Some(t)) => winmask::taxid_to_db(t).unwrap_or_else(|| fail("could not open ".into())),
        (None, None) => fail("-window_masker_db or -window_masker_taxid is required".into()),
        _ => fail("Please specify at most one of -filtering_db, -window_masker_taxid, or -window_masker_db.".into()),
    };
    let wm = WindowMasker::load(&path).unwrap_or_else(|e| fail(e));
    let query = query.unwrap_or_else(|| fail("-query is required".into()));
    let raw = fasta::read_file(std::path::Path::new(&query)).unwrap_or_else(|e| fail(e));
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| fail(e));
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for (i, rec) in recs.iter().filter(|x| !x.residues.is_empty()).enumerate() {
        let seq = &rec.residues;
        let r = match loc {
            Some((f, t)) => f.min(seq.len() - 1)..t.min(seq.len() - 1) + 1,
            None => 0..seq.len(),
        };
        let m = if warts { wm.mask_query_blast(seq, r, minus) } else { wm.mask_query(seq, r) };
        for x in m {
            writeln!(out, "Query_{}\t{}\t{}", i + 1, x.start, x.end - 1).unwrap();
        }
    }
}
