//! Prints the DUST masks blastn would compute for each query of a blastn
//! command line, one row per interval.
//!
//!   Query_<n>  from  to        (0-based, inclusive, full-query coordinates)
//!
//! `blastn -outfmt 11` merges abutting intervals and omits whole-query masks,
//! so compare after normalising. DUSTCHECK_MODE=sdust runs SDUST instead,
//! taking level and window from `-dust` and ignoring the linker.

use blast_rs::{cli, cli::frontend::{Program, Strand}};
use blast_rs::query::mask::{self, dust};
use blast_rs::{seq::fasta, db::subjects};
use std::io::Write;

fn fail(e: String) -> ! {
    eprintln!("BLAST error: {e}");
    std::process::exit(2);
}

fn main() {
    let argv: Vec<String> = std::env::args().skip(1).collect();
    let r = cli::resolve_or_exit(Program::Blastn, &argv);
    let raw = fasta::read_file(std::path::Path::new(&r.query)).unwrap_or_else(|e| fail(e));
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| fail(e));
    let Some(d) = r.core.dust else { return };
    let u = |x: i32| u32::try_from(x).unwrap_or(0);
    let merge = if r.warts_and_all { dust::DustMerge::BackOnly } else { dust::DustMerge::Union };
    let ncbi = dust::NcbiDust::new(u(d.level), u(d.window), u(d.linker), merge);
    let sdust = std::env::var("DUSTCHECK_MODE").is_ok_and(|m| m == "sdust");
    let minus = r.strand == Strand::Minus;
    let out = std::io::stdout();
    let mut out = std::io::BufWriter::new(out.lock());
    for (i, rec) in recs.iter().filter(|x| !x.residues.is_empty()).enumerate() {
        let seq = &rec.residues;
        let loc = match r.query_loc {
            Some(l) => (l.from as usize).min(seq.len() - 1)..(l.to as usize).min(seq.len() - 1) + 1,
            None => 0..seq.len(),
        };
        let m = if sdust {
            let s = dust::SDust::new(u(d.level), u(d.window));
            s.mask(&seq[loc.clone()]).into_iter().map(|x| x.start + loc.start as u32..x.end + loc.start as u32).collect()
        } else {
            dust::dust_query(&ncbi, seq, loc, minus)
        };
        for x in mask::merge_abutting(m) {
            writeln!(out, "Query_{}\t{}\t{}", i + 1, x.start, x.end - 1).unwrap();
        }
    }
}
