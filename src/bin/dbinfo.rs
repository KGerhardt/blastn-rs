//! dbinfo: sequences, bases and ambiguity runs of a BLAST nucleotide db.
//!
//!   dbinfo <db prefix>

use blast_rs::blastdb::NuclDb;

fn main() {
    let a: Vec<String> = std::env::args().collect();
    let db = NuclDb::open(&a[1]).expect("open db");
    let (mut seqs_amb, mut runs, mut bases_amb, mut total) = (0usize, 0usize, 0u64, 0u64);
    let mut codes = [0u64; 16];
    for oid in 0..db.num_seqs() {
        total += db.len(oid) as u64;
        let amb = db.ambiguities(oid);
        seqs_amb += !amb.is_empty() as usize;
        runs += amb.len();
        for (_, len, code) in amb {
            bases_amb += len as u64;
            codes[code as usize] += len as u64;
        }
    }
    println!("{} sequences, {total} bases; {seqs_amb} sequences with {runs} ambiguity runs, {bases_amb} ambiguous bases",
             db.num_seqs());
    let names = ["-", "A", "C", "M", "G", "R", "S", "V", "T", "W", "Y", "H", "K", "D", "B", "N"];
    let used: Vec<String> = codes.iter().enumerate().filter(|(_, c)| **c > 0).map(|(i, c)| format!("{}:{c}", names[i])).collect();
    println!("by code: {}", used.join(" "));
}
