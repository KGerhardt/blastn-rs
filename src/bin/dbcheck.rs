//! dbcheck: a `-db` string as blast-rs's database layer opens it, printed
//! for comparison with BLAST (tests/blastn/db_gate.py):
//!
//!   dbcheck '<-db string>' [--chunks] [--ids] [--seqs]
//!
//! Lines: `title`, `num_seqs`, `total_length`, `max_len`, `version`, `volume <path>`
//! (as `blastdbcmd -info` reports them), the totals the search reads (`D ...`, as
//! instrument_dbtotals.py prints them) and, with --seqs, one line per
//! searched OID: `<oid> <length> <sequence>` (blastdbcmd -outfmt
//! '%o %l %s'). Errors go to stderr with exit status 2.

use blast_rs::db::seqdb::SeqDb;
use std::io::{self, Write};

/// `dbcheck --subject <fasta> [--loc a-b] [--lcase]`: the D line and one
/// S line per subject, as instrument_dbtotals.py / instrument_subjects.py
/// print them for `blastn -subject`.
fn subject_mode(a: &[String]) {
    use blast_rs::db::subjects;
    let path = &a[1];
    let loc = a.iter().position(|x| x == "--loc").map(|i| {
        let (f, t) = a[i + 1].split_once('-').unwrap();
        (f.parse::<u32>().unwrap() - 1, t.parse::<u32>().unwrap() - 1)
    });
    let lcase = a.iter().any(|x| x == "--lcase");
    let fail = |e: String| -> ! {
        eprintln!("BLAST error: {e}");
        std::process::exit(2);
    };
    let raw = blast_rs::seq::fasta::read_file(std::path::Path::new(path)).unwrap_or_else(|e| fail(e));
    let mut rep = subjects::ReadReport::default();
    let recs = subjects::ncbi_nucleotide(&raw, &mut rep).unwrap_or_else(|e| fail(e));
    if recs.is_empty() {
        fail("Empty CBlastQueryVector".into());
    }
    let subj = subjects::build(&recs, loc, lcase).unwrap_or_else(|e| fail(e));
    let t = subjects::totals(&subj);
    if t.avg_len == 0 {
        fail("The average subject length is too short".into());
    }
    for w in &rep.warnings {
        eprintln!("Warning: {w}");
    }
    println!("D\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", t.total_length, t.total_length_stats, t.num_seqs,
             t.num_seqs_stats, t.max_len, t.min_len, t.avg_len, t.used_total_length, t.used_num_seqs);
    for (oid, s) in subj.iter().enumerate() {
        if s.is_empty() {
            continue; // the engine skips subjects shorter than its minimum
        }
        let ranges = if s.seq_ranges.is_empty() {
            "-".to_string()
        } else {
            s.seq_ranges.iter().map(|(l, r)| format!("{l}-{r}")).collect::<Vec<_>>().join(",")
        };
        println!("S\t{oid}\t{}\t{:016x}\t{:016x}\t{}\t{}\t{ranges}", s.len(), subjects::fnv1a(&s.packed),
                 subjects::fnv1a(&s.blastna), if s.seq_ranges.is_empty() { 0 } else { 1 }, s.seq_ranges.len());
        // then its chunks, as the engine scans them right after
        print_chunks(oid, s.len() as i32, &s.seq_ranges);
    }
}

/// K lines: a subject's chunks as instrument_chunks.py prints them.
fn print_chunks(oid: usize, len: i32, soft: &[(i32, i32)]) {
    for c in blast_rs::db::seqdb::chunks(len, soft) {
        let r = c.ranges.iter().map(|(l, r)| format!("{l}-{r}")).collect::<Vec<_>>().join(",");
        println!("K\t{oid}\t{}\t{}\t{}\t{}\t{r}", c.index, c.offset, c.length, c.ranges.len());
    }
}

fn main() {
    let a: Vec<String> = std::env::args().skip(1).collect();
    if a.first().map(String::as_str) == Some("--subject") {
        return subject_mode(&a);
    }
    let db = match SeqDb::open(&a[0]) {
        Ok(d) => d,
        Err(e) => {
            eprintln!("BLAST Database error: {e}");
            std::process::exit(2);
        }
    };
    let out = io::stdout();
    let mut o = io::BufWriter::new(out.lock());
    o.write_all(b"title\t").unwrap();
    o.write_all(&db.title()).unwrap();
    writeln!(o).unwrap();
    writeln!(o, "num_seqs\t{}", db.num_seqs()).unwrap();
    writeln!(o, "total_length\t{}", db.total_length()).unwrap();
    writeln!(o, "max_len\t{}", db.max_len()).unwrap();
    writeln!(o, "version\t{}", db.volumes.first().map_or(0, |v| v.version)).unwrap();
    for v in db.info_volumes() {
        writeln!(o, "volume\t{}", v.display()).unwrap();
    }
    let t = db.totals();
    writeln!(o, "D\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}\t{}", t.total_length, t.total_length_stats, t.num_seqs,
             t.num_seqs_stats, t.max_len, t.min_len, t.avg_len, t.used_total_length, t.used_num_seqs).unwrap();
    if a.iter().any(|x| x == "--chunks") {
        o.flush().unwrap();
        for oid in (0..db.num_oids()).filter(|&i| db.included(i)) {
            let n = db.seq_len(oid);
            if n > 0 {
                print_chunks(oid, n as i32, &[]);
            }
        }
    }
    if a.iter().any(|x| x == "--ids") {
        // per definition line of each searched OID, as blastdbcmd -outfmt
        // '%o %T %i %a %g %t' writes them (CBlastDeflineUtil)
        use blast_rs::db::defline::{SeqId, worst_rank};
        for oid in (0..db.num_oids()).filter(|&i| db.included(i)) {
            match db.deflines(oid) {
                Ok(set) => {
                    for d in set {
                        let best = worst_rank(&d.seqids);
                        let gi = d.seqids.iter().find_map(|x| match x {
                            SeqId::Gi(g) => Some(g.to_string()),
                            _ => None,
                        });
                        write!(o, "id\t{oid}\t{}\t{}\t{}\t{}\t", d.taxid.unwrap_or(0),
                               best.map(|b| b.fasta()).unwrap_or_default(),
                               best.map(|b| b.bare_id()).unwrap_or_default(), gi.as_deref().unwrap_or("N/A"))
                            .unwrap();
                        match &d.title {
                            Some(t) => o.write_all(t).unwrap(),
                            None => o.write_all(b"N/A").unwrap(),
                        }
                        writeln!(o).unwrap();
                    }
                }
                Err(e) => writeln!(o, "id\t{oid}\tERROR {e}").unwrap(),
            }
        }
    }
    if a.iter().any(|x| x == "--seqs") {
        for oid in (0..db.num_oids()).filter(|&i| db.included(i)) {
            write!(o, "{oid}\t{}\t", db.seq_len(oid)).unwrap();
            o.write_all(&db.iupac(oid)).unwrap();
            writeln!(o).unwrap();
        }
    }
}
