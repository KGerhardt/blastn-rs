//! `-query-db`: queries read straight from a BLAST database must give what
//! the FASTA `blastdbcmd` prints for them gives as `-query` text.
//! Self-contained: builds its own database and scoring matrix.

use blast_rs::db::fetch::QuerySelection;
use blast_rs::rmblastn::{Libraries, call};
use blast_rs::{blastdbcmd, makeblastdb};

fn strings(v: &[&str]) -> Vec<String> {
    v.iter().map(|s| s.to_string()).collect()
}

/// Twelve records sharing mutated pieces of one source, so they hit each
/// other, with N runs and ambiguity codes.
fn records() -> String {
    let mut x: u64 = 11;
    let mut rnd = move || {
        x = x.wrapping_mul(6364136223846793005).wrapping_add(1442695040888963407);
        (x >> 33) as usize
    };
    let source: Vec<u8> = (0..4000).map(|_| b"ACGT"[rnd() % 4]).collect();
    let mut s = String::new();
    for k in 0..12 {
        s.push_str(&format!(">lcl|s{k} record {k}\n"));
        let mut seq: Vec<u8> = (0..200 + 37 * k).map(|_| b"ACGT"[rnd() % 4]).collect();
        let at = (k * 311) % 2500;
        seq.extend(source[at..at + 1200].iter().map(|&c| match rnd() % 100 {
            0..=5 => b"ACGT"[rnd() % 4],
            6 => b'N',
            7 => b"RYKMSWBDHV"[rnd() % 10],
            _ => c,
        }));
        seq.extend((0..150).map(|_| b"ACGT"[rnd() % 4]));
        for line in seq.chunks(70) {
            s.push_str(std::str::from_utf8(line).unwrap());
            s.push('\n');
        }
    }
    s
}

/// A RepeatMasker-format nucleotide matrix: +5 for a match, -4 otherwise,
/// -1 against N or an ambiguity code.
fn matrix() -> String {
    let letters = ["A", "R", "G", "C", "Y", "T", "K", "M", "S", "W", "N"];
    let mut m = format!("# FREQS A 0.25 C 0.25 G 0.25 T 0.25\n    {}\n", letters.join("   "));
    for a in letters {
        let row: Vec<String> = letters
            .iter()
            .map(|&b| {
                let plain = |l: &str| "ACGT".contains(l);
                let v = if !plain(a) || !plain(b) { -1 } else if a == b { 5 } else { -4 };
                format!("{v:>3}")
            })
            .collect();
        m.push_str(&format!("{a} {}\n", row.join(" ")));
    }
    m
}

#[test]
fn database_queries_match_fasta_queries() {
    let dir = std::env::temp_dir().join(format!("blast_rs_query_db_{}", std::process::id()));
    std::fs::create_dir_all(&dir).unwrap();
    let fa = dir.join("in.fa");
    std::fs::write(&fa, records()).unwrap();
    std::fs::write(dir.join("t.matrix"), matrix()).unwrap();
    let db = dir.join("d");
    let db = db.to_str().unwrap();
    makeblastdb::run(&strings(&["-dbtype", "nucl", "-parse_seqids", "-blastdb_version", "4", "-in", fa.to_str().unwrap(),
                                "-out", db]),
                     makeblastdb::BuildTime::parse("2026-12-12T10:00").unwrap())
        .unwrap();
    let batch = dir.join("batch.txt");
    std::fs::write(&batch, "s1\nlcl|s4 100-900 minus\ns7 50-\n\ns9\ns1\n").unwrap();
    let batch = batch.to_str().unwrap();

    // the selection reads as blastdbcmd prints it
    let mut printed = Vec::new();
    let status = blastdbcmd::run(&strings(&["-db", db, "-entry_batch", batch]), &mut printed, &mut Vec::new());
    assert_eq!(status, 0);
    let sel = QuerySelection { db: db.into(), entries: None, batch: Some(batch.into()) };
    assert_eq!(sel.fasta().unwrap(), printed);

    // and searches as that text does
    let mats = dir.as_path();
    let base = strings(&["-db", db, "-matrix", "t.matrix", "-gapopen", "20", "-gapextend", "5", "-word_size", "11",
                         "-dust", "no", "-complexity_adjust", "-outfmt", "6"]);
    let libs = Libraries::default();
    let want = call(&base, mats, &printed, &libs).unwrap();
    assert!(want.iter().filter(|&&c| c == b'\n').count() > 5, "the records must hit each other");
    let mut from_db = base.clone();
    from_db.extend(strings(&["-query-db", db, "-query-batch", batch]));
    assert_eq!(String::from_utf8_lossy(&call(&from_db, mats, b"", &libs).unwrap()), String::from_utf8_lossy(&want));

    let mut printed = Vec::new();
    blastdbcmd::run(&strings(&["-db", db, "-entry", "s2,lcl|s5,s11"]), &mut printed, &mut Vec::new());
    let mut from_db = base.clone();
    from_db.extend(strings(&["-query-db", db, "-query-entries", "s2,lcl|s5,s11"]));
    assert_eq!(call(&from_db, mats, b"", &libs).unwrap(), call(&base, mats, &printed, &libs).unwrap());

    // ids with no sequence are skipped and reported, as blastdbcmd does
    let missing = dir.join("missing.txt");
    std::fs::write(&missing, "s3\nnosuch\ns6 1-500\n").unwrap();
    let missing = missing.to_str().unwrap();
    let (mut printed, mut err) = (Vec::new(), Vec::new());
    assert_eq!(blastdbcmd::run(&strings(&["-db", db, "-entry_batch", missing]), &mut printed, &mut err), 1);
    let sel = QuerySelection { db: db.into(), entries: None, batch: Some(missing.into()) };
    let (text, skipped) = sel.read().unwrap();
    assert_eq!(text, printed);
    assert_eq!(skipped, ["Skipped nosuch"]);
    assert_eq!(String::from_utf8_lossy(&err), "Error: [blastdbcmd] Skipped nosuch\n");
    let mut skip = base.clone();
    skip.extend(strings(&["-query-db", db, "-query-batch", missing]));
    assert_eq!(call(&skip, mats, b"", &libs).unwrap(), call(&base, mats, &printed, &libs).unwrap());
    let sel = QuerySelection { db: db.into(), entries: Some("s2,nosuch".into()), batch: None };
    assert_eq!(sel.read().unwrap().1, ["Entry not found: nosuch"]);
    let sel = QuerySelection { db: db.into(), entries: Some("nosuch,nope".into()), batch: None };
    assert!(sel.read().unwrap_err().contains("Entry or entries not found"));

    // a query given both ways is refused
    let err = call(&from_db, mats, &printed, &libs).unwrap_err();
    assert!(err.contains("given twice"), "{err}");
    let _ = std::fs::remove_dir_all(&dir);
}
