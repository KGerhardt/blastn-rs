//! The result file kept behind text output, and queries without a
//! definition line, through the `blastn` binary.
//!
//! - Runs that share a default result file name (or an explicit `-store`)
//!   run at once without failing, and each prints its own hits.
//!
//! At most [`AT_ONCE`] blastn processes run at a time (run this file with
//! `--test-threads 1` to keep it so across tests).
//! - A query on a pipe without `-store` keeps no file.
//! - A query in a regular file keeps `<query>.vs.<db>.parquet` as before.
//! - A query or subject with no `>` line is one sequence named `Query_1` /
//!   `Subject_1`, as in NCBI blastn 2.17; makeblastdb still refuses it.

use std::path::{Path, PathBuf};
use std::process::{Command, Stdio};

const BLASTN: &str = env!("CARGO_BIN_EXE_blastn");
const MAKEBLASTDB: &str = env!("CARGO_BIN_EXE_makeblastdb");
const BLASTRES: &str = env!("CARGO_BIN_EXE_blastres");

/// Concurrent blastn processes per round.
const AT_ONCE: usize = 4;
/// Rounds of concurrent runs.
const ROUNDS: usize = 6;

/// Subject and query of the NCBI 2.17 check below: the query is bases
/// 101-300 of the subject.
const SUBJECT: &str = "CCGTAATGCCTTTCCCTAACAGAGTTTTTCGAACTCGTGTTGTCGAGCGACGGAATTAGATCAGTTAAATGGCAGAAAACTGGCAGGGCTTTTAGTCGTG\
GGATGATCAGTGGGTAAAGGTGGCGCGGGGTAACGCGCGCTAAGGCTCAGCTGCAACGCGGAGCTGGTGTGTTATCCATTCATGGCAGACAACTAATACG\
CATAAGCGTAGCCAACCGCATTAGCGTATGAACAAAATAATGCGAGTTGGGCGTACATACAGTTATAGTGTTTACCGATCTCAGGGATATAGAATCCTAA\
ATCAGAAATGGAACAAAGCACCCTTGGTGTATCTCTTCTCCATTTCCGCCGCGTGCGAGTTCCGCGTCTTCTATATATCCACGCCGCCAGCAGCTAAAAG\
GAGTGAAGGTTTACTTCGAGATATGAGGTGGAGATGAGCCCGTAACGTGCTTGCAACTGAGGTACATGCGGTTAGTACGAAACCTTCCTCCCCGGGATTT\
GGTGTACAACTCTCCCATAGCCTAAAGCATAGGGGCAAAGCACTCTGAATACCTTTATCTGATTTTCTAGGGTGTCACGGCTCCCACTCACACTTCAATT";

/// NCBI blastn 2.17 `-outfmt 6` for the bare query against `subj1`.
const NCBI_BARE: &str = "Query_1\tsubj1\t100.000\t200\t0\t0\t1\t200\t101\t300\t3.41e-107\t370\n";

fn query() -> &'static str {
    &SUBJECT[100..300]
}

/// A fresh directory under cargo's temporary directory for tests.
fn tmp_dir(name: &str) -> PathBuf {
    let d = Path::new(env!("CARGO_TARGET_TMPDIR")).join(format!("text_store_{name}_{}", std::process::id()));
    let _ = std::fs::remove_dir_all(&d);
    std::fs::create_dir_all(&d).unwrap();
    d
}

/// Builds database `db` in `dir` from the test subject.
fn make_db(dir: &Path) {
    std::fs::write(dir.join("db.fa"), format!(">subj1 desc\n{SUBJECT}\n")).unwrap();
    let st = Command::new(MAKEBLASTDB)
        .current_dir(dir)
        .args(["-in", "db.fa", "-dbtype", "nucl", "-out", "db"])
        .stdout(Stdio::null())
        .status()
        .unwrap();
    assert!(st.success());
}

fn files(dir: &Path) -> Vec<String> {
    let mut v: Vec<String> =
        std::fs::read_dir(dir).unwrap().map(|e| e.unwrap().file_name().to_string_lossy().into_owned()).collect();
    v.sort();
    v
}

/// Runs blastn in `dir` with `stdin` (if any) piped in. Returns (exit code,
/// stdout, stderr).
fn blastn(dir: &Path, args: &[&str], stdin: Option<&str>) -> (i32, String, String) {
    let mut c = Command::new(BLASTN);
    c.current_dir(dir).args(args).stdout(Stdio::piped()).stderr(Stdio::piped());
    c.stdin(if stdin.is_some() { Stdio::piped() } else { Stdio::null() });
    let mut ch = c.spawn().unwrap();
    if let Some(t) = stdin {
        use std::io::Write;
        ch.stdin.take().unwrap().write_all(t.as_bytes()).unwrap();
    }
    let o = ch.wait_with_output().unwrap();
    (o.status.code().unwrap_or(-1), String::from_utf8_lossy(&o.stdout).into(), String::from_utf8_lossy(&o.stderr).into())
}

/// Query `k` of the concurrency tests: a different 120-base piece of the
/// subject each, so each run's output is its own.
fn piece(k: usize) -> String {
    let at = 20 * k;
    format!(">q{k}\n{}\n", &SUBJECT[at..at + 120])
}

/// Many runs whose queries are regular files with the same stem, so they
/// share the default `q.vs.db.parquet`, all at once.
#[test]
fn concurrent_runs_sharing_a_default_name() {
    let dir = tmp_dir("shared_default");
    make_db(&dir);
    const N: usize = AT_ONCE;
    for k in 0..N {
        let d = dir.join(format!("d{k}"));
        std::fs::create_dir_all(&d).unwrap();
        std::fs::write(d.join("q.fa"), piece(k)).unwrap();
    }
    // Expected outputs, one run at a time.
    let mut want = Vec::new();
    for k in 0..N {
        let q = format!("d{k}/q.fa");
        let (rc, out, err) = blastn(&dir, &["-query", &q, "-db", "db", "-outfmt", "6"], None);
        assert_eq!(rc, 0, "{err}");
        assert!(out.starts_with(&format!("q{k}\t")), "{out}");
        want.push(out);
    }
    for round in 0..ROUNDS {
        let kids: Vec<_> = (0..N)
            .map(|k| {
                let q = format!("d{k}/q.fa");
                Command::new(BLASTN)
                    .current_dir(&dir)
                    .args(["-query", &q, "-db", "db", "-outfmt", "6"])
                    .stdout(Stdio::piped())
                    .stderr(Stdio::piped())
                    .spawn()
                    .unwrap()
            })
            .collect();
        for (k, ch) in kids.into_iter().enumerate() {
            let o = ch.wait_with_output().unwrap();
            assert_eq!(o.status.code(), Some(0), "round {round} run {k}: {}", String::from_utf8_lossy(&o.stderr));
            assert_eq!(String::from_utf8_lossy(&o.stdout), want[k], "round {round} run {k}");
        }
    }
    // One complete kept file, from one of the runs, and nothing else left.
    let left: Vec<String> = files(&dir).into_iter().filter(|f| f.contains("parquet")).collect();
    assert_eq!(left, vec!["q.vs.db.parquet".to_string()]);
    let o = Command::new(BLASTRES).current_dir(&dir).args(["view", "q.vs.db.parquet", "-outfmt", "6"]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(want.contains(&String::from_utf8_lossy(&o.stdout).into_owned()));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Many runs naming the same `-store` at once.
#[test]
fn concurrent_runs_sharing_an_explicit_store() {
    let dir = tmp_dir("shared_store");
    make_db(&dir);
    const N: usize = AT_ONCE;
    let mut want = Vec::new();
    for k in 0..N {
        std::fs::write(dir.join(format!("q{k}.fa")), piece(k)).unwrap();
        let q = format!("q{k}.fa");
        let (rc, out, err) = blastn(&dir, &["-query", &q, "-db", "db", "-outfmt", "6", "-store", "solo.parquet"], None);
        assert_eq!(rc, 0, "{err}");
        want.push(out);
    }
    for round in 0..ROUNDS {
        let kids: Vec<_> = (0..N)
            .map(|k| {
                let q = format!("q{k}.fa");
                Command::new(BLASTN)
                    .current_dir(&dir)
                    .args(["-query", &q, "-db", "db", "-outfmt", "6", "-store", "s.parquet"])
                    .stdout(Stdio::piped())
                    .stderr(Stdio::piped())
                    .spawn()
                    .unwrap()
            })
            .collect();
        for (k, ch) in kids.into_iter().enumerate() {
            let o = ch.wait_with_output().unwrap();
            assert_eq!(o.status.code(), Some(0), "round {round} run {k}: {}", String::from_utf8_lossy(&o.stderr));
            assert_eq!(String::from_utf8_lossy(&o.stdout), want[k], "round {round} run {k}");
        }
    }
    let o = Command::new(BLASTRES).current_dir(&dir).args(["view", "s.parquet", "-outfmt", "6"]).output().unwrap();
    assert!(o.status.success(), "{}", String::from_utf8_lossy(&o.stderr));
    assert!(want.contains(&String::from_utf8_lossy(&o.stdout).into_owned()));
    assert!(files(&dir).iter().all(|f| !f.contains(".partial") && !f.ends_with(".tmp")), "{:?}", files(&dir));
    let _ = std::fs::remove_dir_all(&dir);
}

/// Queries on a pipe keep no result file; concurrent ones all succeed.
#[test]
fn pipe_query_keeps_no_file() {
    let dir = tmp_dir("pipe");
    make_db(&dir);
    let before = files(&dir);
    let text = format!(">subj1 desc\n{SUBJECT}\n");
    for q in ["-", "/dev/stdin"] {
        let (rc, out, err) = blastn(&dir, &["-query", q, "-db", "db", "-outfmt", "6"], Some(&text));
        assert_eq!(rc, 0, "{err}");
        assert!(out.starts_with("subj1\tsubj1\t100.000\t600\t"), "{out}");
        assert_eq!(files(&dir), before, "-query {q}");
    }
    // Concurrent pipe queries, as EDTA's per-sequence calls.
    let kids: Vec<_> = (0..AT_ONCE)
        .map(|k| {
            let mut ch = Command::new(BLASTN)
                .current_dir(&dir)
                .args(["-query", "/dev/stdin", "-db", "db", "-outfmt", "6"])
                .stdin(Stdio::piped())
                .stdout(Stdio::piped())
                .stderr(Stdio::piped())
                .spawn()
                .unwrap();
            use std::io::Write;
            ch.stdin.take().unwrap().write_all(piece(k).as_bytes()).unwrap();
            ch
        })
        .collect();
    for (k, ch) in kids.into_iter().enumerate() {
        let o = ch.wait_with_output().unwrap();
        assert_eq!(o.status.code(), Some(0), "run {k}: {}", String::from_utf8_lossy(&o.stderr));
        assert!(String::from_utf8_lossy(&o.stdout).starts_with(&format!("q{k}\tsubj1\t100.000\t120\t")));
    }
    assert_eq!(files(&dir), before);
    // -store on a pipe query is kept.
    let (rc, _, err) = blastn(&dir, &["-query", "-", "-db", "db", "-outfmt", "6", "-store", "p.parquet"], Some(&text));
    assert_eq!(rc, 0, "{err}");
    assert!(dir.join("p.parquet").is_file());
    let _ = std::fs::remove_dir_all(&dir);
}

/// A query in a regular file keeps `<query>.vs.<db>.parquet` in the
/// working directory, and `-out F` keeps `F.parquet`, as before.
#[test]
fn regular_file_query_keeps_its_default_file() {
    let dir = tmp_dir("regular");
    make_db(&dir);
    std::fs::write(dir.join("q.fa"), piece(3)).unwrap();
    let (rc, out, err) = blastn(&dir, &["-query", "q.fa", "-db", "db", "-outfmt", "6"], None);
    assert_eq!(rc, 0, "{err}");
    let kept: Vec<String> = files(&dir).into_iter().filter(|f| f.contains("parquet")).collect();
    assert_eq!(kept, vec!["q.vs.db.parquet".to_string()]);
    let o = Command::new(BLASTRES).current_dir(&dir).args(["view", "q.vs.db.parquet", "-outfmt", "6"]).output().unwrap();
    assert_eq!(String::from_utf8_lossy(&o.stdout), out);
    // outfmt 7 also keeps the queries companion.
    let (rc, _, err) = blastn(&dir, &["-query", "q.fa", "-db", "db", "-outfmt", "7", "-out", "o7.txt"], None);
    assert_eq!(rc, 0, "{err}");
    assert!(dir.join("o7.txt.parquet").is_file() && dir.join("o7.txt.parquet.queries").is_file());
    assert!(files(&dir).iter().all(|f| !f.contains(".partial") && !f.ends_with(".tmp")), "{:?}", files(&dir));
    let _ = std::fs::remove_dir_all(&dir);
}

/// A query without a definition line is one sequence, `Query_1`, as NCBI
/// blastn reads it, whatever blank lines and white space surround it; as a
/// subject it is `Subject_1`. makeblastdb refuses it, as NCBI's does.
#[test]
fn bare_fasta_query_and_subject() {
    let dir = tmp_dir("bare");
    make_db(&dir);
    let q = query();
    let cases = [
        ("bare.fa", format!("{}\n{}\n", &q[..80], &q[80..])),
        ("blank.fa", format!("\n\n{q}\n")),
        ("ws.fa", format!("  {}  \n\t{}\n", &q[..100], &q[100..])),
        ("nonl.fa", q.to_string()),
    ];
    for (name, text) in &cases {
        std::fs::write(dir.join(name), text).unwrap();
        let (rc, out, err) = blastn(&dir, &["-query", name, "-db", "db", "-outfmt", "6"], None);
        assert_eq!(rc, 0, "{name}: {err}");
        assert_eq!(out, NCBI_BARE, "{name}");
        // The same through a pipe.
        let (rc, out, err) = blastn(&dir, &["-query", "-", "-db", "db", "-outfmt", "6"], Some(text));
        assert_eq!(rc, 0, "{name} on stdin: {err}");
        assert_eq!(out, NCBI_BARE, "{name} on stdin");
    }
    // Blank and white-space-only lines before the first residue, after a
    // definition line too (NCBI 2.17: `x`, 200).
    std::fs::write(dir.join("blank_after_defline.fa"), format!(">x\n\n \n\t\n{q}\n")).unwrap();
    let (rc, out, err) = blastn(&dir, &["-query", "blank_after_defline.fa", "-db", "db", "-outfmt", "6 qseqid qlen length"], None);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(out, "x\t200\t200\n");
    // A bare first record followed by named ones; NCBI 2.17 gives Query_1
    // then the names.
    std::fs::write(dir.join("mixed.fa"), format!("{q}\n>second\n{q}\n")).unwrap();
    let (rc, out, err) = blastn(&dir, &["-query", "mixed.fa", "-db", "db", "-outfmt", "6 qseqid qacc qlen sseqid"], None);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(out, "Query_1\tQuery_1\t200\tsubj1\nsecond\tsecond\t200\tsubj1\n");
    // outfmt 7 shows an empty title, as NCBI's "# Query: ".
    let (rc, out, err) = blastn(&dir, &["-query", "bare.fa", "-db", "db", "-outfmt", "7"], None);
    assert_eq!(rc, 0, "{err}");
    assert!(out.lines().nth(1) == Some("# Query: "), "{out}");
    // Subject without a definition line.
    let (rc, out, err) = blastn(&dir, &["-query", "db.fa", "-subject", "bare.fa", "-outfmt", "6 qseqid sseqid slen"], None);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(out, "subj1\tSubject_1\t200\n");
    let (rc, out, err) = blastn(&dir, &["-query", "bare.fa", "-subject", "bare.fa", "-outfmt", "6 qseqid sseqid slen"], None);
    assert_eq!(rc, 0, "{err}");
    assert_eq!(out, "Query_1\tSubject_1\t200\n");
    // makeblastdb still refuses it.
    let st = Command::new(MAKEBLASTDB)
        .current_dir(&dir)
        .args(["-in", "bare.fa", "-dbtype", "nucl", "-out", "bdb"])
        .stdout(Stdio::null())
        .stderr(Stdio::null())
        .status()
        .unwrap();
    assert!(!st.success());
    let _ = std::fs::remove_dir_all(&dir);
}
