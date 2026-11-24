//! blastres: blast-rs result files (Parquet, Arrow IPC, SQLite; see
//! `blast_rs::results`) on the command line.
//!
//!   blastres view <file> [-outfmt "6 std" | "7 …" | "10 …" | "20 …" | bb | sam | paf] [-out <file>] [-query <fasta>] [-threads N]
//!       render a result file as BLAST text (the search's own bytes), SAM or PAF;
//!       qseq/sseq the file does not store are rebuilt from btop and the
//!       query FASTA (-query, else the search's own query file when it is
//!       unchanged), which also gives SAM its SEQ
//!   blastres view <file> -outfmt 0 [-query <fasta>] [-db <db>] [-num_descriptions N] [-num_alignments N]
//!       a blastn search's file as BLAST's pairwise report (stock blastn
//!       -outfmt 0 for the same search, byte for byte), from the stored rows
//!       and the search's query file and database (recorded; -query / -db
//!       name them when they moved). Defaults: 500 descriptions and 250
//!       alignments for a search that kept 500 subjects per query (blastn's
//!       default), else as many as it kept (-max_target_seqs N's report)
//!   blastres convert <in> <out> [-to parquet|arrow|sqlite] [-from "<text format>"]
//!   blastres import  <in> <out> [-to …] [-from "<text format>"]
//!       between database formats; BLAST text in (`-from "6 std qlen"`, "7",
//!       "10 …", "20", sam, paf; default "6 std"; stock BLAST's too)
//!   blastres merge <out> <in>... [-to …]
//!       several result files as one (a run column tells them apart)
//!   blastres info <file>
//!       format, columns, rows, runs
//!   blastres compare <a> <b>
//!       the differences of two result files (exit 1 when any)
//!
//! A text input to `view` needs `-from`. Output formats follow the
//! extension (.parquet, .arrow/.feather, .sqlite/.db) unless `-to` says.

use blast_rs::results::{self, Filter, Format, Results, TextFormat};
use std::io::Write;
use std::path::Path;
use std::process::exit;

const USAGE: &str = "usage:
  blastres view <file> [-outfmt \"6 std\" | \"7 ...\" | \"10 ...\" | \"20 ...\" | bb | sam | paf] [-out <file>] [-from <text format>] [-query <fasta>] [-threads N]
      (-threads: threads rendering a search's own file as tabular text; default: all cores)
  blastres view <file> -outfmt 0 [-query <fasta>] [-db <db>] [-num_descriptions N] [-num_alignments N] [-out <file>]
      (BLAST's pairwise report of a blastn search's file)
  blastres convert <in> <out> [-to parquet|arrow|sqlite] [-from \"6 std ...\" | 7 | 10 | 20 | sam | paf]
  blastres import <in> <out> [-to ...] [-from ...]     (convert from BLAST text; default -from \"6 std\")
  blastres merge <out> <in>... [-to ...]
  blastres info <file>
  blastres compare <a> <b>     (same columns, rows, queries and metadata? exit 0 if so)";

fn die(m: impl std::fmt::Display) -> ! {
    eprintln!("blastres: {m}");
    exit(1)
}

/// Positional arguments and `-name value` options (`--name` too).
fn parse(args: &[String]) -> (Vec<String>, std::collections::HashMap<String, String>) {
    let mut pos = Vec::new();
    let mut opt = std::collections::HashMap::new();
    let mut i = 0;
    while i < args.len() {
        let a = &args[i];
        if a.len() > 1 && a.starts_with('-') && !a.chars().nth(1).is_some_and(|c| c.is_ascii_digit()) {
            let k = a.trim_start_matches('-').to_string();
            let v = args.get(i + 1).cloned().unwrap_or_else(|| die(format!("{a} needs a value")));
            opt.insert(k, v);
            i += 2;
        } else {
            pos.push(a.clone());
            i += 1;
        }
    }
    (pos, opt)
}

/// A database file, or text read as `from` (given, or `default` for a
/// file that is not a database).
fn open(path: &str, from: Option<&String>, default: Option<&str>) -> Results {
    let p = Path::new(path);
    if from.is_none() && path != "-" && Format::detect(p).is_ok() {
        return Results::open(p).unwrap_or_else(|e| die(e));
    }
    let f = from.map(|s| s.as_str()).or(default).unwrap_or_else(|| {
        die(format!("{path} is not a Parquet, Arrow or SQLite file; for BLAST text say its format with -from \"6 std ...\""))
    });
    let tf = TextFormat::parse(f).unwrap_or_else(|e| die(e));
    results::import(p, &tf).unwrap_or_else(|e| die(e))
}

fn to(opt: &std::collections::HashMap<String, String>) -> Option<Format> {
    opt.get("to").map(|t| Format::from_name(t).unwrap_or_else(|| die(format!("-to {t}: parquet, arrow or sqlite"))))
}

blast_rs::binary_allocator!();

fn main() {
    blast_rs::alloc::startup();
    let args: Vec<String> = std::env::args().skip(1).collect();
    let Some(cmd) = args.first() else { die(USAGE) };
    let (pos, opt) = parse(&args[1..]);
    match cmd.as_str() {
        "view" => {
            let [file] = pos.as_slice() else { die(USAGE) };
            let r = open(file, opt.get("from"), None);
            let fmt = opt.get("outfmt").map(|s| s.as_str()).unwrap_or("6");
            if fmt.trim_start().starts_with('7') && !r.has_queries() {
                eprintln!("blastres: note: {file} has no queries table (-query-table): -outfmt 7 lists the queries \
                           with hits only, titled by their ids");
            }
            let mut out: Box<dyn Write> = match opt.get("out") {
                Some(p) => Box::new(std::io::BufWriter::new(std::fs::File::create(p).unwrap_or_else(|e| die(format!("{p}: {e}"))))),
                None => Box::new(std::io::BufWriter::new(std::io::stdout().lock())),
            };
            let num = |k: &str| opt.get(k).map(|v| v.parse::<usize>().unwrap_or_else(|_| die(format!("-{k} {v}: not a count"))));
            let vo = results::ViewOptions { query: opt.get("query").cloned(), db: opt.get("db").cloned(),
                                            num_descriptions: num("num_descriptions"),
                                            num_alignments: num("num_alignments"),
                                            threads: num("threads").unwrap_or_else(|| {
                                                std::thread::available_parallelism().map_or(1, |n| n.get())
                                            }) };
            results::view_with(&r, fmt, &mut out, &vo).unwrap_or_else(|e| die(e));
            out.flush().unwrap_or_else(|e| die(e));
        }
        "convert" | "import" => {
            let [src, dst] = pos.as_slice() else { die(USAGE) };
            let def = (cmd == "import").then_some("6");
            let r = open(src, opt.get("from"), def);
            results::convert(&r, Path::new(dst), to(&opt)).unwrap_or_else(|e| die(e));
        }
        "merge" => {
            let Some((dst, srcs)) = pos.split_first() else { die(USAGE) };
            if srcs.is_empty() {
                die(USAGE);
            }
            let rs: Vec<Results> = srcs.iter().map(|s| open(s, opt.get("from"), None)).collect();
            results::merge(&rs, Path::new(dst), to(&opt)).unwrap_or_else(|e| die(e));
        }
        "info" => {
            let [file] = pos.as_slice() else { die(USAGE) };
            let r = open(file, opt.get("from"), None);
            let rows: usize = r
                .scan(&Filter { columns: Some(vec!["run".into()]), ..Default::default() })
                .unwrap_or_else(|e| die(e))
                .map(|b| b.map(|b| b.num_rows()).unwrap_or_else(|e| die(e)))
                .sum();
            let q: usize = r.queries().unwrap_or_else(|e| die(e)).iter().map(|b| b.num_rows()).sum();
            println!("format\t{}", r.format().map_or("text", |f| f.name()));
            println!("hits\t{rows}");
            println!("queries_table\t{}", if r.has_queries() { "yes" } else { "no" });
            println!("queries\t{q}");
            println!("columns\t{}", r.column_names().join(" "));
            for (k, run) in r.runs().iter().enumerate() {
                println!("run {k}\t{run}");
            }
        }
        "compare" => {
            let [a, b] = pos.as_slice() else { die(USAGE) };
            let d = results::differences(&open(a, None, None), &open(b, None, None)).unwrap_or_else(|e| die(e));
            for x in &d {
                println!("{x}");
            }
            exit(if d.is_empty() { 0 } else { 1 });
        }
        "-h" | "--help" | "help" => println!("{USAGE}"),
        c => die(format!("unknown command '{c}'\n{USAGE}")),
    }
}
