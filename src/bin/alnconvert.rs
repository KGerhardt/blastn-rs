//! alnconvert: converts alignments between BLAST tabular, PAF and SAM
//! (docs/spec/alignment_formats.md).
//!
//! alnconvert --from <fmt> --to <fmt> [--fields "<spec>"] [--out-fields "<spec>"]
//!            [--query-fasta f] [--subject-fasta f] [--keep-case] [--strict] < in > out
//!
//! Formats: tabular (6), tabular7 (7, comment lines), paf, sam, blast-sam
//! (stock BLAST -outfmt 17, input only); output only: cigar, cigar_eqx,
//! btop (one string per alignment). What the target cannot carry is
//! listed on stderr (with --strict it is an error). FASTA letters are
//! upper-cased (as BLAST prints them) unless --keep-case.

use std::collections::HashMap;
use std::io::{Read, Write};
use std::path::Path;
use std::process::exit;
use std::sync::Arc;

use blast_rs::output::alnfmt::{self, strings, tabular::Spec, Alignment, Format};
use blast_rs::seq::fasta;

const USAGE: &str = "usage: alnconvert --from <tabular|tabular7|paf|sam|blast-sam> \
--to <tabular|tabular7|paf|sam|cigar|cigar_eqx|btop> [--fields \"6 qseqid sseqid ...\"] \
[--out-fields \"...\"] [--query-fasta f] [--subject-fasta f] [--keep-case] [--strict] < in > out";

fn die(m: impl std::fmt::Display) -> ! {
    eprintln!("alnconvert: {m}");
    exit(1)
}

/// FASTA records by id (first word of the defline); upper case unless
/// `keep_case` (soft-masking kept).
fn load(path: &str, keep_case: bool) -> HashMap<String, Arc<Vec<u8>>> {
    let recs = fasta::read_file(Path::new(path)).unwrap_or_else(|e| die(e));
    let mut m = HashMap::new();
    for r in recs {
        let d = String::from_utf8_lossy(&r.defline).into_owned();
        let id = d.split_whitespace().next().unwrap_or("").to_string();
        let seq: Vec<u8> = r.lines.concat().iter().filter(|c| !c.is_ascii_whitespace())
            .map(|&c| if keep_case { c } else { c.to_ascii_uppercase() })
            .collect();
        m.insert(id, Arc::new(seq));
    }
    m
}

/// Looks a name up as is, then without a `lcl|` prefix.
fn find<'a>(m: &'a HashMap<String, Arc<Vec<u8>>>, name: &str) -> Option<&'a Arc<Vec<u8>>> {
    m.get(name).or_else(|| m.get(name.strip_prefix("lcl|")?)).or_else(|| m.get(&format!("lcl|{name}")))
}

fn tabular(spec: Option<&str>, comments: bool) -> Spec {
    let mut s = match spec {
        Some(s) => Spec::parse(s).unwrap_or_else(|e| die(e)),
        None => Spec { columns: Vec::new(), comments, delim: "\t".into() },
    };
    if comments {
        s.comments = true;
    }
    s
}

fn main() {
    let args: Vec<String> = std::env::args().skip(1).collect();
    let mut opt: HashMap<&str, String> = HashMap::new();
    let mut strict = false;
    let mut keep_case = false;
    let mut i = 0;
    while i < args.len() {
        let a = args[i].as_str();
        match a {
            "--strict" => strict = true,
            "--keep-case" => keep_case = true,
            "-h" | "--help" => {
                println!("{USAGE}");
                return;
            }
            "--from" | "--to" | "--fields" | "--out-fields" | "--query-fasta" | "--subject-fasta" => {
                let v = args.get(i + 1).unwrap_or_else(|| die(format!("{a} needs a value")));
                opt.insert(a, v.clone());
                i += 1;
            }
            _ => die(format!("unknown argument '{a}'\n{USAGE}")),
        }
        i += 1;
    }
    let from = opt.get("--from").unwrap_or_else(|| die(USAGE));
    let to = opt.get("--to").unwrap_or_else(|| die(USAGE));
    let fields = opt.get("--fields").map(String::as_str);
    let in_fmt = match from.as_str() {
        "tabular" | "6" | "tabular7" | "7" => Format::Tabular(tabular(fields, from.ends_with('7'))),
        "paf" => Format::Paf,
        "sam" => Format::Sam,
        "blast-sam" => Format::BlastSam,
        f => die(format!("unknown input format '{f}' (cigar and btop strings need coordinates: use tabular input with those columns)\n{USAGE}")),
    };
    let mut text = String::new();
    std::io::stdin().read_to_string(&mut text).unwrap_or_else(|e| die(format!("reading input: {e}")));
    let (mut recs, notes) = alnfmt::read(&in_fmt, &text).unwrap_or_else(|e| die(e));
    for n in notes {
        eprintln!("alnconvert: note: {n}");
    }
    if let Some(p) = opt.get("--query-fasta") {
        let m = load(p, keep_case);
        for r in recs.iter_mut() {
            let s = find(&m, &r.qname).unwrap_or_else(|| die(format!("query {} is not in {p}", r.qname))).clone();
            r.add_query_sequence(s).unwrap_or_else(|e| die(e));
        }
    }
    if let Some(p) = opt.get("--subject-fasta") {
        let m = load(p, keep_case);
        for r in recs.iter_mut() {
            let s = find(&m, &r.sname).unwrap_or_else(|| die(format!("subject {} is not in {p}", r.sname))).clone();
            r.add_subject_sequence(&s).unwrap_or_else(|e| die(e));
        }
    }
    let one = |f: fn(&Alignment) -> alnfmt::Result<String>| -> String {
        recs.iter().map(|r| f(r).unwrap_or_else(|e| die(e)) + "\n").collect()
    };
    let out = match to.as_str() {
        "cigar" => one(|r| strings::cigar(r, false)),
        "cigar_eqx" => one(|r| strings::cigar(r, true)),
        "btop" => one(strings::btop),
        t => {
            let out_fmt = match t {
                "tabular" | "6" | "tabular7" | "7" => {
                    // --out-fields, else the input's own columns, else std
                    let mut s = match (opt.get("--out-fields"), &in_fmt) {
                        (Some(s), _) => tabular(Some(s), false),
                        (None, Format::Tabular(s)) => {
                            let mut s = s.clone();
                            if s.columns.is_empty() {
                                if let Some(l) = text.lines().find(|l| l.starts_with("# Fields: ")) {
                                    s.columns = Spec::from_fields_line(l).unwrap_or_else(|e| die(e));
                                }
                            }
                            s
                        }
                        _ => tabular(Some("std"), false),
                    };
                    if s.columns.is_empty() {
                        s = tabular(Some("std"), false);
                    }
                    s.comments = t.ends_with('7');
                    Format::Tabular(s)
                }
                "paf" => Format::Paf,
                "sam" => Format::Sam,
                f => die(format!("unknown output format '{f}'\n{USAGE}")),
            };
            let out = alnfmt::write(&out_fmt, &recs).unwrap_or_else(|e| die(e));
            let lost = alnfmt::losses(&out_fmt, &recs, &out).unwrap_or_else(|e| die(e));
            for (what, n) in &lost {
                eprintln!("alnconvert: {to} cannot carry the {what} of {n} of {} alignments", recs.len());
            }
            if strict && !lost.is_empty() {
                die("information would be lost (--strict)");
            }
            out
        }
    };
    std::io::stdout().write_all(out.as_bytes()).unwrap_or_else(|e| die(e));
}
