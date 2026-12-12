//! Drop-in for BLAST 2.17's `blastdb_aliastool` in its GI file conversion
//! mode, which RepeatModeler runs: `-gi_file_in TEXT [-gi_file_out
//! BINARY]` writes the binary GI list `-gilist` reads. Output, messages and
//! exit codes match NCBI's (`ConvertGiFile`, `CBinaryListBuilder`):
//!
//! - each line is one signed 64-bit integer (an optional sign, digits only);
//!   empty lines, `#` lines and lines that do not parse are skipped silently
//!   (a CR from a CRLF line makes a line not parse, as in NCBI's);
//! - ids are sorted but not deduplicated;
//! - the file holds a magic word (-1, or -2 when an id needs more than 32
//!   bits), the count, then the ids, all big-endian, 4 or 8 bytes each.
//!
//! Alias file creation and the seqid list modes are refused with a message.

use std::io::Write;

const USAGE: &str = r#"USAGE
  blastdb_aliastool [-h] [-help] [-gi_file_in input_file]
    [-gi_file_out output_file] [-db dbname] [-dbtype molecule_type]
    [-title database_title] [-gilist input_file] [-seqidlist input_file]
    [-taxidlist input_file] [-oid_masks oid_masks] [-out database_name]
    [-dblist database_names] [-dblist_file file_name] [-vdblist vdb_names]
    [-vdblist_file file_name] [-num_volumes positive_integer]
    [-seqid_file_in input_file] [-seqid_title seqid_title]
    [-seqid_file_out output_file] [-seqid_db dbname]
    [-seqid_dbtype molecule_type] [-seqid_file_info seqid_file_info]
    [-logfile File_Name] [-version]

DESCRIPTION
   Application to create BLAST database aliases, version 2.17.0+
   
   This application has three modes of operation:
   
   1) GI file conversion:
      Converts a text file containing GIs (one per line) to a more efficient
      binary format. This can be provided as an argument to the -gilist option
      of the BLAST search command line binaries or to the -gilist option of
      this program to create an alias file for a BLAST database (see below).
   
   2) Alias file creation (restricting with GI List or Sequence ID List):
      Creates an alias for a BLAST database and a GI or ID list which
      restricts this database. This is useful if one often searches a subset
      of a database (e.g., based on organism or a curated list). The alias
      file makes the search appear as if one were searching a regular BLAST
      database rather than the subset of one.
   
   3) Alias file creation (aggregating BLAST databases):
      Creates an alias for multiple BLAST databases. All databases must be of
      the same molecule type (no validation is done). The relevant options are
      -dblist and -num_volumes.

Use '-help' to print detailed descriptions of command line arguments
"#;

/// Options of NCBI's blastdb_aliastool, and whether each takes a value.
const OPTIONS: &[(&str, bool)] = &[
    ("h", false), ("help", false), ("version", false), ("gi_file_in", true), ("gi_file_out", true), ("db", true),
    ("dbtype", true), ("title", true), ("gilist", true), ("seqidlist", true), ("taxidlist", true),
    ("oid_masks", true), ("out", true), ("dblist", true), ("dblist_file", true), ("vdblist", true),
    ("vdblist_file", true), ("num_volumes", true), ("seqid_file_in", true), ("seqid_title", true),
    ("seqid_file_out", true), ("seqid_db", true), ("seqid_dbtype", true), ("seqid_file_info", true),
    ("logfile", true),
];

/// What -gi_file_in excludes (`CBlastDBAliasApp::Init`).
const EXCLUDED: &[&str] = &[
    "db", "dbtype", "title", "gilist", "seqidlist", "out", "dblist", "num_volumes", "vdblist", "seqid_file_in",
    "seqid_file_out", "seqid_db", "seqid_dbtype", "seqid_file_info",
];

struct ArgErr {
    kind: &'static str,
    msg: String,
}

fn parse_args(argv: &[String]) -> Result<Vec<(&'static str, String)>, ArgErr> {
    let mut out: Vec<(&'static str, String)> = Vec::new();
    let mut i = 0;
    while i < argv.len() {
        let a = &argv[i];
        let Some(body) = a.strip_prefix('-').filter(|b| !b.is_empty()) else {
            return Err(ArgErr { kind: "eSynopsis", msg: format!("Too many positional arguments (1), the offending value: {a}") });
        };
        let (name, inline) = match body.split_once('=') {
            Some((n, v)) => (n, Some(v.to_string())),
            None => (body, None),
        };
        let Some(&(name, takes)) = OPTIONS.iter().find(|(n, _)| *n == name) else {
            return Err(ArgErr { kind: "eInvalidArg", msg: format!("Unknown argument: \"{name}\"") });
        };
        let value = if !takes {
            String::new()
        } else if let Some(v) = inline {
            v
        } else {
            i += 1;
            match argv.get(i) {
                Some(v) => v.clone(),
                None => return Err(ArgErr { kind: "eNoArg", msg: format!("Argument \"{a}\". Value is missing") }),
            }
        };
        if out.iter().any(|(n, _)| *n == name) {
            return Err(ArgErr { kind: "eSynopsis", msg: format!("Argument with this name is defined already: {name}") });
        }
        out.push((name, value));
        i += 1;
    }
    Ok(out)
}

/// `NStr::StringToInt8` with default flags.
fn int8(s: &[u8]) -> Option<i64> {
    let digits = s.strip_prefix(b"+").or_else(|| s.strip_prefix(b"-")).unwrap_or(s);
    if digits.is_empty() || !digits.iter().all(u8::is_ascii_digit) {
        return None;
    }
    std::str::from_utf8(s.strip_prefix(b"+").unwrap_or(s)).ok()?.parse().ok()
}

/// Reads a text GI list the way `ConvertGiFile` does.
pub fn read_gi_text(text: &[u8]) -> Vec<i64> {
    text.split(|&b| b == b'\n')
        // the line is parsed as a C string, so it ends at a NUL
        .map(|l| l.split(|&b| b == 0).next().unwrap_or_default())
        .filter(|l| !l.is_empty() && !l.starts_with(b"#"))
        .filter_map(int8)
        .collect()
}

/// The binary GI list `CBinaryListBuilder` writes for `ids`.
pub fn binary_gi_list(ids: &[i64]) -> Vec<u8> {
    let mut ids = ids.to_vec();
    ids.sort_unstable();
    let eight = ids.iter().any(|&id| id >> 32 != 0);
    let mut out = Vec::with_capacity(8 + ids.len() * if eight { 8 } else { 4 });
    out.extend_from_slice(&(if eight { -2i32 } else { -1 }).to_be_bytes());
    out.extend_from_slice(&(ids.len() as i32).to_be_bytes());
    for id in ids {
        if eight {
            out.extend_from_slice(&id.to_be_bytes());
        } else {
            out.extend_from_slice(&(id as i32).to_be_bytes());
        }
    }
    out
}

/// Runs blastdb_aliastool with `argv` (without the program name). Returns
/// the exit status.
pub fn run(argv: &[String], stdout: &mut dyn Write, stderr: &mut dyn Write) -> i32 {
    let arg_err = |stderr: &mut dyn Write, e: ArgErr| {
        let _ = write!(stderr, "{USAGE}========================================================================\n\n");
        let _ = writeln!(stderr, "Error: {}\nError:  (CArgException::{}) {}", e.msg, e.kind, e.msg);
        1
    };
    let args = match parse_args(argv) {
        Ok(a) => a,
        Err(e) => return arg_err(stderr, e),
    };
    let get = |n: &str| args.iter().find(|(k, _)| *k == n).map(|(_, v)| v.as_str());
    if get("h").is_some() || get("help").is_some() {
        let _ = stdout.write_all(USAGE.as_bytes());
        return 0;
    }
    if get("version").is_some() {
        let _ = writeln!(stdout, "blastdb_aliastool: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return 0;
    }
    // NCBI opens -gi_file_out (fPreOpen) while reading the arguments, so it
    // exists, empty, even when a later check fails
    if let Some(out) = get("gi_file_out")
        && std::fs::File::create(out).is_err()
    {
        return arg_err(stderr, ArgErr { kind: "eNoFile",
            msg: format!("Argument \"gi_file_out\". File is not accessible:  `{out}'") });
    }
    let Some(input) = get("gi_file_in") else {
        if get("gi_file_out").is_some() {
            return arg_err(stderr, ArgErr { kind: "eConstraint",
                msg: "Argument \"gi_file_in\". Must be specified, as it is required by argument:  `gi_file_out'".into() });
        }
        let _ = writeln!(stderr, "Error: [blastdb_aliastool] blast-rs blastdb_aliastool converts GI files only \
                                  (-gi_file_in) yet; alias files and seqid lists are not supported");
        return 1;
    };
    for (name, _) in &args {
        if EXCLUDED.contains(name) {
            return arg_err(stderr, ArgErr { kind: "eConstraint",
                msg: format!("Argument \"gi_file_in\". Incompatible with argument:  `{name}'") });
        }
    }
    if args.iter().any(|(n, _)| !matches!(*n, "gi_file_in" | "gi_file_out" | "logfile")) {
        let _ = writeln!(stderr, "Error: [blastdb_aliastool] blast-rs blastdb_aliastool supports only -gi_file_in \
                                  and -gi_file_out yet");
        return 1;
    }
    let text = match std::fs::read(input) {
        Ok(t) => t,
        Err(_) => {
            let _ = writeln!(stderr, "Command line argument error: Argument \"gi_file_in\". File is not accessible:  `{input}'");
            return 1;
        }
    };
    let output = get("gi_file_out").map_or_else(|| format!("{input}.bgl"), String::from);
    let ids = read_gi_text(&text);
    if std::fs::write(&output, binary_gi_list(&ids)).is_err() {
        return arg_err(stderr, ArgErr { kind: "eNoFile",
            msg: format!("Argument \"gi_file_out\". File is not accessible:  `{output}'") });
    }
    let _ = writeln!(stderr, "Converted {} GIs into binary GI file", ids.len());
    0
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn gi_lists() {
        let ids = read_gi_text(b"5\n3\n5\n\n# c\n  7  \ngi|12\n13\n21\r\n+4\n-0\n007\nabc\n9223372036854775808\n9\0x\n");
        assert_eq!(ids, [5, 3, 5, 13, 4, 0, 7, 9]);
        assert_eq!(binary_gi_list(&[5, 3, 5, 1]),
                   [0xff, 0xff, 0xff, 0xff, 0, 0, 0, 4, 0, 0, 0, 1, 0, 0, 0, 3, 0, 0, 0, 5, 0, 0, 0, 5]);
        let b = binary_gi_list(&[4294967296, -3, 0]);
        assert_eq!(&b[..8], [0xff, 0xff, 0xff, 0xfe, 0, 0, 0, 3]);
        assert_eq!(&b[8..16], (-3i64).to_be_bytes());
        assert_eq!(binary_gi_list(&[]), [0xff, 0xff, 0xff, 0xff, 0, 0, 0, 0]);
    }
}
