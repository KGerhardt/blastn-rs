//! Drop-in for BLAST 2.17's `blastdbcmd` on nucleotide databases, covering
//! what RepeatModeler and similar pipelines run: `-info`, `-entry`
//! (`all`, or comma-separated ids), `-entry_batch` (with per-line ranges
//! and strands), `-outfmt` (`%f` FASTA, and lines of `%s %a %i %g %o %t
//! %l %h %T`), `-range`, `-strand`, `-line_length` and `-out`. Output,
//! messages and exit codes match NCBI's.
//!
//! Faster where it can be: a dump of every sequence reads each volume's
//! sidecar ([`crate::db::sidecar`], built and saved on first use), and one
//! id is found through the ISAM indexes without reading the rest of the
//! database.
//!
//! Refused with a message rather than approximated: protein databases,
//! id lookups in version 5 databases, masking options and `%m`, taxonomy
//! names, `-target_only`, `-get_dups`, `-ctrl_a`, `-long_seqids`, database
//! listing, and FASTA headers of sequences with several definition lines.

mod lookup;

use std::fs::File;
use std::io::{self, BufRead, BufReader, BufWriter, Write};

use crate::db::extract::{self, Header};
use crate::db::seqdb::SeqDb;
use crate::db::sidecar::Sidecar;

pub use lookup::Index;

const USAGE: &str = "USAGE
  blastdbcmd [-h] [-help] [-db dbname] [-dbtype molecule_type]
    [-entry sequence_identifier] [-entry_batch input_file] [-ipg IPG]
    [-ipg_batch input_file] [-info] [-metadata] [-metadata_output_prefix ]
    [-tax_info] [-range numbers] [-strand strand]
    [-mask_sequence_with mask_algo_id] [-taxids taxonomy_ids]
    [-taxidlist input_file] [-no_taxid_expansion] [-out output_file]
    [-outfmt format] [-target_only] [-get_dups] [-line_length number]
    [-ctrl_a] [-show_blastdb_search_path] [-list directory]
    [-remove_redundant_dbs] [-recursive] [-list_outfmt format] [-exact_length]
    [-long_seqids] [-logfile File_Name] [-version]

DESCRIPTION
   BLAST database client, version 2.17.0+

Use '-help' to print detailed descriptions of command line arguments
";

/// NCBI's options: (name, takes a value).
const OPTIONS: &[(&str, bool)] = &[
    ("h", false), ("help", false), ("db", true), ("dbtype", true), ("entry", true), ("entry_batch", true),
    ("ipg", true), ("ipg_batch", true), ("info", false), ("metadata", false), ("metadata_output_prefix", true),
    ("tax_info", false), ("range", true), ("strand", true), ("mask_sequence_with", true), ("taxids", true),
    ("taxidlist", true), ("no_taxid_expansion", false), ("out", true), ("outfmt", true), ("target_only", false),
    ("get_dups", false), ("line_length", true), ("ctrl_a", false), ("show_blastdb_search_path", false),
    ("list", true), ("remove_redundant_dbs", false), ("recursive", false), ("list_outfmt", true),
    ("exact_length", false), ("long_seqids", false), ("logfile", true), ("version", false),
];

/// Options blast-rs does not implement.
const UNSUPPORTED: &[&str] = &[
    "ipg", "ipg_batch", "metadata", "metadata_output_prefix", "tax_info", "mask_sequence_with", "taxids",
    "taxidlist", "no_taxid_expansion", "target_only", "get_dups", "ctrl_a", "show_blastdb_search_path", "list",
    "remove_redundant_dbs", "recursive", "list_outfmt", "long_seqids", "logfile",
];

/// Exclusions as CArgs reports them: (reported argument, the other one).
const EXCLUDES: &[(&str, &str)] = &[
    ("entry_batch", "entry"), ("entry_batch", "range"), ("entry_batch", "strand"),
    ("entry_batch", "mask_sequence_with"), ("ipg", "entry"), ("ipg", "entry_batch"), ("ipg", "target_only"),
    ("ipg", "ipg_batch"), ("ipg_batch", "entry"), ("ipg_batch", "entry_batch"), ("ipg_batch", "range"),
    ("ipg_batch", "strand"), ("ipg_batch", "mask_sequence_with"),
    ("info", "entry"), ("info", "entry_batch"), ("info", "outfmt"), ("info", "strand"), ("info", "target_only"),
    ("info", "ctrl_a"), ("info", "get_dups"), ("info", "range"), ("info", "list"),
    ("info", "remove_redundant_dbs"), ("info", "recursive"), ("info", "list_outfmt"), ("info", "metadata"),
    ("info", "metadata_output_prefix"), ("info", "taxidlist"), ("info", "taxids"), ("info", "no_taxid_expansion"),
    ("target_only", "get_dups"), ("long_seqids", "info"),
];

/// A command line error, reported with the usage text.
struct ArgErr {
    msg: String,
    kind: &'static str,
    /// An extra first line, as CArgs prints for conversion errors.
    pre: Option<String>,
}

fn arg_err(kind: &'static str, msg: String) -> ArgErr {
    ArgErr { msg, kind, pre: None }
}

struct Args {
    given: Vec<(&'static str, String)>,
}

impl Args {
    fn get(&self, name: &str) -> Option<&str> {
        self.given.iter().find(|(n, _)| *n == name).map(|(_, v)| v.as_str())
    }
    fn has(&self, name: &str) -> bool {
        self.get(name).is_some()
    }
}

/// NStr::StringToInt as CArgs uses it: optional sign, decimal digits.
fn int_arg(name: &str, v: &str) -> Result<i64, ArgErr> {
    let digits = v.strip_prefix(['+', '-']).unwrap_or(v);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return Err(ArgErr {
            pre: Some(format!("Cannot convert string '{v}' to Int8 (m_Pos = 0)")),
            ..arg_err("eConvert", format!("Argument \"{name}\". Argument cannot be converted:  `{v}'"))
        });
    }
    match v.parse::<i64>().ok().filter(|n| i32::try_from(*n).is_ok()) {
        Some(n) => Ok(n),
        None => Err(arg_err("eConvert", format!("Argument \"{name}\". Integer value is out of range:  `{v}'"))),
    }
}

fn parse_args(argv: &[String]) -> Result<Args, ArgErr> {
    let mut given: Vec<(&'static str, String)> = Vec::new();
    let mut i = 0;
    while i < argv.len() {
        let a = &argv[i];
        let Some(name) = a.strip_prefix('-').filter(|n| !n.is_empty()) else {
            return Err(arg_err("eSynopsis", format!("Too many positional arguments (1), the offending value: {a}")));
        };
        let Some(&(name, valued)) = OPTIONS.iter().find(|(n, _)| *n == name) else {
            return Err(arg_err("eInvalidArg", format!("Unknown argument: \"{name}\"")));
        };
        let value = if valued {
            i += 1;
            argv.get(i).cloned().ok_or_else(|| arg_err("eNoArg", format!("Argument \"-{name}\". Value is missing")))?
        } else {
            String::new()
        };
        if given.iter().any(|(n, _)| *n == name) {
            return Err(arg_err("eSynopsis", format!("Argument with this name is defined already: {name}")));
        }
        match name {
            "line_length" => {
                if int_arg(name, &value)? < 1 {
                    return Err(arg_err("eConstraint", format!("Argument \"{name}\". Illegal value, expected >=1:  `{value}'")));
                }
            }
            "ipg" => {
                int_arg(name, &value)?;
            }
            "strand" if value != "minus" && value != "plus" => {
                return Err(arg_err("eConstraint",
                                   format!("Argument \"{name}\". Illegal value, expected `minus', `plus':  `{value}'")));
            }
            "dbtype" if !["guess", "nucl", "prot"].contains(&value.as_str()) => {
                return Err(arg_err("eConstraint", format!(
                    "Argument \"{name}\". Illegal value, expected `guess', `nucl', `prot':  `{value}'")));
            }
            _ => {}
        }
        given.push((name, value));
        i += 1;
    }
    let has = |n: &str| given.iter().any(|(g, _)| *g == n);
    if has("exact_length") && !has("info") {
        return Err(arg_err("eConstraint",
                           "Argument \"info\". Must be specified, as it is required by argument:  `exact_length'".into()));
    }
    if let Some((a, b)) = EXCLUDES.iter().find(|(a, b)| has(a) && has(b)) {
        return Err(arg_err("eConstraint", format!("Argument \"{a}\". Incompatible with argument:  `{b}'")));
    }
    Ok(Args { given })
}

/// Why a run stopped: an error line after the `[blastdbcmd]` prefix, or
/// a database error.
enum Fail {
    Msg(String),
    Db(String),
}

impl From<io::Error> for Fail {
    fn from(e: io::Error) -> Fail {
        Fail::Msg(e.to_string())
    }
}

/// A sequence range: 0-based `from`, inclusive `to` (None: to the end).
/// `from` is None for NCBI's "-1", which selects the whole sequence.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
struct Range {
    from: Option<u32>,
    to: Option<u32>,
}

/// `NStr::StringToInt` with its messages.
fn range_int(s: &str) -> Result<i64, String> {
    let digits = s.strip_prefix('+').unwrap_or(s);
    if digits.is_empty() || !digits.bytes().all(|c| c.is_ascii_digit()) {
        return Err(format!("Cannot convert string '{s}' to Int8"));
    }
    digits.parse::<i64>().ok().filter(|n| *n <= i32::MAX as i64).ok_or_else(|| format!("Cannot convert string '{s}' to int, overflow"))
}

/// `ParseSequenceRangeOpenEnd`.
fn parse_range(s: &str) -> Result<Range, String> {
    const E: &str = "Failed to parse sequence range";
    let tokens: Vec<&str> = s.split('-').collect();
    let (front, back) = (tokens[0], tokens[tokens.len() - 1]);
    if front.is_empty() {
        return Err(format!("{E} (start cannot be empty)"));
    }
    let from = range_int(front)?;
    let mut to = None;
    if !back.is_empty() {
        let t = range_int(back)?;
        if from <= 0 || t <= 0 {
            return Err(format!("{E} (range elements cannot be less than or equal to 0)"));
        }
        if from > t {
            return Err(format!("{E} (start cannot be larger than stop)"));
        }
        to = Some((t - 1) as u32);
    }
    Ok(Range { from: (from >= 1).then(|| (from - 1) as u32), to })
}

#[derive(Clone, Copy, Debug)]
struct Config {
    range: Option<Range>,
    minus: bool,
}

/// One `-entry_batch` line's specifiers (`x_ModifyConfigForBatchEntry`).
/// Returns None when a mask algorithm id is given (none can be valid).
fn batch_config(spec: &str) -> Result<Option<Config>, Fail> {
    let mut c = Config { range: None, minus: false };
    for tok in spec.split([' ', '\t']).filter(|t| !t.is_empty()) {
        if tok.contains('-') {
            if let Ok(r) = parse_range(tok) {
                c.range = Some(r);
            }
        } else if tok.eq_ignore_ascii_case("minus") {
            c.minus = true;
        } else if tok.bytes().all(|b| b.is_ascii_digit()) && tok.parse::<i32>().is_ok() {
            return Ok(None);
        }
    }
    Ok(Some(c))
}

/// The 0-based inclusive span a range selects in a sequence of `len`, or
/// None for the whole sequence.
fn span(r: Option<Range>, len: usize) -> Option<(usize, usize)> {
    let r = r?;
    let from = r.from? as usize;
    let to = r.to.map_or(usize::MAX, |t| t as usize).min(len.wrapping_sub(1));
    (from <= to && len > 0).then_some((from, to))
}

fn revcomp(s: &mut [u8]) {
    s.reverse();
    for c in s.iter_mut() {
        *c = match *c {
            b'A' => b'T', b'T' => b'A', b'C' => b'G', b'G' => b'C', b'M' => b'K', b'K' => b'M', b'R' => b'Y',
            b'Y' => b'R', b'V' => b'B', b'B' => b'V', b'H' => b'D', b'D' => b'H', x => x,
        };
    }
}

/// `-outfmt` other than `%f`, split as `CBlastDB_SeqFormatter` does.
struct Spec {
    seps: Vec<Vec<u8>>,
    types: Vec<u8>,
}

impl Spec {
    fn parse(fmt: &str) -> Result<Spec, Fail> {
        let f = fmt.as_bytes();
        let (mut seps, mut types, mut sp) = (Vec::new(), Vec::new(), Vec::new());
        let mut i = 0;
        while i < f.len() {
            if f[i] == b'%' {
                // std::string's operator[] gives NUL one past the end
                let next = f.get(i + 1).copied().unwrap_or(0);
                if next == b'%' {
                    sp.push(b'%');
                    i += 2;
                    continue;
                }
                types.push(next);
                seps.push(std::mem::take(&mut sp));
                i += 2;
                continue;
            }
            sp.push(f[i]);
            i += 1;
        }
        seps.push(sp);
        if types.is_empty() {
            return Err(Fail::Msg("Invalid format specification".into()));
        }
        if let Some(t) = types.iter().find(|t| b"XPLCBKSNmend".contains(t)) {
            return Err(Fail::Msg(format!("blast-rs blastdbcmd does not support -outfmt %{} yet", *t as char)));
        }
        Ok(Spec { seps, types })
    }

    fn needs_defline(&self) -> bool {
        self.types.iter().any(|t| b"aigtT".contains(t))
    }
}

/// `%h`: `CChecksum(eCRC32ZIP)` of the sequence letters (the zlib CRC-32
/// without its final inversion), printed with `std::showbase`.
fn seq_hash(seq: &[u8]) -> String {
    match !crc32fast::hash(seq) {
        0 => "0".into(),
        h => format!("0X{h:X}"),
    }
}

/// Thousands separators, as `NStr::fWithCommas`.
fn commas(n: u64) -> String {
    let s = n.to_string();
    let mut out = String::new();
    for (i, c) in s.chars().enumerate() {
        if i > 0 && (s.len() - i).is_multiple_of(3) {
            out.push(',');
        }
        out.push(c);
    }
    out
}

/// A BLAST database date (`b d, Y  H:m P`) as a sortable key.
fn date_key(d: &str) -> Option<(u32, u32, u32, u32, u32)> {
    const M: [&str; 12] = ["Jan", "Feb", "Mar", "Apr", "May", "Jun", "Jul", "Aug", "Sep", "Oct", "Nov", "Dec"];
    let mut it = d.split_whitespace();
    let mon_name = it.next()?;
    let mon = M.iter().position(|m| *m == mon_name)? as u32;
    let day: u32 = it.next()?.strip_suffix(',')?.parse().ok()?;
    let year: u32 = it.next()?.parse().ok()?;
    let (h, m) = it.next()?.split_once(':')?;
    let (h, m): (u32, u32) = (h.parse().ok()?, m.parse().ok()?);
    let h = match it.next()? {
        "AM" => h % 12,
        "PM" => h % 12 + 12,
        _ => return None,
    };
    Some((year, mon, day, h, m))
}

struct Cmd<'a> {
    db: &'a SeqDb,
    index: Index<'a>,
    starts: Vec<usize>,
    /// Per volume, for whole-database dumps.
    sidecars: Vec<Option<Sidecar>>,
    line_length: usize,
}

impl<'a> Cmd<'a> {
    fn new(db: &'a SeqDb, line_length: usize) -> Self {
        let mut starts = vec![0];
        for v in &db.volumes {
            starts.push(starts.last().unwrap() + v.num_oids as usize);
        }
        Cmd { db, index: Index::new(db), starts, sidecars: Vec::new(), line_length }
    }

    /// Opens (building if needed) every volume's sidecar.
    fn load_sidecars(&mut self) -> Result<(), Fail> {
        self.sidecars = self.db.volumes.iter().map(|v| Sidecar::open_or_build(v).map(Some)).collect::<Result<_, _>>()
            .map_err(Fail::Msg)?;
        Ok(())
    }

    fn sidecar_row(&self, oid: usize) -> Option<(&Sidecar, std::ops::Range<usize>, usize)> {
        let (v, local) = self.db.locate_index(oid);
        let s = self.sidecars.get(v)?.as_ref()?;
        Some((s, s.rows_of(local), self.starts[v]))
    }

    fn header(&self, oid: usize) -> Result<Header, Fail> {
        if let Some((s, rows, _)) = self.sidecar_row(oid)
            && let Some(h) = s.header(rows.start)
        {
            return Ok(h);
        }
        extract::header(&self.db.deflines(oid).map_err(Fail::Msg)?).map_err(Fail::Msg)
    }

    /// The `-outfmt` fields of each definition line of `oid`.
    fn fields(&self, oid: usize) -> Result<Vec<extract::Fields>, Fail> {
        if let Some((s, rows, base)) = self.sidecar_row(oid) {
            return Ok(rows.map(|r| s.fields(r, base)).collect());
        }
        Ok(self.db.deflines(oid).map_err(Fail::Msg)?.iter().map(extract::fields).collect())
    }

    /// The letters a record prints, after range and strand.
    fn sequence(&self, oid: usize, c: &Config) -> (Vec<u8>, Option<(usize, usize)>) {
        let sp = span(c.range, self.db.seq_len(oid));
        let mut s = match sp {
            Some((a, b)) => self.db.iupac_window(oid, a, b + 1),
            None => self.db.iupac(oid),
        };
        if c.minus {
            revcomp(&mut s);
        }
        (s, sp)
    }

    fn fasta(&self, oid: usize, c: &Config, out: &mut dyn Write) -> Result<(), Fail> {
        let h = self.header(oid)?;
        let (seq, sp) = self.sequence(oid, c);
        let range = sp.map(|(a, b)| if c.minus { format!(":c{}-{}", b + 1, a + 1) } else { format!(":{}-{}", a + 1, b + 1) });
        out.write_all(&h.line(range.as_deref()))?;
        out.write_all(b"\n")?;
        for line in seq.chunks(self.line_length) {
            out.write_all(line)?;
            out.write_all(b"\n")?;
        }
        Ok(())
    }

    fn lines(&self, spec: &Spec, oid: usize, c: &Config, out: &mut dyn Write) -> Result<(), Fail> {
        let seq = spec.types.contains(&b's').then(|| self.sequence(oid, c).0);
        let hash = spec.types.contains(&b'h').then(|| seq_hash(&self.db.iupac(oid)));
        let rows = if spec.needs_defline() { self.fields(oid)?.into_iter().map(Some).collect() } else { vec![None] };
        for f in rows {
            for (k, &t) in spec.types.iter().enumerate() {
                out.write_all(&spec.seps[k])?;
                let f = f.as_ref();
                match t {
                    b's' => out.write_all(seq.as_deref().unwrap_or_default())?,
                    b'a' => out.write_all(f.unwrap().accession.as_bytes())?,
                    b'i' => out.write_all(f.unwrap().seqid.as_bytes())?,
                    b'g' => match f.unwrap().gi {
                        Some(g) => write!(out, "{g}")?,
                        None => out.write_all(b"N/A")?,
                    },
                    b'o' => write!(out, "{oid}")?,
                    b't' => out.write_all(f.unwrap().title.as_deref().unwrap_or(b"N/A"))?,
                    b'l' => write!(out, "{}", self.db.seq_len(oid))?,
                    b'h' => out.write_all(hash.as_deref().unwrap_or_default().as_bytes())?,
                    b'T' => write!(out, "{}", f.unwrap().taxid)?,
                    _ => {
                        let mut m = b"Unrecognized format specification: '%".to_vec();
                        m.push(t);
                        m.push(b'\'');
                        return Err(Fail::Msg(String::from_utf8_lossy(&m).into_owned()));
                    }
                }
            }
            out.write_all(spec.seps.last().unwrap())?;
            out.write_all(b"\n")?;
        }
        Ok(())
    }

    fn write(&self, spec: Option<&Spec>, oid: usize, c: &Config, out: &mut dyn Write) -> Result<(), Fail> {
        match spec {
            None => self.fasta(oid, c, out),
            Some(s) => self.lines(s, oid, c, out),
        }
    }
}

fn info(db: &SeqDb, out: &mut dyn Write) -> Result<(), Fail> {
    if db.volumes.iter().any(|v| crate::db::mask::volume_has_masks(&v.path, v.num_oids)) {
        return Err(Fail::Msg("blast-rs blastdbcmd does not support -info for databases with masking data yet".into()));
    }
    let mut date = String::new();
    for v in &db.volumes {
        let d = String::from_utf8_lossy(&v.date).trim_end_matches('\0').to_string();
        if date.is_empty() {
            date = d;
        } else if d != date && let (Some(a), Some(b)) = (date_key(&date), date_key(&d)) && b > a {
            date = d;
        }
    }
    out.write_all(b"Database: ")?;
    out.write_all(&db.title())?;
    writeln!(out, "\n\t{} sequences; {} total bases\n", commas(db.num_seqs() as u64), commas(db.total_length() as u64))?;
    writeln!(out, "Date: {date}\tLongest sequence: {} bases\n", commas(db.max_len() as u64))?;
    let version = if db.volumes.iter().any(|v| v.version == 5) { 5 } else { 4 };
    writeln!(out, "BLASTDB Version: {version}")?;
    writeln!(out, "\nVolumes:")?;
    for v in db.info_volumes() {
        writeln!(out, "\t{}", v.display())?;
    }
    Ok(())
}

/// Runs blastdbcmd with `argv` (without the program name), writing to
/// `stdout` unless `-out` names a file. Returns the exit status.
pub fn run(argv: &[String], stdout: &mut dyn Write, stderr: &mut dyn Write) -> i32 {
    let args = match parse_args(argv) {
        Ok(a) => a,
        Err(e) => {
            let _ = write!(stderr, "{USAGE}========================================================================\n\n");
            if let Some(p) = &e.pre {
                let _ = writeln!(stderr, "Error: {p}");
            }
            let _ = writeln!(stderr, "Error: {}\nError:  (CArgException::{}) {}", e.msg, e.kind, e.msg);
            return 1;
        }
    };
    if args.has("version") {
        let _ = writeln!(stdout, "blastdbcmd: 2.17.0+\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return 0;
    }
    if args.has("h") || args.has("help") {
        let _ = stdout.write_all(USAGE.as_bytes());
        return 0;
    }
    let mut file;
    let out: &mut dyn Write = match args.get("out").filter(|o| *o != "-") {
        Some(path) => match File::create(path) {
            Ok(f) => {
                file = BufWriter::with_capacity(1 << 16, f);
                &mut file
            }
            Err(_) => {
                let _ = writeln!(stderr, "Command line argument error: Argument \"out\". File is not accessible:  `{path}'");
                return 1;
            }
        },
        None => stdout,
    };
    let status = match main_body(&args, out, stderr) {
        Ok(s) => s,
        Err(Fail::Msg(m)) => {
            let _ = writeln!(stderr, "Error: [blastdbcmd] {m}");
            1
        }
        Err(Fail::Db(m)) => {
            let _ = writeln!(stderr, "BLAST Database error: {m}");
            2
        }
    };
    if let Err(e) = out.flush() {
        let _ = writeln!(stderr, "Error: [blastdbcmd] {e}");
        return 1;
    }
    status
}

fn main_body(args: &Args, out: &mut dyn Write, stderr: &mut dyn Write) -> Result<i32, Fail> {
    if let Some(o) = UNSUPPORTED.iter().find(|o| args.has(o)) {
        return Err(Fail::Msg(format!("blast-rs blastdbcmd does not support -{o} yet")));
    }
    if args.get("dbtype") == Some("prot") {
        return Err(Fail::Msg("blast-rs blastdbcmd reads nucleotide databases only".into()));
    }
    let db = SeqDb::open(args.get("db").unwrap_or("nr")).map_err(|e| Fail::Db(e.to_string()))?;
    if args.has("info") {
        info(&db, out)?;
        return Ok(0);
    }
    // x_InitSearchRequest
    let outfmt = args.get("outfmt").unwrap_or("%f");
    if outfmt.contains("%b") || outfmt.contains("%d") {
        return Err(Fail::Msg("blast-rs blastdbcmd does not support -outfmt %b or %d".into()));
    }
    let spec = if outfmt.contains("%f") { None } else { Some(outfmt) };
    if spec.is_some_and(|s| s.contains("%m")) {
        return Err(Fail::Msg("blast-rs blastdbcmd does not support -outfmt %m yet".into()));
    }
    let mut config = Config { range: None, minus: args.get("strand") == Some("minus") };
    if let Some(r) = args.get("range") {
        config.range = Some(parse_range(r).map_err(Fail::Msg)?);
    }
    let spec = spec.map(Spec::parse).transpose()?;
    let line_length = args.get("line_length").map_or(80, |v| v.parse().unwrap_or(80));
    let mut cmd = Cmd::new(&db, line_length);
    let version5 = db.volumes.iter().any(|v| v.version == 5);
    let lookup_v5 = || Fail::Msg("blast-rs blastdbcmd does not look up ids in version 5 databases yet".into());

    if args.get("entry") == Some("all") {
        if spec.as_ref().is_none_or(Spec::needs_defline) {
            cmd.load_sidecars()?;
        }
        for oid in 0..db.num_oids() {
            if db.included(oid) {
                cmd.write(spec.as_ref(), oid, &config, out)?;
            }
        }
        return Ok(0);
    }
    if let Some(path) = args.get("entry_batch") {
        if version5 {
            return Err(lookup_v5());
        }
        let input: Box<dyn BufRead> = if path == "-" {
            Box::new(BufReader::new(io::stdin()))
        } else {
            match File::open(path) {
                Ok(f) => Box::new(BufReader::new(f)),
                Err(_) => {
                    return Err(Fail::Msg(format!("Argument \"entry_batch\". File is not accessible:  `{path}'")));
                }
            }
        };
        let mut lines = Vec::new();
        for line in input.split(b'\n') {
            let line = line?;
            // NcbiGetlineEOL keeps a CR, which then ends the id or specifier
            let line = String::from_utf8_lossy(&line).into_owned();
            let t = line.trim_matches([' ', '\t']);
            if t.is_empty() {
                continue;
            }
            let (id, fmt) = match t.find([' ', '\t']) {
                Some(p) => (&t[..p], t[p..].trim_matches([' ', '\t'])),
                None => (t, ""),
            };
            lines.push((id.to_string(), fmt.to_string()));
        }
        // AccessionsToOids looks every id up before anything is written
        let oids = lines.iter().map(|(id, _)| cmd.index.batch_oid(id)).collect::<Result<Vec<_>, _>>().map_err(Fail::Msg)?;
        let mut errors = 0;
        for ((id, fmt), oid) in lines.iter().zip(oids) {
            let Some(oid) = oid else {
                errors += 1;
                writeln!(stderr, "Error: [blastdbcmd] Skipped {id}")?;
                continue;
            };
            let Some(c) = batch_config(fmt)? else {
                errors += 1;
                let algo = fmt.split([' ', '\t']).find(|t| !t.is_empty() && t.bytes().all(|b| b.is_ascii_digit())).unwrap_or("");
                writeln!(stderr, "Error: [blastdbcmd] Invalid filtering algorithm ID: {}", algo.parse::<i64>().unwrap_or(0))?;
                writeln!(stderr, "Error: [blastdbcmd] Skipped {id}")?;
                continue;
            };
            cmd.write(spec.as_ref(), oid, &c, out)?;
        }
        return Ok((errors > 0) as i32);
    }
    let Some(entry) = args.get("entry") else {
        return Err(Fail::Msg("Must specify query type: one of 'entry', 'entry_batch', or 'pig'".into()));
    };
    if version5 {
        return Err(lookup_v5());
    }
    let queries: Vec<&str> = entry.split(',').collect();
    let mut errors = 0;
    for q in &queries {
        let oids = cmd.index.entry_oids(q).map_err(Fail::Msg)?;
        if oids.is_empty() {
            errors += 1;
            writeln!(stderr, "Error: [blastdbcmd] Entry not found: {q}")?;
            continue;
        }
        for oid in oids {
            cmd.write(spec.as_ref(), oid, &config, out)?;
        }
    }
    if errors == queries.len() {
        return Err(Fail::Msg("Entry or entries not found in BLAST database".into()));
    }
    Ok((errors > 0) as i32)
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ranges() {
        let r = |s| parse_range(s);
        assert_eq!(r("5-20"), Ok(Range { from: Some(4), to: Some(19) }));
        assert_eq!(r("5"), Ok(Range { from: Some(4), to: Some(4) }));
        assert_eq!(r("5-10-20"), Ok(Range { from: Some(4), to: Some(19) }));
        assert_eq!(r("5-"), Ok(Range { from: Some(4), to: None }));
        assert_eq!(r("0-"), Ok(Range { from: None, to: None }));
        assert_eq!(r("+5-10"), Ok(Range { from: Some(4), to: Some(9) }));
        assert_eq!(r("-5").unwrap_err(), "Failed to parse sequence range (start cannot be empty)");
        assert_eq!(r("20-5").unwrap_err(), "Failed to parse sequence range (start cannot be larger than stop)");
        assert_eq!(r("0-5").unwrap_err(), "Failed to parse sequence range (range elements cannot be less than or equal to 0)");
        assert_eq!(r(" 5-10").unwrap_err(), "Cannot convert string ' 5' to Int8");
        assert_eq!(r("99999999999-1").unwrap_err(), "Cannot convert string '99999999999' to int, overflow");
        assert_eq!(span(Some(Range { from: Some(989), to: Some(4999) }), 1000), Some((989, 999)));
        assert_eq!(span(Some(Range { from: Some(1000), to: None }), 1000), None);
        assert_eq!(span(Some(Range { from: Some(999), to: None }), 1000), Some((999, 999)));
    }

    #[test]
    fn numbers() {
        assert_eq!(commas(0), "0");
        assert_eq!(commas(437864), "437,864");
        assert_eq!(commas(1234567), "1,234,567");
        assert!(date_key("Dec 12, 2026  11:38 AM") < date_key("Dec 12, 2026  1:05 PM"));
        assert!(date_key("Dec 12, 2026  12:05 AM") < date_key("Dec 12, 2026  1:05 AM"));
    }
}
