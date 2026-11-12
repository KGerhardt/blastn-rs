//! blastn's command line as NCBI's `CArgDescriptions` / `CArgs` parse it
//! (BLAST 2.17.0): the option table of `blastn -help`, value types and
//! their conversions, constraints, and the excludes / requires
//! dependencies. Checked against stock blastn by `tests/blastn/frontend.sh`.
//!
//! Parsing rules, as observed on the 2.17.0 binary:
//! - `-name value` or `-name=value`; a value may start with `-`
//!   (`-penalty -3`); a flag takes no value;
//! - an unknown option, a positional argument, a repeated option or a
//!   missing value is an argument error;
//! - integers: optional sign, then decimal digits or `0x` + hex digits
//!   (`011` is 11, not octal); `Integer` must fit 32 bits, `Int8` 64;
//! - reals: optional sign, digits with an optional point, optional
//!   exponent; no spaces, no `inf` / `nan` words; overflow gives inf;
//! - booleans: true/t/yes/y/1/on and false/f/no/n/0/off, any case;
//! - constraints apply to given values; dependencies only between options
//!   given on the command line.
//!
//! Options blast-rs adds use hyphens (`-clean-input`); BLAST's own keep
//! their underscore names.

use std::collections::BTreeMap;

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Type {
    Str,
    Int,
    Int8,
    Real,
    Bool,
    FileIn,
    FileOut,
}

#[derive(Clone, Copy, Debug)]
pub enum Constraint {
    None,
    IntGe(i64),
    IntLe(i64),
    IntRange(i64, i64),
    IntSet(&'static [i64]),
    /// closed interval
    RealRange(f64, f64),
    /// open interval
    RealOpen(f64, f64),
    StrSet(&'static [&'static str]),
}

#[derive(Clone, Copy)]
pub struct Desc {
    pub name: &'static str,
    /// `None` for a flag
    pub ty: Option<Type>,
    pub default: Option<&'static str>,
    pub constraint: Constraint,
    pub excludes: &'static [&'static str],
    pub requires: &'static [&'static str],
}

const fn flag(name: &'static str) -> Desc {
    Desc { name, ty: None, default: None, constraint: Constraint::None, excludes: &[], requires: &[] }
}
const fn key(name: &'static str, ty: Type) -> Desc {
    Desc { name, ty: Some(ty), default: None, constraint: Constraint::None, excludes: &[], requires: &[] }
}
impl Desc {
    const fn dflt(mut self, d: &'static str) -> Self {
        self.default = Some(d);
        self
    }
    const fn c(mut self, c: Constraint) -> Self {
        self.constraint = c;
        self
    }
    const fn ex(mut self, e: &'static [&'static str]) -> Self {
        self.excludes = e;
        self
    }
    const fn req(mut self, r: &'static [&'static str]) -> Self {
        self.requires = r;
        self
    }
}

use Constraint as C;
use Type as T;

const DBFILTERS: &[&str] = &[
    "gilist", "seqidlist", "negative_gilist", "negative_seqidlist", "taxids", "taxidlist", "negative_taxids",
    "negative_taxidlist",
];

/// Every option of stock `blastn` 2.17.0, in `-help` order, plus
/// RMBlast's matrix options (blast-rs offers custom matrices and
/// `-task rmblastn` in blastn mode) and blast-rs's own `-clean-input`.
pub const OPTIONS: &[Desc] = &[
    flag("h"),
    flag("help"),
    flag("version"),
    key("query", T::FileIn).dflt("-"),
    key("query_loc", T::Str),
    key("strand", T::Str).dflt("both").c(C::StrSet(&["both", "minus", "plus"])),
    key("task", T::Str).dflt("megablast").c(C::StrSet(&["blastn", "blastn-short", "dc-megablast", "megablast", "rmblastn"])),
    key("db", T::Str).ex(&["subject", "subject_loc"]),
    key("out", T::FileOut).dflt("-"),
    key("evalue", T::Real),
    key("word_size", T::Int).c(C::IntGe(4)),
    key("gapopen", T::Int),
    key("gapextend", T::Int),
    key("penalty", T::Int).c(C::IntLe(0)),
    key("reward", T::Int).c(C::IntGe(0)),
    key("use_index", T::Bool).dflt("false"),
    key("index_name", T::Str),
    key("subject", T::FileIn).ex(&[
        "no_taxid_expansion", "db", "gilist", "seqidlist", "negative_gilist", "negative_seqidlist", "taxids",
        "taxidlist", "negative_taxids", "negative_taxidlist", "db_soft_mask", "db_hard_mask",
    ]),
    key("subject_loc", T::Str).ex(&[
        "no_taxid_expansion", "db", "gilist", "seqidlist", "negative_gilist", "negative_seqidlist", "taxids",
        "taxidlist", "negative_taxids", "negative_taxidlist", "db_soft_mask", "db_hard_mask", "remote",
    ]),
    key("outfmt", T::Str).dflt("0"),
    flag("show_gis"),
    key("num_descriptions", T::Int).c(C::IntGe(0)).ex(&["max_target_seqs"]),
    key("num_alignments", T::Int).c(C::IntGe(0)).ex(&["max_target_seqs"]),
    key("line_length", T::Int).dflt("60").c(C::IntGe(1)),
    flag("html"),
    key("sorthits", T::Int).c(C::IntRange(0, 4)),
    key("sorthsps", T::Int).c(C::IntRange(0, 4)),
    key("dust", T::Str),
    key("filtering_db", T::Str),
    key("window_masker_taxid", T::Int).ex(&["no_taxid_expansion"]),
    key("window_masker_db", T::Str).ex(&["remote"]),
    key("soft_masking", T::Bool).dflt("true"),
    flag("lcase_masking"),
    key("gilist", T::Str).ex(&[
        "no_taxid_expansion", "seqidlist", "taxids", "taxidlist", "negative_gilist", "negative_seqidlist",
        "negative_taxids", "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("seqidlist", T::Str).ex(&[
        "no_taxid_expansion", "gilist", "taxids", "taxidlist", "negative_gilist", "negative_seqidlist",
        "negative_taxids", "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("negative_gilist", T::Str).ex(&[
        "no_taxid_expansion", "gilist", "seqidlist", "taxids", "taxidlist", "negative_seqidlist",
        "negative_taxids", "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("negative_seqidlist", T::Str).ex(&[
        "no_taxid_expansion", "gilist", "seqidlist", "taxids", "taxidlist", "negative_gilist", "negative_taxids",
        "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("taxids", T::Str).ex(&[
        "gilist", "seqidlist", "taxidlist", "negative_gilist", "negative_seqidlist", "negative_taxids",
        "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("negative_taxids", T::Str).ex(&[
        "gilist", "seqidlist", "taxids", "taxidlist", "negative_gilist", "negative_seqidlist",
        "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("taxidlist", T::Str).ex(&[
        "gilist", "seqidlist", "taxids", "negative_gilist", "negative_seqidlist", "negative_taxids",
        "negative_taxidlist", "remote", "subject", "subject_loc",
    ]),
    key("negative_taxidlist", T::Str).ex(&[
        "gilist", "seqidlist", "taxids", "taxidlist", "negative_gilist", "negative_seqidlist", "negative_taxids",
        "remote", "subject", "subject_loc",
    ]),
    flag("no_taxid_expansion").ex(&[
        "subject", "subject_loc", "window_masker_taxid", "gilist", "seqidlist", "negative_gilist",
        "negative_seqidlist",
    ]),
    key("entrez_query", T::Str).req(&["remote"]),
    key("db_soft_mask", T::Str).ex(&["db_hard_mask", "subject", "subject_loc"]),
    key("db_hard_mask", T::Str).ex(&["db_soft_mask", "subject", "subject_loc"]),
    key("perc_identity", T::Real).c(C::RealRange(0.0, 100.0)),
    key("qcov_hsp_perc", T::Real).c(C::RealRange(0.0, 100.0)),
    key("max_hsps", T::Int).c(C::IntGe(1)),
    key("culling_limit", T::Int).c(C::IntGe(0)).ex(&["best_hit_overhang", "best_hit_score_edge"]),
    key("best_hit_overhang", T::Real).c(C::RealOpen(0.0, 0.5)).ex(&["culling_limit"]),
    key("best_hit_score_edge", T::Real).c(C::RealOpen(0.0, 0.5)).ex(&["culling_limit"]),
    flag("subject_besthit"),
    key("max_target_seqs", T::Int).c(C::IntGe(1)).ex(&["num_descriptions", "num_alignments"]),
    key("template_type", T::Str).c(C::StrSet(&["coding", "coding_and_optimal", "optimal"])).req(&["template_length"]),
    key("template_length", T::Int).c(C::IntSet(&[16, 18, 21])).req(&["template_type"]),
    key("dbsize", T::Int8),
    key("searchsp", T::Int8).c(C::IntGe(0)),
    key("import_search_strategy", T::FileIn).ex(&["export_search_strategy"]),
    key("export_search_strategy", T::FileOut).ex(&["import_search_strategy"]),
    key("xdrop_ungap", T::Real),
    key("xdrop_gap", T::Real),
    key("xdrop_gap_final", T::Real),
    flag("no_greedy"),
    key("min_raw_gapped_score", T::Int),
    flag("ungapped"),
    key("window_size", T::Int).c(C::IntGe(0)),
    key("off_diagonal_range", T::Int).dflt("0").c(C::IntGe(0)),
    flag("parse_deflines"),
    key("num_threads", T::Int).dflt("1").c(C::IntGe(1)).ex(&["remote"]),
    key("mt_mode", T::Int).dflt("0").c(C::IntRange(0, 2)).req(&["num_threads"]),
    flag("remote").ex(&[
        "gilist", "seqidlist", "taxids", "taxidlist", "negative_gilist", "negative_seqidlist", "negative_taxids",
        "negative_taxidlist", "subject_loc", "window_masker_db", "num_threads",
    ]),
    // RMBlast's (CRMBlastNArg); in blastn mode without defaults
    key("matrix", T::Str),
    flag("complexity_adjust"),
    key("mask_level", T::Int).c(C::IntLe(101)),
    key("mask_level_algo", T::Str).c(C::StrSet(&["cross_subject", "per_subject"])),
    key("matrix_lambda", T::Real),
    key("matrix_k", T::Real),
    key("matrix_alpha", T::Real),
    key("matrix_beta", T::Real),
    // blast-rs's own
    flag("clean-input"),
    flag("warts-and-all"),
    // performance mode: each query searched alone and whole (no BLAST
    // query splitting), exact per-diagonal state (docs/history/performance_mode.md)
    flag("perf-mode"),
    // query maskers (src/mask): a union of the listed algorithms; `dust`
    // takes its parameters from BLAST's -dust
    key("mask-algo", T::Str),
    key("longdust", T::Str),
    key("tantan-period", T::Int).c(C::IntGe(1)),
    key("tantan-r", T::Real),
    key("tantan-min-prob", T::Real),
    key("ultra-period", T::Int).c(C::IntGe(1)),
    key("ultra-indel", T::Int).c(C::IntGe(0)),
    key("ultra-min-score", T::Real),
    key("ultra-window", T::Int8).c(C::IntGe(1)),
    key("mask-out", T::FileOut),
    // blast-rs's worker count (BLAST's -num_threads is accepted too)
    key("threads", T::Int).c(C::IntGe(1)),
];

/// RMBlast 2.17.1's `rmblastn` options: blastn's, with task `rmblastn` by
/// default (and `vecscreen` allowed), RMBlast's matrix options with their
/// defaults (`CRMBlastNArg`: `-matrix ""`, `-mask_level -1`,
/// `-mask_level_algo cross_subject`), `-sum_stats`, and no
/// `-off_diagonal_range`.
pub fn rmblastn_options() -> &'static [Desc] {
    static T: std::sync::OnceLock<Vec<Desc>> = std::sync::OnceLock::new();
    T.get_or_init(|| {
        let mut v: Vec<Desc> = OPTIONS
            .iter()
            .filter(|d| d.name != "off_diagonal_range")
            .map(|d| match d.name {
                "task" => key("task", T::Str).dflt("rmblastn").c(C::StrSet(&[
                    "blastn", "blastn-short", "dc-megablast", "megablast", "rmblastn", "vecscreen",
                ])),
                "matrix" => key("matrix", T::Str).dflt(""),
                "mask_level" => key("mask_level", T::Int).dflt("-1").c(C::IntLe(101)),
                "mask_level_algo" => key("mask_level_algo", T::Str)
                    .dflt("cross_subject")
                    .c(C::StrSet(&["cross_subject", "per_subject"])),
                _ => *d,
            })
            .collect();
        v.push(key("sum_stats", T::Bool));
        v
    })
}

/// blast-rs's own options (accepted as `-name` or `--name`).
pub const OWN: &[&str] = &[
    "clean-input", "warts-and-all", "perf-mode", "mask-algo", "longdust", "tantan-period", "tantan-r", "tantan-min-prob",
    "ultra-period", "ultra-indel", "ultra-min-score", "ultra-window", "mask-out", "threads",
];

/// Database-restricting options blast-rs has not ported.
pub const DB_FILTER_OPTIONS: &[&str] = DBFILTERS;

#[derive(Debug)]
pub struct ArgError(pub String);

/// The parsed command line: each given option's raw value (`""` for a
/// flag), plus defaults for the options that have one.
pub struct Args {
    given: BTreeMap<&'static str, String>,
    table: &'static [Desc],
}

impl Args {
    /// Whether `name` was on the command line.
    pub fn given(&self, name: &str) -> bool {
        self.given.contains_key(name)
    }
    /// Whether this program has option `name` (`args.Exist`).
    pub fn exists(&self, name: &str) -> bool {
        desc_in(self.table, name).is_some()
    }
    /// The value of `name`: given, else its default.
    pub fn get(&self, name: &str) -> Option<&str> {
        if let Some(v) = self.given.get(name) {
            return Some(v);
        }
        desc_in(self.table, name).and_then(|d| d.default)
    }
    pub fn flag(&self, name: &str) -> bool {
        self.given(name)
    }
    pub fn int(&self, name: &str) -> Option<i32> {
        self.get(name).map(|v| parse_int(v).unwrap() as i32)
    }
    pub fn int8(&self, name: &str) -> Option<i64> {
        self.get(name).map(|v| parse_int(v).unwrap())
    }
    pub fn real(&self, name: &str) -> Option<f64> {
        self.get(name).map(|v| parse_real(v).unwrap())
    }
    pub fn boolean(&self, name: &str) -> Option<bool> {
        self.get(name).map(|v| parse_bool(v).unwrap())
    }
    pub fn given_names(&self) -> impl Iterator<Item = &&'static str> {
        self.given.keys()
    }
}

pub fn desc_in(table: &'static [Desc], name: &str) -> Option<&'static Desc> {
    table.iter().find(|d| d.name == name)
}

/// `NStr::StringToInt8` as CArgs calls it: sign, then decimal or 0x-hex.
pub fn parse_int(s: &str) -> Option<i64> {
    let (neg, rest) = match s.as_bytes().first()? {
        b'+' => (false, &s[1..]),
        b'-' => (true, &s[1..]),
        _ => (false, s),
    };
    let mag: i128 = if let Some(h) = rest.strip_prefix("0x").or_else(|| rest.strip_prefix("0X")) {
        if h.is_empty() || !h.bytes().all(|b| b.is_ascii_hexdigit()) || h.len() > 17 {
            return None;
        }
        i128::from_str_radix(h, 16).ok()?
    } else {
        if rest.is_empty() || !rest.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        let t = rest.trim_start_matches('0');
        if t.len() > 20 {
            return None;
        }
        if t.is_empty() { 0 } else { t.parse().ok()? }
    };
    let v = if neg { -mag } else { mag };
    i64::try_from(v).ok()
}

/// `NStr::StringToInt` with the default radix: optional sign, decimal
/// digits only (as `-dust`, ranges and `-outfmt` are parsed).
pub fn parse_decimal(s: &str) -> Option<i64> {
    let rest = s.strip_prefix(['+', '-']).unwrap_or(s);
    if rest.is_empty() || !rest.bytes().all(|b| b.is_ascii_digit()) {
        return None;
    }
    s.parse::<i64>().ok().or_else(|| s.strip_prefix('+').and_then(|t| t.parse().ok()))
}

/// A C99 hexadecimal float without its sign (`0x1.8p1`), wholly consumed.
fn parse_hex_real(s: &str) -> Option<f64> {
    let h = s.strip_prefix("0x").or_else(|| s.strip_prefix("0X"))?;
    let (mant, exp) = match h.find(['p', 'P']) {
        Some(k) => (&h[..k], Some(&h[k + 1..])),
        None => (h, None),
    };
    let (int, frac) = mant.split_once('.').unwrap_or((mant, ""));
    if int.len() + frac.len() == 0 || !int.chars().chain(frac.chars()).all(|c| c.is_ascii_hexdigit()) {
        return None;
    }
    let mut v = 0f64;
    for c in int.chars().chain(frac.chars()) {
        v = v * 16.0 + c.to_digit(16).unwrap() as f64;
    }
    let mut e2: i64 = -4 * frac.len() as i64;
    if let Some(e) = exp {
        let digits = e.strip_prefix(['+', '-']).unwrap_or(e);
        if digits.is_empty() || !digits.bytes().all(|b| b.is_ascii_digit()) {
            return None;
        }
        e2 += e.parse::<i64>().ok()?;
    }
    Some(v * 2f64.powi(e2.clamp(-2200, 2200) as i32))
}

/// `NStr::StringToDouble` as CArgs calls it: decimal (an exponent marker
/// without digits is accepted: `1e` is 1), or a C99 hexadecimal float
/// (`0x1p3`).
pub fn parse_real(s: &str) -> Option<f64> {
    let b = s.as_bytes();
    let mut i = 0;
    if i < b.len() && (b[i] == b'+' || b[i] == b'-') {
        i += 1;
    }
    if let Some(v) = parse_hex_real(&s[i..]) {
        return Some(if b[0] == b'-' { -v } else { v });
    }
    let d0 = i;
    while i < b.len() && b[i].is_ascii_digit() {
        i += 1;
    }
    let mut digits = i - d0;
    if i < b.len() && b[i] == b'.' {
        i += 1;
        let f0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        digits += i - f0;
    }
    if digits == 0 {
        return None;
    }
    let mut mant_end = i;
    if i < b.len() && (b[i] == b'e' || b[i] == b'E') {
        i += 1;
        let signed = i < b.len() && (b[i] == b'+' || b[i] == b'-');
        if signed {
            i += 1;
        }
        let e0 = i;
        while i < b.len() && b[i].is_ascii_digit() {
            i += 1;
        }
        if i > e0 {
            mant_end = i;
        } else if signed {
            return None; // "1e+" is rejected
        }
    }
    if i != b.len() {
        return None;
    }
    // "1e" parses as its mantissa
    s[..mant_end].parse::<f64>().ok()
}

/// `NStr::StringToBool`.
pub fn parse_bool(s: &str) -> Option<bool> {
    match s.to_ascii_lowercase().as_str() {
        "true" | "t" | "yes" | "y" | "1" | "on" => Some(true),
        "false" | "f" | "no" | "n" | "0" | "off" => Some(false),
        _ => None,
    }
}

fn check_value(d: &Desc, v: &str) -> Result<(), ArgError> {
    let bad = |what: &str| ArgError(format!("Argument \"{}\". {what}: `{v}'", d.name));
    let ty = d.ty.unwrap();
    match ty {
        T::Int => {
            let n = parse_int(v).ok_or_else(|| bad("Attempt to cast to a wrong (Integer) type"))?;
            if i32::try_from(n).is_err() {
                return Err(bad("Integer value is out of range"));
            }
        }
        T::Int8 => {
            parse_int(v).ok_or_else(|| bad("Attempt to cast to a wrong (Int8) type"))?;
        }
        T::Real => {
            parse_real(v).ok_or_else(|| bad("Attempt to cast to a wrong (Double) type"))?;
        }
        T::Bool => {
            parse_bool(v).ok_or_else(|| bad("Attempt to cast to a wrong (Boolean) type"))?;
        }
        T::FileIn => {
            if v != "-" && std::fs::File::open(v).is_err() {
                return Err(bad("File is not accessible"));
            }
        }
        T::FileOut => {
            if v.len() >= 256 {
                return Err(bad("File name is too long"));
            }
        }
        T::Str => {}
    }
    let ok = match d.constraint {
        C::None => true,
        C::IntGe(lo) => parse_int(v).unwrap() >= lo,
        C::IntLe(hi) => parse_int(v).unwrap() <= hi,
        C::IntRange(lo, hi) => (lo..=hi).contains(&parse_int(v).unwrap()),
        C::IntSet(set) => set.contains(&parse_int(v).unwrap()),
        C::RealRange(lo, hi) => {
            let x = parse_real(v).unwrap();
            x >= lo && x <= hi
        }
        C::RealOpen(lo, hi) => {
            let x = parse_real(v).unwrap();
            x > lo && x < hi
        }
        C::StrSet(set) => set.contains(&v),
    };
    if !ok {
        return Err(bad("Illegal value"));
    }
    Ok(())
}

/// Parse a blastn command line (without the program name).
pub fn parse<S: AsRef<str>>(argv: &[S]) -> Result<Args, ArgError> {
    parse_with(OPTIONS, argv)
}

/// Parse a command line against an option table ([`OPTIONS`] for blastn,
/// [`rmblastn_options`] for rmblastn).
pub fn parse_with<S: AsRef<str>>(table: &'static [Desc], argv: &[S]) -> Result<Args, ArgError> {
    let mut given: BTreeMap<&'static str, String> = BTreeMap::new();
    let mut i = 0;
    while i < argv.len() {
        let a = argv[i].as_ref();
        // blast-rs's own options also take GNU-style `--name`
        let a = if a.starts_with("--") && desc_in(table, &a[2..]).is_some_and(|d| OWN.contains(&d.name)) { &a[1..] } else { a };
        let Some(body) = a.strip_prefix('-').filter(|b| !b.is_empty()) else {
            return Err(ArgError(format!("Too many positional arguments (1), the offending value: {a}")));
        };
        let (name, inline) = match body.split_once('=') {
            Some((n, v)) => (n, Some(v)),
            None => (body, None),
        };
        let d = desc_in(table, name).ok_or_else(|| ArgError(format!("Unknown argument: \"{name}\"")))?;
        if given.contains_key(d.name) {
            return Err(ArgError(format!("Argument \"{}\" specified more than once", d.name)));
        }
        let value = if d.ty.is_none() {
            if inline.is_some() {
                return Err(ArgError(format!("Argument \"{}\" is a flag and takes no value", d.name)));
            }
            String::new()
        } else {
            let v = match inline {
                Some(v) => v.to_string(),
                None => {
                    i += 1;
                    argv.get(i)
                        .ok_or_else(|| ArgError(format!("Argument \"{}\" requires a value", d.name)))?
                        .as_ref()
                        .to_string()
                }
            };
            check_value(d, &v)?;
            v
        };
        given.insert(d.name, value);
        i += 1;
    }
    for &n in given.keys() {
        let d = desc_in(table, n).unwrap();
        if let Some(x) = d.excludes.iter().find(|x| given.contains_key(**x)) {
            return Err(ArgError(format!("Incompatible with other arguments: \"{n}\" and \"{x}\"")));
        }
        if let Some(x) = d.requires.iter().find(|x| !given.contains_key(**x)) {
            return Err(ArgError(format!("Argument \"{n}\" requires \"{x}\"")));
        }
    }
    Ok(Args { given, table })
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn ints() {
        assert_eq!(parse_int("011"), Some(11));
        assert_eq!(parse_int("+11"), Some(11));
        assert_eq!(parse_int("0x10"), Some(16));
        assert_eq!(parse_int("-3"), Some(-3));
        assert_eq!(parse_int("11.0"), None);
        assert_eq!(parse_int(" 11"), None);
        assert_eq!(parse_int(""), None);
    }

    #[test]
    fn reals() {
        assert_eq!(parse_real(".5"), Some(0.5));
        assert_eq!(parse_real("+5"), Some(5.0));
        assert_eq!(parse_real("1E2"), Some(100.0));
        assert_eq!(parse_real("1e400"), Some(f64::INFINITY));
        assert_eq!(parse_real("inf"), None);
        assert_eq!(parse_real("nan"), None);
        assert_eq!(parse_real("5x"), None);
        assert_eq!(parse_real(" 5"), None);
        assert_eq!(parse_real("."), None);
        assert_eq!(parse_real("0x10"), Some(16.0));
        assert_eq!(parse_real("0x1p3"), Some(8.0));
        assert_eq!(parse_real("0x.8"), Some(0.5));
        assert_eq!(parse_real("0x1.8p1"), Some(3.0));
        assert_eq!(parse_real("-0x10"), Some(-16.0));
        assert_eq!(parse_real("0x"), None);
        assert_eq!(parse_real("0x10p"), None);
        assert_eq!(parse_real("1e"), Some(1.0));
    }

    #[test]
    fn dependencies() {
        assert!(parse(&["-culling_limit", "1", "-best_hit_overhang", "0.1"]).is_err());
        assert!(parse(&["-template_type", "coding"]).is_err());
        assert!(parse(&["-evalue", "1", "-evalue", "2"]).is_err());
        assert!(parse(&["-evalue=1", "-penalty", "-3"]).is_ok());
        assert!(parse(&["-ungapped", "true"]).is_err());
    }
}
