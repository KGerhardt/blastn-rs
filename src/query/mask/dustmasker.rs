//! Drop-in for BLAST 2.17's `dustmasker` on FASTA input, writing the
//! `interval` (default) or `fasta` output format. RepeatScout's
//! `filter-stage-1.prl` runs `dustmasker -in FILE -outfmt fasta` from
//! RepeatModeler.
//!
//! Masking follows dustmasker's `GetDustMasks_SkipNs`: runs of N longer
//! than the window, and N runs at either end, are masked and not scanned;
//! DUST runs on the pieces between them, one `CRandom` per sequence
//! replacing the remaining Ns. DUST itself is blast-rs's corrected
//! symmetric DUST, the one blastn's `-dust` uses: masked intervals are
//! joined as a proper union, where BLAST only extends the last one and
//! loses intervals. `-warts-and-all` (a blast-rs option) gives NCBI's
//! output exactly.
//!
//! Reading, headers and messages follow NCBI's: `CFastaReader` with
//! dustmasker's flags (`-` is N, U is T, other non-IUPAC characters are
//! dropped, `>?N` gap lines, an empty record stops the run), titles as
//! `CDeflineGenerator` writes them, and 60-letter lines.
//!
//! Refused with a message: `-infmt blastdb`, the other output formats,
//! `-xmlhelp`, and `-parse_seqids` ids other than `gi|N`, `lcl|X`,
//! `gnl|DB|T` and bare ids that cannot be accessions.

use std::io::{self, BufRead, Read, Write};

use crate::query::mask::dust::{DustMerge, NcbiDust};
use crate::seq::crandom::CRandom;

const USAGE: &str = r#"USAGE
  dustmasker [-h] [-help] [-xmlhelp] [-in input_file_name]
    [-out output_file_name] [-window window_size] [-level level]
    [-linker linker] [-infmt input_format] [-outfmt output_format]
    [-parse_seqids] [-hard_masking] [-version-full] [-version-full-xml]
    [-version-full-json]

DESCRIPTION
   Low complexity region masker based on Symmetric DUST algorithm

Use '-help' to print detailed descriptions of command line arguments
"#;
const HELP: &str = r#"USAGE
  dustmasker [-h] [-help] [-xmlhelp] [-in input_file_name]
    [-out output_file_name] [-window window_size] [-level level]
    [-linker linker] [-infmt input_format] [-outfmt output_format]
    [-parse_seqids] [-hard_masking] [-version-full] [-version-full-xml]
    [-version-full-json]

DESCRIPTION
   Low complexity region masker based on Symmetric DUST algorithm

OPTIONAL ARGUMENTS
 -h
   Print USAGE and DESCRIPTION;  ignore all other parameters
 -help
   Print USAGE, DESCRIPTION and ARGUMENTS; ignore all other parameters
 -xmlhelp
   Print USAGE, DESCRIPTION and ARGUMENTS in XML format; ignore all other
   parameters
 -in <File_In>
   input file name
   Default = `-'
 -out <File_Out>
   output file name
   Default = `-'
 -window <Integer>
   DUST window length
   Default = `64'
 -level <Integer>
   DUST level (score threshold for subwindows)
   Default = `20'
 -linker <Integer>
   DUST linker (how close masked intervals should be to get merged together).
   Default = `1'
 -infmt <String>
   input format (possible values: fasta, blastdb)
   Default = `fasta'
 -outfmt <String, `acclist', `fasta', `interval', `maskinfo_asn1_bin',
                  `maskinfo_asn1_text', `maskinfo_xml', `seqloc_asn1_bin',
                  `seqloc_asn1_text', `seqloc_xml'>
   output format
   Default = `interval'
 -parse_seqids
   Parse Seq-ids in FASTA input
 -hard_masking
   Use hard masking for fasta outfmt
 -version-full
   Print extended version data;  ignore other arguments
 -version-full-xml
   Print extended version data in XML format;  ignore other arguments
 -version-full-json
   Print extended version data in JSON format;  ignore other arguments

"#;

const OUTFMTS: &[&str] = &[
    "acclist", "fasta", "interval", "maskinfo_asn1_bin", "maskinfo_asn1_text", "maskinfo_xml", "seqloc_asn1_bin",
    "seqloc_asn1_text", "seqloc_xml",
];

/// Options, and whether each takes a value.
const OPTIONS: &[(&str, bool)] = &[
    ("h", false), ("help", false), ("xmlhelp", false), ("in", true), ("out", true), ("window", true),
    ("level", true), ("linker", true), ("infmt", true), ("outfmt", true), ("parse_seqids", false),
    ("hard_masking", false), ("version", false), ("version-full", false), ("version-full-xml", false),
    ("version-full-json", false), ("warts-and-all", false),
];

struct ArgErr {
    kind: &'static str,
    msg: String,
    /// A line logged before the error itself.
    pre: Option<String>,
}

fn arg_err(kind: &'static str, msg: String) -> ArgErr {
    ArgErr { kind, msg, pre: None }
}

fn parse_args(argv: &[String]) -> Result<Vec<(&'static str, String)>, ArgErr> {
    let mut out: Vec<(&'static str, String)> = Vec::new();
    let mut i = 0;
    while i < argv.len() {
        let a = &argv[i];
        let Some(body) = a.strip_prefix('-').filter(|b| !b.is_empty()) else {
            return Err(arg_err("eSynopsis", format!("Too many positional arguments (1), the offending value: {a}")));
        };
        let body = body.strip_prefix('-').filter(|_| body == "-warts-and-all").unwrap_or(body);
        let (name, inline) = match body.split_once('=') {
            Some((n, v)) => (n, Some(v.to_string())),
            None => (body, None),
        };
        let Some(&(name, takes)) = OPTIONS.iter().find(|(n, _)| *n == name) else {
            return Err(arg_err("eInvalidArg", format!("Unknown argument: \"{name}\"")));
        };
        let value = if !takes {
            String::new()
        } else if let Some(v) = inline {
            v
        } else {
            i += 1;
            match argv.get(i) {
                Some(v) => v.clone(),
                None => return Err(arg_err("eNoArg", format!("Argument \"{a}\". Value is missing"))),
            }
        };
        if out.iter().any(|(n, _)| *n == name) {
            return Err(arg_err("eSynopsis", format!("Argument with this name is defined already: {name}")));
        }
        out.push((name, value));
        i += 1;
    }
    Ok(out)
}

/// A CArgs Integer: `NStr::StringToInt8` (optional sign, decimal digits),
/// then a 32-bit range check. Errors carry the extra line NStr logs.
fn int_arg(name: &str, v: &str) -> Result<i64, ArgErr> {
    let d = v.strip_prefix(['+', '-']).unwrap_or(v);
    let conv = |extra: String| {
        let m = match v {
            "" => format!("Argument \"{name}\". Argument cannot be converted"),
            _ => format!("Argument \"{name}\". Argument cannot be converted:  `{v}'"),
        };
        ArgErr { kind: "eConvert", msg: m, pre: Some(extra) }
    };
    if let Some(bad) = d.bytes().position(|c| !c.is_ascii_digit()).or(d.is_empty().then_some(0)) {
        let at = bad + v.len() - d.len();
        return Err(conv(format!("Cannot convert string '{v}' to Int8 (m_Pos = {at})")));
    }
    let neg = v.starts_with('-');
    let limit = if neg { i64::MIN.unsigned_abs() } else { i64::MAX as u64 };
    let mut acc: u64 = 0;
    for (k, c) in d.bytes().enumerate() {
        match acc.checked_mul(10).and_then(|x| x.checked_add((c - b'0') as u64)).filter(|&x| x <= limit) {
            Some(x) => acc = x,
            None => {
                let at = k + v.len() - d.len();
                return Err(conv(format!("Cannot convert string '{v}' to Int8, overflow (m_Pos = {at})")));
            }
        }
    }
    let n = if neg { (acc as i64).wrapping_neg() } else { acc as i64 };
    if i32::try_from(n).is_err() {
        return Err(arg_err("eConvert", format!("Argument \"{name}\". Integer value is out of range:  `{v}'")));
    }
    Ok(n)
}

/// HTML entities `NStr::HtmlDecode` knows (`s_HtmlEntities`).
const ENTITIES: &[(&str, u32)] = &[
    ("Tab", 9),
    ("NewLine", 10),
    ("excl", 33),
    ("quot", 34),
    ("num", 35),
    ("dollar", 36),
    ("percnt", 37),
    ("amp", 38),
    ("apos", 39),
    ("lpar", 40),
    ("rpar", 41),
    ("ast", 42),
    ("plus", 43),
    ("comma", 44),
    ("period", 46),
    ("sol", 47),
    ("colon", 58),
    ("semi", 59),
    ("lt", 60),
    ("equals", 61),
    ("gt", 62),
    ("quest", 63),
    ("commat", 64),
    ("lsqb", 91),
    ("bsol", 92),
    ("rsqb", 93),
    ("Hat", 94),
    ("lowbar", 95),
    ("grave", 96),
    ("lcub", 123),
    ("verbar", 124),
    ("rcub", 125),
    ("nbsp", 160),
    ("iexcl", 161),
    ("cent", 162),
    ("pound", 163),
    ("curren", 164),
    ("yen", 165),
    ("brvbar", 166),
    ("sect", 167),
    ("uml", 168),
    ("copy", 169),
    ("ordf", 170),
    ("laquo", 171),
    ("not", 172),
    ("shy", 173),
    ("reg", 174),
    ("macr", 175),
    ("deg", 176),
    ("plusmn", 177),
    ("sup2", 178),
    ("sup3", 179),
    ("acute", 180),
    ("micro", 181),
    ("para", 182),
    ("middot", 183),
    ("cedil", 184),
    ("sup1", 185),
    ("ordm", 186),
    ("raquo", 187),
    ("frac14", 188),
    ("frac12", 189),
    ("frac34", 190),
    ("iquest", 191),
    ("Agrave", 192),
    ("Aacute", 193),
    ("Acirc", 194),
    ("Atilde", 195),
    ("Auml", 196),
    ("Aring", 197),
    ("AElig", 198),
    ("Ccedil", 199),
    ("Egrave", 200),
    ("Eacute", 201),
    ("Ecirc", 202),
    ("Euml", 203),
    ("Igrave", 204),
    ("Iacute", 205),
    ("Icirc", 206),
    ("Iuml", 207),
    ("ETH", 208),
    ("Ntilde", 209),
    ("Ograve", 210),
    ("Oacute", 211),
    ("Ocirc", 212),
    ("Otilde", 213),
    ("Ouml", 214),
    ("times", 215),
    ("Oslash", 216),
    ("Ugrave", 217),
    ("Uacute", 218),
    ("Ucirc", 219),
    ("Uuml", 220),
    ("Yacute", 221),
    ("THORN", 222),
    ("szlig", 223),
    ("agrave", 224),
    ("aacute", 225),
    ("acirc", 226),
    ("atilde", 227),
    ("auml", 228),
    ("aring", 229),
    ("aelig", 230),
    ("ccedil", 231),
    ("egrave", 232),
    ("eacute", 233),
    ("ecirc", 234),
    ("euml", 235),
    ("igrave", 236),
    ("iacute", 237),
    ("icirc", 238),
    ("iuml", 239),
    ("eth", 240),
    ("ntilde", 241),
    ("ograve", 242),
    ("oacute", 243),
    ("ocirc", 244),
    ("otilde", 245),
    ("ouml", 246),
    ("divide", 247),
    ("oslash", 248),
    ("ugrave", 249),
    ("uacute", 250),
    ("ucirc", 251),
    ("uuml", 252),
    ("yacute", 253),
    ("thorn", 254),
    ("yuml", 255),
    ("OElig", 338),
    ("oelig", 339),
    ("Scaron", 352),
    ("scaron", 353),
    ("Yuml", 376),
    ("fnof", 402),
    ("circ", 710),
    ("tilde", 732),
    ("Alpha", 913),
    ("Beta", 914),
    ("Gamma", 915),
    ("Delta", 916),
    ("Epsilon", 917),
    ("Zeta", 918),
    ("Eta", 919),
    ("Theta", 920),
    ("Iota", 921),
    ("Kappa", 922),
    ("Lambda", 923),
    ("Mu", 924),
    ("Nu", 925),
    ("Xi", 926),
    ("Omicron", 927),
    ("Pi", 928),
    ("Rho", 929),
    ("Sigma", 931),
    ("Tau", 932),
    ("Upsilon", 933),
    ("Phi", 934),
    ("Chi", 935),
    ("Psi", 936),
    ("Omega", 937),
    ("alpha", 945),
    ("beta", 946),
    ("gamma", 947),
    ("delta", 948),
    ("epsilon", 949),
    ("zeta", 950),
    ("eta", 951),
    ("theta", 952),
    ("iota", 953),
    ("kappa", 954),
    ("lambda", 955),
    ("mu", 956),
    ("nu", 957),
    ("xi", 958),
    ("omicron", 959),
    ("pi", 960),
    ("rho", 961),
    ("sigmaf", 962),
    ("sigma", 963),
    ("tau", 964),
    ("upsilon", 965),
    ("phi", 966),
    ("chi", 967),
    ("psi", 968),
    ("omega", 969),
    ("thetasym", 977),
    ("upsih", 978),
    ("piv", 982),
    ("ensp", 8194),
    ("emsp", 8195),
    ("thinsp", 8201),
    ("zwnj", 8204),
    ("zwj", 8205),
    ("lrm", 8206),
    ("rlm", 8207),
    ("ndash", 8211),
    ("mdash", 8212),
    ("lsquo", 8216),
    ("rsquo", 8217),
    ("sbquo", 8218),
    ("ldquo", 8220),
    ("rdquo", 8221),
    ("bdquo", 8222),
    ("dagger", 8224),
    ("Dagger", 8225),
    ("bull", 8226),
    ("hellip", 8230),
    ("permil", 8240),
    ("prime", 8242),
    ("Prime", 8243),
    ("lsaquo", 8249),
    ("rsaquo", 8250),
    ("oline", 8254),
    ("frasl", 8260),
    ("euro", 8364),
    ("weierp", 8472),
    ("image", 8465),
    ("real", 8476),
    ("trade", 8482),
    ("alefsym", 8501),
    ("larr", 8592),
    ("uarr", 8593),
    ("rarr", 8594),
    ("darr", 8595),
    ("harr", 8596),
    ("crarr", 8629),
    ("lArr", 8656),
    ("uArr", 8657),
    ("rArr", 8658),
    ("dArr", 8659),
    ("hArr", 8660),
    ("forall", 8704),
    ("part", 8706),
    ("exist", 8707),
    ("empty", 8709),
    ("nabla", 8711),
    ("isin", 8712),
    ("notin", 8713),
    ("ni", 8715),
    ("prod", 8719),
    ("sum", 8721),
    ("minus", 8722),
    ("lowast", 8727),
    ("radic", 8730),
    ("prop", 8733),
    ("infin", 8734),
    ("ang", 8736),
    ("and", 8743),
    ("or", 8744),
    ("cap", 8745),
    ("cup", 8746),
    ("int", 8747),
    ("there4", 8756),
    ("sim", 8764),
    ("cong", 8773),
    ("asymp", 8776),
    ("ne", 8800),
    ("equiv", 8801),
    ("le", 8804),
    ("ge", 8805),
    ("sub", 8834),
    ("sup", 8835),
    ("nsub", 8836),
    ("sube", 8838),
    ("supe", 8839),
    ("oplus", 8853),
    ("otimes", 8855),
    ("perp", 8869),
    ("sdot", 8901),
    ("lceil", 8968),
    ("rceil", 8969),
    ("lfloor", 8970),
    ("rfloor", 8971),
    ("lang", 9001),
    ("rang", 9002),
    ("loz", 9674),
    ("spades", 9824),
    ("clubs", 9827),
    ("hearts", 9829),
    ("diams", 9830)
];

/// `NStr::HtmlDecode` on text that is ASCII or UTF-8.
fn html_decode(s: &str) -> String {
    let b = s.as_bytes();
    let mut out = String::with_capacity(s.len());
    let mut i = 0;
    while i < b.len() {
        let ch = b[i];
        i += 1;
        if ch == b'&' && i < b.len() {
            let mut it = i;
            let ent = b[it].is_ascii_alphabetic();
            let mut dec = false;
            let mut hex = false;
            if !ent && b[it] == b'#' {
                it += 1;
                dec = it < b.len() && b[it].is_ascii_digit();
                if !dec && it < b.len() && (b[it] == b'x' || b[it] == b'X') {
                    it += 1;
                    hex = it < b.len() && b[it].is_ascii_hexdigit();
                }
            }
            let start = it;
            let (mut ent, mut dec, mut hex) = (ent, dec, hex);
            let mut end = None;
            if it < b.len() && (ent || dec || hex) {
                let mut len = 0;
                while len < 16 && it < b.len() {
                    let c = b[it];
                    if c == b'&' || c == b'#' {
                        break;
                    }
                    if c == b';' {
                        end = Some(it);
                        break;
                    }
                    ent = ent && c.is_ascii_alphanumeric();
                    dec = dec && c.is_ascii_digit();
                    hex = hex && c.is_ascii_hexdigit();
                    len += 1;
                    it += 1;
                }
            }
            if let Some(e) = end.filter(|_| ent || dec || hex) {
                let name = &s[start..e];
                let u = if ent {
                    ENTITIES.iter().find(|(n, _)| *n == name).map(|&(_, u)| u)
                } else {
                    let radix = if dec { 10 } else { 16 };
                    Some(name.bytes().fold(0u32, |a, c| a.wrapping_mul(radix).wrapping_add((c as char).to_digit(radix).unwrap())))
                };
                if let Some(u) = u {
                    out.push(char::from_u32(u).unwrap_or('\u{FFFD}'));
                    i = e + 1;
                    continue;
                }
            }
        }
        // copy the whole UTF-8 sequence starting here
        let n = match ch {
            0xF0..=0xF7 => 4,
            0xE0..=0xEF => 3,
            0xC0..=0xDF => 2,
            _ => 1,
        };
        let from = i - 1;
        let to = (from + n).min(b.len());
        out.push_str(&s[from..to]);
        i = to;
    }
    out
}

/// `x_CleanAndCompress` for a nucleotide title.
fn clean_and_compress(s: &str) -> String {
    let b = s.trim_matches(' ').as_bytes();
    if b.is_empty() {
        return String::new();
    }
    let mut out: Vec<u8> = Vec::with_capacity(b.len());
    let mut i = 0;
    let mut curr = b[i];
    i += 1;
    let mut two: u16 = curr as u16;
    let tw = |a: u8, c: u8| ((a as u16) << 8) | c as u16;
    while i < b.len() {
        let mut next = b[i];
        i += 1;
        two = (two << 8) | next as u16;
        if two == tw(b',', b',') {
            out.push(curr);
            next = b' ';
        } else if two == tw(b' ', b' ') || two == tw(b' ', b')') {
        } else if two == tw(b'(', b' ') {
            next = curr;
            two = curr as u16;
        } else if two == tw(b' ', b',') || two == tw(b' ', b';') {
            out.push(next);
            next = curr;
            two = curr as u16;
        } else if two == tw(b',', b' ') || two == tw(b';', b' ') {
            let skip = curr;
            out.push(curr);
            out.push(b' ');
            while next == b' ' || next == skip {
                next = b.get(i).copied().unwrap_or(0);
                i += 1;
            }
            two = next as u16;
        } else {
            out.push(curr);
        }
        curr = next;
    }
    if curr > 0 && curr != b' ' {
        out.push(curr);
    }
    String::from_utf8_lossy(&out).into_owned()
}

/// Title prefixes `CDeflineGenerator` removes (`s_tpaPrefixList`).
const TPA_PREFIXES: &[&str] = &[
    "MAG ", "MAG:", "MULTISPECIES:", "TLS:", "TPA:", "TPA_exp:", "TPA_inf:", "TPA_reasm:", "TPA_asm:",
    "TPA_assembly:", "TSA:", "UNVERIFIED_ORG:", "UNVERIFIED_ASMBLY:", "UNVERIFIED:",
];

/// `s` with trailing characters from `set` removed, unless that would
/// remove all of it (`find_last_not_of` finding nothing leaves the string).
fn trim_end_unless_all<'a>(s: &'a str, set: &[char]) -> &'a str {
    match s.trim_end_matches(set) {
        "" => s,
        t => t,
    }
}

/// The definition line `CDeflineGenerator` makes from a FASTA title.
fn defline_title(title: &str) -> String {
    let mut t = trim_end_unless_all(title, &['.', ',', ';', '~', ' ']).to_string();
    for p in TPA_PREFIXES {
        if t.len() >= p.len() && t.is_char_boundary(p.len()) && t[..p.len()].eq_ignore_ascii_case(p) {
            t = t[p.len()..].trim_start_matches(' ').to_string();
        }
    }
    let t = t.trim_start_matches(' ');
    let decoded = html_decode(t);
    let decoded = trim_end_unless_all(&decoded, &[',', ';', '~', ' ']);
    clean_and_compress(decoded)
}

/// The title CFastaReader keeps: leading blanks dropped, cut at a tab.
fn reader_title(t: &str) -> &str {
    let t = t.trim_start_matches([' ', '\t']);
    t.split('\t').next().unwrap_or("")
}

/// Bytes outside ASCII and UTF-8 are read as Latin-1, as NCBI's encoding
/// guess does.
fn text(b: &[u8]) -> String {
    match std::str::from_utf8(b) {
        Ok(s) => s.to_string(),
        Err(_) => b.iter().map(|&c| c as char).collect(),
    }
}

/// Inclusive masked intervals for upper-case IUPAC `seq`
/// (`GetDustMasks_SkipNs`). `window` and `linker` are as given: the N rule
/// and the joins use them unchecked, DUST falls back to its defaults.
fn masks(seq: &[u8], level: i64, window: i64, linker: i64, warts: bool) -> Vec<(u32, u32)> {
    let (window_u, linker_u) = (window as u32, linker as u32);
    let merge = if warts { DustMerge::BackOnly } else { DustMerge::Union };
    let dust = NcbiDust::new(level as u32, window_u, linker_u, merge);
    let mut rng = CRandom::default_state();
    let mut piece = |from: usize, to: usize| -> Vec<(u32, u32)> {
        if to < from + 3 {
            return Vec::new();
        }
        dust.mask_with(&seq[from..=to], &mut rng).into_iter().map(|r| (r.start + from as u32, r.end - 1 + from as u32)).collect()
    };
    // s_FindSegmentWithLongNs
    let mut ns: Vec<(u32, u32)> = Vec::new();
    let (mut pos, mut run) = (0u32, 0u32);
    for &c in seq {
        if c == b'N' {
            run += 1;
        } else {
            if run > 0 {
                if run > window_u || pos == 0 {
                    ns.push((pos, pos + run - 1));
                }
                pos += run;
                run = 0;
            }
            pos += 1;
        }
    }
    if run > 0 {
        ns.push((pos, pos + run - 1));
    }
    if seq.is_empty() {
        return Vec::new();
    }
    if ns.is_empty() {
        return piece(0, seq.len() - 1);
    }
    if !warts {
        // the corrected union of the N runs and every piece's DUST
        let mut all = ns.clone();
        let mut start = 0usize;
        for &(a, b) in &ns {
            if a > 0 {
                all.extend(piece(start, a as usize - 1));
            }
            start = b as usize + 1;
        }
        if start < seq.len() {
            all.extend(piece(start, seq.len() - 1));
        }
        all.sort_unstable();
        let link = dust.linker();
        let mut out: Vec<(u32, u32)> = Vec::with_capacity(all.len());
        for (a, b) in all {
            match out.last_mut() {
                Some(back) if back.1 + link >= a => back.1 = back.1.max(b),
                _ => out.push((a, b)),
            }
        }
        return out;
    }
    let insert_merge = |list: &mut Vec<(u32, u32)>, m: (u32, u32)| match list.last_mut() {
        Some(back) if back.1.wrapping_add(linker_u) == m.0 => back.1 = m.1,
        _ => list.push(m),
    };
    let mut rv: Vec<(u32, u32)> = Vec::new();
    let mut start = 0usize;
    for &r in &ns {
        if r.0 == 0 {
            start = r.1 as usize + 1;
            rv.push(r);
            continue;
        }
        let m = piece(start, r.0 as usize - 1);
        if let Some((&first, rest)) = m.split_first() {
            insert_merge(&mut rv, first);
            rv.extend_from_slice(rest);
            insert_merge(&mut rv, r);
        } else {
            rv.push(r);
        }
        start = r.1 as usize + 1;
    }
    if start < seq.len() {
        let m = piece(start, seq.len() - 1);
        if let Some((&first, rest)) = m.split_first() {
            insert_merge(&mut rv, first);
            rv.extend_from_slice(rest);
        }
    }
    rv
}

/// `CMaskWriterFasta::Print`'s letters, 60 to a line.
fn write_fasta_seq(seq: &[u8], mask: &[(u32, u32)], hard: bool, out: &mut Vec<u8>) {
    let mut im = 0;
    let lower = |c: u8| if hard { b'N' } else { c.to_ascii_lowercase() };
    for (i, &c) in seq.iter().enumerate() {
        let i32_ = i as u32;
        let mut letter = c;
        if im < mask.len() && i32_ >= mask[im].0 {
            if i32_ <= mask[im].1 {
                letter = lower(c);
            } else {
                im += 1;
                if im < mask.len() && i32_ >= mask[im].0 && i32_ <= mask[im].1 {
                    letter = lower(c);
                }
            }
        }
        out.push(letter);
        if (i + 1) % 60 == 0 {
            out.push(b'\n');
        }
    }
    if !seq.len().is_multiple_of(60) {
        out.push(b'\n');
    }
}

/// One FASTA record as dustmasker reads it.
struct Record {
    defline: Vec<u8>,
    seq: Vec<u8>,
    /// 1-based number of the record's last line.
    last_line: usize,
}

enum ReadErr {
    NoDefline(usize),
    NoResidues(usize),
}

/// IUPAC letter for a FASTA character, or None to drop it.
fn residue(c: u8) -> Option<u8> {
    match c.to_ascii_uppercase() {
        b'-' => Some(b'N'),
        b'U' => Some(b'T'),
        x if b"ACGTRYKMSWBDHVN".contains(&x) => Some(x),
        _ => None,
    }
}

/// Number of Ns a `>?N` or `>?unkN` gap line stands for.
fn gap_line(defline: &[u8]) -> Option<usize> {
    let rest = defline.strip_prefix(b"?")?;
    let rest = rest.strip_prefix(b"unk").unwrap_or(rest);
    std::str::from_utf8(rest).ok()?.trim().parse().ok()
}

/// Calls `each` on each record of `input` in order, reading one record at
/// a time; stops at the first reading error.
fn read_records(input: &mut dyn BufRead, mut each: impl FnMut(Record) -> io::Result<()>) -> io::Result<Result<(), ReadErr>> {
    let mut n = 0usize;
    let mut cur: Option<Record> = None;
    let mut buf = Vec::new();
    loop {
        buf.clear();
        if input.read_until(b'\n', &mut buf)? == 0 {
            break;
        }
        n += 1;
        let line = buf.strip_suffix(b"\n").unwrap_or(&buf);
        let line = line.strip_suffix(b"\r").unwrap_or(line);
        if let Some(d) = line.strip_prefix(b">") {
            if let (Some(k), Some(r)) = (gap_line(d), cur.as_mut()) {
                r.seq.extend(std::iter::repeat_n(b'N', k));
                r.last_line = n;
                continue;
            }
            if let Some(r) = cur.take() {
                if r.seq.is_empty() {
                    return Ok(Err(ReadErr::NoResidues(r.last_line)));
                }
                each(r)?;
            }
            cur = Some(Record { defline: d.to_vec(), seq: Vec::new(), last_line: n });
            continue;
        }
        match cur.as_mut() {
            None => {
                if line.iter().all(|c| c.is_ascii_whitespace()) || line.starts_with(b";") {
                    continue;
                }
                return Ok(Err(ReadErr::NoDefline(n)));
            }
            Some(r) => {
                r.last_line = n;
                if line.starts_with(b";") {
                    continue;
                }
                r.seq.extend(line.iter().filter_map(|&c| residue(c)));
            }
        }
    }
    if let Some(r) = cur {
        if r.seq.is_empty() {
            return Ok(Err(ReadErr::NoResidues(r.last_line)));
        }
        each(r)?;
    }
    Ok(Ok(()))
}

/// The `>` line dustmasker writes for a record.
fn header(defline: &[u8], parse_ids: bool, generated: &mut usize) -> Result<String, String> {
    let d = text(defline);
    if !parse_ids {
        return Ok(format!(">{}", defline_title(reader_title(&d))));
    }
    let d = d.trim_start_matches([' ', '\t']);
    let end = d.find([' ', '\t']).unwrap_or(d.len());
    let (tok, rest) = d.split_at(end);
    let id = if tok.is_empty() {
        *generated += 1;
        format!("lcl|{generated}")
    } else {
        fasta_id(tok)?
    };
    let title = reader_title(rest);
    Ok(format!(">{id} {}", defline_title(title)))
}

/// A `-parse_seqids` id as dustmasker prints it, for the forms blast-rs's
/// makeblastdb supports. Commas print as '_'.
fn fasta_id(tok: &str) -> Result<String, String> {
    let id = crate::db::makeblastdb::ids::parse_token(tok)?;
    Ok(id.fasta().replace(',', "_"))
}

/// Runs dustmasker with `argv` (without the program name). Returns the exit
/// status.
pub fn run(argv: &[String], stdin: &mut dyn Read, stdout: &mut dyn Write, stderr: &mut dyn Write) -> i32 {
    let usage_err = |stderr: &mut dyn Write, e: ArgErr| {
        let _ = write!(stderr, "{USAGE}========================================================================\n\n");
        if let Some(p) = &e.pre {
            let _ = writeln!(stderr, "Error: {p}");
        }
        let _ = writeln!(stderr, "Error: {}\nError:  (CArgException::{}) {}", e.msg, e.kind, e.msg);
        1
    };
    let args = match parse_args(argv) {
        Ok(a) => a,
        Err(e) => return usage_err(stderr, e),
    };
    let get = |n: &str| args.iter().find(|(k, _)| *k == n).map(|(_, v)| v.as_str());
    if get("h").is_some() {
        let _ = stdout.write_all(USAGE.as_bytes());
        return 0;
    }
    if get("help").is_some() {
        let _ = stdout.write_all(HELP.as_bytes());
        return 0;
    }
    if get("version").is_some() || get("version-full").is_some() {
        let _ = writeln!(stdout, "dustmasker: 1.0.0\n Package: blast 2.17.0 (blast_rs {})", env!("CARGO_PKG_VERSION"));
        return 0;
    }
    let refuse = |stderr: &mut dyn Write, m: &str| {
        let _ = writeln!(stderr, "Error: [dustmasker] blast-rs dustmasker {m}");
        1
    };
    if get("xmlhelp").is_some() || get("version-full-xml").is_some() || get("version-full-json").is_some() {
        return refuse(stderr, "does not support XML or JSON help or version output");
    }
    let outfmt = get("outfmt").unwrap_or("interval");
    if !OUTFMTS.contains(&outfmt) {
        let m = format!("Argument \"outfmt\". Illegal value, expected `{}':  `{outfmt}'", OUTFMTS.join("', `"));
        return usage_err(stderr, arg_err("eConstraint", m));
    }
    let int = |n: &str, d: i64| get(n).map_or(Ok(d), |v| int_arg(n, v));
    let (window, level, linker) = match (int("window", 64), int("level", 20), int("linker", 1)) {
        (Ok(w), Ok(l), Ok(k)) => (w, l, k),
        (Err(e), _, _) | (_, Err(e), _) | (_, _, Err(e)) => return usage_err(stderr, e),
    };
    // -in is opened while the arguments are read
    let mut stdin_buf;
    let mut file_in;
    let input: &mut dyn BufRead = match get("in").unwrap_or("-") {
        "-" => {
            stdin_buf = io::BufReader::with_capacity(1 << 16, stdin);
            &mut stdin_buf
        }
        p => match std::fs::File::open(p) {
            Ok(f) => {
                file_in = io::BufReader::with_capacity(1 << 16, f);
                &mut file_in
            }
            Err(_) => {
                let m = format!("Argument \"in\". File is not accessible:  `{p}'");
                let _ = write!(stderr, "{USAGE}========================================================================\n\n");
                let _ = writeln!(stderr, "Error: {m}\nError: Application's execution failed\nError:  (CArgException::eNoFile) {m}");
                return 1;
            }
        },
    };
    let mut file;
    let out: &mut dyn Write = match get("out").filter(|o| *o != "-") {
        Some(p) => match std::fs::File::create(p) {
            Ok(f) => {
                file = io::BufWriter::with_capacity(1 << 16, f);
                &mut file
            }
            Err(_) => {
                let m = format!("Argument \"out\". File is not accessible:  `{p}'");
                let _ = write!(stderr, "{USAGE}========================================================================\n\n");
                let _ = writeln!(stderr, "Error: {m}\nError: Application's execution failed\nError:  (CArgException::eNoFile) {m}");
                return 1;
            }
        },
        None => stdout,
    };
    if get("infmt").is_some_and(|f| f != "fasta") {
        return refuse(stderr, "reads FASTA input only (-infmt fasta)");
    }
    if !matches!(outfmt, "fasta" | "interval") {
        return refuse(stderr, &format!("writes -outfmt interval and fasta only, not {outfmt}"));
    }
    let (parse_ids, hard, warts) = (get("parse_seqids").is_some(), get("hard_masking").is_some(), get("warts-and-all").is_some());
    let mut generated = 0usize;
    let mut fail: Option<String> = None;
    let mut buf = Vec::new();
    let res = read_records(input, |r| {
        if fail.is_some() {
            return Ok(());
        }
        let h = match header(&r.defline, parse_ids, &mut generated) {
            Ok(h) => h,
            Err(e) => {
                fail = Some(e);
                return Ok(());
            }
        };
        let m = masks(&r.seq, level, window, linker, warts);
        buf.clear();
        buf.extend_from_slice(h.as_bytes());
        buf.push(b'\n');
        if outfmt == "fasta" {
            write_fasta_seq(&r.seq, &m, hard, &mut buf);
        } else {
            for (a, b) in &m {
                buf.extend_from_slice(format!("{a} - {b}\n").as_bytes());
            }
        }
        out.write_all(&buf)
    });
    let flushed = out.flush();
    if let Some(e) = fail {
        return refuse(stderr, &e);
    }
    match (res, flushed) {
        (Err(e), _) | (_, Err(e)) => {
            let _ = writeln!(stderr, "Error: [dustmasker] {e}");
            1
        }
        (Ok(Err(e)), _) => {
            let m = match e {
                ReadErr::NoDefline(n) => format!(
                    "(CObjReaderParseException::eNoDefline) CFastaReader: Input doesn't start with a defline or comment around line {n} (m_Pos = {n})"),
                ReadErr::NoResidues(n) => format!("(CObjReaderParseException::eNoResidues) FASTA-Reader: No residues given (m_Pos = {n})"),
            };
            let _ = writeln!(stderr, "Error: {m}\nError: (106.16) Application's execution failed {m}");
            3
        }
        (Ok(Ok(())), Ok(())) => 0,
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn titles() {
        let t = |s: &str| defline_title(reader_title(s));
        assert_eq!(t("rnd-1_family-5 ( Recon Family Size = 3 )"), "rnd-1_family-5 (Recon Family Size = 3)");
        assert_eq!(t("x  two  spaces   inside"), "x two spaces inside");
        assert_eq!(t("a\tb"), "a");
        assert_eq!(t("\tx"), "x");
        assert_eq!(t("a &amp; b"), "a & b");
        assert_eq!(t("a &lt;i&gt;"), "a <i&gt");
        assert_eq!(t("a &#65; &#x42;"), "a A &#x42");
        assert_eq!(t("a,,b"), "a, b");
        assert_eq!(t("a ;; b"), "a;; b");
        assert_eq!(t("end ,; ~"), "end");
        assert_eq!(t("end."), "end");
        assert_eq!(t("x   ,   y"), "x, y");
        assert_eq!(t("x ( ( y ) )"), "x ((y))");
        assert_eq!(t("TPA: thing"), "thing");
        assert_eq!(t(",; ~"), ",; ~");
        assert_eq!(t(". "), ".");
        assert_eq!(t("TPA: ."), "");
        assert_eq!(t("x &amp;"), "x &amp");
    }

    #[test]
    fn n_runs() {
        // leading and trailing Ns are masked; a short inner run is not
        let s = b"NNACGTACGTACGTANNACGTAGCTAGNNN";
        let m = masks(s, 20, 64, 1, true);
        assert_eq!(m.first(), Some(&(0, 1)));
        assert_eq!(m.last(), Some(&(27, 29)));
    }
}
