//! blastn's front end. Turns a command line into resolved search options
//! the way BLAST 2.17.0's CBlastnAppArgs::SetOptions does, with the same
//! errors.
//!
//! The order matters because later steps overwrite earlier ones:
//! 1. CArgs parsing and checks ([`super::args`]).
//! 2. Task defaults (CBlastOptionsFactory::CreateTask,
//!    blast_nucl_options.cpp, disc_nucl_options.cpp).
//! 3. Each argument group's ExtractAlgorithmOptions, in CBlastnAppArgs
//!    order: database, generic search, nucleotide, discontiguous
//!    megablast, filtering, gapped, HSP filtering, window size,
//!    off-diagonal range, megablast index, query options, formatting,
//!    threads.
//! 4. CBlastOptionsLocal::Validate (BLAST_ValidateOptions).
//! 5. The scoring statistics check BLAST makes when the search starts
//!    (Blast_KarlinBlkNuclGappedCalc), decided here up front.
//!
//! Error classes follow BLAST's exit codes. Arg, Input and Options exit
//! with 1, InputEngine and Engine with 3, and Other (an uncaught
//! exception, e.g. -outfmt out of range) with 255. Two classes are our
//! own and exit with 1. NoStatistics refuses reward/penalty scoring whose
//! expected score is not negative, where BLAST's behaviour varies per
//! query and can crash. NotPorted refuses options blast-rs does not
//! support.

use super::args::{self, Args};
use super::options::*;
use crate::scoring::nucl_ka;
pub use crate::query::{Range, Strand};

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Class {
    Arg,
    Input,
    InputEngine,
    Other,
    Options,
    Engine,
    NoStatistics,
    NotPorted,
}

impl Class {
    pub fn exit_code(self) -> i32 {
        match self {
            Class::InputEngine | Class::Engine => 3,
            Class::Other => 255,
            _ => 1,
        }
    }
    pub fn name(self) -> &'static str {
        match self {
            Class::Arg => "arg",
            Class::Input => "input",
            Class::InputEngine => "input-engine",
            Class::Other => "other",
            Class::Options => "options",
            Class::Engine => "engine",
            Class::NoStatistics => "no-statistics",
            Class::NotPorted => "not-ported",
        }
    }
}

#[derive(Debug)]
pub struct Refusal {
    pub class: Class,
    pub msg: String,
    /// The options as BLAST would dump them, if it got that far.
    pub options: Option<CoreOptions>,
}

#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Task {
    Megablast,
    DcMegablast,
    Blastn,
    BlastnShort,
    /// RMBlast's task: blastn with matrix scoring (reward/penalty 0/0
    /// signal a matrix), complexity adjustment and mask level.
    Rmblastn,
}

impl Task {
    pub fn name(self) -> &'static str {
        match self {
            Task::Megablast => "megablast",
            Task::DcMegablast => "dc-megablast",
            Task::Blastn => "blastn",
            Task::BlastnShort => "blastn-short",
            Task::Rmblastn => "rmblastn",
        }
    }
}

/// NCBI's blastn or RMBlast's rmblastn (CRMBlastnAppArgs), which differ in
/// default task and available options.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub enum Program {
    Blastn,
    Rmblastn,
}

/// BLAST's built-in protein matrices (BlastLoadMatrixValues). As -matrix
/// they would set protein gap costs, so blast-rs refuses them.
const PROTEIN_MATRICES: &[&str] =
    &["BLOSUM45", "BLOSUM50", "BLOSUM62", "BLOSUM62_20", "BLOSUM80", "BLOSUM90", "PAM30", "PAM70", "PAM250", "IDENTITY", "TESTMATRIX"];

#[derive(Clone, Debug, PartialEq)]
pub enum Target {
    /// -db, space-separated database names.
    Db(String),
    /// -subject FASTA and -subject_loc.
    Subject { path: String, range: Option<Range> },
}

/// -taxids, -taxidlist, -negative_taxids or -negative_taxidlist.
#[derive(Clone, Debug, PartialEq)]
pub enum TaxIds {
    /// Comma-separated -taxids value.
    Inline(String),
    /// A -taxidlist file.
    File(String),
}

#[derive(Clone, Debug, PartialEq)]
pub struct TaxArg {
    pub ids: TaxIds,
    pub negative: bool,
    /// -no_taxid_expansion
    pub exact: bool,
}

/// -gilist, -seqidlist, -negative_gilist or -negative_seqidlist.
#[derive(Clone, Debug, PartialEq)]
pub struct IdListArg {
    pub kind: crate::db::seqdb::IdListKind,
    pub negative: bool,
    pub path: String,
}

#[derive(Clone, Debug, PartialEq)]
pub struct OutFmt {
    /// 6 (tabular) or 7 (tabular with comments).
    pub kind: i32,
    /// Columns as given. Empty means `std`.
    pub columns: Vec<String>,
    pub delim: String,
}

impl OutFmt {
    /// The -outfmt text this came from, in the form `blastres view` reads.
    pub fn spec(&self) -> String {
        let mut f = self.kind.to_string();
        if !self.delim.is_empty() {
            f.push_str(&format!(" delim={}", self.delim));
        }
        for c in &self.columns {
            f.push(' ');
            f.push_str(c);
        }
        f
    }
}

/// Threads per worker process for `-procs auto`. 8 cores matches one AMD
/// CCX sharing an L3.
pub const PROCS_AUTO_THREADS: usize = 8;

/// How the default mode splits queries into parts (-part-rule).
#[derive(Clone, Copy, Debug, PartialEq, Eq, Default)]
pub enum PartRule {
    /// A small first part measures the database scan cost and hit memory,
    /// and later parts are sized from that (engine::sizing).
    #[default]
    Measure,
    /// Enough parts to occupy the threads the database units leave idle.
    Axis,
    /// The axis rule plus a query load limit of 256 kb unmasked per part.
    Load,
}

#[derive(Clone, Debug)]
pub struct Resolved {
    /// rmblastn's query reader keeps every character.
    pub program: Program,
    pub task: Task,
    pub core: CoreOptions,
    /// -query; `-` is standard input (or none, with `query_db`).
    pub query: String,
    /// -query-db with -query-entries or -query-batch: the queries are read
    /// from a BLAST database instead of -query.
    pub query_db: Option<crate::db::fetch::QuerySelection>,
    /// -out; `-` is standard output.
    pub out: String,
    pub target: Target,
    pub strand: Strand,
    pub query_loc: Option<Range>,
    pub lcase_masking: bool,
    pub parse_deflines: bool,
    /// At most one id list, by BLAST's argument exclusions.
    pub id_list: Option<IdListArg>,
    /// Taxonomy filter. Excludes the id lists.
    pub tax: Option<TaxArg>,
    /// Directory for -matrix files. None means $BLASTMAT, else the working
    /// directory. Set by the rmblastn library API.
    pub matrix_dir: Option<String>,
    /// -db_soft_mask or -db_hard_mask.
    pub db_mask: Option<crate::db::mask::DbMaskArg>,
    pub outfmt: OutFmt,
    pub num_threads: i32,
    /// Threads for blast-rs's parallel stages: -threads, else -num_threads
    /// (even with -subject, where BLAST forces 1), capped at the CPU count.
    /// Results do not depend on it.
    pub threads: usize,
    pub mt_mode: i32,
    /// Set when -searchsp is given. BLAST then sets OLD_FSC=true in its
    /// environment, which changes the effective length calculation.
    pub old_fsc: bool,
    pub clean_input: bool,
    /// -warts-and-all: reproduce BLAST's known defects.
    pub warts_and_all: bool,
    /// -perf-mode: search each query alone and whole, without query
    /// splitting, with exact per-diagonal state in the word finder. This
    /// departs from BLAST's output.
    pub perf_mode: bool,
    /// Query parts for -warts-and-all. The query file is cut into this many
    /// contiguous parts balanced by bases, each searched as stock BLAST
    /// would search a separate file. Taken from -query-parts, else the
    /// uncapped thread count, so it depends only on the options. Output
    /// depends on it. The default mode ignores it.
    pub query_parts: usize,
    /// -subject-memory in bytes, the traceback's budget for shared decoded
    /// subjects. None uses the default. Output does not depend on it.
    pub subject_memory: Option<usize>,
    /// -procs, the number of worker processes sharing `threads`. Output
    /// does not depend on it.
    pub procs: usize,
    /// -part-rule. Output does not depend on it.
    pub part_rule: PartRule,
    /// Query maskers from -mask-algo and related options.
    pub masking: crate::query::mask::MaskConfig,
    /// -mask-out, a BED file of each query's final masks.
    pub mask_out: Option<String>,
    /// Warnings BLAST prints for this command line.
    pub warnings: Vec<String>,
}

/// Options refused before anything is resolved. They change which database
/// sequences are searched, need remote services or other data sources, or
/// replace the command line.
const NOT_PORTED_EARLY: &[&str] = &[
    "remote", "entrez_query", "import_search_strategy", "export_search_strategy", "filtering_db",
];

fn refuse(class: Class, msg: impl Into<String>) -> Refusal {
    Refusal { class, msg: msg.into(), options: None }
}

/// Task defaults as CBlastOptionsFactory::CreateTask sets them.
pub fn task_defaults(task: Task) -> CoreOptions {
    // megablast (SetTraditionalMegablastDefaults)
    let mut o = CoreOptions {
        gap_x_dropoff: 25.0,
        gap_x_dropoff_final: 100.0,
        prelim_gap_ext: GREEDY,
        tback_ext: GREEDY,
        matrix: None,
        reward: 1,
        penalty: -2,
        gapped_calculation: true,
        complexity_adjusted_scoring: false,
        gap_open: 0,
        gap_extend: 0,
        matrix_lambda: 0.0,
        matrix_k: 0.0,
        matrix_alpha: 0.0,
        matrix_beta: 0.0,
        lut_type: MB_LOOKUP,
        word_size: 28,
        mb_template_length: 0,
        mb_template_type: 0,
        gap_trigger: 27.0,
        window_size: 0,
        scan_range: 0,
        x_dropoff: 0.0,
        expect_value: 10.0,
        cutoff_score: 0,
        percent_identity: 0.0,
        hitlist_size: 500,
        culling_limit: 0,
        mask_level: 101,
        per_subject_masklevel: false,
        do_sum_stats: false,
        min_diag_separation: 6,
        query_cov_hsp_perc: 0.0,
        max_hsps_per_subject: 0,
        best_hit: None,
        culling: None,
        culling_blast: false,
        subject_besthit: None,
        strand_option: 3,
        mask_at_hash: true,
        dust: Some(DUST_DEFAULT),
        wmask_struct: false,
        db_length: 0,
        searchsp_eff: 0,
    };
    match task {
        Task::Megablast => {}
        Task::DcMegablast => {
            // CDiscNucleotideOptionsHandle: MB lookup table with a template,
            // blastn scoring and DP extension, megablast hit saving
            o.mb_template_type = 0;
            o.mb_template_length = 18;
            o.word_size = 11;
            o.x_dropoff = 20.0;
            o.window_size = 40;
            o.gap_x_dropoff = 30.0;
            o.prelim_gap_ext = DYN_PROG;
            o.tback_ext = DYN_PROG;
            o.reward = 2;
            o.penalty = -3;
            o.gap_open = 5;
            o.gap_extend = 2;
        }
        Task::Blastn | Task::BlastnShort | Task::Rmblastn => {
            // SetTraditionalBlastnDefaults
            o.lut_type = NA_LOOKUP;
            o.word_size = 11;
            o.x_dropoff = 20.0;
            o.gap_x_dropoff = 30.0;
            o.prelim_gap_ext = DYN_PROG;
            o.tback_ext = DYN_PROG;
            o.reward = 2;
            o.penalty = -3;
            o.gap_open = 5;
            o.gap_extend = 2;
            o.min_diag_separation = 50;
            if task == Task::BlastnShort {
                o.reward = 1;
                o.penalty = -3;
                o.expect_value = 1000.0;
                o.word_size = 7;
                // ClearFilterOptions (it also allocates an empty
                // window-masker struct)
                o.dust = None;
                o.mask_at_hash = false;
                o.wmask_struct = true;
            }
            if task == Task::Rmblastn {
                o.reward = 0;
                o.penalty = 0;
            }
        }
    }
    o
}

/// `ParseSequenceRange` (`blast_input_aux.cpp`).
fn parse_range(s: &str, prefix: &str) -> Result<Range, Refusal> {
    let err = |what: &str| refuse(Class::InputEngine, format!("{prefix} ({what})"));
    let tokens: Vec<&str> = s.split('-').collect();
    if tokens.len() != 2 || tokens[0].is_empty() || tokens[1].is_empty() {
        return Err(err("Format: start-stop"));
    }
    let num = |t: &str| {
        args::parse_decimal(t).filter(|v| i32::try_from(*v).is_ok()).ok_or_else(|| {
            refuse(Class::Other, format!("Cannot convert string '{t}' to int"))
        })
    };
    let (from, to) = (num(tokens[0])?, num(tokens[1])?);
    if from <= 0 || to <= 0 {
        return Err(err("range elements cannot be less than or equal to 0"));
    }
    if from == to {
        return Err(err("range cannot be empty"));
    }
    if from > to {
        return Err(err("start cannot be larger than stop"));
    }
    Ok(Range { from: from as u32 - 1, to: to as u32 - 1 })
}

/// `-dust`: "yes", "no" or "level window linker".
fn parse_dust(v: &str) -> Result<Option<Dust>, Refusal> {
    match v {
        "no" => Ok(None),
        "yes" => Ok(Some(DUST_DEFAULT)),
        _ => {
            let t: Vec<&str> = v.split(' ').collect();
            if t.len() != 3 {
                return Err(refuse(Class::Input, "Invalid number of arguments to filtering option"));
            }
            let n = |s: &str| {
                args::parse_decimal(s)
                    .and_then(|x| i32::try_from(x).ok())
                    .ok_or_else(|| refuse(Class::Input, "Invalid input for filtering parameters"))
            };
            Ok(Some(Dust { level: n(t[0])?, window: n(t[1])?, linker: n(t[2])? }))
        }
    }
}

/// `-outfmt bb`, blast-rs's tabular preset that carries the alignment.
pub const BB_PRESET: &str = "bb";
/// Columns of `-outfmt bb`. `std` comes first so any outfmt 6 reader can
/// read it.
pub const BB_COLUMNS: &str = "std qlen slen score btop";

/// `CFormattingArgs::ParseFormattingString`, for blastn.
fn parse_outfmt(v: &str) -> Result<(i32, String, String), Refusal> {
    let v = v.trim_matches(|c: char| c.is_ascii_whitespace());
    let (choice, spec) = match v.split_once(' ') {
        Some((c, s)) => (c, s.to_string()),
        None => (v, String::new()),
    };
    // The bb preset: `std`, then the columns CIGAR, SAM, PAF, qseq/sseq
    // and the pairwise view are rebuilt from. More columns may follow.
    let (choice, spec) = if choice == BB_PRESET {
        ("6", format!("{BB_COLUMNS} {spec}").trim_end().to_string())
    } else {
        (choice, spec)
    };
    let mut spec = spec;
    let mut delim = String::new();
    if spec.starts_with("delim") {
        let first = spec.split(' ').next().unwrap_or("").to_string();
        match first.split_once('=') {
            Some((_, d)) => {
                delim = d.to_string();
                // NStr::Replace replaces every occurrence
                spec = spec.replace(&first, "").trim().to_string();
            }
            None => {
                return Err(refuse(
                    Class::Input,
                    "Delimiter format is invalid. Valid format is delim=<delimiter value>",
                ));
            }
        }
    }
    let val = args::parse_decimal(choice)
        .and_then(|x| i32::try_from(x).ok())
        .ok_or_else(|| refuse(Class::Input, format!("'{choice}' is not a valid output format")))?;
    // EOutputFormat (blast_args.hpp): 0 pairwise .. 21 FASTA, eEndValue 22
    if !(0..22).contains(&val) {
        return Err(refuse(Class::Other, "Formatting choice is out of range"));
    }
    match val {
        19 => return Err(refuse(Class::Input, "AIRR rearrangement format is only applicable to igblastn")),
        21 => return Err(refuse(Class::Input, "FASTA output format is only applicable to magicblast")),
        _ => {}
    }
    // tabular (6, 7), CSV (10, 20 with header) and SAM (17) keep a spec
    if !matches!(val, 6 | 7 | 10 | 17 | 20) {
        spec.clear();
    }
    if delim.is_empty() {
        match val {
            6 | 7 => delim = "\t".into(),
            10 | 20 => delim = ",".into(),
            _ => {}
        }
    }
    // s_ValidateCustomDelim refuses a delimiter that a multi-value column
    // uses itself. Like BLAST, this tests substrings of the spec.
    let sp = spec.trim_matches(|c: char| c.is_ascii_whitespace());
    if !sp.is_empty() {
        let clash = match delim.as_str() {
            ";" => ["sallseqid", "staxids", "sscinames", "scomnames", "sblastnames", "sskingdoms"]
                .into_iter()
                .find(|f| sp.contains(f)),
            "/" => Some("frames").filter(|f| sp.contains(f)),
            "<>" => Some("salltitles").filter(|f| sp.contains(f)),
            _ => None,
        };
        if let Some(f) = clash {
            return Err(refuse(
                Class::Input,
                format!("Your custom record separator ({delim}) is also used by the format specifier ({f}) to separate multiple \
                         entries. Please use a different record separator (delim keyword)."),
            ));
        }
    }
    Ok((val, spec, delim))
}

/// The gapped statistics BLAST looks up when the search starts
/// (`s_GetNuclValuesArray`, `Blast_KarlinBlkNuclGappedCalc`).
pub fn check_gapped_scoring(reward: i32, penalty: i32, gap_open: i32, gap_extend: i32) -> Result<(), String> {
    let divisor = gcd(reward, penalty);
    let (r, p) = if divisor != 1 && divisor != 0 { (reward / divisor, penalty / divisor) } else { (reward, penalty) };
    let Some(pair) = nucl_ka::PAIRS.iter().find(|e| e.reward == r && -e.penalty == p) else {
        return Err(format!("Substitution scores {r} and {p} are not supported"));
    };
    let d = if divisor == 0 { 1 } else { divisor } as f64;
    let linear = pair.rows[0][0] == 0.0 && pair.rows[0][1] == 0.0;
    let normal = if linear { &pair.rows[1..] } else { pair.rows };
    if gap_open == 0 && gap_extend == 0 && linear {
        return Ok(());
    }
    if normal.iter().any(|row| row[0] * d == gap_open as f64 && row[1] * d == gap_extend as f64) {
        return Ok(());
    }
    if gap_open >= pair.gap_open_max * d as i32 && gap_extend >= pair.gap_extend_max * d as i32 {
        return Ok(());
    }
    let mut msg = format!(
        "Gap existence and extension values {gap_open} and {gap_extend} are not supported for substitution scores \
         {reward} and {penalty}"
    );
    for row in normal {
        msg.push_str(&format!("\n{} and {} are supported existence and extension values", row[0] * d, row[1] * d));
    }
    Err(msg)
}

use crate::seq::cmath::gcd;

/// `BLAST_ValidateOptions` for blastn, plus `CBlastOptionsLocal::Validate`.
fn validate(o: &CoreOptions) -> Result<(), String> {
    // BlastScoringOptionsValidate
    if !(o.penalty == 0 && o.reward == 0) && o.penalty >= 0 {
        return Err("BLASTN penalty must be negative".into());
    }
    if o.gapped_calculation && o.gap_open > 0 && o.gap_extend == 0 {
        return Err("BLASTN gap extension penalty cannot be 0".into());
    }
    // LookupTableOptionsValidate
    if o.word_size <= 0 {
        return Err("Word-size must be greater than zero".into());
    }
    if o.word_size < 4 {
        return Err("Word-size must be 4 or greater for nucleotide comparison".into());
    }
    if o.word_size > 100 {
        return Err("Word-size must be less than or equal to 100".into());
    }
    if o.mb_template_length > 0 {
        if o.word_size != 11 && o.word_size != 12 {
            return Err("Invalid discontiguous template parameters: word size must be either 11 or 12".into());
        }
        if ![16, 18, 21].contains(&o.mb_template_length) {
            return Err("Invalid discontiguous template parameters: template length must be 16, 18, or 21".into());
        }
        if o.mb_template_type > 2 {
            return Err("Invalid discontiguous template parameters: template type must be 0, 1, or 2".into());
        }
        if o.lut_type != MB_LOOKUP {
            return Err("Invalid lookup table type for discontiguous Mega BLAST".into());
        }
    }
    // BlastInitialWordOptionsValidate
    if o.scan_range != 0 && o.window_size == 0 {
        return Err("off_diagonal_range is only useful in 2-hit algorithm".into());
    }
    // BlastHitSavingOptionsValidate
    if o.hitlist_size < 1 {
        return Err("No hits are being saved".into());
    }
    if o.expect_value <= 0.0 && o.cutoff_score <= 0 {
        return Err("expect value or cutoff score must be greater than zero".into());
    }
    // s_BlastExtensionScoringOptionsValidate
    if o.gap_open == 0 && o.gap_extend == 0 && o.prelim_gap_ext != GREEDY && o.tback_ext != GREEDY {
        return Err("Greedy extension must be used if gap existence and extension options are zero".into());
    }
    Ok(())
}

/// Resolves a blastn command line, without the program name.
pub fn resolve<S: AsRef<str>>(argv: &[S]) -> Result<Resolved, Refusal> {
    resolve_program(Program::Blastn, argv)
}

/// Resolves a command line of `program`, without the program name.
pub fn resolve_program<S: AsRef<str>>(program: Program, argv: &[S]) -> Result<Resolved, Refusal> {
    let table = match program {
        Program::Blastn => args::OPTIONS,
        Program::Rmblastn => args::rmblastn_options(),
    };
    let a: Args = args::parse_with(table, argv).map_err(|e| refuse(Class::Arg, e.0))?;
    if let Some(n) = NOT_PORTED_EARLY.iter().find(|n| a.given(n)) {
        return Err(refuse(Class::NotPorted, format!("-{n} is not supported by blast-rs")));
    }
    // With -use_index true, BLAST warns and searches normally if the
    // database has no megablast index, and would use the index if it had
    // one (not ported). -index_name alone changes nothing.
    if a.boolean("use_index") == Some(true) && a.given("use_index") {
        let base = a.get("index_name").or(a.get("db")).unwrap_or("");
        let has_index = std::path::Path::new(&format!("{}.00.idx", base.trim())).exists()
            || std::path::Path::new(&format!("{}.shd", base.trim())).exists();
        if has_index {
            return Err(refuse(Class::NotPorted, "-use_index true with a megablast database index is not supported by blast-rs"));
        }
    }
    let mut warnings = Vec::new();
    let task = match a.get("task").unwrap() {
        "megablast" => Task::Megablast,
        "dc-megablast" => Task::DcMegablast,
        "blastn" => Task::Blastn,
        "blastn-short" => Task::BlastnShort,
        "rmblastn" => Task::Rmblastn,
        _ => return Err(refuse(Class::NotPorted, "-task vecscreen is not supported by blast-rs")),
    };
    // Scoring matrices come from RMBlast. blastn has no -matrix, and
    // RMBlast's other tasks would run a reward/penalty and matrix hybrid.
    // So the matrix options, and -complexity_adjust which needs the
    // matrix's FREQS, are allowed only with task rmblastn.
    if task != Task::Rmblastn {
        let given: Vec<&str> = ["matrix", "matrix_lambda", "matrix_k", "matrix_alpha", "matrix_beta", "complexity_adjust"]
            .into_iter()
            .filter(|n| a.given(n))
            .collect();
        if let Some(n) = given.first() {
            return Err(refuse(
                Class::Input,
                format!("-{n} requires -task rmblastn (scoring matrices are RMBlast's; blastn scores with -reward/-penalty)"),
            ));
        }
    }
    let mut o = task_defaults(task);
    // RMBlast's matrix options get their rmblastn defaults in the rmblastn
    // program and with -task rmblastn in blastn, and no defaults otherwise.
    let rm = program == Program::Rmblastn || task == Task::Rmblastn;
    let rm_default = |n: &str| match n {
        "matrix" => Some(""),
        "mask_level" => Some("-1"),
        "mask_level_algo" => Some("cross_subject"),
        _ => None,
    };
    let rmv = |n: &str| a.get(n).or(if rm { rm_default(n) } else { None }).map(str::to_string);

    // CBlastDatabaseArgs
    let target = if let Some(db) = a.get("db") {
        Target::Db(db.trim().to_string())
    } else if let Some(s) = a.get("subject") {
        let range = match a.get("subject_loc") {
            Some(l) => Some(parse_range(l, "Invalid specification of subject location")?),
            None => None,
        };
        Target::Subject { path: s.to_string(), range }
    } else {
        return Err(refuse(Class::Input, "Either a BLAST database or subject sequence(s) must be specified"));
    };
    if let Some(d) = a.int8("dbsize") {
        o.db_length = d;
    }

    // CGenericSearchArgs. With -matrix, missing gap costs come from the
    // matrix's preferred row in BLAST's built-in table
    // (BLAST_GetProteinGapExistenceExtendParams). RMBlast's matrices have
    // one row and the lookup starts at row 1, so they get 0/0.
    if let Some(e) = a.real("evalue") {
        o.expect_value = e;
    }
    let matrix = rmv("matrix");
    if let Some(m) = &matrix {
        if PROTEIN_MATRICES.iter().any(|p| p.eq_ignore_ascii_case(m)) {
            return Err(refuse(Class::NotPorted, format!("-matrix {m}: protein matrices are not supported by blast-rs")));
        }
    }
    match a.int("gapopen") {
        Some(g) => o.gap_open = g,
        None if matrix.is_some() => o.gap_open = 0,
        None => {}
    }
    match a.int("gapextend") {
        Some(g) => o.gap_extend = g,
        None if matrix.is_some() => o.gap_extend = 0,
        None => {}
    }
    if let Some(x) = a.real("xdrop_ungap") {
        o.x_dropoff = x;
    }
    if let Some(x) = a.real("xdrop_gap") {
        o.gap_x_dropoff = x;
    }
    if let Some(x) = a.real("xdrop_gap_final") {
        o.gap_x_dropoff_final = x;
    }
    if let Some(w) = a.int("word_size") {
        o.word_size = w;
    }
    let old_fsc = a.given("searchsp");
    if let Some(s) = a.int8("searchsp") {
        o.searchsp_eff = s;
    }
    if let Some(p) = a.real("perc_identity") {
        o.percent_identity = p;
    }
    if let Some(p) = a.real("qcov_hsp_perc") {
        o.query_cov_hsp_perc = p;
    }
    if let Some(m) = a.int("max_hsps") {
        o.max_hsps_per_subject = m;
    }
    if let Some(b) = a.boolean("sum_stats") {
        o.do_sum_stats = b;
    }

    // CNuclArgs
    if let Some(p) = a.int("penalty") {
        o.penalty = p;
    }
    if let Some(r) = a.int("reward") {
        o.reward = r;
    }
    if a.flag("no_greedy") {
        o.prelim_gap_ext = DYN_PROG;
        o.tback_ext = DYN_PROG;
    }

    // CDiscontiguousMegablastArgs
    if let Some(c) = a.int("min_raw_gapped_score") {
        o.cutoff_score = c;
    }
    if let Some(t) = a.get("template_type") {
        o.mb_template_type = match t {
            "coding" => 0,
            "optimal" => 1,
            _ => 2,
        };
    }
    if let Some(l) = a.int("template_length") {
        o.mb_template_length = l;
    }

    // CFilteringArgs
    o.mask_at_hash = a.boolean("soft_masking").unwrap();
    if let Some(d) = a.get("dust") {
        o.dust = parse_dust(d)?;
    }
    let winmask = window_masker(&a)?;

    // CRMBlastNArg (RMBlast)
    if let Some(m) = matrix {
        o.matrix = Some(m);
    }
    o.complexity_adjusted_scoring = a.flag("complexity_adjust");
    if let Some(m) = rmv("mask_level") {
        o.mask_level = args::parse_int(&m).unwrap() as i32;
    }
    if let Some(al) = rmv("mask_level_algo") {
        o.per_subject_masklevel = al == "per_subject";
    }
    if let (Some(l), Some(k), Some(al)) = (a.real("matrix_lambda"), a.real("matrix_k"), a.real("matrix_alpha")) {
        o.matrix_lambda = l;
        o.matrix_k = k;
        o.matrix_alpha = al;
        if let Some(b) = a.real("matrix_beta") {
            o.matrix_beta = b;
        }
    }
    // rmblastn falls back to -xdrop_ungap as the cutoff and reads that
    // real argument as an integer, which CArgs refuses. Reproduced for the
    // rmblastn program only, not for blastn mode.
    if program == Program::Rmblastn && !a.given("min_raw_gapped_score") && a.given("xdrop_ungap") {
        return Err(refuse(Class::Arg, "Argument \"xdrop_ungap\". Attempt to cast to a wrong (Integer) type"));
    }

    // CGappedArgs
    o.gapped_calculation = !a.flag("ungapped");

    // CHspFilteringArgs
    if let Some(c) = a.int("culling_limit").filter(|&c| c > 0) {
        o.culling = Some(c);
        o.culling_limit = c;
    }
    // -culling-algo blast selects BLAST's culling without the other
    // -warts-and-all behaviour.
    o.culling_blast = a.flag("warts-and-all");
    if let Some(v) = a.get("culling-algo") {
        if o.culling.is_none() {
            return Err(refuse(Class::Input, "-culling-algo needs -culling_limit"));
        }
        o.culling_blast = match v {
            "blast" => true,
            "exact" if a.flag("warts-and-all") => {
                return Err(refuse(Class::Input, "-culling-algo exact contradicts -warts-and-all (stock BLAST culls with its tree)"));
            }
            "exact" => false,
            _ => return Err(refuse(Class::Input, &format!("-culling-algo: expected exact or blast, got {v:?}"))),
        };
    }
    if let Some(v) = a.real("best_hit_overhang") {
        let b = o.best_hit.get_or_insert(BestHit { overhang: v, score_edge: BEST_HIT_SCORE_EDGE_DEFAULT });
        b.overhang = v;
    }
    if let Some(v) = a.real("best_hit_score_edge") {
        let b = o.best_hit.get_or_insert(BestHit { overhang: BEST_HIT_OVERHANG_DEFAULT, score_edge: v });
        b.score_edge = v;
    }
    if a.flag("subject_besthit") {
        // DEFAULT_SUBJECT_BESTHIT_NUCL_MAX_RANGE_DIFF
        o.subject_besthit = Some(3);
    }

    // CWindowSizeArg, COffDiagonalRangeArg
    if let Some(w) = a.int("window_size") {
        o.window_size = w;
    }
    if a.exists("off_diagonal_range") {
        o.scan_range = a.int("off_diagonal_range").unwrap();
    }

    // CQueryOptionsArgs
    let strand = match a.get("strand").unwrap() {
        "plus" => Strand::Plus,
        "minus" => Strand::Minus,
        _ => Strand::Both,
    };
    let query_loc = match a.get("query_loc") {
        Some(l) => Some(parse_range(l, "Invalid specification of query location")?),
        None => None,
    };

    // CFormattingArgs
    let (fmt, spec, delim) = parse_outfmt(a.get("outfmt").unwrap())?;
    if fmt == 17 && program == Program::Rmblastn {
        return Err(refuse(Class::Input, "SAM format is only applicable to blastn"));
    }
    let mut hitlist = o.hitlist_size;
    if fmt <= 4 {
        let mut nd = 500;
        let mut na = 250;
        if let Some(v) = a.int("num_descriptions") {
            nd = v;
        }
        if let Some(v) = a.int("num_alignments") {
            na = v;
        }
        if let Some(v) = a.int("max_target_seqs") {
            nd = v;
            na = v;
            hitlist = v;
        }
        if a.given("num_descriptions") || a.given("num_alignments") {
            hitlist = nd.max(na);
        }
    } else {
        if a.given("num_descriptions") {
            warnings.push(
                "The parameter -num_descriptions is ignored for output formats > 4 . Use -max_target_seqs to \
                 control output"
                    .into(),
            );
        }
        if a.given("line_length") {
            warnings.push("The parameter -line_length is not applicable for output formats > 4 .".into());
        }
        if let Some(v) = a.int("max_target_seqs") {
            hitlist = v;
        } else if let Some(v) = a.int("num_alignments") {
            hitlist = v;
        }
        if a.given("sorthits") {
            warnings.push("The parameter -sorthits is ignored for output formats > 4.".into());
        }
    }
    if hitlist < 5 {
        warnings.push("Examining 5 or more matches is recommended".into());
    }
    o.hitlist_size = hitlist;
    if a.given("sorthsps") && fmt != 0 {
        warnings.push("The parameter -sorthsps is ignored for output formats != 0.".into());
    }

    // CMTArgs
    let cpus = std::thread::available_parallelism().map(|n| n.get() as i32).unwrap_or(1);
    let mut num_threads = a.int("num_threads").unwrap();
    // blast-rs's thread count: -threads, else -num_threads (even with
    // -subject, where BLAST forces 1), capped at the CPU count.
    // BLAST_RS_THREADS overrides it for tests when -threads is not given.
    let threads = (a
        .int("threads")
        .or_else(|| std::env::var("BLAST_RS_THREADS").ok().and_then(|v| v.parse().ok()))
        .unwrap_or_else(|| a.int("num_threads").unwrap())
        .min(std::thread::available_parallelism().map_or(1, |n| n.get()) as i32))
    .max(1) as usize;
    // Query parts for -warts-and-all: -query-parts, else the thread count
    // as given. Uncapped and ignoring BLAST_RS_THREADS, so it depends on
    // the options alone.
    if a.given("query-parts") && !a.flag("warts-and-all") {
        return Err(refuse(Class::Input,
                          "-query-parts applies to -warts-and-all only (the default mode's output never depends on parts)"));
    }
    if a.given("part-rule") && a.flag("warts-and-all") && !a.flag("perf-mode") {
        return Err(refuse(Class::Input, "-part-rule applies to the default mode only (-warts-and-all cuts -query-parts parts)"));
    }
    let query_parts = a
        .int("query-parts")
        .or_else(|| a.int("threads"))
        .unwrap_or_else(|| a.int("num_threads").unwrap())
        .max(1) as usize;
    let query_db = match a.get("query-db") {
        None => None,
        Some(_) if !a.given("query-entries") && !a.given("query-batch") => {
            return Err(refuse(Class::Arg, "-query-db needs -query-entries (ids) or -query-batch (a file of them)"));
        }
        Some(db) => Some(crate::db::fetch::QuerySelection {
            db: db.to_string(),
            entries: a.get("query-entries").map(String::from),
            batch: a.get("query-batch").map(String::from),
        }),
    };
    // -procs: worker processes sharing the threads. `auto` gives one per 8
    // threads. Never more processes than threads.
    let procs = match a.get("procs") {
        None => 1,
        Some("auto") => threads.div_ceil(PROCS_AUTO_THREADS),
        Some(v) => match v.parse::<usize>() {
            Ok(k) if k >= 1 => k,
            _ => return Err(refuse(Class::Arg, format!("Argument \"procs\". Illegal value, expected a process count or auto: `{v}'"))),
        },
    }
    .clamp(1, threads);
    let mut mt_mode = a.int("mt_mode").unwrap();
    if a.given("num_threads") {
        if num_threads > cpus {
            num_threads = cpus;
            warnings.push(format!("Number of threads was reduced to {cpus} to match the number of available CPUs"));
        }
        if matches!(target, Target::Subject { .. }) && num_threads != 1 {
            num_threads = 1;
            let mut opt = "num_threads".to_string();
            if mt_mode == 1 {
                mt_mode = 2;
                opt.push_str(" and mt_mode");
            }
            warnings.push(format!("'{opt}' is currently ignored when 'subject' is specified."));
        }
    }

    // CBlastOptionsLocal::Validate
    if let Err(msg) = validate(&o) {
        return Err(Refusal { class: Class::Options, msg, options: Some(o) });
    }

    // Refuse reward/penalty scoring without valid statistics. A non-empty
    // -matrix is checked elsewhere.
    let matrix_scoring = o.matrix.as_deref().is_some_and(|m| !m.is_empty());
    if !matrix_scoring && (o.reward <= 0 || o.reward + 3 * o.penalty >= 0) {
        let msg = format!(
            "-reward {} -penalty {}: the expected score per aligned pair is not negative, so no Karlin-Altschul \
             statistics exist for this scoring (BLAST 2.17 handles this per query and can crash)",
            o.reward, o.penalty
        );
        return Err(Refusal { class: Class::NoStatistics, msg, options: Some(o) });
    }
    // The gapped statistics table BLAST looks up at search start.
    if !matrix_scoring && o.gapped_calculation {
        if let Err(msg) = check_gapped_scoring(o.reward, o.penalty, o.gap_open, o.gap_extend) {
            return Err(Refusal { class: Class::Engine, msg, options: Some(o) });
        }
    }

    // Departure from BLAST: without -outfmt the output is tabular (-outfmt
    // 6) rather than the pairwise report. The hit list size still follows
    // BLAST's default format.
    let kind = if a.given("outfmt") { fmt } else { 6 };

    // Accepted by BLAST but not supported here.
    let late = if kind == 0 {
        // The pairwise report is rendered from the result database after
        // the search.
        Some("-outfmt 0 (the pairwise report) is written by blastres, not during the search: search with the \
              default output (its result database is kept, <out>.parquet or -store FILE), then run \
              `blastres view <store> -outfmt 0`".to_string())
    } else if !matches!(kind, 6 | 7 | 10 | 20) {
        Some(format!("-outfmt {fmt} is not supported by blast-rs (only 6, 7, 10 and 20)"))
    } else if program == Program::Blastn && (a.given("mask_level") || a.given("mask_level_algo")) {
        // RMBlast's options are not yet wired into the engine for the
        // blastn program.
        Some("-mask_level is not implemented in the blastn program yet".into())
    } else if program == Program::Blastn && a.flag("complexity_adjust") {
        Some("-complexity_adjust is not implemented in the blastn program yet".into())
    } else {
        None
    };
    if let Some(msg) = late {
        return Err(Refusal { class: Class::NotPorted, msg, options: Some(o) });
    }

    let mut masking = mask_config(&a, &o, winmask.is_some()).map_err(|m| refuse(Class::Input, &m))?;
    masking.winmask = winmask;

    Ok(Resolved {
        program,
        task,
        core: o,
        query: a.get("query").unwrap().to_string(),
        query_db,
        out: a.get("out").unwrap().to_string(),
        target,
        strand,
        query_loc,
        lcase_masking: a.flag("lcase_masking"),
        parse_deflines: a.flag("parse_deflines"),
        id_list: [("gilist", crate::db::seqdb::IdListKind::Gi, false), ("seqidlist", crate::db::seqdb::IdListKind::Seqid, false),
                  ("negative_gilist", crate::db::seqdb::IdListKind::Gi, true),
                  ("negative_seqidlist", crate::db::seqdb::IdListKind::Seqid, true)]
            .into_iter()
            .find_map(|(n, kind, negative)| a.get(n).map(|p| IdListArg { kind, negative, path: p.to_string() })),
        matrix_dir: None,
        tax: [("taxids", false, false), ("taxidlist", false, true), ("negative_taxids", true, false),
              ("negative_taxidlist", true, true)]
            .into_iter()
            .find_map(|(n, negative, file)| {
                a.get(n).map(|v| TaxArg {
                    ids: if file { TaxIds::File(v.to_string()) } else { TaxIds::Inline(v.to_string()) },
                    negative,
                    exact: a.flag("no_taxid_expansion"),
                })
            }),
        db_mask: [("db_soft_mask", false), ("db_hard_mask", true)]
            .into_iter()
            .find_map(|(n, hard)| a.get(n).map(|x| crate::db::mask::DbMaskArg { algo: x.to_string(), hard })),
        outfmt: OutFmt {
            kind,
            columns: spec.split(' ').filter(|c| !c.is_empty()).map(String::from).collect(),
            delim,
        },
        num_threads,
        threads,
        mt_mode,
        old_fsc,
        clean_input: a.flag("clean-input"),
        warts_and_all: a.flag("warts-and-all"),
        perf_mode: a.flag("perf-mode"),
        query_parts,
        subject_memory: a.real("subject-memory").map(|gb| (gb * (1u64 << 30) as f64) as usize),
        procs,
        part_rule: match a.get("part-rule") {
            Some("axis") => PartRule::Axis,
            Some("load") => PartRule::Load,
            _ => PartRule::Measure,
        },
        masking,
        mask_out: a.get("mask-out").map(String::from),
        warnings,
    })
}

/// -window_masker_db or -window_masker_taxid (CFilteringArgs, after
/// -dust). Loads the counts file. Unlike BLAST, ascii and oascii counts
/// files are accepted (BLAST's WindowMasker can read them but the front end
/// refuses them), and an unreadable file is an input error rather than an
/// uncaught exception.
fn window_masker(a: &args::Args) -> Result<Option<std::sync::Arc<crate::query::mask::winmask::WindowMasker>>, Refusal> {
    use crate::query::mask::winmask;
    let n = ["filtering_db", "window_masker_taxid", "window_masker_db"].iter().filter(|x| a.given(x)).count();
    if n > 1 {
        return Err(refuse(
            Class::Input,
            "Please specify at most one of filtering_db, window_masker_taxid, or window_masker_db.",
        ));
    }
    let path = if let Some(t) = a.int8("window_masker_taxid") {
        match winmask::taxid_to_db(t) {
            Some(p) => p,
            None => return Err(refuse(Class::Input, format!("no WindowMasker counts file for taxid {t} (looked for <WINDOW_MASKER_PATH>/{t}/wmasker.obinary)"))),
        }
    } else if let Some(p) = a.get("window_masker_db") {
        std::path::PathBuf::from(p)
    } else {
        return Ok(None);
    };
    let wm = winmask::WindowMasker::load(&path).map_err(|e| refuse(Class::Input, format!("{}: {e}", path.display())))?;
    Ok(Some(std::sync::Arc::new(wm)))
}

/// Builds the masker configuration from -mask-algo (default `dust`) and
/// the masker options.
/// - `dust` uses -dust's parameters. It is dropped when DUST is off
///   (-dust no, or blastn-short's default) unless -mask-algo lists it.
///   Listing it together with -dust no is a conflict.
/// - `sdust` takes level and window from a numeric -dust, else 20 64.
/// - Each algorithm's own options require it to be listed.
/// - -mask-combine union|all|min:N counts the final list, including an
///   implied windowmasker and excluding a dropped dust. N above the list
///   length is an error. Voting is also an error with -warts-and-all,
///   whose WindowMasker handling discards the other maskers.
fn mask_config(a: &args::Args, o: &CoreOptions, has_winmask: bool) -> Result<crate::query::mask::MaskConfig, String> {
    use crate::query::mask::{self, dust, Algo};
    let mut c = mask::MaskConfig::default();
    let listed = a.given("mask-algo");
    c.algos = mask::parse_algos(a.get("mask-algo").unwrap_or("dust"))?;
    c.warts_and_all = a.flag("warts-and-all");
    // A counts file implies windowmasker, and listing windowmasker needs one.
    if has_winmask && !c.algos.contains(&Algo::WindowMasker) {
        c.algos.push(Algo::WindowMasker);
    }
    if !has_winmask && c.algos.contains(&Algo::WindowMasker) {
        return Err("-mask-algo windowmasker needs -window_masker_db or -window_masker_taxid".into());
    }
    let has = |c: &mask::MaskConfig, x: Algo| c.algos.contains(&x);
    let d = match o.dust {
        Some(d) => Some(d),
        None if listed && has(&c, Algo::Dust) => {
            if a.get("dust") == Some("no") {
                return Err("-mask-algo lists dust but -dust is no".into());
            }
            Some(DUST_DEFAULT)
        }
        None => None,
    };
    let u = |x: i32| u32::try_from(x).unwrap_or(0);
    let merge = if a.flag("warts-and-all") { dust::DustMerge::BackOnly } else { dust::DustMerge::Union };
    match d {
        Some(d) => c.dust = dust::NcbiDust::new(u(d.level), u(d.window), u(d.linker), merge),
        None => c.algos.retain(|&x| x != Algo::Dust),
    }
    if let Some(d) = o.dust.filter(|_| a.get("dust").is_some_and(|v| v != "yes")) {
        // SDUST needs level >= 2 and window >= 8 (sdust.c needs W > 3).
        // BLAST's silent clamping of DUST parameters does not apply.
        if d.level < 2 || d.window < 8 {
            if has(&c, Algo::Sdust) {
                return Err(format!("sdust needs level >= 2 and window >= 8 (got {} {})", d.level, d.window));
            }
        } else {
            c.sdust = dust::SDust::new(d.level as u32, d.window as u32);
        }
    }
    let need = |opt: &str, x: Algo| -> Result<(), String> {
        if a.given(opt) && !c.algos.contains(&x) {
            return Err(format!("-{opt} needs `{}` in -mask-algo", x.name()));
        }
        Ok(())
    };
    need("longdust", Algo::Longdust)?;
    if let Some(v) = a.get("longdust") {
        let t: Vec<&str> = v.split_ascii_whitespace().collect();
        let bad = || format!("-longdust takes \"kmer window threshold\", got \"{v}\"");
        if t.len() != 3 {
            return Err(bad());
        }
        c.longdust.kmer = t[0].parse().map_err(|_| bad())?;
        c.longdust.window = t[1].parse().map_err(|_| bad())?;
        c.longdust.threshold = t[2].parse().map_err(|_| bad())?;
    }
    c.longdust.validate()?;
    for (opt, x) in [("tantan-period", Algo::Tantan), ("tantan-r", Algo::Tantan), ("tantan-min-prob", Algo::Tantan)] {
        need(opt, x)?;
    }
    if let Some(v) = a.int("tantan-period") {
        c.tantan.max_period = v;
    }
    if let Some(v) = a.real("tantan-r") {
        c.tantan.repeat_prob = v;
    }
    if let Some(v) = a.real("tantan-min-prob") {
        c.tantan.min_mask_prob = v;
    }
    c.tantan.validate()?;
    for opt in ["ultra-period", "ultra-indel", "ultra-min-score", "ultra-window"] {
        need(opt, Algo::Ultra)?;
    }
    if let Some(v) = a.int("ultra-period") {
        c.ultra.max_period = v as u32;
    }
    if let Some(v) = a.int("ultra-indel") {
        c.ultra.max_indel = v as u32;
    }
    if let Some(v) = a.real("ultra-min-score") {
        c.ultra.min_score = v as f32;
    }
    if let Some(v) = a.int8("ultra-window") {
        c.ultra.window = v;
    }
    c.ultra.validate()?;
    if let Some(v) = a.get("mask-combine") {
        c.min_votes = mask::Combine::parse(v)?.min_votes(c.algos.len())?;
        if c.min_votes > 1 && c.warts_and_all && has(&c, Algo::WindowMasker) {
            return Err(format!(
                "-mask-combine {v} conflicts with -warts-and-all's WindowMasker replacement (WindowMasker's masks alone)"
            ));
        }
    }
    if has(&c, Algo::Tantan) && !mask::tantan::AVAILABLE {
        return Err("-mask-algo tantan: this blast-rs was built without the `tantan` feature (GPL-3)".into());
    }
    if has(&c, Algo::Ultra) && !mask::ultra::AVAILABLE {
        return Err("-mask-algo ultra: this blast-rs was built without the `ultra` feature".into());
    }
    Ok(c)
}

/// Reads the run's query records, with RMBlast's reader for rmblastn and
/// blastn's otherwise.
pub fn read_for(r: &Resolved) -> Result<Vec<crate::query::layer::QueryRecord>, String> {
    if let Some(sel) = &r.query_db {
        // re-read for rendering: the search already reported skipped ids
        let text = sel.read()?.0;
        return match r.program {
            Program::Rmblastn => Ok(crate::query::layer::read_bytes_rmblast(&text, r.query_loc)),
            Program::Blastn => Ok(crate::query::layer::read_bytes(&text, r.query_loc)?.0),
        };
    }
    if r.program == Program::Rmblastn {
        let raw = if r.query == "-" {
            use std::io::Read;
            let mut b = Vec::new();
            std::io::stdin().read_to_end(&mut b).map_err(|e| e.to_string())?;
            b
        } else {
            std::fs::read(&r.query).map_err(|e| format!("{}: {e}", r.query))?
        };
        return Ok(crate::query::layer::read_bytes_rmblast(&raw, r.query_loc));
    }
    Ok(crate::query::layer::read(&r.query, r.query_loc)?.0)
}

impl crate::query::layer::LayerOptions {
    pub fn from_resolved(r: &Resolved) -> Self {
        crate::query::layer::LayerOptions {
            masking: r.masking.clone(),
            lcase_masking: r.lcase_masking,
            strand: r.strand,
            soft_masking: r.core.mask_at_hash,
        }
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    #[test]
    fn scoring_tables() {
        assert!(check_gapped_scoring(1, -2, 0, 0).is_ok());
        assert!(check_gapped_scoring(2, -3, 5, 2).is_ok());
        assert!(check_gapped_scoring(4, -6, 10, 4).is_ok()); // 2/-3 scaled by 2
        assert!(check_gapped_scoring(3, -4, 0, 0).is_err()); // no linear row
        assert!(check_gapped_scoring(2, -1, 5, 2).is_err());
        assert!(check_gapped_scoring(1, -3, 10, 10).is_ok()); // infinite domain
    }

    #[test]
    fn matrix_needs_rmblastn_task() {
        let q = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml");
        let base = ["-db", "x", "-query", q, "-matrix", "25p41g.matrix", "-gapopen", "25", "-gapextend", "5",
                    "-outfmt", "6"];
        // Refused for every other task, including the default megablast.
        for task in [None, Some("blastn"), Some("dc-megablast"), Some("blastn-short")] {
            let mut v = base.to_vec();
            if let Some(t) = task {
                v.extend(["-task", t]);
            }
            let e = resolve_program(Program::Blastn, &v).unwrap_err();
            assert_eq!(e.class, Class::Input, "{task:?}");
            assert!(e.msg.contains("requires -task rmblastn"), "{}", e.msg);
        }
        // Also refused in the rmblastn program with another task.
        let mut v = base.to_vec();
        v.extend(["-task", "megablast"]);
        assert!(resolve_program(Program::Rmblastn, &v).is_err());
        // Same for -complexity_adjust and the matrix statistics.
        let v = ["-db", "x", "-query", q, "-complexity_adjust", "-outfmt", "6"];
        assert!(resolve_program(Program::Blastn, &v).unwrap_err().msg.contains("-complexity_adjust"));
        // Accepted with -task rmblastn.
        let mut v = base.to_vec();
        v.extend(["-task", "rmblastn"]);
        assert!(resolve_program(Program::Blastn, &v).is_ok());
    }

    #[test]
    fn rmblastn_preset() {
        let q = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"); // any readable file
        let rm = ["-db", "x", "-query", q, "-matrix", "25p41g.matrix", "-gapopen", "25", "-gapextend", "5",
                  "-min_raw_gapped_score", "27", "-dust", "no", "-outfmt", "6"];
        let r = resolve_program(Program::Rmblastn, &rm).expect("RepeatMasker's call is accepted");
        assert_eq!(r.task, Task::Rmblastn);
        assert_eq!((r.core.reward, r.core.penalty, r.core.mask_level), (0, 0, -1));
        assert_eq!(r.core.matrix.as_deref(), Some("25p41g.matrix"));
        // blastn -task rmblastn gets the same defaults.
        let mut b = rm.to_vec();
        b.extend(["-task", "rmblastn"]);
        let rb = resolve_program(Program::Blastn, &b).unwrap();
        assert_eq!(rb.core.dump(), r.core.dump());
        // Without gap costs a matrix gives 0/0, which validation refuses.
        let no_gaps: Vec<&str> =
            rm.iter().copied().filter(|a| !["-gapopen", "25", "-gapextend", "5"].contains(a)).collect();
        assert_eq!(resolve_program(Program::Rmblastn, &no_gaps).unwrap_err().class, Class::Options);
        // RMBlast's -xdrop_ungap cast error, rmblastn only.
        let mut x: Vec<&str> =
            rm.iter().copied().filter(|a| !["-min_raw_gapped_score", "27"].contains(a)).collect();
        x.extend(["-xdrop_ungap", "20"]);
        assert_eq!(resolve_program(Program::Rmblastn, &x).unwrap_err().class, Class::Arg);
    }

    #[test]
    fn subject_memory() {
        let q = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"); // any readable file
        let run = |extra: &[&str]| {
            let mut v = vec!["-db", "x", "-query", q, "-outfmt", "6"];
            v.extend_from_slice(extra);
            resolve_program(Program::Blastn, &v)
        };
        assert_eq!(run(&[]).unwrap().subject_memory, None);
        assert_eq!(run(&["-subject-memory", "12"]).unwrap().subject_memory, Some(12 << 30));
        assert_eq!(run(&["-subject-memory", "0.5"]).unwrap().subject_memory, Some(1 << 29));
        assert_eq!(run(&["-subject-memory", "0"]).unwrap().subject_memory, Some(0));
        assert!(run(&["-subject-memory", "-1"]).is_err());
    }

    #[test]
    fn culling_algo() {
        let q = concat!(env!("CARGO_MANIFEST_DIR"), "/Cargo.toml"); // any readable file
        let run = |extra: &[&str]| {
            let mut v = vec!["-db", "x", "-query", q, "-outfmt", "6"];
            v.extend_from_slice(extra);
            resolve_program(Program::Blastn, &v)
        };
        let blast = |extra: &[&str]| run(extra).unwrap().core.culling_blast;
        assert!(!blast(&["-culling_limit", "2"]));
        assert!(!blast(&["-culling_limit", "2", "-culling-algo", "exact"]));
        assert!(blast(&["-culling_limit", "2", "-culling-algo", "blast"]));
        assert!(blast(&["-culling_limit", "2", "-warts-and-all"]));
        assert!(blast(&["-culling_limit", "2", "-warts-and-all", "-culling-algo", "blast"]));
        for bad in [&["-culling-algo", "blast"][..], &["-culling_limit", "2", "-culling-algo", "tree"],
                    &["-culling_limit", "2", "-warts-and-all", "-culling-algo", "exact"]] {
            assert!(run(bad).unwrap_err().msg.contains("-culling-algo"), "{bad:?}");
        }
    }

    #[test]
    fn defaults_validate() {
        for t in [Task::Megablast, Task::DcMegablast, Task::Blastn, Task::BlastnShort] {
            assert!(validate(&task_defaults(t)).is_ok(), "{t:?}");
        }
    }
}
