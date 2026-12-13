//! Engine event counters for profiling, compiled in only with the `kstats`
//! feature. Without it every `bump`, `hist` and `timed` is a no-op. Each
//! thread writes its own block without locked adds, and `report` sums them.
//! The counting slows the engine, so take stage times (BLAST_RS_TIMING) from
//! a build without this feature.

#[cfg(feature = "kstats")]
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// Whether the counters are compiled in.
pub const ON: bool = cfg!(feature = "kstats");

#[derive(Clone, Copy)]
#[repr(usize)]
pub enum C {
    // word finder hits (`WordFinder::hit`)
    Seeds,
    DiagSkip,
    WordReject,
    TwoHitWait,
    ApproxReject,
    ExactCalls,
    Saved,
    SavedOffFound,
    UnsavedExact,
    SameRunRepeat,
    // scan-only runs (BLAST_RS_SCAN_ONLY)
    ScanOnlyHits,
    // greedy extension sides, preliminary and traceback
    GreedyPrelimPacked,
    GreedyPrelimBytes,
    GreedyTb,
    GreedyPrelimCells,
    GreedyPrelimCellsPacked,
    GreedyTbCells,
    GreedyRows,
    GreedyRetry,
    GreedyPrelimDecode,
    // containment trees
    TreeContains,
    TreeContainsTrue,
    TreeMidpointWalk,
    TreeAdd,
    TreeContainsNs,
    AfterExtCandidates,
    AfterExtContained,
    // traceback
    TbLists,
    TbHspsIn,
    TbTraced,
    TbKept,
    TbContainedSkip,
    TbDupStarts,
    TbAlignNs,
    TbFinishNs,
    TbReevalNs,
    TbIdentNs,
    TbPurgeNs,
    TbDecodeNs,
    // score-only greedy and lists reaching the output
    TbScoreOnlyNs,
    TbScoreOnlyDiffers,
    TbNeeded,
    TbListsOut,
    TbTracedInOutLists,
    TbNeededInOutLists,
    RuleAgree,
    RuleExtButSkipped,
    RuleExtButSkippedKept,
    RuleSkipButExt,
    RuleLongRun,
    N,
}

#[cfg_attr(not(feature = "kstats"), allow(dead_code))]
const NAMES: [&str; C::N as usize] = [
    "M1 seeds (hit calls)", "M1 diagonal skips", "M1 word rejects", "M1 two-hit waits (first hit)",
    "M1 approx rejects (no exact call)", "M1 exact kernel calls", "M1 saved", "M1 saved by off_found",
    "M1 exact calls not saved (S1 ceiling)", "M3 exact repeats same diag (same result)",
    "M2 scan-only hits",
    "M4 greedy prelim sides packed", "M4 greedy prelim sides bytes", "M4 greedy traceback sides",
    "M4 greedy prelim cells", "M4 greedy prelim cells on packed", "M4 greedy traceback cells",
    "M4 greedy rows (distances)", "M4 greedy retries (max_dist doubled)",
    "M4 greedy prelim chunk decodes",
    "M5 tree contains calls", "M5 tree contains true", "M5 tree midpoint nodes walked", "M5 tree add calls",
    "M5 tree contains ns", "M6 candidates right after an extension", "M6 of those contained",
    "M8 tb lists", "M8 tb HSPs in", "M8 tb traced", "M8 tb kept", "M8 tb contained skips",
    "M8 tb duplicate planned starts", "M8 tb align ns", "M8 tb finish ns", "M8 tb reevaluate ns",
    "M8 tb identities ns", "M8 tb purge ns", "M8 tb subject decode ns",
    "T8 score-only greedy ns (same starts)", "T8 score-only score/box differs from tb",
       "T8 traced with raw >= list's m-th final", "T8 lists in the output",
    "T8 traced in output lists", "T8 needed in output lists",
    "R run rule agrees", "R rule extends, sweep skips", "R   of those under a kept extension", "R rule skips, sweep extends",
    "R left run >= 64 (not checked)",
];

/// Log2 histograms.
#[derive(Clone, Copy)]
#[repr(usize)]
pub enum H {
    /// Matched run lengths found by greedy cells (prelim).
    GreedyRun,
    /// Final distance of a greedy side (prelim).
    GreedyDistPrelim,
    /// Final distance of a greedy side (traceback).
    GreedyDistTb,
    /// Band width of a greedy side, in cells per distance.
    GreedyBand,
    TbListLen,
    /// Exact kernel: 16-base blocks scored on the left / right side.
    XBlocksL,
    XBlocksR,
    /// Exact kernel: exact-match run around the seed (left + right).
    XRun,
    N,
}

#[cfg_attr(not(feature = "kstats"), allow(dead_code))]
const HNAMES: [&str; H::N as usize] =
    ["M4 greedy run length (prelim)", "M4 greedy distance (prelim side)", "M8 greedy distance (traceback side)",
     "M4 greedy band width", "M8 traceback list length",
     "X exact blocks left", "X exact blocks right", "X exact seed run"];

#[cfg_attr(not(feature = "kstats"), allow(dead_code))]
const BUCKETS: usize = 33;
#[cfg(feature = "kstats")]
const SLOTS: usize = C::N as usize + H::N as usize * BUCKETS;

#[cfg(feature = "kstats")]
struct Block([AtomicU64; SLOTS]);

#[cfg(feature = "kstats")]
static BLOCKS: std::sync::Mutex<Vec<&'static Block>> = std::sync::Mutex::new(Vec::new());

#[cfg(feature = "kstats")]
thread_local! {
    static MINE: &'static Block = {
        let b: &'static Block = Box::leak(Box::new(Block([const { AtomicU64::new(0) }; SLOTS])));
        BLOCKS.lock().unwrap_or_else(|e| e.into_inner()).push(b);
        b
    };
}

#[cfg(feature = "kstats")]
#[inline(always)]
fn add_slot(i: usize, n: u64) {
    MINE.with(|b| {
        let x = &b.0[i];
        x.store(x.load(Relaxed) + n, Relaxed);
    });
}

#[inline(always)]
pub fn bump(c: C, n: u64) {
    #[cfg(feature = "kstats")]
    add_slot(c as usize, n);
    #[cfg(not(feature = "kstats"))]
    let _ = (c, n);
}

/// Counts `v` in histogram `h`. The bucket is the bit length of `v`.
#[inline(always)]
pub fn hist(h: H, v: u64) {
    #[cfg(feature = "kstats")]
    add_slot(C::N as usize + h as usize * BUCKETS + (64 - v.leading_zeros()) as usize % BUCKETS, 1);
    #[cfg(not(feature = "kstats"))]
    let _ = (h, v);
}

/// Runs `f` and adds its wall time in ns to counter `c`.
#[inline(always)]
pub fn timed<X>(c: C, f: impl FnOnce() -> X) -> X {
    #[cfg(feature = "kstats")]
    {
        let t = std::time::Instant::now();
        let x = f();
        add_slot(c as usize, t.elapsed().as_nanos() as u64);
        x
    }
    #[cfg(not(feature = "kstats"))]
    {
        let _ = c;
        f()
    }
}

#[cfg(feature = "kstats")]
static LISTS: std::sync::Mutex<Option<std::collections::HashMap<usize, (u64, u64)>>> = std::sync::Mutex::new(None);
#[cfg(feature = "kstats")]
static LIST_IDS: std::sync::Mutex<Option<std::collections::HashMap<(u32, u32), usize>>> = std::sync::Mutex::new(None);

/// Records a traced list's (traced, needed) counts, keyed by its HSP slice's address.
pub fn list_note(key: usize, traced: u64, needed: u64) {
    #[cfg(feature = "kstats")]
    LISTS.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Default::default).insert(key, (traced, needed));
    #[cfg(not(feature = "kstats"))]
    let _ = (key, traced, needed);
}

/// Maps (subject, query) to a list address.
pub fn list_id(oid: u32, qi: u32, key: usize) {
    #[cfg(feature = "kstats")]
    LIST_IDS.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Default::default).insert((oid, qi), key);
    #[cfg(not(feature = "kstats"))]
    let _ = (oid, qi, key);
}

/// Counts a list that reached the output.
pub fn list_out(oid: u32, qi: u32) {
    #[cfg(feature = "kstats")]
    {
        bump(C::TbListsOut, 1);
        let key = LIST_IDS.lock().unwrap_or_else(|e| e.into_inner()).as_ref().and_then(|m| m.get(&(oid, qi)).copied());
        if let Some((t, n)) = key.and_then(|k| LISTS.lock().unwrap_or_else(|e| e.into_inner()).as_ref().and_then(|m| m.get(&k).copied())) {
            bump(C::TbTracedInOutLists, t);
            bump(C::TbNeededInOutLists, n);
        }
    }
    #[cfg(not(feature = "kstats"))]
    let _ = (oid, qi);
}

/// Prints the counters to stderr. Does nothing without the feature.
pub fn report() {
    #[cfg(feature = "kstats")]
    {
        let blocks = BLOCKS.lock().unwrap_or_else(|e| e.into_inner());
        let sum = |i: usize| blocks.iter().map(|b| b.0[i].load(Relaxed)).sum::<u64>();
        for (i, name) in NAMES.iter().enumerate() {
            eprintln!("kstats {name:45} {}", sum(i));
        }
        for (h, name) in HNAMES.iter().enumerate() {
            let row: Vec<u64> = (0..BUCKETS).map(|k| sum(C::N as usize + h * BUCKETS + k)).collect();
            let total: u64 = row.iter().sum();
            if total == 0 {
                continue;
            }
            let cells: Vec<String> = row
                .iter()
                .enumerate()
                .filter(|&(_, &n)| n > 0)
                .map(|(k, n)| {
                    let lo = if k == 0 { 0 } else { 1u64 << (k - 1) };
                    format!("{lo}+:{n}")
                })
                .collect();
            eprintln!("kstats hist {name} (n {total}) {}", cells.join(" "));
        }
        // ALIGN_EX DPs sent to the scalar path by ambiguous query rows
        let x: Vec<u64> = crate::extend::xdrop_simd::KSTATS.iter().map(|a| a.load(Relaxed)).collect();
        eprintln!("kstats xdrop left quiet/stop/exact {} {} {}  right quiet/stop/exact {} {} {}  extensions {}",
                  x[0], x[1], x[2], x[3], x[4], x[5], x[6]);
        eprintln!("kstats settle hit {} | miss: L run16 {} L amb {} L improves {} L no-drop {} | R run16 {} R improves {} R no-drop {}",
                  x[7], x[8], x[9], x[10], x[11], x[12], x[13], x[14]);
        let (dps, rows) = &crate::traceback::align_ex::TB_AMB;
        eprintln!("kstats {:45} {}", "M9 ALIGN_EX DPs with ambiguous rows", dps.load(Relaxed));
        eprintln!("kstats {:45} {}", "M9 ambiguous rows", rows.load(Relaxed));
    }
}
