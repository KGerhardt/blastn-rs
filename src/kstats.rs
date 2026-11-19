//! Engine event counters for the kernel agenda's measurements
//! (`docs/plans/kernel_agenda.md`, M1–M9), compiled in only with the
//! `kstats` feature: without it every `bump`, `hist` and `timed` is empty
//! and inlines away. Counts never change a result. Each thread writes its
//! own block (plain load + store, no locked add); `report` sums the blocks.
//! Times taken here are inflated by the counting itself: stage times come
//! from a build without the feature (`BLAST_RS_TIMING`).

#[cfg(feature = "kstats")]
use std::sync::atomic::{AtomicU64, Ordering::Relaxed};

/// Whether the counters are compiled in.
pub const ON: bool = cfg!(feature = "kstats");

/// The counters: (name, agenda item).
#[derive(Clone, Copy)]
#[repr(usize)]
pub enum C {
    // M1, M3: the word finder's hits (`WordFinder::hit`)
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
    // M2: scan-only runs (BLAST_RS_SCAN_ONLY)
    ScanOnlyHits,
    // M4: greedy, per side (prelim / traceback; packed / bytes subject)
    GreedyPrelimPacked,
    GreedyPrelimBytes,
    GreedyTb,
    GreedyPrelimCells,
    GreedyPrelimCellsPacked,
    GreedyTbCells,
    GreedyRows,
    GreedyRetry,
    GreedyPrelimDecode,
    // M5, M6: containment trees (prelim and traceback)
    TreeContains,
    TreeContainsTrue,
    TreeMidpointWalk,
    TreeAdd,
    TreeContainsNs,
    AfterExtCandidates,
    AfterExtContained,
    // M8: traceback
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
    // T8 measurements
    TbScoreOnlyNs,
    TbScoreOnlyDiffers,
    TbNeeded,
    TbListsOut,
    TbTracedInOutLists,
    TbNeededInOutLists,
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
];

/// The log2 histograms: (name).
#[derive(Clone, Copy)]
#[repr(usize)]
pub enum H {
    /// M4: matched run lengths the greedy cells find (prelim)
    GreedyRun,
    /// M4/M8: the last distance of a greedy side (prelim)
    GreedyDistPrelim,
    /// M8: the last distance of a greedy side (traceback)
    GreedyDistTb,
    /// M4/M8: band width (cells / distances) of a greedy side
    GreedyBand,
    /// M8: HSPs per traceback list
    TbListLen,
    N,
}

#[cfg_attr(not(feature = "kstats"), allow(dead_code))]
const HNAMES: [&str; H::N as usize] =
    ["M4 greedy run length (prelim)", "M4 greedy distance (prelim side)", "M8 greedy distance (traceback side)",
     "M4 greedy band width", "M8 traceback list length"];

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

/// Add `n` to counter `c`.
#[inline(always)]
pub fn bump(c: C, n: u64) {
    #[cfg(feature = "kstats")]
    add_slot(c as usize, n);
    #[cfg(not(feature = "kstats"))]
    let _ = (c, n);
}

/// Count `v` in histogram `h` (bucket = bit length of `v`: 0, 1, 2–3, 4–7, ...).
#[inline(always)]
pub fn hist(h: H, v: u64) {
    #[cfg(feature = "kstats")]
    add_slot(C::N as usize + h as usize * BUCKETS + (64 - v.leading_zeros()) as usize % BUCKETS, 1);
    #[cfg(not(feature = "kstats"))]
    let _ = (h, v);
}

/// Run `f`, adding its wall time (ns) to counter `c`.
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

/// T8: a traced list's (traced, needed), keyed by its HSP slice's address.
pub fn list_note(key: usize, traced: u64, needed: u64) {
    #[cfg(feature = "kstats")]
    LISTS.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Default::default).insert(key, (traced, needed));
    #[cfg(not(feature = "kstats"))]
    let _ = (key, traced, needed);
}

/// T8: the (subject, query) a list address belongs to.
pub fn list_id(oid: u32, qi: u32, key: usize) {
    #[cfg(feature = "kstats")]
    LIST_IDS.lock().unwrap_or_else(|e| e.into_inner()).get_or_insert_with(Default::default).insert((oid, qi), key);
    #[cfg(not(feature = "kstats"))]
    let _ = (oid, qi, key);
}

/// T8: a list that reached the output.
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

/// The counters on stderr ("kstats ..." lines; nothing without the feature).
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
        // M9: ALIGN_EX DPs evicted to scalar by ambiguous query rows
        let (dps, rows) = &crate::traceback::align_ex::TB_AMB;
        eprintln!("kstats {:45} {}", "M9 ALIGN_EX DPs with ambiguous rows", dps.load(Relaxed));
        eprintln!("kstats {:45} {}", "M9 ambiguous rows", rows.load(Relaxed));
    }
}
