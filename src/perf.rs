//! Performance mode (docs/performance_mode.md): BLAST's search with each
//! whole sequence as the query, instead of RepeatMasker's 60 kb fragments.
//! Only the feeding changes; the results are BLAST's.
//!
//! This part is seeding and the ungapped stage, streamed along the
//! sequence so memory stays bounded and the work splits into regions.
//! BLAST's roles are kept: the sequence is the query (its minus strand is
//! BLAST's second query context, the reverse complement), library
//! sequences are the subjects, scored `m[query][subject]`.
//!
//! - Seeds: the library's plus strand is indexed by `lut`-mer at BLAST's
//!   subject scan positions (every `W - lut + 1`th); each query strand is
//!   looked up at every position and each hit extended to a W-long exact
//!   word as BLAST does (`s_BlastNaExtend`, left first). For whole
//!   sequences BLAST uses `lut = W` whenever W <= 12, so every exact W-mer
//!   match is a seed.
//! - Diagonals: each strand is scanned forward, so every diagonal is
//!   walked in the order BLAST walks it (query and subject offsets both
//!   increase along it). The last extension's end is kept per diagonal
//!   exactly; BLAST's tables alias diagonals or take over cells still live
//!   for a few positions, which across the 670 captured calls only ever
//!   added unsaved extensions (0.04%) and never changed a saved one or any
//!   later result.
//! - BLAST keys diagonals by subject minus concatenated query offset, so a
//!   plus- and a minus-strand diagonal share a key when the query is
//!   shorter than the subject. Scanning strands separately can't reproduce
//!   that, so sequences no longer than the longest subject + 1 go through
//!   the compatibility path instead (`needs_whole_call`).
//! - Regions: a region's scan starts `warm_up` (longest subject + W)
//!   before it, with an empty diagonal table. All seeds on one diagonal of
//!   a subject lie within that subject's length, so this rebuilds exactly
//!   the state a scan from the start would have; results don't depend on
//!   how the sequence is cut or on the thread count. Only diagonals that
//!   reach the region are extended in the warm-up (where a diagonal leaves
//!   its subject is the same for all its seeds), so its cost follows each
//!   diagonal's own reach, not the longest subject.
//! - The kernel's query buffer is a cache-sized window of the strand, plus
//!   the reach on each side (farther than any ungapped extension goes).
//!   Per-strand validity and cutoffs come from the whole sequence.

use crate::{
    blastdb::NuclDb,
    params,
    query::{BLASTNA_COMPLEMENT, Query},
    search::{Library, SearchParams},
    ungapped::{self, Profile},
    xdrop_simd::SimdQuery,
};

/// A lookup table of the library's plus-strand `lut`-mers at BLAST's
/// subject scan positions.
pub struct WordIndex {
    lut: usize,
    /// entries of word w: `entries[offsets[w]..offsets[w + 1]]`
    offsets: Vec<u32>,
    /// `start[oid] + position`
    entries: Vec<u32>,
    /// first base of each sequence in the concatenated library, plus the
    /// total
    starts: Vec<u32>,
    max_len: usize,
    /// per 256 positions of the concatenated library, the sequence that
    /// holds the first of them
    oid_at: Vec<u32>,
}

impl WordIndex {
    /// The table BLAST would use for a whole-sequence query: `lut =
    /// min(W, 12)`, subject positions every `W - lut + 1`.
    pub fn for_params(db: &NuclDb, p: &SearchParams) -> Self {
        let lut = p.word_size.min(12);
        Self::build(db, lut, p.word_size - lut + 1)
    }

    /// `lut` at most 13; library positions that are multiples of `step`.
    pub fn build(db: &NuclDb, lut: usize, step: usize) -> Self {
        assert!((1..=13).contains(&lut) && step >= 1);
        let n = db.num_seqs();
        let mut starts = Vec::with_capacity(n + 1);
        let mut total = 0u64;
        for oid in 0..n {
            starts.push(total as u32);
            total += db.len(oid) as u64;
        }
        assert!(total < 1 << 32, "library over 4 Gbp");
        starts.push(total as u32);
        let max_len = (0..n).map(|o| db.len(o)).max().unwrap_or(0);
        let mask = (1u64 << (2 * lut)) - 1;
        let words = |f: &mut dyn FnMut(usize, u32)| {
            for oid in 0..n {
                let mut code = 0u64;
                for (p, &b) in db.bases(oid).iter().enumerate() {
                    code = ((code << 2) | b as u64) & mask;
                    if p + 1 >= lut && (p + 1 - lut) % step == 0 {
                        f(code as usize, starts[oid] + (p + 1 - lut) as u32);
                    }
                }
            }
        };
        let mut offsets = vec![0u32; (1usize << (2 * lut)) + 1];
        words(&mut |w, _| offsets[w + 1] += 1);
        for i in 1..offsets.len() {
            offsets[i] += offsets[i - 1];
        }
        let mut fill = offsets.clone();
        let mut entries = vec![0u32; *offsets.last().unwrap() as usize];
        words(&mut |w, at| {
            entries[fill[w] as usize] = at;
            fill[w] += 1;
        });
        let oid_at = (0..total.div_ceil(256)).map(|b| (starts.partition_point(|&s| s as u64 <= b * 256) - 1) as u32).collect();
        WordIndex { lut, offsets, entries, starts, max_len, oid_at }
    }

    /// (oid, position) of an entry.
    #[inline]
    fn locate(&self, e: u32) -> (usize, usize) {
        let mut oid = self.oid_at[(e >> 8) as usize] as usize;
        while self.starts[oid + 1] <= e {
            oid += 1;
        }
        (oid, (e - self.starts[oid]) as usize)
    }

    pub fn max_len(&self) -> usize {
        self.max_len
    }
}

/// Whether a sequence must be searched as one whole compatibility-mode
/// call rather than streamed: when it is not longer than the longest
/// subject + 1, BLAST's diagonal keys can join its two strands.
pub fn needs_whole_call(idx: &WordIndex, seq_len: usize) -> bool {
    seq_len <= idx.max_len + 1
}

/// A saved ungapped extension, in the coordinates BLAST would report for
/// a query that is this whole sequence: `minus` extensions are on the
/// sequence's reverse complement (query) against the subject's plus
/// strand.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Saved {
    pub oid: u32,
    pub minus: bool,
    /// the seed (word start) the extension ran from, on the query strand
    /// and the subject
    pub seed_q: usize,
    pub seed_s: usize,
    /// start on the query strand (the sequence, or its reverse complement)
    pub q_start: usize,
    pub s_start: usize,
    pub length: usize,
    pub score: i32,
}

/// Counts from one sequence's scan.
#[derive(Clone, Copy, Debug, Default)]
pub struct ScanStats {
    /// W-long seeds found
    pub seeds: u64,
    /// ungapped extensions run (seeds not skipped by their diagonal)
    pub extensions: u64,
    /// extensions run in the warm-up before the region
    pub warm_up_extensions: u64,
    pub saved: u64,
    /// the most live diagonals at a window's end
    pub max_diagonals: usize,
    /// cells in the diagonal table at the end
    pub table_slots: usize,
}

/// Diagonals: key -> genome end of the last extension on it. Chained
/// buckets, as BLAST's diagonal hash: an insert updates the key's cell or
/// takes over the first dead cell on its chain (one whose end the scan has
/// passed: exact, where BLAST's staleness is a window), so chains stay as
/// short as the live set allows.
struct DiagTable {
    /// first cell of each bucket's chain, + 1 (0 = empty)
    heads: Vec<u32>,
    cells: Vec<DiagCell>,
    mask: u64,
}

#[derive(Clone, Copy)]
struct DiagCell {
    key: u64,
    end: usize,
    /// next cell + 1 (0 = end of chain)
    next: u32,
}

impl DiagTable {
    fn new(bits: u32) -> Self {
        DiagTable { heads: vec![0; 1 << bits], cells: Vec::new(), mask: (1 << bits) - 1 }
    }

    #[inline]
    fn bucket(&self, key: u64) -> usize {
        (key.wrapping_mul(0x9E37_79B9_7F4A_7C15) >> 40 & self.mask) as usize
    }

    /// The end stored for `key`, if any (possibly dead).
    #[inline]
    fn get(&self, key: u64) -> Option<usize> {
        let mut i = self.heads[self.bucket(key)];
        while i != 0 {
            let c = &self.cells[i as usize - 1];
            if c.key == key {
                return Some(c.end);
            }
            i = c.next;
        }
        None
    }

    /// Set `key`'s end; entries ending at or before `now` are dead.
    #[inline]
    fn insert(&mut self, key: u64, end: usize, now: usize) {
        let b = self.bucket(key);
        let mut i = self.heads[b];
        while i != 0 {
            let c = &mut self.cells[i as usize - 1];
            if c.key == key || c.end <= now {
                // a dead cell taken over ahead of a live one for the same
                // key is found first from now on; the older one dies
                c.key = key;
                c.end = end;
                return;
            }
            i = c.next;
        }
        self.cells.push(DiagCell { key, end, next: self.heads[b] });
        self.heads[b] = self.cells.len() as u32;
    }

    fn live(&self, now: usize) -> usize {
        self.cells.iter().filter(|c| c.end > now).count()
    }
}

/// Genome positions scanned per window (the kernel's query buffer is this
/// plus the warm-up on each side; kept cache-sized: 1 Mb windows ran 17%
/// slower).
const WINDOW: usize = 1 << 17;

/// Region length for parallel scans (a multiple of the 256 kb split
/// spacing).
pub const REGION: usize = 1 << 20;

/// One sequence's per-strand ungapped parameters (validity, X-drop and
/// cutoff from the whole sequence's composition and length).
#[derive(Clone, Copy, Debug)]
pub struct StrandParams {
    x_dropoff: [i32; 2],
    cutoff: [i32; 2],
}

impl StrandParams {
    pub fn new(lib: &Library, p: &SearchParams, seq: &[u8]) -> Self {
        let sc = p.scoring();
        let ka = params::table_ka(sc.matrix_name, sc.gap_open, sc.gap_extend);
        let cutoff_max = sc.min_raw_gapped_score / 2;
        let plus = params::residue_counts(seq);
        let mut minus = [0u64; 16];
        for (c, &n) in plus.iter().enumerate() {
            minus[BLASTNA_COMPLEMENT[c] as usize] += n;
        }
        let s = [plus, minus].map(|c| params::context_params(&sc, ka, cutoff_max, &c, seq.len() as i64, lib.avg_len()));
        StrandParams { x_dropoff: [s[0].1, s[1].1], cutoff: [s[0].2, s[1].2] }
    }
}

/// Seeding and the ungapped stage over one sequence (blastna): the plus
/// strand, then the minus strand; each saved extension goes to `on_saved`.
pub fn scan_sequence(lib: &Library, idx: &WordIndex, p: &SearchParams, seq: &[u8],
                     mut on_saved: impl FnMut(Saved)) -> ScanStats {
    let sp = StrandParams::new(lib, p, seq);
    let mut st = scan_region(lib, idx, p, &sp, seq, false, 0..seq.len(), &mut on_saved);
    let m = scan_region(lib, idx, p, &sp, seq, true, 0..seq.len(), &mut on_saved);
    st.add(&m);
    st
}

/// How far before a region its scan starts (the longest subject plus the
/// word size).
pub fn warm_up(idx: &WordIndex, p: &SearchParams) -> usize {
    idx.max_len + p.word_size
}

impl ScanStats {
    pub fn add(&mut self, o: &ScanStats) {
        self.seeds += o.seeds;
        self.extensions += o.extensions;
        self.warm_up_extensions += o.warm_up_extensions;
        self.saved += o.saved;
        self.max_diagonals = self.max_diagonals.max(o.max_diagonals);
        self.table_slots = self.table_slots.max(o.table_slots);
    }
}

/// Seeding and the ungapped stage for the lookup positions in `region` of
/// one strand of `seq` (`minus`: the reverse complement, positions on it),
/// starting from an empty diagonal table `warm_up` positions earlier; only
/// seeds looked up inside the region are counted and reported.
#[allow(clippy::too_many_arguments)]
pub fn scan_region(lib: &Library, idx: &WordIndex, p: &SearchParams, sp: &StrandParams, seq: &[u8], minus: bool,
                   region: std::ops::Range<usize>, on_saved: impl FnMut(Saved)) -> ScanStats {
    scan_region_for(lib, idx, p, sp, seq, minus, region, None, on_saved)
}

/// `scan_region`, keeping only seeds on subject `only` when given (each
/// subject's diagonals are independent, so its results are the same).
#[allow(clippy::too_many_arguments)]
pub fn scan_region_for(lib: &Library, idx: &WordIndex, p: &SearchParams, sp: &StrandParams, seq: &[u8], minus: bool,
                       region: std::ops::Range<usize>, only: Option<u32>, mut on_saved: impl FnMut(Saved)) -> ScanStats {
    let db = &lib.db;
    let (w, lut) = (p.word_size, idx.lut);
    assert!(lut <= w);
    let ext = w - lut;
    let len = seq.len();
    let mut st = ScanStats::default();
    if len < w {
        return st;
    }
    let ctx = minus as usize;
    let (x, cutoff) = (sp.x_dropoff[ctx], sp.cutoff[ctx]);
    let m = &p.matrix().m;
    // base i of this strand
    let strand = |i: usize| if minus { BLASTNA_COMPLEMENT[seq[len - 1 - i] as usize] } else { seq[i] };

    let reach = warm_up(idx, p);
    let mask = (1u64 << (2 * lut)) - 1;
    let mut diags = DiagTable::new(12);
    let end = region.end.min(len);
    let mut w0 = region.start.saturating_sub(reach);
    let mut win: Vec<u8> = Vec::new();
    while w0 < end && w0 + w <= len {
        let w1 = (w0 + WINDOW).min(end);
        // the window: strand positions [b0, b1), laid out as a BLAST query
        let (b0, b1) = (w0.saturating_sub(reach), (w1 + reach).min(len));
        win.clear();
        win.extend((b0..b1).map(strand));
        let q = Query::from_seqs(&[&win[..]]);
        let c0 = q.contexts[0].start;
        let xs = [x, x];
        let simd = SimdQuery::new(&q.buf, q.blast_len(), m, &xs);
        let prof = simd.is_none().then(|| Profile::new(&q, m));

        let mut g = w0;
        while g < w1 && g + lut <= len {
            // entries ending here or before can't matter to seeds from this
            // position on (they start at g - ext or later)
            let now = g.saturating_sub(ext);
            let at = g - b0;
            // the lut-mer at g (none if it holds an ambiguity code)
            let word = win[at..at + lut].iter().try_fold(0u64, |c, &b| (b < 4).then_some((c << 2) | b as u64));
            let Some(code) = word.map(|c| (c & mask) as usize) else {
                g += 1;
                continue;
            };
            for &e in &idx.entries[idx.offsets[code] as usize..idx.offsets[code + 1] as usize] {
                if let Some(o) = only {
                    if e < idx.starts[o as usize] || e >= idx.starts[o as usize + 1] {
                        continue;
                    }
                }
                let (oid, pos) = idx.locate(e);
                let lb = db.bases(oid);
                // extend to a W-long exact word, left first (s_BlastNaExtend)
                let mut left = 0;
                while left < ext && left < pos && left < at && win[at - left - 1] == lb[pos - left - 1] {
                    left += 1;
                }
                let need = ext - left;
                let (gr, pr) = (at + lut, pos + lut);
                if pr + need > lb.len() || gr + need > win.len() || (0..need).any(|k| win[gr + k] != lb[pr + k]) {
                    continue;
                }
                let (gs, ps) = (g - left, pos - left);
                let own = g >= region.start;
                // a warm-up seed matters only if its diagonal reaches the
                // region: along a diagonal, gs + (subject length - ps) is
                // where it leaves the subject, the same for all its seeds
                if !own && gs + (lb.len() - ps) <= region.start {
                    continue;
                }
                st.seeds += own as u64;
                let dkey = (oid as u64) << 40 | ((gs as u64).wrapping_sub(ps as u64) & ((1 << 40) - 1));
                if diags.get(dkey).is_some_and(|end| gs < end) {
                    continue;
                }
                let s_len = db.len(oid);
                let q_off = c0 + (gs - b0);
                let (qs, ss, length, score) = match &simd {
                    Some(v) => {
                        let (buf, s0) = db.bases_padded(oid);
                        v.extend(buf, s0, s_len, q_off, ps, x)
                    }
                    None => ungapped::extend_profile(prof.as_ref().unwrap(), lb, q_off, ps, x),
                };
                st.extensions += own as u64;
                st.warm_up_extensions += !own as u64;
                let saved = score >= cutoff;
                // strand end the diagonal is covered to
                let end = if saved { b0 + (qs as usize - c0) + length as usize } else { gs + w };
                diags.insert(dkey, end, now);
                if saved && own {
                    st.saved += 1;
                    on_saved(Saved { oid: oid as u32, minus, seed_q: gs, seed_s: ps, q_start: qs as usize - c0 + b0,
                                     s_start: ss as usize, length: length as usize, score });
                }
            }
            g += 1;
        }
        st.max_diagonals = st.max_diagonals.max(diags.live(w1));
        st.table_slots = diags.cells.len();
        w0 = w1;
    }
    st
}

// ---- the whole pipeline ----

use crate::{
    gapped::{self, GappedParams, InitHsp},
    output::HitList,
    search::{self, Workspace},
    traceback::{self, TbHsp, TbParams},
};
use rayon::prelude::*;

/// Everything one sequence's search needs besides its bases.
struct SeqSearch<'a> {
    seq: &'a [u8],
    /// the sequence as BLAST's query: both strands, concatenated
    q: Query,
    sp: StrandParams,
    gp: GappedParams,
    tp: TbParams,
}

impl<'a> SeqSearch<'a> {
    fn new(lib: &Library, p: &SearchParams, seq: &'a [u8]) -> Self {
        let q = Query::from_seqs(&[seq]);
        let sc = p.scoring();
        let cp = params::derive(&sc, &q, lib.avg_len());
        let gp = GappedParams::new(&p.matrix().m, p.gap_open, p.gap_extend, p.xdrop_gap, p.min_raw_gapped_score, 2);
        let stats = params::derive_traceback(&sc, &q, &cp.valid, lib.total_len(), lib.db.num_seqs() as i32);
        let tp = search::traceback_params(p, &gp, 2, &stats);
        SeqSearch { seq, sp: StrandParams::new(lib, p, seq), q, gp, tp }
    }

    /// A saved extension as BLAST's initial HSP (concatenated query
    /// offsets: the minus strand's context starts at len + 1).
    fn init(&self, x: &Saved) -> InitHsp {
        let at = if x.minus { self.seq.len() + 1 } else { 0 };
        InitHsp { q_off: (at + x.seed_q) as i32, s_off: x.seed_s as i32, q_start: (at + x.q_start) as i32,
                  s_start: x.s_start as i32, length: x.length as i32, score: x.score }
    }
}

/// How far apart (query positions) two initial HSPs of a subject of
/// `s_len` bases must be for neither stage to connect them: a preliminary
/// gapped alignment reaches `gapped::reach` from its seed, and traceback
/// from inside that alignment reaches as far again with its own X-drop.
fn group_reach(ss: &SeqSearch, s_len: usize) -> i64 {
    let tb = GappedParams::new(&ss.tp.m, ss.tp.gap_open, ss.tp.gap_extend, ss.tp.x_dropoff, 0, 0);
    gapped::reach(&ss.gp, s_len) + gapped::reach(&tb, s_len)
}

/// A group run on its own: its subject, initial HSPs (kept in case it has
/// to be merged and rerun), final HSPs, and footprint: the query range
/// (concatenated offsets) covered by everything it put in BLAST's trees
/// (initial HSPs, preliminary gapped HSPs before the purge, traced
/// alignments, final HSPs). Groups of one subject whose footprints don't
/// overlap can't affect each other.
struct Ran {
    oid: u32,
    inits: Vec<InitHsp>,
    fin: Vec<TbHsp>,
    lo: i64,
    hi: i64,
}

/// The gapped stage, the purge and traceback for groups (each one
/// subject's initial HSPs): every group's DPs run together in SIMD lanes,
/// then each is replayed, purged and traced on its own.
fn run_groups(lib: &Library, ss: &SeqSearch, w: &mut Workspace, groups: Vec<(u32, Vec<InitHsp>)>) -> Vec<Ran> {
    let db = &lib.db;
    let kept: Vec<(u32, Vec<InitHsp>)> = groups.clone();
    let mut subjects: Vec<(&[u8], Vec<InitHsp>)> =
        groups.into_iter().map(|(o, v)| (db.bases(o as usize), v)).collect();
    let results = gapped::run_subjects_simd(&mut w.lanes, &mut w.dp, &ss.gp, &ss.q, &mut subjects);
    let ctx = |c: i32| ss.q.contexts[c as usize].start as i64;
    let mut out = Vec::new();
    for ((oid, inits), (_, hsps)) in kept.into_iter().zip(results) {
        let (mut lo, mut hi) = (i64::MAX, i64::MIN);
        let mut cover = |a: i64, b: i64| {
            lo = lo.min(a);
            hi = hi.max(b);
        };
        for h in &inits {
            cover(h.q_start as i64, (h.q_start + h.length) as i64);
        }
        for h in &hsps {
            cover(ctx(h.context) + h.q_off as i64, ctx(h.context) + h.q_end as i64);
        }
        let mut list = hsps;
        gapped::finish_prelim(&mut list, ss.gp.cutoff[0]);
        let mut fin = Vec::new();
        if !list.is_empty() {
            let sb = db.blastna(oid as usize);
            let (f, tries) = traceback::traceback_list(&ss.tp, &ss.q, &sb, &list);
            for t in &tries {
                if let Some(d) = t.done.as_ref().filter(|d| d.kept) {
                    let c = ctx(list[t.index as usize].context);
                    cover(c + d.a.q_start as i64, c + d.a.q_stop as i64);
                }
            }
            for h in &f {
                cover(ctx(h.context) + h.q_off as i64, ctx(h.context) + h.q_end as i64);
            }
            fin = f;
        }
        out.push(Ran { oid, inits, fin, lo, hi });
    }
    out
}

/// Merge and rerun one subject's pending groups whose footprints overlap
/// or touch (BLAST compares ends inclusively), until none do.
fn resolve(lib: &Library, ss: &SeqSearch, w: &mut Workspace, oid: u32, gs: &mut Vec<Ran>) {
    loop {
        gs.sort_by_key(|g| g.lo);
        let mut keep: Vec<Ran> = Vec::new();
        let mut rerun: Vec<Vec<InitHsp>> = Vec::new();
        let mut merged: Option<(Vec<InitHsp>, i64)> = None;
        for g in std::mem::take(gs) {
            match (&mut merged, keep.last()) {
                (Some((inits, hi)), _) if g.lo <= *hi => {
                    *hi = (*hi).max(g.hi);
                    inits.extend(g.inits);
                }
                (Some(_), _) => {
                    rerun.push(merged.take().unwrap().0);
                    keep.push(g);
                }
                (None, Some(last)) if g.lo <= last.hi => {
                    let last = keep.pop().unwrap();
                    let hi = last.hi.max(g.hi);
                    let mut inits = last.inits;
                    inits.extend(g.inits);
                    merged = Some((inits, hi));
                }
                _ => keep.push(g),
            }
        }
        if let Some((inits, _)) = merged {
            rerun.push(inits);
        }
        *gs = keep;
        if rerun.is_empty() {
            return;
        }
        gs.extend(run_groups(lib, ss, w, rerun.into_iter().map(|g| (oid, g)).collect()));
    }
}

/// How `search_with` runs.
#[derive(Clone, Copy, Debug)]
pub struct PerfOptions {
    /// region length per strand
    pub region_len: usize,
    /// groups are released once the scan is one subject length plus this
    /// past their end: how far back an alignment has been seen to reach
    /// past its initial HSPs, plus room (on the gator scaffold: at most 177
    /// query bases beyond the subject span); a group that reaches farther
    /// is caught and the subject recomputed exactly
    pub release_slack: i64,
}

impl Default for PerfOptions {
    fn default() -> Self {
        PerfOptions { region_len: REGION, release_slack: 1024 }
    }
}

/// What a search did besides its results.
#[derive(Clone, Copy, Debug, Default)]
pub struct PerfStats {
    /// (sequence, subject) pairs where a group overlapped one already
    /// released, each recomputed exactly
    pub recomputed: usize,
}

/// Initial HSPs per call of the gapped engine.
const ENGINE_BATCH: usize = 4096;

/// A region of a chain: (sequence, minus strand, strand positions).
type Region = (usize, bool, std::ops::Range<usize>);

/// The scheduler's shared state.
struct Sched {
    /// regions handed out so far, and the next one to walk
    next_spawn: usize,
    next_walk: usize,
    /// finished regions not yet walked
    done: std::collections::BTreeMap<usize, Vec<Ran>>,
    /// groups of the chain being walked that later ones might still overlap
    pending: std::collections::BTreeMap<u32, Vec<Ran>>,
    /// per sequence, released groups' final HSPs
    found: Vec<Vec<(u32, Vec<TbHsp>)>>,
    /// per sequence, whether its minus strand's chain has been walked to the end
    complete: Vec<bool>,
    /// the next sequence to emit
    next_emit: usize,
    /// results of sequences searched as one whole call
    whole: Vec<Option<Vec<HitList>>>,
    /// footprints of released groups of the chain being walked, within the
    /// worst-case reach of the scan
    released: std::collections::BTreeMap<u32, Vec<(i64, i64)>>,
    /// (sequence, subject) pairs to recompute exactly before emitting
    violated: std::collections::BTreeSet<(usize, u32)>,
    stats: PerfStats,
}

thread_local! {
    static WORKSPACE: std::cell::RefCell<Workspace> = std::cell::RefCell::new(Workspace::default());
}

/// Everything the region tasks share.
struct Ctx<'a, F> {
    lib: &'a Library,
    idx: &'a WordIndex,
    p: &'a SearchParams,
    seqs: &'a [&'a [u8]],
    searches: Vec<Option<SeqSearch<'a>>>,
    regions: Vec<Region>,
    window: usize,
    slack: i64,
    sched: std::sync::Mutex<Sched>,
    emit: F,
}

impl<'a, F: Fn(usize, Vec<HitList>) + Sync> Ctx<'a, F> {
    /// Scan a region, group its saved extensions per subject
    /// optimistically (initial HSPs within one subject length), run every
    /// group.
    fn process(&self, k: usize) -> Vec<Ran> {
        let (i, minus, r) = &self.regions[k];
        let ss = self.searches[*i].as_ref().unwrap();
        let mut by_oid: std::collections::BTreeMap<u32, Vec<InitHsp>> = Default::default();
        scan_region(self.lib, self.idx, self.p, &ss.sp, ss.seq, *minus, r.clone(), |x| {
            by_oid.entry(x.oid).or_default().push(ss.init(&x));
        });
        let groups: Vec<(u32, Vec<InitHsp>)> = by_oid.into_iter().flat_map(|(oid, mut inits)| {
            let ls = self.lib.db.len(oid as usize) as i64;
            inits.sort_by_key(|h| h.q_start);
            let mut out: Vec<(u32, Vec<InitHsp>)> = Vec::new();
            let mut hi = i64::MIN;
            for h in inits {
                let (a, b) = (h.q_start as i64 - ls, (h.q_start + h.length) as i64 + ls);
                match out.last_mut() {
                    Some((_, g)) if a <= hi => g.push(h),
                    _ => out.push((oid, vec![h])),
                }
                hi = hi.max(b);
            }
            out
        }).collect();
        // groups go to the engine a few thousand initial HSPs at a time:
        // enough to fill the lanes, and per-thread work memory stays small
        let mut out = Vec::new();
        let mut batch: Vec<(u32, Vec<InitHsp>)> = Vec::new();
        let mut n = 0;
        WORKSPACE.with(|w| {
            let mut w = w.borrow_mut();
            for g in groups {
                n += g.1.len();
                batch.push(g);
                if n >= ENGINE_BATCH {
                    out.extend(run_groups(self.lib, ss, &mut w, std::mem::take(&mut batch)));
                    n = 0;
                }
            }
            out.extend(run_groups(self.lib, ss, &mut w, batch));
        });
        out
    }

    /// Walk region k (the next in chain order): merge and rerun
    /// overlapping groups, release those no later initial HSP can reach
    /// (the worst-case reach behind the scan), and emit finished sequences.
    fn walk(&self, st: &mut Sched, k: usize, ran: Vec<Ran>) {
        let (i, minus, r) = &self.regions[k];
        let ss = self.searches[*i].as_ref().unwrap();
        for g in ran {
            st.pending.entry(g.oid).or_default().push(g);
        }
        let at = if *minus { ss.seq.len() as i64 + 1 } else { 0 };
        let last = r.end == ss.seq.len();
        let mut pending = std::mem::take(&mut st.pending);
        let mut released = std::mem::take(&mut st.released);
        WORKSPACE.with(|w| {
            let mut w = w.borrow_mut();
            for (oid, gs) in pending.iter_mut() {
                resolve(self.lib, ss, &mut w, *oid, gs);
                let ls = self.lib.db.len(*oid as usize) as i64;
                let rel = released.entry(*oid).or_default();
                // a group reaching a released one: that one's result may not
                // be BLAST's; recompute the subject at the sequence's end
                if gs.iter().any(|g| rel.iter().any(|&(lo, hi)| g.lo <= hi && lo <= g.hi)) {
                    st.violated.insert((*i, *oid));
                }
                let bound = at + r.end as i64 - ls - (ls + self.slack);
                gs.retain_mut(|g| {
                    if last || g.hi + 1 < bound {
                        rel.push((g.lo, g.hi));
                        if !g.fin.is_empty() {
                            st.found[*i].push((*oid, std::mem::take(&mut g.fin)));
                        }
                        false
                    } else {
                        true
                    }
                });
                // beyond the worst-case reach nothing can overlap
                let floor = at + r.end as i64 - ls - group_reach(ss, ls as usize);
                rel.retain(|&(_, hi)| hi + 1 >= floor);
            }
        });
        pending.retain(|_, gs| !gs.is_empty());
        released.retain(|_, v| !v.is_empty());
        st.pending = pending;
        st.released = if last { Default::default() } else { released };
        if last && *minus {
            // recompute violated subjects exactly, then the sequence is done
            let redo: Vec<u32> = st.violated.iter().filter(|v| v.0 == *i).map(|v| v.1).collect();
            for oid in redo {
                st.violated.remove(&(*i, oid));
                st.found[*i].retain(|g| g.0 != oid);
                let fin = self.recompute(*i, oid);
                if !fin.is_empty() {
                    st.found[*i].push((oid, fin));
                }
                st.stats.recomputed += 1;
            }
            st.complete[*i] = true;
        }
        // emit sequences in order as they complete
        while st.next_emit < self.seqs.len() {
            let e = st.next_emit;
            let hits = match st.whole[e].take() {
                Some(h) => h,
                None if st.complete[e] => order_groups(std::mem::take(&mut st.found[e])),
                None => break,
            };
            (self.emit)(e, hits);
            st.next_emit += 1;
        }
    }

    /// One subject's results for a whole sequence, exactly and without
    /// assumptions: both strands scanned for that subject alone, its
    /// initial HSPs grouped with the worst-case reach, every group run.
    fn recompute(&self, i: usize, oid: u32) -> Vec<TbHsp> {
        let ss = self.searches[i].as_ref().unwrap();
        let reach = group_reach(ss, self.lib.db.len(oid as usize));
        let mut inits = Vec::new();
        for minus in [false, true] {
            scan_region_for(self.lib, self.idx, self.p, &ss.sp, ss.seq, minus, 0..ss.seq.len(), Some(oid), |x| {
                inits.push(ss.init(&x));
            });
        }
        inits.sort_by_key(|h| h.q_start);
        let mut groups: Vec<(u32, Vec<InitHsp>)> = Vec::new();
        let mut hi = i64::MIN;
        for h in inits {
            let (a, b) = (h.q_start as i64 - reach, (h.q_start + h.length) as i64 + reach);
            match groups.last_mut() {
                Some((_, g)) if a <= hi => g.push(h),
                _ => groups.push((oid, vec![h])),
            }
            hi = hi.max(b);
        }
        WORKSPACE.with(|w| run_groups(self.lib, ss, &mut w.borrow_mut(), groups))
            .into_iter().flat_map(|g| g.fin).collect()
    }

    /// Run region k, then walk every region now next in order, and hand
    /// out new regions to keep the window full.
    fn run<'s>(&'s self, scope: &rayon::Scope<'s>, k: usize) {
        let ran = self.process(k);
        let mut st = self.sched.lock().unwrap();
        st.done.insert(k, ran);
        loop {
            let nw = st.next_walk;
            let Some(ran) = st.done.remove(&nw) else { break };
            self.walk(&mut st, nw, ran);
            st.next_walk += 1;


        }
        while st.next_spawn < self.regions.len() && st.next_spawn < st.next_walk + self.window {
            let j = st.next_spawn;
            st.next_spawn += 1;
            scope.spawn(move |s| self.run(s, j));
        }
    }
}

/// Each subject's groups merged in BLAST's score order, then the subjects
/// in rmblastn's order.
fn order_groups(groups: Vec<(u32, Vec<TbHsp>)>) -> Vec<HitList> {
    let mut by_oid: std::collections::BTreeMap<u32, Vec<TbHsp>> = Default::default();
    for (oid, hsps) in groups {
        by_oid.entry(oid).or_default().extend(hsps);
    }
    let lists = by_oid.into_iter().map(|(oid, mut hsps)| {
        hsps.sort_by(traceback::cmp_final);
        HitList { oid, hsps }
    }).collect();
    crate::output::order_hit_lists(lists)
}

/// Performance mode: each sequence (blastna) searched as one whole BLAST
/// query, with the same results as rmblastn given that sequence alone
/// (BLAST's internal splitting of queries over 1 Mb aside, which is a
/// feeding artifact like RepeatMasker's fragments). For each sequence, its
/// subjects' hit lists in rmblastn's order; HSP contexts 0 (plus) and 1
/// (minus). Runs on the current rayon pool; see `search_with`.
pub fn search(lib: &Library, idx: &WordIndex, p: &SearchParams, seqs: &[&[u8]], region_len: usize)
              -> Vec<Vec<HitList>> {
    let out = std::sync::Mutex::new(seqs.iter().map(|_| Vec::new()).collect::<Vec<Vec<HitList>>>());
    let opts = PerfOptions { region_len, ..Default::default() };
    search_with(lib, idx, p, seqs, &opts, |i, h| out.lock().unwrap()[i] = h);
    out.into_inner().unwrap()
}

/// `search`, handing each sequence's hit lists to `emit` as soon as it is
/// finished, in sequence order, instead of keeping them all.
///
/// Each strand of each sequence is a chain of regions (`region_len`),
/// handed out in chain order to the pool as threads free up, at most
/// twice the pool's threads ahead of the oldest region not yet walked. A
/// region scans its seeds, groups each subject's saved extensions
/// optimistically (within one subject length) and runs every group. The
/// regions are walked in order by whichever thread finishes the next one:
/// groups of one subject whose footprints (`Ran`) overlap are merged and
/// rerun until none do. A group is released once the scan is a subject
/// length plus `release_slack` past it, as far back as alignments reach in
/// practice; released footprints are kept (within the worst-case reach,
/// `group_reach`), and should a later group ever overlap one, that subject
/// is recomputed exactly for the whole sequence before it is emitted. The
/// final groups are those of the whole sequence with footprints apart,
/// whatever the regions, so the results are BLAST's.
pub fn search_with<F: Fn(usize, Vec<HitList>) + Sync>(lib: &Library, idx: &WordIndex, p: &SearchParams,
                                                      seqs: &[&[u8]], opts: &PerfOptions, emit: F) -> PerfStats {
    let region_len = opts.region_len;
    // sequences short enough for BLAST's diagonal keys to join their
    // strands run as one whole call, first
    let streamed: Vec<bool> = seqs.iter().map(|s| !needs_whole_call(idx, s.len())).collect();
    let whole: Vec<Option<Vec<HitList>>> = seqs.par_iter().zip(&streamed)
        .map(|(s, &st)| (!st).then(|| search::search_call(lib, p, &[s]).pop().unwrap())).collect();
    let region_len = region_len.max(1);
    let regions: Vec<Region> = seqs.iter().enumerate()
        .filter(|(i, _)| streamed[*i])
        .flat_map(|(i, s)| [false, true].into_iter().flat_map(move |m| {
            (0..s.len()).step_by(region_len).map(move |a| (i, m, a..(a + region_len).min(s.len())))
        }))
        .collect();
    let ctx = Ctx {
        lib, idx, p, seqs,
        searches: seqs.iter().zip(&streamed).map(|(s, &st)| st.then(|| SeqSearch::new(lib, p, s))).collect(),
        window: 2 * rayon::current_num_threads(),
        slack: opts.release_slack,
        sched: std::sync::Mutex::new(Sched {
            next_spawn: 0, next_walk: 0, done: Default::default(), pending: Default::default(),
            found: seqs.iter().map(|_| Vec::new()).collect(), complete: vec![false; seqs.len()], next_emit: 0,
            whole, released: Default::default(), violated: Default::default(), stats: PerfStats::default(),
        }),
        regions, emit,
    };
    let ctx = &ctx;
    rayon::scope(|s| {
        let mut st = ctx.sched.lock().unwrap();
        // nothing to stream: emit what is ready
        if ctx.regions.is_empty() {
            while st.next_emit < seqs.len() {
                let e = st.next_emit;
                let h = st.whole[e].take().unwrap_or_default();
                (ctx.emit)(e, h);
                st.next_emit += 1;
            }
            return;
        }
        while st.next_spawn < ctx.regions.len() && st.next_spawn < ctx.window {
            let j = st.next_spawn;
            st.next_spawn += 1;
            s.spawn(move |s| ctx.run(s, j));
        }
    });
    let stats = ctx.sched.lock().unwrap().stats;
    stats
}
