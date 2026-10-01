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
    packed::PackedSeq,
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
                // positions p + 1 - lut that are multiples of step
                let mut phase = 0;
                for (p, &b) in db.bases(oid).iter().enumerate() {
                    code = ((code << 2) | b as u64) & mask;
                    if p + 1 >= lut {
                        if phase == 0 {
                            f(code as usize, starts[oid] + (p + 1 - lut) as u32);
                        }
                        phase = if phase + 1 == step { 0 } else { phase + 1 };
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
    pub fn new(lib: &Library, p: &SearchParams, seq: &PackedSeq) -> Self {
        Self::from_counts(lib, p, seq.counts(), seq.len())
    }

    /// From the sequence's residue counts (blastna codes) and length.
    pub fn from_counts(lib: &Library, p: &SearchParams, plus: [u64; 16], len: usize) -> Self {
        let sc = p.scoring();
        let ka = params::table_ka(sc.matrix_name, sc.gap_open, sc.gap_extend);
        let cutoff_max = sc.min_raw_gapped_score / 2;
        let mut minus = [0u64; 16];
        for (c, &n) in plus.iter().enumerate() {
            minus[BLASTNA_COMPLEMENT[c] as usize] += n;
        }
        let s = [plus, minus].map(|c| params::context_params(&sc, ka, cutoff_max, &c, len as i64, lib.avg_len()));
        StrandParams { x_dropoff: [s[0].1, s[1].1], cutoff: [s[0].2, s[1].2] }
    }
}

/// Seeding and the ungapped stage over one sequence (blastna): the plus
/// strand, then the minus strand; each saved extension goes to `on_saved`.
pub fn scan_sequence(lib: &Library, idx: &WordIndex, p: &SearchParams, seq: &PackedSeq,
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
pub fn scan_region(lib: &Library, idx: &WordIndex, p: &SearchParams, sp: &StrandParams, seq: &PackedSeq, minus: bool,
                   region: std::ops::Range<usize>, on_saved: impl FnMut(Saved)) -> ScanStats {
    scan_region_for(lib, idx, p, sp, seq, minus, region, None, on_saved)
}

/// `scan_region`, keeping only seeds on subject `only` when given (each
/// subject's diagonals are independent, so its results are the same).
#[allow(clippy::too_many_arguments)]
pub fn scan_region_for(lib: &Library, idx: &WordIndex, p: &SearchParams, sp: &StrandParams, seq: &PackedSeq, minus: bool,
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
        if minus {
            seq.decode_minus(b0..b1, &mut win);
        } else {
            seq.decode(b0..b1, &mut win);
        }
        let q = Query::from_seqs(&[&win[..]]);
        let c0 = q.contexts[0].start;
        let xs = [x, x];
        let simd = SimdQuery::new(&q.buf, q.blast_len(), m, &xs);
        let prof = simd.is_none().then(|| Profile::new(&q, m));

        let mut g = w0;
        // the lut-mer at g, rolled along: its code, and how many
        // unambiguous bases end at its last position (a word needs lut)
        let (mut code, mut run) = (0u64, 0usize);
        for &b in &win[g - b0..(g - b0 + lut - 1).min(win.len())] {
            code = (code << 2) | (b & 3) as u64;
            run = if b < 4 { run + 1 } else { 0 };
        }
        while g < w1 && g + lut <= len {
            // entries ending here or before can't matter to seeds from this
            // position on (they start at g - ext or later)
            let now = g.saturating_sub(ext);
            let at = g - b0;
            let b = win[at + lut - 1];
            code = ((code << 2) | (b & 3) as u64) & mask;
            run = if b < 4 { run + 1 } else { 0 };
            if run < lut {
                g += 1;
                continue;
            }
            let code = code as usize;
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
use std::sync::Arc;

/// Everything one sequence's search needs besides its bases.
struct SeqSearch {
    /// the sequence's length
    len: usize,
    /// the sequence as BLAST's query: both strands, concatenated
    q: Query,
    sp: StrandParams,
    gp: GappedParams,
    tp: TbParams,
}

impl SeqSearch {
    fn new(lib: &Library, p: &SearchParams, seq: &Arc<PackedSeq>) -> Self {
        // the query reads the packed sequence itself (no byte copy)
        let q = Query::from_packed(seq.clone());
        let sc = p.scoring();
        let cp = params::derive(&sc, &q, lib.avg_len());
        let gp = GappedParams::new(&p.matrix().m, p.gap_open, p.gap_extend, p.xdrop_gap, p.min_raw_gapped_score, 2);
        let stats = params::derive_traceback(&sc, &q, &cp.valid, lib.total_len(), lib.db.num_seqs() as i32);
        let tp = search::traceback_params(p, &gp, 2, &stats);
        SeqSearch { len: seq.len(), sp: StrandParams::new(lib, p, seq), q, gp, tp }
    }

    /// A saved extension as BLAST's initial HSP (concatenated query
    /// offsets: the minus strand's context starts at len + 1).
    fn init(&self, x: &Saved) -> InitHsp {
        let at = if x.minus { self.len + 1 } else { 0 };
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
    /// whether the gapped stage saved any HSP: a group that saved none
    /// puts nothing in any tree, and whether a DP result is saved depends
    /// only on its own score, so it can neither affect another group nor
    /// be affected (at most its initial HSPs would be skipped)
    active: bool,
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
    // purged lists, then every list's traceback DPs at once on the lane
    // engine; groups come per subject, so the subject with true ambiguity
    // codes is built once for consecutive groups of it
    let mut sbs: Vec<(u32, Vec<u8>)> = Vec::new();
    let mut pending = Vec::with_capacity(kept.len());
    for ((oid, inits), (_, hsps)) in kept.into_iter().zip(results) {
        let (mut lo, mut hi) = (i64::MAX, i64::MIN);
        for h in &inits {
            (lo, hi) = (lo.min(h.q_start as i64), hi.max((h.q_start + h.length) as i64));
        }
        for h in &hsps {
            (lo, hi) = (lo.min(ctx(h.context) + h.q_off as i64), hi.max(ctx(h.context) + h.q_end as i64));
        }
        let active = !hsps.is_empty();
        let mut list = hsps;
        gapped::finish_prelim(&mut list, ss.gp.cutoff[0]);
        let mut sbi = usize::MAX;
        if !list.is_empty() {
            if sbs.last().is_none_or(|c| c.0 != oid) {
                sbs.push((oid, db.blastna(oid as usize)));
            }
            sbi = sbs.len() - 1;
        }
        pending.push((oid, inits, list, sbi, lo, hi, active));
    }
    let jobs: Vec<(&[u8], &[gapped::Hsp])> = pending.iter()
        .filter(|g| !g.2.is_empty())
        .map(|g| (&sbs[g.3].1[..], &g.2[..]))
        .collect();
    let mut traced = traceback::traceback_lists(&mut w.lanes, &ss.tp, &ss.q, &jobs).into_iter();
    let mut out = Vec::with_capacity(pending.len());
    for (oid, inits, list, _, mut lo, mut hi, active) in pending {
        let mut fin = Vec::new();
        if !list.is_empty() {
            let (f, tries) = traced.next().unwrap();
            let mut cover = |a: i64, b: i64| {
                lo = lo.min(a);
                hi = hi.max(b);
            };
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
        out.push(Ran { oid, inits, fin, lo, hi, active });
    }
    out
}

/// Merge and rerun one subject's pending groups whose footprints overlap
/// or touch (BLAST compares ends inclusively), until none do.
fn resolve(lib: &Library, ss: &SeqSearch, w: &mut Workspace, oid: u32, gs: &mut Vec<Ran>) -> (usize, usize) {
    let (mut reruns, mut rerun_inits) = (0, 0);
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
            return (reruns, rerun_inits);
        }
        reruns += rerun.len();
        rerun_inits += rerun.iter().map(|g| g.len()).sum::<usize>();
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
    /// groups merged and rerun because their footprints overlapped, and the
    /// initial HSPs those reruns repeated
    pub reruns: usize,
    pub rerun_inits: usize,
    /// active groups that reached a region edge (kept as computed, checked
    /// at the seams), and their initial HSPs
    pub seam_actives: usize,
    pub seam_inits: usize,
}

/// Initial HSPs per call of the gapped engine.
const ENGINE_BATCH: usize = 4096;

/// A region of a chain: (sequence, minus strand, strand positions).
type Region = (usize, bool, std::ops::Range<usize>);

thread_local! {
    static WORKSPACE: std::cell::RefCell<Workspace> = std::cell::RefCell::new(Workspace::default());
}

/// Group one subject's initial HSPs optimistically: those within one
/// subject length of each other.
fn modest_groups(oid: u32, ls: i64, mut inits: Vec<InitHsp>) -> Vec<(u32, Vec<InitHsp>)> {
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
}

/// Run groups a few thousand initial HSPs at a time (enough to fill the
/// lanes; per-thread work memory stays small), then merge and rerun each
/// subject's groups whose footprints overlap until none do.
fn run_resolved(lib: &Library, ss: &SeqSearch, groups: Vec<(u32, Vec<InitHsp>)>) -> (Vec<Ran>, (usize, usize)) {
    WORKSPACE.with(|w| {
        let mut w = w.borrow_mut();
        let mut ran = Vec::new();
        let mut batch: Vec<(u32, Vec<InitHsp>)> = Vec::new();
        let mut n = 0;
        for g in groups {
            n += g.1.len();
            batch.push(g);
            if n >= ENGINE_BATCH {
                ran.extend(run_groups(lib, ss, &mut w, std::mem::take(&mut batch)));
                n = 0;
            }
        }
        ran.extend(run_groups(lib, ss, &mut w, batch));
        let mut by_oid: std::collections::BTreeMap<u32, Vec<Ran>> = Default::default();
        for g in ran {
            by_oid.entry(g.oid).or_default().push(g);
        }
        let (mut out, mut rr) = (Vec::new(), (0, 0));
        for (oid, mut gs) in by_oid {
            let r = resolve(lib, ss, &mut w, oid, &mut gs);
            rr = (rr.0 + r.0, rr.1 + r.1);
            out.extend(gs);
        }
        (out, rr)
    })
}

/// One subject's results for a whole sequence, exactly and without
/// assumptions: both strands scanned for that subject alone, its initial
/// HSPs grouped with the worst-case reach, every group run.
fn recompute(lib: &Library, idx: &WordIndex, p: &SearchParams, ss: &SeqSearch, seq: &PackedSeq, oid: u32)
             -> Vec<TbHsp> {
    let reach = group_reach(ss, lib.db.len(oid as usize));
    let mut inits = Vec::new();
    for minus in [false, true] {
        scan_region_for(lib, idx, p, &ss.sp, seq, minus, 0..seq.len(), Some(oid), |x| inits.push(ss.init(&x)));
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
    WORKSPACE.with(|w| run_groups(lib, ss, &mut w.borrow_mut(), groups)).into_iter().flat_map(|g| g.fin).collect()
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
    let packed = seqs.iter().map(|s| ((), PackedSeq::from_blastna(s)));
    search_with(lib, idx, p, packed, &opts, |i, _, _, h| out.lock().unwrap()[i] = h);
    out.into_inner().unwrap()
}

/// One batch of sequences after its regions ran: what the finish needs.
struct Phase<T> {
    /// index of the batch's first sequence
    first: usize,
    /// the batch's sequences, with the caller's payloads
    items: Vec<(T, Arc<PackedSeq>)>,
    whole: Vec<Option<Vec<HitList>>>,
    searches: Vec<Option<SeqSearch>>,
    found: Vec<Vec<(u32, Vec<TbHsp>)>>,
    seams: std::collections::BTreeMap<(usize, u32), Vec<Ran>>,
    nears: std::collections::BTreeMap<(usize, u32), Vec<(i64, i64)>>,
    stats: PerfStats,
}

impl PerfStats {
    fn add(&mut self, o: &PerfStats) {
        self.recomputed += o.recomputed;
        self.reruns += o.reruns;
        self.rerun_inits += o.rerun_inits;
        self.seam_actives += o.seam_actives;
        self.seam_inits += o.seam_inits;
    }
}

/// A batch's regions (every region of every strand of its sequences, in
/// parallel) and its whole-call sequences.
fn regions_phase<T: Send + Sync>(lib: &Library, idx: &WordIndex, p: &SearchParams, items: Vec<(T, Arc<PackedSeq>)>,
                                 first: usize, opts: &PerfOptions) -> Phase<T> {
    let streamed: Vec<bool> = items.iter().map(|(_, s)| !needs_whole_call(idx, s.len())).collect();
    let whole: Vec<Option<Vec<HitList>>> = items.par_iter().zip(&streamed)
        .map(|((_, s), &st)| (!st).then(|| search::search_call(lib, p, &[&s.to_blastna()[..]]).pop().unwrap()))
        .collect();
    let searches: Vec<Option<SeqSearch>> =
        items.iter().zip(&streamed).map(|((_, s), &st)| st.then(|| SeqSearch::new(lib, p, s))).collect();
    let rl = opts.region_len.max(1);
    let regions: Vec<Region> = items.iter().enumerate()
        .filter(|(i, _)| streamed[*i])
        .flat_map(|(i, (_, s))| [false, true].into_iter().flat_map(move |m| {
            (0..s.len()).step_by(rl).map(move |a| (i, m, a..(a + rl).min(s.len())))
        }))
        .collect();
    // (never negative: interior groups of neighbouring regions must stay apart)
    let margin = |oid: u32| (lib.db.len(oid as usize) as i64 + opts.release_slack).max(0);

    // every region in parallel: final groups' results, seam HSPs, and the
    // footprints of final active groups
    let outs: Vec<(usize, Vec<(u32, Vec<TbHsp>)>, Vec<Ran>, Vec<(u32, i64, i64)>, (usize, usize, usize))> =
        regions.par_iter().map(|(i, minus, r)| {
            let (ss, seq) = (searches[*i].as_ref().unwrap(), &items[*i].1);
            let mut by_oid: std::collections::BTreeMap<u32, Vec<InitHsp>> = Default::default();
            scan_region(lib, idx, p, &ss.sp, seq, *minus, r.clone(), |x| {
                by_oid.entry(x.oid).or_default().push(ss.init(&x));
            });
            let groups: Vec<(u32, Vec<InitHsp>)> = by_oid.into_iter()
                .flat_map(|(oid, inits)| modest_groups(oid, lib.db.len(oid as usize) as i64, inits)).collect();
            let at = if *minus { seq.len() as i64 + 1 } else { 0 };
            let (lo, hi) = (at + r.start as i64, at + r.end as i64);
            let (first, last) = (r.start == 0, r.end == seq.len());
            let (mut done, mut seam, mut near) = (Vec::new(), Vec::new(), Vec::new());
            let (ran, rr) = run_resolved(lib, ss, groups);
            let mut seam_actives = 0;
            for g in ran {
                // inert groups: no results, no effect on anything
                if !g.active {
                    continue;
                }
                let m = margin(g.oid);
                if (first || g.lo > lo + m) && (last || g.hi < hi - m) {
                    near.push((g.oid, g.lo, g.hi));
                    if !g.fin.is_empty() {
                        done.push((g.oid, g.fin));
                    }
                } else {
                    // kept as computed: only rerun at the seams if it
                    // overlaps another group there
                    seam_actives += 1;
                    seam.push(g);
                }
            }
            (*i, done, seam, near, (rr.0, rr.1, seam_actives))
        }).collect();

    let mut found: Vec<Vec<(u32, Vec<TbHsp>)>> = items.iter().map(|_| Vec::new()).collect();
    let mut seams: std::collections::BTreeMap<(usize, u32), Vec<Ran>> = Default::default();
    let mut nears: std::collections::BTreeMap<(usize, u32), Vec<(i64, i64)>> = Default::default();
    let mut stats = PerfStats::default();
    for (i, done, seam, near, (r0, r1, sa)) in outs {
        stats.reruns += r0;
        stats.rerun_inits += r1;
        stats.seam_actives += sa;
        stats.seam_inits += seam.iter().map(|g| g.inits.len()).sum::<usize>();
        found[i].extend(done);
        for g in seam {
            seams.entry((i, g.oid)).or_default().push(g);
        }
        for (oid, a, b) in near {
            nears.entry((i, oid)).or_default().push((a, b));
        }
    }
    Phase { first, items, whole, searches, found, seams, nears, stats }
}

/// A batch's seams, exact fallback and ordering: each sequence's hit
/// lists, in order.
#[allow(clippy::type_complexity)]
fn finish_phase<T: Send + Sync>(lib: &Library, idx: &WordIndex, p: &SearchParams, ph: Phase<T>)
                                -> (usize, Vec<(T, Arc<PackedSeq>, Vec<HitList>)>, PerfStats) {
    let Phase { first, items, mut whole, searches, mut found, seams, nears, mut stats } = ph;
    // the seams: per sequence and subject, in parallel. An active seam
    // group must not meet a region's final active group (else: recompute
    // the subject exactly).
    // the seams, per sequence and subject in parallel: edge groups keep the
    // results their regions computed; only those whose footprints overlap
    // are merged and rerun; each is checked against the regions' final
    // active footprints (a meeting: recompute the subject exactly)
    let empty = Vec::new();
    let seam_out: Vec<(usize, u32, Vec<(u32, Vec<TbHsp>)>, bool, (usize, usize))> =
        seams.into_par_iter().map(|((i, oid), mut gs)| {
            let ss = searches[i].as_ref().unwrap();
            let rr = WORKSPACE.with(|w| resolve(lib, ss, &mut w.borrow_mut(), oid, &mut gs));
            let near = nears.get(&(i, oid)).unwrap_or(&empty);
            let ok = gs.iter().filter(|g| g.active).all(|g| !near.iter().any(|&(x, y)| g.lo <= y && x <= g.hi));
            (i, oid, gs.into_iter().filter(|g| !g.fin.is_empty()).map(|g| (g.oid, g.fin)).collect(), ok, rr)
        }).collect();
    let mut redo: Vec<(usize, u32)> = Vec::new();
    for (i, oid, d, ok, rr) in seam_out {
        stats.reruns += rr.0;
        stats.rerun_inits += rr.1;
        found[i].extend(d);
        if !ok {
            redo.push((i, oid));
        }
    }
    let redone: Vec<(usize, u32, Vec<TbHsp>)> = redo.into_par_iter()
        .map(|(i, oid)| (i, oid, recompute(lib, idx, p, searches[i].as_ref().unwrap(), &items[i].1, oid))).collect();
    for (i, oid, fin) in redone {
        found[i].retain(|g| g.0 != oid);
        if !fin.is_empty() {
            found[i].push((oid, fin));
        }
        stats.recomputed += 1;
    }
    let out = found.into_iter().zip(items).enumerate()
        .map(|(i, (f, (t, seq)))| (t, seq, whole[i].take().unwrap_or_else(|| order_groups(f)))).collect();
    (first, out, stats)
}

/// `search`, handing each sequence's hit lists to `emit`, in sequence
/// order, as each batch of sequences is finished.
///
/// Sequences go in input order, in batches: consecutive sequences until
/// the batch has work for four times the pool's threads (a large scaffold
/// is a batch of its own; small contigs share one). In a batch, every
/// region of every strand runs in parallel: it scans its seeds, groups each
/// subject's saved extensions within one subject length, runs the groups,
/// and merges and reruns those whose footprints overlap. Groups that saved
/// no gapped HSP can neither affect nor be affected by any other and are
/// dropped; an active group whose footprint stays a margin (subject length
/// + `release_slack`) inside its region is final, the others are kept as
/// computed for the seams. A batch's finish (its seams: overlapping edge
/// groups merged and rerun, each checked against the final active
/// footprints, a meeting recomputing that subject exactly; then ordering
/// and emitting) runs alongside the next batch's regions. The results are
/// BLAST's whatever the regions and batches; memory follows two batches.
pub fn search_with<T, I, F>(lib: &Library, idx: &WordIndex, p: &SearchParams, seqs: I, opts: &PerfOptions,
                           emit: F) -> PerfStats
where
    T: Send + Sync,
    I: IntoIterator<Item = (T, PackedSeq)>,
    F: Fn(usize, &T, &PackedSeq, Vec<HitList>) + Sync,
{
    let rl = opts.region_len.max(1);
    let target = 4 * rayon::current_num_threads();
    let units = |s: &PackedSeq| if needs_whole_call(idx, s.len()) { 1 } else { 2 * s.len().div_ceil(rl) };
    let mut input = seqs.into_iter().peekable();
    let mut next_index = 0;
    // the next batch: consecutive sequences until there's enough work
    let mut take_batch = || {
        let (first, mut items, mut n) = (next_index, Vec::new(), 0);
        while n < target {
            let Some((t, seq)) = input.next() else { break };
            n += units(&seq);
            items.push((t, Arc::new(seq)));
        }
        next_index += items.len();
        (!items.is_empty()).then_some((first, items))
    };
    let mut stats = PerfStats::default();
    let mut emit_all = |done: (usize, Vec<(T, Arc<PackedSeq>, Vec<HitList>)>, PerfStats)| {
        let (first, out, st) = done;
        for (j, (t, seq, h)) in out.into_iter().enumerate() {
            emit(first + j, &t, &seq, h);
        }
        stats.add(&st);
    };
    let mut pending: Option<Phase<T>> = None;
    while let Some((first, items)) = take_batch() {
        let prev = pending.take();
        let (done, next) = rayon::join(
            move || prev.map(|ph| finish_phase(lib, idx, p, ph)),
            || regions_phase(lib, idx, p, items, first, opts),
        );
        if let Some(d) = done {
            emit_all(d);
        }
        pending = Some(next);
    }
    if let Some(ph) = pending {
        emit_all(finish_phase(lib, idx, p, ph));
    }
    stats
}

/// rmblastn's tabular output for one sequence's hit lists, decoding only
/// each HSP's stretch of the query.
pub fn write_tabular(out: &mut Vec<u8>, lib: &Library, qid: &[u8], seq: &PackedSeq, hits: &[HitList]) {
    let mut window = Vec::new();
    for l in hits {
        let sb = lib.db.blastna(l.oid as usize);
        for h in &l.hsps {
            let minus = h.context == 1;
            let (a, b) = (h.q_off.max(0) as usize, h.q_end.max(0) as usize);
            window.clear();
            if minus {
                seq.decode_minus(a..b, &mut window);
            } else {
                seq.decode(a..b, &mut window);
            }
            crate::output::format_row(out, h, qid, &window, a, seq.len() as i32, minus, lib.id(l.oid), &sb);
        }
    }
}
