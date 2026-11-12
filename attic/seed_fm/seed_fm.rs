//! Track B seeding experiment: BLAST 2.17 blastn's contiguous word hits
//! (what `BlastNaWordFinder` hands the diagonal routine, after the
//! extender) found with FM-indexes over the database, then put back in
//! BLAST's order. Findings: docs/research/seed_fm_findings.md.
//!
//! **Index:** one FM-index per block of subject chunks (`seqdb::chunks`:
//! 5 Mb, 100-base overlap), so every occurrence comes out in the
//! chunk-relative coordinates of BLAST's scan grid, and the overlap is
//! indexed (and seeded) once per chunk, as BLAST scans it.
//!
//! **What is searched:** not the lookup words (`lut` long, far too many
//! random occurrences) but full words (`word_size` long). Every seed BLAST
//! reports is backed by an exact `word_size` match inside the chunk that
//! contains its lookup hit, and every such match contains exactly one scan
//! position `p` (positions are `step = word_size - lut + 1` apart and a
//! word holds `step` lookup windows). So: find all word matches
//! `(a, s)`, map each to `p = ⌈s/step⌉·step`, `qo = a + p - s`, dedupe
//! `(chunk, p, qo)`, and run BLAST's extender (from `seed.rs`) on each,
//! which decides where the word is reported.
//! - Direct / Exact (MB and Na tables): the word must match the blastna
//!   query (ambiguity codes and sentinels never match).
//! - SmallNa extenders compare against the compressed query, where an
//!   ambiguous base reads as `code & 3`; only the lookup window must be
//!   unambiguous. Searched in that alphabet, filtered on the window.
//! - `s_BlastSmallNaExtendAlignedOneByte` skips its right check when the
//!   lookup word ends at the query's end, accepting a hit without a full
//!   word; that lookup word is searched on its own.
//!
//! **Order:** chunk (OID, then chunk), scan position `p`, then the lookup
//! chain (MB: query offset descending; SmallNa / Na: ascending), on the
//! lookup hit's query offset `qo`, not the reported one.

use crate::blastdb::NuclDb;
use crate::fmindex::{Fm, Stats as FmStats};
use crate::query::Query;
use crate::seed::{self, CompressedQuery, Extender, LutType, SeedParams};
use crate::seqdb;
use rayon::prelude::*;
use std::time::{Duration, Instant};

/// A subject chunk as BLAST searches it.
#[derive(Clone, Debug)]
pub struct ChunkInfo {
    pub oid: u32,
    /// index among the subject's chunks
    pub index: u32,
    pub offset: u32,
    pub len: u32,
}

/// How chunks are grouped into FM-indexes.
#[derive(Clone, Copy, Debug)]
pub enum Layout {
    /// one index per chunk (a subject under 5 Mb is one chunk)
    Chunk,
    /// consecutive chunks packed into indexes of at least this many bases
    Pack(usize),
    /// one index for the whole database
    Volume,
}

pub struct Block {
    pub fm: Fm,
    /// (chunk id, text position of the chunk's first base), ascending
    segs: Vec<(u32, u32)>,
}

pub struct FmDb {
    pub chunks: Vec<ChunkInfo>,
    pub blocks: Vec<Block>,
}

impl FmDb {
    pub fn build(db: &NuclDb, layout: Layout, sample: usize, threads: usize) -> FmDb {
        let mut chunks = Vec::new();
        for oid in 0..db.num_seqs() {
            for c in seqdb::chunks(db.len(oid) as i32, &[]) {
                chunks.push(ChunkInfo { oid: oid as u32, index: c.index as u32, offset: c.offset as u32,
                                        len: c.length as u32 });
            }
        }
        let mut groups: Vec<Vec<u32>> = Vec::new();
        let mut size = usize::MAX;
        for (i, c) in chunks.iter().enumerate() {
            let fits = match layout {
                Layout::Chunk => false,
                Layout::Pack(max) => size < max,
                Layout::Volume => !groups.is_empty(),
            };
            if !fits {
                groups.push(Vec::new());
                size = 0;
            }
            groups.last_mut().unwrap().push(i as u32);
            size += c.len as usize;
        }
        let pool = rayon::ThreadPoolBuilder::new().num_threads(threads).build().unwrap();
        let blocks = pool.install(|| {
            groups
                .par_iter()
                .map(|g| {
                    let segs: Vec<&[u8]> = g
                        .iter()
                        .map(|&i| {
                            let c = &chunks[i as usize];
                            &db.bases(c.oid as usize)[c.offset as usize..(c.offset + c.len) as usize]
                        })
                        .collect();
                    let mut starts = Vec::with_capacity(g.len());
                    let mut at = 0u32;
                    for (&i, s) in g.iter().zip(&segs) {
                        starts.push((i, at));
                        at += s.len() as u32 + 1;
                    }
                    Block { fm: Fm::build(&segs, sample), segs: starts }
                })
                .collect()
        });
        FmDb { chunks, blocks }
    }

    pub fn bytes(&self) -> usize {
        self.blocks.iter().map(|b| b.fm.bytes() + b.segs.len() * 8).sum::<usize>() + self.chunks.len() * 16
    }
}

/// One seed as the diagonal routine receives it, with its scan position
/// and lookup query offset.
#[derive(Clone, Copy, Debug, PartialEq, Eq)]
pub struct Seed {
    pub chunk: u32,
    /// scan position (chunk-relative)
    pub p: u32,
    /// query offset of the lookup hit (the chain entry)
    pub qo: u32,
    /// reported offsets, after the extender (s chunk-relative)
    pub q_off: u32,
    pub s_off: u32,
}

#[derive(Default, Debug, Clone)]
pub struct Stats {
    pub windows: u64,
    pub keys: u64,
    pub keys_found: u64,
    pub occurrences: u64,
    pub candidates: u64,
    pub seeds: u64,
    pub fm: FmStats,
    pub max_occ: u64,
    pub t_words: Duration,
    pub t_search: Duration,
    pub t_extend: Duration,
}

/// Is every base of q_off `qo..qo + lut` unambiguous?
fn clean_lut(q: &Query, lut: usize) -> Vec<bool> {
    let n = q.blast_len();
    let mut clean = vec![false; n + 1];
    for c in &q.contexts {
        let mut run = 0;
        for i in 0..c.len {
            run = if q.at(c.start + i) < 4 { run + 1 } else { 0 };
            if run >= lut {
                clean[c.start + i + 1 - lut] = true;
            }
        }
    }
    clean
}

/// BLAST's seeds for one query batch, in BLAST's order, over every chunk.
pub fn find_seeds(db: &NuclDb, idx: &FmDb, q: &Query, p: &SeedParams, st: &mut Stats) -> Vec<Seed> {
    let t0 = Instant::now();
    let (ws, lut, step) = (p.word_size, p.lut, p.step);
    assert!(ws <= 32);
    let small = matches!(p.extender, Extender::Small | Extender::SmallOneByte);
    let clean = clean_lut(q, lut);
    let mask = if ws == 32 { u64::MAX } else { (1u64 << (2 * ws)) - 1 };

    // every searchable word: (key, query start)
    let mut words: Vec<(u64, u32)> = Vec::new();
    for c in &q.contexts {
        if c.len < ws {
            continue;
        }
        let (mut key, mut run) = (0u64, 0usize);
        for i in 0..c.len {
            let b = q.at(c.start + i);
            let b = if small {
                b & 3
            } else if b < 4 {
                b
            } else {
                run = 0;
                continue;
            };
            key = ((key << 2) | b as u64) & mask;
            run += 1;
            if run >= ws {
                let a = c.start + i + 1 - ws;
                if !small || (a..=a + ws - lut).any(|qo| clean[qo]) {
                    words.push((key, a as u32));
                }
            }
        }
    }
    words.sort_unstable();
    st.windows += words.len() as u64;

    // the extra lookup word of AlignedOneByte's end-of-query rule
    // ablation switches for the findings (never set in normal use)
    let no_tail = std::env::var_os("SEED_FM_NO_TAIL").is_some();
    let global_grid = std::env::var_os("SEED_FM_GLOBAL_GRID").is_some();
    let tail: Option<(u64, u32)> = (p.extender == Extender::SmallOneByte && !no_tail)
        .then(|| {
            let qo = q.blast_len() - lut;
            let c = q.contexts.last()?;
            (c.len >= ws && clean[qo]).then(|| {
                let key = (0..lut).fold(0u64, |k, i| k << 2 | q.at(qo + i) as u64);
                (key, qo as u32)
            })
        })
        .flatten();
    st.t_words += t0.elapsed();

    let t1 = Instant::now();
    let mut cand: Vec<(u32, u32, u32)> = Vec::new();
    let mut rows_buf = Vec::new();
    for b in &idx.blocks {
        let fm = &b.fm;
        let search = |key: u64, len: usize, st: &mut Stats| -> (u32, u32) {
            let (mut l, mut r) = fm.base_rows((key & 3) as usize);
            for i in 1..len {
                if l >= r {
                    break;
                }
                st.fm.lf_search += 1;
                (l, r) = fm.step((key >> (2 * i) & 3) as usize, l, r);
            }
            (l, r)
        };
        let locate = |l: u32, r: u32, st: &mut Stats, out: &mut Vec<(u32, u32)>| {
            out.clear();
            for row in l..r {
                let pos = fm.locate(row as usize, &mut st.fm);
                let k = b.segs.partition_point(|s| s.1 <= pos) - 1;
                out.push((b.segs[k].0, pos - b.segs[k].1));
            }
        };
        let mut i = 0;
        while i < words.len() {
            let key = words[i].0;
            let j = i + words[i..].partition_point(|w| w.0 == key);
            st.keys += 1;
            let (l, r) = search(key, ws, st);
            if l < r {
                st.keys_found += 1;
                st.occurrences += (r - l) as u64;
                st.max_occ = st.max_occ.max((r - l) as u64);
                locate(l, r, st, &mut rows_buf);
                for &(chunk, s) in &rows_buf {
                    let pp = if global_grid {
                        // the grid of the whole subject, not the chunk's
                        let off = idx.chunks[chunk as usize].offset;
                        (s + off).div_ceil(step as u32) * step as u32 - off
                    } else {
                        s.div_ceil(step as u32) * step as u32
                    };
                    for w in &words[i..j] {
                        let qo = w.1 + (pp - s);
                        if !small || clean[qo as usize] {
                            cand.push((chunk, pp, qo));
                        }
                    }
                }
            }
            i = j;
        }
        if let Some((key, qo)) = tail {
            let (l, r) = search(key, lut, st);
            if l < r {
                locate(l, r, st, &mut rows_buf);
                for &(chunk, s) in &rows_buf {
                    let len = idx.chunks[chunk as usize].len;
                    if s % step as u32 == 0 && s + lut as u32 <= len {
                        cand.push((chunk, s, qo));
                    }
                }
            }
        }
    }
    st.t_search += t1.elapsed();

    let t2 = Instant::now();
    if p.table == LutType::Mb {
        cand.sort_unstable_by(|a, b| (a.0, a.1, b.2).cmp(&(b.0, b.1, a.2)));
    } else {
        cand.sort_unstable();
    }
    cand.dedup();
    st.candidates += cand.len() as u64;
    let cq = CompressedQuery::new(q);
    let mut out = Vec::with_capacity(cand.len());
    for &(chunk, pp, qo) in &cand {
        let c = &idx.chunks[chunk as usize];
        let packed = &db.packed(c.oid as usize)[c.offset as usize / 4..];
        let (s_len, qo_u, s_u) = (c.len as usize, qo as usize, pp as usize);
        let r = match p.extender {
            Extender::Direct => Some((qo_u, s_u)),
            Extender::Exact => seed::extend_exact(q, packed, s_len, qo_u, s_u, p),
            Extender::SmallOneByte => seed::extend_small_one_byte(q, &cq, packed, s_len, qo_u, s_u, p),
            Extender::Small => seed::extend_small(q, &cq, packed, s_len, qo_u, s_u, p),
        };
        if let Some((qq, ss)) = r {
            out.push(Seed { chunk, p: pp, qo, q_off: qq as u32, s_off: ss as u32 });
        }
    }
    st.seeds += out.len() as u64;
    st.t_extend += t2.elapsed();
    out
}
