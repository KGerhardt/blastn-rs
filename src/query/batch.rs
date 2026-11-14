//! How rmblastn groups query sequences into searches (`rmblastn_app.cpp`).
//!
//! With no `BATCH_SIZE` in the environment, rmblastn sizes batches with
//! `CBatchSizeMixer`: sequences are added to a batch while its total length is
//! below the batch size, and after each batch the size is re-aimed at a
//! target number of saved ungapped extensions (`good_init_extends`). So the
//! batch boundaries depend on the previous batches' extension results.

/// `CBatchSizeMixer` (`blast_app_util.{hpp,cpp}`)
pub struct BatchSizeMixer {
    target_hits: i32,
    ratio: f64,
    batch_size: i32,
    max_batch_size: i32,
}

const MIX_IN: f64 = 0.3;
const MIN_BATCH_SIZE: i32 = 100;
const MIN_TARGET_HITS: i32 = 1_000_000;
/// `SplitQuery_GetChunkSize(eBlastn)`
pub const BLASTN_CHUNK_SIZE: i32 = 1_000_000;

impl BatchSizeMixer {
    /// As rmblastn sets it up for a database of `db_total_len` bases.
    pub fn for_db(db_total_len: i64) -> Self {
        Self::new(BLASTN_CHUNK_SIZE as i64, db_total_len)
    }

    /// `CBatchSizeMixer(SplitQuery_GetChunkSize(program) - 1000)` then
    /// `SetTargetHits(total / 3000)` when the database total is positive.
    /// The chunk size is a `size_t` and the maximum an `Int4`: a chunk size
    /// below 1000 gives a maximum ≤ 0 (negative: every batch reads the whole
    /// input, see [`take_batch`]).
    pub fn new(chunk_size: i64, db_total_len: i64) -> Self {
        let mut m = BatchSizeMixer {
            target_hits: 1_000_000,
            ratio: -1.0,
            batch_size: 5000,
            max_batch_size: (chunk_size as u64).wrapping_sub(1000) as i32,
        };
        if db_total_len > 0 {
            let t = (db_total_len / 3000) as i32;
            m.target_hits = t.max(MIN_TARGET_HITS);
            m.batch_size = m.target_hits / 200;
        }
        m
    }

    /// The next batch size; `hits` is the previous batch's saved extensions.
    pub fn batch_size(&mut self, hits: Option<i32>) -> i32 {
        if let Some(h) = hits {
            let r = (h as f64 + 1.0) / self.batch_size as f64;
            self.ratio = if self.ratio < 0.0 { r } else { MIX_IN * r + (1.0 - MIX_IN) * self.ratio };
            self.batch_size = c_int4(self.target_hits as f64 / self.ratio);
        }
        if self.batch_size > self.max_batch_size {
            self.batch_size = self.max_batch_size;
            self.ratio = -1.0;
        } else if self.batch_size < MIN_BATCH_SIZE {
            self.batch_size = MIN_BATCH_SIZE;
            self.ratio = -1.0;
        }
        self.batch_size
    }
}

use crate::seq::cmath::c_int as c_int4;

/// `CBlastInput::GetNextSeqBatch`: how many of `lens` (full record
/// lengths; 0 for empty records) go in the next batch. The size is held as
/// a `TSeqPos` (u32), so a negative size reads everything and 0 nothing.
pub fn take_batch(lens: &[usize], batch_size: i32) -> usize {
    let cap = batch_size as u32 as usize;
    let (mut read, mut n) = (0usize, 0);
    while n < lens.len() && read < cap {
        read += lens[n];
        n += 1;
    }
    n
}

/// `-warts-and-all`'s query parts (docs/decisions.md, "Warts mode in query
/// parts"): the records cut into at most `p` contiguous parts balanced by
/// bases, the rule of the benchmarks' disk partitions
/// (`bench/datasets/derive.py partition`). With `lens[i]` record i's length
/// as read (every record, empty ones too; masks and `-query_loc` do not
/// count), `cum_i` the sum of the lengths before it and `tot` the sum of
/// all (1 when 0), record i goes to part
/// `min(p - 1, floor((2·cum_i + lens[i]) · p / (2·tot)))`: the part holding
/// its midpoint on the cumulative-bases axis. Parts that get no record
/// (fewer records than `p`, or a record longer than a part) are left out,
/// so the result has at most `min(p, records)` ranges, each non-empty.
pub fn query_parts(lens: &[usize], p: usize) -> Vec<std::ops::Range<usize>> {
    let p = p.max(1) as u128;
    let tot = (lens.iter().map(|&l| l as u128).sum::<u128>()).max(1);
    let mut out: Vec<std::ops::Range<usize>> = Vec::new();
    let (mut cum, mut last) = (0u128, u128::MAX);
    for (i, &l) in lens.iter().enumerate() {
        let k = ((2 * cum + l as u128) * p / (2 * tot)).min(p - 1);
        match out.last_mut() {
            Some(r) if k == last => r.end = i + 1,
            _ => out.push(i..i + 1),
        }
        (last, cum) = (k, cum + l as u128);
    }
    out
}

/// `SplitQuery_GetChunkSize`: `$CHUNK_SIZE` (any task) or the task's
/// default, 5e6 for megablast and dc-megablast, else 1e6.
pub fn chunk_size(megablast_family: bool) -> Result<i64, String> {
    match std::env::var("CHUNK_SIZE") {
        Ok(v) if !v.trim().is_empty() => {
            parse_env_int(&v).map(|x| x as i64).ok_or_else(|| format!("CHUNK_SIZE: not an integer: {v:?}"))
        }
        _ => Ok(if megablast_family { 5_000_000 } else { 1_000_000 }),
    }
}

/// `NStr::StringToInt`: optional sign, decimal digits.
fn parse_env_int(v: &str) -> Option<i32> {
    crate::seq::cmath::parse_decimal(v).and_then(|x| i32::try_from(x).ok())
}

/// The batch sizes of a run (`blastn_app.cpp: Run`): `$BATCH_SIZE` when it
/// is set and non-zero (every batch that size), else the mixer.
pub struct Batcher {
    fixed: Option<i32>,
    mixer: BatchSizeMixer,
}

impl Batcher {
    /// `db_total_len`: the database (or `-subject` set) total length.
    pub fn new(megablast_family: bool, db_total_len: i64) -> Result<Self, String> {
        let fixed = match std::env::var("BATCH_SIZE") {
            Ok(v) => Some(parse_env_int(&v).ok_or_else(|| format!("BATCH_SIZE: not an integer: {v:?}"))?),
            Err(_) => None,
        }
        .filter(|&b| b != 0);
        Ok(Batcher { fixed, mixer: BatchSizeMixer::new(chunk_size(megablast_family)?, db_total_len) })
    }

    /// The first batch's size.
    pub fn first(&mut self) -> i32 {
        self.fixed.unwrap_or_else(|| self.mixer.batch_size(None))
    }

    /// The next batch's size after a batch with `extensions` saved ungapped
    /// extensions (`GetNumExtensions`; 0 after a split batch, whose chunks
    /// keep their own diagnostics).
    pub fn next(&mut self, extensions: i32) -> i32 {
        self.fixed.unwrap_or_else(|| self.mixer.batch_size(Some(extensions)))
    }

    /// Whether later batch sizes are known without search results.
    pub fn is_fixed(&self) -> bool {
        self.fixed.is_some()
    }

    /// The mixer's largest batch (`SplitQuery_GetChunkSize - 1000`, an
    /// `Int4`): the default mode's virtual batches and part cap.
    pub fn max_size(&self) -> i32 {
        self.mixer.max_batch_size
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// `derive.py partition` as written: every part, empty ones included
    fn derive_py(lens: &[usize], p: usize) -> Vec<Vec<usize>> {
        let tot = lens.iter().sum::<usize>().max(1) as u128;
        let mut parts = vec![Vec::new(); p];
        let mut cum = 0u128;
        for (i, &l) in lens.iter().enumerate() {
            let mid2 = 2 * cum + l as u128;
            parts[((mid2 * p as u128) / (2 * tot)).min(p as u128 - 1) as usize].push(i);
            cum += l as u128;
        }
        parts
    }

    #[test]
    fn query_parts_match_the_bench_partitioner() {
        let mut x = 0x9e3779b97f4a7c15u64;
        let mut rnd = move |m: u64| {
            x ^= x << 13;
            x ^= x >> 7;
            x ^= x << 17;
            x % m
        };
        for case in 0..3000 {
            let n = rnd(40) as usize;
            let lens: Vec<usize> = (0..n)
                .map(|_| match rnd(10) {
                    0 => 0,
                    1 => rnd(10_000_000) as usize,
                    _ => rnd(3000) as usize,
                })
                .collect();
            let p = 1 + rnd(if case % 2 == 0 { 8 } else { 70 }) as usize;
            let want: Vec<std::ops::Range<usize>> = derive_py(&lens, p)
                .into_iter()
                .filter(|v| !v.is_empty())
                .map(|v| {
                    assert!(v.windows(2).all(|w| w[1] == w[0] + 1), "contiguous");
                    v[0]..v[v.len() - 1] + 1
                })
                .collect();
            assert_eq!(query_parts(&lens, p), want, "lens {lens:?} p {p}");
        }
    }

    #[test]
    fn query_parts_edges() {
        // no records; one part = the whole file
        assert!(query_parts(&[], 4).is_empty());
        assert_eq!(query_parts(&[5, 6, 7], 1), vec![0..3]);
        // fewer records than parts: one record each
        assert_eq!(query_parts(&[100, 100, 100], 7), vec![0..1, 1..2, 2..3]);
        // a single huge record takes its parts; the short ones beside it
        // land where their midpoints are
        assert_eq!(query_parts(&[10, 10_000, 10], 4), vec![0..1, 1..2, 2..3]);
        assert_eq!(query_parts(&[10_000, 10, 10], 4), vec![0..1, 1..3]);
        // empty records only: everything in part 0
        assert_eq!(query_parts(&[0, 0, 0], 3), vec![0..3]);
        // balanced: 8 equal records in 4 parts
        assert_eq!(query_parts(&[50; 8], 4), vec![0..2, 2..4, 4..6, 6..8]);
    }

    /// A first batch with no saved extensions: 1e6 / (1/5000) overflows
    /// Int4, so the next batch is the minimum size, then the ratio restarts.
    #[test]
    fn overflow_clamps_to_minimum() {
        let mut m = BatchSizeMixer::for_db(15864);
        assert_eq!(m.batch_size(None), 5000);
        assert_eq!(m.batch_size(Some(0)), 100);
        assert_eq!(m.batch_size(Some(0)), BLASTN_CHUNK_SIZE - 1000);
    }

    #[test]
    fn small_chunk_sizes() {
        // CHUNK_SIZE 500: maximum -500, so the first size is -500, which as
        // TSeqPos reads every record
        let mut m = BatchSizeMixer::new(500, 0);
        let b = m.batch_size(None);
        assert_eq!(b, -500);
        assert_eq!(take_batch(&[300; 40], b), 40);
        // CHUNK_SIZE 1000: maximum 0, reads nothing
        let mut m = BatchSizeMixer::new(1000, 0);
        assert_eq!(take_batch(&[300; 40], m.batch_size(None)), 0);
    }

    #[test]
    fn forty_reads() {
        // docs/spec/query_layer.md §4 [verified]: 40 x 300 bp against the same
        // 40 reads as -subject (total 12,000): batch 0 = 17 queries
        let mut m = BatchSizeMixer::new(1_000_000, 12_000);
        assert_eq!(take_batch(&[300; 40], m.batch_size(None)), 17);
    }
}
