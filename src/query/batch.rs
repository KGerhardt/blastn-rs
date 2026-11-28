//! Query batching as in rmblastn_app.cpp.
//!
//! Without BATCH_SIZE in the environment, batches are sized by
//! `CBatchSizeMixer`, which retunes the size after each batch towards a
//! target number of saved ungapped extensions. Batch boundaries therefore
//! depend on earlier search results.

/// Port of `CBatchSizeMixer` (blast_app_util.cpp).
pub struct BatchSizeMixer {
    target_hits: i32,
    ratio: f64,
    batch_size: i32,
    max_batch_size: i32,
}

const MIX_IN: f64 = 0.3;
const MIN_BATCH_SIZE: i32 = 100;
const MIN_TARGET_HITS: i32 = 1_000_000;
pub const BLASTN_CHUNK_SIZE: i32 = 1_000_000;

impl BatchSizeMixer {
    pub fn for_db(db_total_len: i64) -> Self {
        Self::new(BLASTN_CHUNK_SIZE as i64, db_total_len)
    }

    /// The maximum is chunk_size - 1000 truncated to Int4 as in BLAST, so a
    /// chunk size below 1000 gives a maximum <= 0 (see `take_batch`).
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

    /// `hits` is the previous batch's saved extension count.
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

/// Number of records that go in the next batch (`CBlastInput::GetNextSeqBatch`).
/// BLAST holds the size as an unsigned `TSeqPos`, so a negative size reads
/// everything and 0 reads nothing.
pub fn take_batch(lens: &[usize], batch_size: i32) -> usize {
    let cap = batch_size as u32 as usize;
    let (mut read, mut n) = (0usize, 0);
    while n < lens.len() && read < cap {
        read += lens[n];
        n += 1;
    }
    n
}

/// Splits records into at most `p` contiguous parts of roughly equal bases,
/// used by -warts-and-all. Each record goes to the part containing its
/// midpoint on the cumulative length axis, using raw record lengths. Empty
/// parts are dropped. This must match the benchmark dataset builder (derive.py), which
/// builds the on-disk partitions we compare against.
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

/// `SplitQuery_GetChunkSize`: CHUNK_SIZE from the environment, else 5e6
/// for megablast and dc-megablast and 1e6 otherwise.
pub fn chunk_size(megablast_family: bool) -> Result<i64, String> {
    match std::env::var("CHUNK_SIZE") {
        Ok(v) if !v.trim().is_empty() => {
            parse_env_int(&v).map(|x| x as i64).ok_or_else(|| format!("CHUNK_SIZE: not an integer: {v:?}"))
        }
        _ => Ok(if megablast_family { 5_000_000 } else { 1_000_000 }),
    }
}

/// Same rules as `NStr::StringToInt`.
fn parse_env_int(v: &str) -> Option<i32> {
    crate::seq::cmath::parse_decimal(v).and_then(|x| i32::try_from(x).ok())
}

/// Batch sizes for a run: a fixed BATCH_SIZE when set and non-zero,
/// otherwise the mixer (blastn_app.cpp, `Run`).
pub struct Batcher {
    fixed: Option<i32>,
    mixer: BatchSizeMixer,
}

impl Batcher {
    pub fn new(megablast_family: bool, db_total_len: i64) -> Result<Self, String> {
        let fixed = match std::env::var("BATCH_SIZE") {
            Ok(v) => Some(parse_env_int(&v).ok_or_else(|| format!("BATCH_SIZE: not an integer: {v:?}"))?),
            Err(_) => None,
        }
        .filter(|&b| b != 0);
        Ok(Batcher { fixed, mixer: BatchSizeMixer::new(chunk_size(megablast_family)?, db_total_len) })
    }

    pub fn first(&mut self) -> i32 {
        self.fixed.unwrap_or_else(|| self.mixer.batch_size(None))
    }

    /// `extensions` is the previous batch's `GetNumExtensions`, which is 0
    /// after a split batch.
    pub fn next(&mut self, extensions: i32) -> i32 {
        self.fixed.unwrap_or_else(|| self.mixer.batch_size(Some(extensions)))
    }

    pub fn is_fixed(&self) -> bool {
        self.fixed.is_some()
    }

    /// Largest batch the mixer allows (chunk size - 1000).
    pub fn max_size(&self) -> i32 {
        self.mixer.max_batch_size
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    /// Direct transcription of derive.py, keeping empty parts.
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
        // no records, and a single part
        assert!(query_parts(&[], 4).is_empty());
        assert_eq!(query_parts(&[5, 6, 7], 1), vec![0..3]);
        // fewer records than parts: one record each
        assert_eq!(query_parts(&[100, 100, 100], 7), vec![0..1, 1..2, 2..3]);
        // short records beside a huge one land where their midpoints are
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
        // CHUNK_SIZE 500 gives a maximum of -500, which reads every record
        let mut m = BatchSizeMixer::new(500, 0);
        let b = m.batch_size(None);
        assert_eq!(b, -500);
        assert_eq!(take_batch(&[300; 40], b), 40);
        // CHUNK_SIZE 1000 gives a maximum of 0, which reads nothing
        let mut m = BatchSizeMixer::new(1000, 0);
        assert_eq!(take_batch(&[300; 40], m.batch_size(None)), 0);
    }

    #[test]
    fn forty_reads() {
        // Checked against rmblastn: 40 x 300 bp queries with the same reads
        // as -subject give a first batch of 17 queries.
        let mut m = BatchSizeMixer::new(1_000_000, 12_000);
        assert_eq!(take_batch(&[300; 40], m.batch_size(None)), 17);
    }
}
