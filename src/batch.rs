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

/// C's `(Int4)` cast of a double as rmblastn's x86-64 build executes it
/// (`cvttsd2si`): truncation, and INT_MIN when out of range. After a batch
/// with almost no saved extensions, `target / ratio` overflows (e.g. 1e6 /
/// (1/5000) = 5e9), becomes INT_MIN, and the next batch size is clamped to
/// the minimum, 100, rather than the maximum.
fn c_int4(x: f64) -> i32 {
    if x.is_nan() || x >= 2147483648.0 || x < -2147483648.0 { i32::MIN } else { x as i32 }
}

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
    crate::blastn::args::parse_decimal(v).and_then(|x| i32::try_from(x).ok())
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
}

#[cfg(test)]
mod tests {
    use super::*;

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
