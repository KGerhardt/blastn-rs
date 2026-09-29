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
        let mut m = BatchSizeMixer {
            target_hits: 1_000_000,
            ratio: -1.0,
            batch_size: 5000,
            max_batch_size: BLASTN_CHUNK_SIZE - 1000,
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

/// `CBlastInput::GetNextSeqBatch`: how many of `lens` go in the next batch.
pub fn take_batch(lens: &[usize], batch_size: i32) -> usize {
    let (mut read, mut n) = (0usize, 0);
    while n < lens.len() && read < batch_size.max(0) as usize {
        read += lens[n];
        n += 1;
    }
    n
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
}
