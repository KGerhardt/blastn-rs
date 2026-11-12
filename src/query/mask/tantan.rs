//! tantan (gitlab.com/mcfrith/tantan 7b3a4d4, GPL-3.0-or-later,
//! vendor/tantan) through FFI, only with `--features tantan`. Masks every
//! position whose repeat probability is at least `min_mask_prob`, as
//! `tantan -f 3` (BED) reports it for DNA with the same `-w -r -e -d -i -j
//! -a -b -s`.

use std::ops::Range;

/// tantan's DNA defaults (mcf_tantan_options.cc; masking output type).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct TantanParams {
    /// `-w`
    pub max_period: i32,
    /// `-r`
    pub repeat_prob: f64,
    /// `-e`
    pub repeat_end_prob: f64,
    /// `-d`
    pub period_decay: f64,
    /// `-i`
    pub match_score: i32,
    /// `-j` (0 = infinite)
    pub mismatch_cost: i32,
    /// `-a`
    pub gap_existence: i32,
    /// `-b` (0 = no gaps)
    pub gap_extension: i32,
    /// `-s`
    pub min_mask_prob: f64,
}

impl Default for TantanParams {
    fn default() -> Self {
        TantanParams {
            max_period: 100,
            repeat_prob: 0.005,
            repeat_end_prob: 0.05,
            period_decay: 0.9,
            match_score: 1,
            mismatch_cost: 1,
            gap_existence: 0,
            gap_extension: 0,
            min_mask_prob: 0.5,
        }
    }
}

impl TantanParams {
    /// tantan's own option checks (mcf_tantan_options.cc).
    pub fn validate(&self) -> Result<(), String> {
        if self.max_period <= 0 {
            return Err("tantan maximum period must be positive".into());
        }
        if !(0.0..1.0).contains(&self.repeat_prob) {
            return Err("tantan repeat probability must be in [0, 1)".into());
        }
        if !(0.0..=1.0).contains(&self.repeat_end_prob) {
            return Err("tantan repeat end probability must be in [0, 1]".into());
        }
        if !(self.period_decay > 0.0 && self.period_decay <= 1.0) {
            return Err("tantan period decay must be in (0, 1]".into());
        }
        if self.match_score <= 0 || self.mismatch_cost < 0 || self.gap_extension < 0 {
            return Err("tantan scores must be positive".into());
        }
        if self.gap_extension > 0 && self.gap_existence + self.gap_extension <= 0 {
            return Err("tantan gap existence + extension cost is too low".into());
        }
        Ok(())
    }
}

#[cfg(feature = "tantan")]
mod ffi {
    unsafe extern "C" {
        #[allow(clippy::too_many_arguments)]
        pub fn blastrs_tantan_probabilities(
            ascii: *const u8,
            len: usize,
            max_cycle_length: i32,
            repeat_prob: f64,
            repeat_end_prob: f64,
            repeat_offset_prob_decay: f64,
            match_score: i32,
            mismatch_cost: i32,
            gap_existence_cost: i32,
            gap_extension_cost: i32,
            probabilities: *mut f32,
        ) -> i32;
    }
}

/// Whether this build contains tantan.
pub const AVAILABLE: bool = cfg!(feature = "tantan");

/// tantan's masked tracts of `seq` (IUPAC), sorted, half-open.
#[cfg(feature = "tantan")]
pub fn mask(p: &TantanParams, seq: &[u8]) -> Result<Vec<Range<u32>>, String> {
    let mut prob = vec![0f32; seq.len()];
    let mismatch = if p.mismatch_cost == 0 { i32::MAX } else { p.mismatch_cost };
    let rc = unsafe {
        ffi::blastrs_tantan_probabilities(
            seq.as_ptr(),
            seq.len(),
            p.max_period,
            p.repeat_prob,
            p.repeat_end_prob,
            p.period_decay,
            p.match_score,
            mismatch,
            p.gap_existence,
            p.gap_extension,
            prob.as_mut_ptr(),
        )
    };
    if rc != 0 {
        return Err("tantan can't calculate probabilities for this score matrix".into());
    }
    // tantan_app.cc writeBed: runs of probability >= -s
    let mut out = Vec::new();
    let mut beg: Option<usize> = None;
    for (i, &x) in prob.iter().enumerate() {
        if f64::from(x) >= p.min_mask_prob {
            beg.get_or_insert(i);
        } else if let Some(b) = beg.take() {
            out.push(b as u32..i as u32);
        }
    }
    if let Some(b) = beg {
        out.push(b as u32..seq.len() as u32);
    }
    Ok(out)
}

#[cfg(not(feature = "tantan"))]
pub fn mask(_p: &TantanParams, _seq: &[u8]) -> Result<Vec<Range<u32>>, String> {
    Err("this blast-rs was built without the `tantan` feature (GPL-3; build with --features tantan)".into())
}
