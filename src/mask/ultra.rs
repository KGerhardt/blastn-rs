//! ULTRA (github.com/TravisWheelerLab/ULTRA 99418b9, 1.2.2, BSD-3,
//! vendor/ULTRA) through FFI, only with `--features ultra`
//! (docs/mask_ultra_windowmasker.md §1). Each query is masked whole by one
//! single-threaded ULTRA handle per worker thread, so the result equals
//! `ultra -t 1` with the same settings and never depends on blast-rs's
//! thread count (ULTRA's own `-t` > 1 output does).

use std::ops::Range;

/// ULTRA settings blast-rs exposes. [`Default`] is the masking default of
/// mask_ultra_windowmasker.md §1.4: period 100, indels 3 (README's faster
/// configuration), ULTRA's min score −100, min units 2, automatic window.
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct UltraParams {
    /// `-p`
    pub max_period: u32,
    /// `-i` and `-d`
    pub max_indel: u32,
    /// `-s`
    pub min_score: f32,
    /// `--min_unit`
    pub min_units: u32,
    /// `--win_size`; -1 = ULTRA's automatic value (output depends on it, so
    /// it is never derived from memory or threads)
    pub window: i64,
}

impl Default for UltraParams {
    fn default() -> Self {
        UltraParams { max_period: 100, max_indel: 3, min_score: -100.0, min_units: 2, window: -1 }
    }
}

impl UltraParams {
    pub fn validate(&self) -> Result<(), String> {
        if self.max_period == 0 {
            return Err("ULTRA maximum period must be positive".into());
        }
        if self.window == 0 || self.window < -1 {
            return Err("ULTRA window must be positive".into());
        }
        Ok(())
    }
}

/// Whether this build contains ULTRA.
pub const AVAILABLE: bool = cfg!(feature = "ultra");

#[cfg(feature = "ultra")]
mod imp {
    use super::*;
    use std::cell::RefCell;
    use std::os::raw::c_void;

    #[repr(C)]
    struct Repeat {
        start: u64,
        end: u64,
        period: i32,
        score: f32,
    }

    #[repr(C)]
    struct Params {
        max_period: u32,
        max_insert: u32,
        max_delete: u32,
        min_score: f32,
        min_units: u32,
        window_size: i64,
        overlap: i64,
        at: f32,
        match_probability: f32,
    }

    unsafe extern "C" {
        fn blastrs_ultra_new(p: *const Params) -> *mut c_void;
        fn blastrs_ultra_find(h: *mut c_void, seq: *const u8, n: usize, out: *mut *mut Repeat) -> i64;
        fn blastrs_ultra_free_repeats(r: *mut Repeat);
    }

    thread_local! {
        // ULTRA's handle is large (the DP matrix); one per thread and
        // parameter set, kept for the thread's lifetime
        static HANDLES: RefCell<Vec<(UltraParams, usize)>> = const { RefCell::new(Vec::new()) };
    }

    pub fn mask(p: &UltraParams, seq: &[u8]) -> Result<Vec<Range<u32>>, String> {
        if seq.is_empty() {
            return Ok(Vec::new());
        }
        let h = HANDLES.with(|hs| {
            let mut hs = hs.borrow_mut();
            if let Some(&(_, h)) = hs.iter().find(|(q, _)| q == p) {
                return Ok(h as *mut c_void);
            }
            let cp = Params {
                max_period: p.max_period,
                max_insert: p.max_indel,
                max_delete: p.max_indel,
                min_score: p.min_score,
                min_units: p.min_units,
                window_size: p.window,
                overlap: -1,
                at: 0.5,
                match_probability: 0.7,
            };
            let h = unsafe { blastrs_ultra_new(&cp) };
            if h.is_null() {
                return Err("ULTRA could not allocate its model".to_string());
            }
            hs.push((*p, h as usize));
            Ok(h)
        })?;
        // ULTRA's alphabet: A/C/G/T, everything else unknown
        let ascii: Vec<u8> = seq
            .iter()
            .map(|&c| match c {
                b'A' | b'C' | b'G' | b'T' => c,
                b'U' => b'T',
                _ => b'N',
            })
            .collect();
        let mut out: *mut Repeat = std::ptr::null_mut();
        let n = unsafe { blastrs_ultra_find(h, ascii.as_ptr(), ascii.len(), &mut out) };
        if n < 0 {
            return Err("ULTRA failed".into());
        }
        let v = (0..n as usize)
            .map(|i| unsafe {
                let r = &*out.add(i);
                r.start as u32..r.end as u32
            })
            .collect();
        unsafe { blastrs_ultra_free_repeats(out) };
        Ok(v)
    }
}

#[cfg(feature = "ultra")]
pub use imp::mask;

#[cfg(not(feature = "ultra"))]
pub fn mask(_p: &UltraParams, _seq: &[u8]) -> Result<Vec<Range<u32>>, String> {
    Err("this blast-rs was built without the `ultra` feature (build with --features ultra)".into())
}
