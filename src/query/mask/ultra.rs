//! ULTRA (github.com/TravisWheelerLab/ULTRA 99418b9, 1.2.2, BSD-3,
//! vendor/ULTRA) through FFI, only with `--features ultra`
//! (docs/spec/mask_ultra_windowmasker.md §1). ULTRA's windows are analysed in
//! parallel on the run's rayon pool when called from one of its workers
//! (one single-threaded ULTRA handle per worker thread) and joined in window order as the single-threaded run
//! does, so the result equals `ultra -t 1 --disable_streaming_out` with the same settings and never
//! depends on the thread count (ULTRA's own `-t` > 1 output does).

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
        fn blastrs_ultra_geometry(h: *mut c_void, window_size: *mut i64, overlap: *mut i64);
        fn blastrs_ultra_window(
            h: *mut c_void,
            seq: *const u8,
            new_start: u64,
            new_len: u64,
            ov_len: u64,
            read_id: u64,
        ) -> *mut c_void;
        fn blastrs_ultra_join(h: *mut c_void, lists: *mut *mut c_void, n: usize, out: *mut *mut Repeat) -> i64;
        fn blastrs_ultra_free_repeats(r: *mut Repeat);
    }

    thread_local! {
        // ULTRA's handle is large (the DP matrix); one per thread and
        // parameter set, kept for the thread's lifetime
        static HANDLES: RefCell<Vec<(UltraParams, usize)>> = const { RefCell::new(Vec::new()) };
    }

    /// This thread's handle for `p`.
    fn handle(p: &UltraParams) -> Result<*mut c_void, String> {
        HANDLES.with(|hs| {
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
        })
    }

    /// ULTRA's windows over a sequence of `n` symbols, as its FASTA reader
    /// cuts them: `(new_start, new_len, overlap_len)`. Window k holds
    /// symbols [kW, kW+W); once kW ≥ overlap, the `min(overlap, W)` symbols
    /// before it are prepended.
    pub(super) fn windows(n: u64, w: u64, ov: u64) -> Vec<(u64, u64, u64)> {
        let mut v = Vec::new();
        let mut pos = 0;
        while pos < n {
            let len = w.min(n - pos);
            let ol = if pos > 0 && pos >= ov { ov.min(w) } else { 0 };
            v.push((pos, len, ol));
            pos += len;
        }
        v
    }

    /// ULTRA's repeats of `seq`, equal to `ultra -t 1 --disable_streaming_out`
    /// on that record alone: the windows are analysed (in parallel when
    /// called on a worker of the run's pool, one handle per worker; else on
    /// this thread), then joined on this thread in window order.
    pub fn mask(p: &UltraParams, seq: &[u8]) -> Result<Vec<Range<u32>>, String> {
        use rayon::prelude::*;
        if seq.is_empty() {
            return Ok(Vec::new());
        }
        // ULTRA's alphabet: A/C/G/T, everything else unknown
        let ascii: Vec<u8> = seq
            .iter()
            .map(|&c| match c {
                b'A' | b'C' | b'G' | b'T' => c,
                b'U' => b'T',
                _ => b'N',
            })
            .collect();
        let master = handle(p)?;
        let (mut w, mut ov) = (0i64, 0i64);
        unsafe { blastrs_ultra_geometry(master, &mut w, &mut ov) };
        let wins = windows(ascii.len() as u64, w as u64, ov as u64);
        let window = |(i, &(start, len, ol)): (usize, &(u64, u64, u64))| {
            let h = handle(p)?;
            let l = unsafe { blastrs_ultra_window(h, ascii.as_ptr(), start, len, ol, i as u64) };
            if l.is_null() { Err("ULTRA failed".to_string()) } else { Ok(l as usize) }
        };
        // windows in parallel only inside the run's pool: one handle per
        // worker, so memory is bounded by the run's threads. Outside a pool
        // (one thread) rayon would fall back to its global pool, one thread
        // and one handle per CPU.
        let lists: Vec<usize> = if rayon::current_thread_index().is_some() {
            wins.par_iter().enumerate().map(window).collect::<Result<_, String>>()?
        } else {
            wins.iter().enumerate().map(window).collect::<Result<_, String>>()?
        };
        let mut lists: Vec<*mut c_void> = lists.into_iter().map(|x| x as *mut c_void).collect();
        let mut out: *mut Repeat = std::ptr::null_mut();
        let n = unsafe { blastrs_ultra_join(master, lists.as_mut_ptr(), lists.len(), &mut out) };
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
