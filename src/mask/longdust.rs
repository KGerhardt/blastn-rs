//! longdust (lh3/longdust 1.4-r97, MIT, vendor/longdust) through FFI: long
//! low-complexity regions. Masks the union of both strands (`ld_dust2`, the
//! CLI's default) unless `forward_only` (`-f`). Equals `longdust` run with
//! the same `-k -w -t -e -g -s` on each record.

use std::cell::RefCell;
use std::ops::Range;
use std::os::raw::c_void;

#[repr(C)]
#[derive(Clone, Copy, Debug, PartialEq)]
struct LdOpt {
    kmer: i32,
    ws: i32,
    xdrop_len: i32,
    approx: i32,
    min_start_cnt: i32,
    thres: f64,
    gc: f64,
}

#[repr(C)]
struct LdIntv {
    st: i64,
    en: i64,
}

unsafe extern "C" {
    fn ld_opt_init(opt: *mut LdOpt);
    fn ld_data_init(km: *mut c_void, opt: *const LdOpt) -> *mut c_void;
    fn ld_data_destroy(ld: *mut c_void);
    fn ld_dust1(ld: *mut c_void, len: i64, seq: *const u8);
    fn ld_dust2(ld: *mut c_void, len: i64, seq: *const u8);
    fn ld_get_intv(ld: *const c_void, n: *mut i64) -> *const LdIntv;
}

/// longdust's parameters; [`Default`] is `ld_opt_init` (k 7, w 5000,
/// t 0.6, e 50, s 3, no GC correction).
#[derive(Clone, Copy, Debug, PartialEq)]
pub struct LongdustParams {
    pub kmer: i32,
    pub window: i32,
    pub threshold: f64,
    pub xdrop: i32,
    /// genome GC content for the background model; ≤ 0 or ≥ 1 disables it
    pub gc: f64,
    pub min_start_cnt: i32,
    pub approx: bool,
    pub forward_only: bool,
}

impl Default for LongdustParams {
    fn default() -> Self {
        let mut o = LdOpt { kmer: 0, ws: 0, xdrop_len: 0, approx: 0, min_start_cnt: 0, thres: 0.0, gc: 0.0 };
        unsafe { ld_opt_init(&mut o) };
        LongdustParams {
            kmer: o.kmer,
            window: o.ws,
            threshold: o.thres,
            xdrop: o.xdrop_len,
            gc: o.gc,
            min_start_cnt: o.min_start_cnt,
            approx: o.approx != 0,
            forward_only: false,
        }
    }
}

impl LongdustParams {
    /// The ranges longdust's own code asserts or relies on.
    pub fn validate(&self) -> Result<(), String> {
        if !(1..=15).contains(&self.kmer) {
            return Err(format!("longdust k-mer length {} must be in 1..=15", self.kmer));
        }
        if !(1..0xffff).contains(&self.window) {
            return Err(format!("longdust window {} must be in 1..=65534", self.window));
        }
        Ok(())
    }

    fn opt(&self) -> LdOpt {
        LdOpt {
            kmer: self.kmer,
            ws: self.window,
            xdrop_len: self.xdrop,
            approx: self.approx as i32,
            // main.c: values below 2 become 2
            min_start_cnt: self.min_start_cnt.max(2),
            thres: self.threshold,
            gc: self.gc,
        }
    }
}

/// One `ld_data_t` per thread, rebuilt when the parameters change; the
/// boxed options outlive it (`ld_data_init` keeps the pointer).
struct Buf {
    opt: Box<LdOpt>,
    ld: *mut c_void,
}

impl Drop for Buf {
    fn drop(&mut self) {
        unsafe { ld_data_destroy(self.ld) }
    }
}

thread_local! {
    static BUF: RefCell<Option<Buf>> = const { RefCell::new(None) };
}

/// longdust intervals of `seq` (IUPAC; non-ACGT letters are breaks),
/// sorted, half-open.
pub fn mask(p: &LongdustParams, seq: &[u8]) -> Vec<Range<u32>> {
    if seq.is_empty() {
        return Vec::new();
    }
    let opt = p.opt();
    BUF.with(|b| {
        let mut b = b.borrow_mut();
        if b.as_ref().is_none_or(|x| *x.opt != opt) {
            *b = None;
            let opt = Box::new(opt);
            let ld = unsafe { ld_data_init(std::ptr::null_mut(), &*opt) };
            *b = Some(Buf { opt, ld });
        }
        let ld = b.as_ref().unwrap().ld;
        let mut n = 0i64;
        unsafe {
            if p.forward_only {
                ld_dust1(ld, seq.len() as i64, seq.as_ptr());
            } else {
                ld_dust2(ld, seq.len() as i64, seq.as_ptr());
            }
            let iv = ld_get_intv(ld, &mut n);
            (0..n as usize).map(|i| (*iv.add(i)).st as u32..(*iv.add(i)).en as u32).collect()
        }
    })
}
