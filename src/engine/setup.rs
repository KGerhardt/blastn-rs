//! Per setup: the lookup table, and the gapped stage's parameters.

#![allow(unused_imports)]
use super::*;

pub(crate) struct GapSetup {
    pub(crate) gp: GappedParams,
    pub(crate) cut: (i32, i32, u64),
}


pub(crate) fn build_lookup(q: &crate::query::Query, o: &crate::blastn::options::CoreOptions, segs: &[(i64, i64)]) -> Result<Lookup, String> {
    let ws = o.word_size as usize;
    Ok(if o.mb_template_length > 0 {
        let len = o.mb_template_length as usize;
        let ts = match o.mb_template_type {
            2 => vec![Template::get(ws, len, 0), Template::get(ws, len, 1)],
            t => vec![Template::get(ws, len, t as u8)],
        };
        let ts: Vec<Template> = ts.into_iter().collect::<Option<_>>().ok_or("no such discontiguous template")?;
        Lookup::discontiguous(q, ws, ts, segs)
    } else {
        Lookup::contiguous(q, ws, segs)
    })
}

