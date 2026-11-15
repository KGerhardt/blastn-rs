//! Spilling a finished part's hit lists to disk while it waits for its
//! commit ([`super::run_plan`]): a helper's part that finishes ahead of
//! the caller keeps its batches until the caller reaches it, and a slow
//! head part can leave many parts' results waiting. Past a size threshold
//! a part's batches go to a file in the spill directory (by default where
//! the output goes: work files stay in the working directory, never on
//! node-local tmp) and are read back at the commit, so memory stays
//! bounded by the parts in flight. The file holds the hit lists exactly
//! (a private binary layout, read back by this process only) and is
//! removed when read back or dropped.

use std::io::{BufReader, BufWriter, Read, Write};
use std::ops::Range;
use std::path::{Path, PathBuf};

use crate::hits::{HitList, QueryHits};
use crate::traceback::TbHsp;

/// Where and when held parts spill.
#[derive(Clone, Debug)]
pub struct Spill {
    /// the directory for the spill files
    pub dir: PathBuf,
    /// a part's held hit lists spill once their estimated size reaches
    /// this many bytes (0: every held part)
    pub bytes: usize,
}

impl Spill {
    /// The default threshold (64 MiB per held part), or
    /// `BLAST_RS_SPILL_BYTES` (tests).
    pub fn default_bytes() -> usize {
        std::env::var("BLAST_RS_SPILL_BYTES").ok().and_then(|v| v.parse().ok()).unwrap_or(64 << 20)
    }

    /// The spill directory beside `out` (a file path; `-` or empty: the
    /// working directory).
    pub fn beside(out: &str) -> Spill {
        let dir = match Path::new(out).parent() {
            Some(p) if !out.is_empty() && out != "-" && !p.as_os_str().is_empty() => p.to_path_buf(),
            _ => PathBuf::from("."),
        };
        Spill { dir, bytes: Spill::default_bytes() }
    }
}

/// A part's batches: `(records, hit lists)` in commit order.
pub(crate) type Batches = Vec<(Range<usize>, Vec<QueryHits>)>;

/// The estimated heap size of `hits` (what holding them costs).
pub(crate) fn size_of(hits: &[QueryHits]) -> usize {
    hits.iter()
        .map(|q| {
            64 + q
                .lists
                .iter()
                .map(|l| {
                    32 + l.hsps.iter().map(|h| std::mem::size_of::<TbHsp>() + h.edit.as_ref().map_or(0, |e| 8 * e.len())).sum::<usize>()
                })
                .sum::<usize>()
        })
        .sum()
}

/// A spilled part: its file, removed on drop.
pub(crate) struct SpillFile {
    path: PathBuf,
    w: Option<BufWriter<std::fs::File>>,
    pub(crate) bytes: u64,
}

static SEQ: std::sync::atomic::AtomicU64 = std::sync::atomic::AtomicU64::new(0);

impl SpillFile {
    pub(crate) fn create(s: &Spill) -> Result<SpillFile, String> {
        let n = SEQ.fetch_add(1, std::sync::atomic::Ordering::Relaxed);
        let path = s.dir.join(format!(".blast-rs-spill.{}.{n}", std::process::id()));
        let f = std::fs::OpenOptions::new()
            .write(true)
            .create_new(true)
            .open(&path)
            .map_err(|e| format!("spill file {}: {e}", path.display()))?;
        Ok(SpillFile { path, w: Some(BufWriter::with_capacity(1 << 20, f)), bytes: 0 })
    }

    /// Appends one batch.
    pub(crate) fn push(&mut self, range: Range<usize>, hits: &[QueryHits]) -> Result<(), String> {
        let mut b = Vec::with_capacity(size_of(hits) / 2 + 32);
        encode(&mut b, range, hits);
        self.bytes += b.len() as u64;
        let w = self.w.as_mut().expect("spill file open");
        w.write_all(&(b.len() as u64).to_le_bytes()).and_then(|_| w.write_all(&b)).map_err(|e| self.err(e))
    }

    fn err(&self, e: std::io::Error) -> String {
        format!("spill file {}: {e}", self.path.display())
    }

    /// Reads the batches back in order, each to `f`; the file is removed.
    pub(crate) fn replay(mut self, f: &mut dyn FnMut(Range<usize>, Vec<QueryHits>) -> Result<(), String>)
                         -> Result<(), String> {
        let w = self.w.take().expect("spill file open");
        w.into_inner().map_err(|e| self.err(e.into_error()))?;
        let file = std::fs::File::open(&self.path).map_err(|e| self.err(e))?;
        // unlinked at once: the open handle reads on
        let _ = std::fs::remove_file(&self.path);
        let mut rd = BufReader::with_capacity(1 << 20, file);
        let mut len = [0u8; 8];
        let mut buf = Vec::new();
        loop {
            match rd.read_exact(&mut len) {
                Ok(()) => {}
                Err(e) if e.kind() == std::io::ErrorKind::UnexpectedEof => return Ok(()),
                Err(e) => return Err(self.err(e)),
            }
            buf.resize(u64::from_le_bytes(len) as usize, 0);
            rd.read_exact(&mut buf).map_err(|e| self.err(e))?;
            let (range, hits) = decode(&buf).ok_or_else(|| format!("spill file {}: corrupt", self.path.display()))?;
            f(range, hits)?;
        }
    }
}

impl Drop for SpillFile {
    fn drop(&mut self) {
        if self.w.is_some() {
            let _ = std::fs::remove_file(&self.path);
        }
    }
}

fn encode(b: &mut Vec<u8>, range: Range<usize>, hits: &[QueryHits]) {
    let u = |b: &mut Vec<u8>, x: u64| b.extend_from_slice(&x.to_le_bytes());
    let i = |b: &mut Vec<u8>, x: i32| b.extend_from_slice(&x.to_le_bytes());
    u(b, range.start as u64);
    u(b, range.end as u64);
    u(b, hits.len() as u64);
    for q in hits {
        u(b, q.record as u64);
        u(b, q.lists.len() as u64);
        for l in &q.lists {
            b.extend_from_slice(&l.oid.to_le_bytes());
            u(b, l.hsps.len() as u64);
            for h in &l.hsps {
                for x in [h.context, h.score, h.q_off, h.q_end, h.s_off, h.s_end, h.q_gs, h.s_gs, h.num_ident] {
                    i(b, x);
                }
                u(b, h.evalue.to_bits());
                u(b, h.bit_score.to_bits());
                match &h.edit {
                    None => b.push(0),
                    Some(e) => {
                        b.push(1);
                        u(b, e.len() as u64);
                        for &(op, n) in e {
                            b.push(op);
                            i(b, n);
                        }
                    }
                }
            }
        }
    }
}

fn decode(mut b: &[u8]) -> Option<(Range<usize>, Vec<QueryHits>)> {
    fn take<'a>(b: &mut &'a [u8], n: usize) -> Option<&'a [u8]> {
        if b.len() < n {
            return None;
        }
        let (x, r) = b.split_at(n);
        *b = r;
        Some(x)
    }
    let u = |b: &mut &[u8]| take(b, 8).map(|x| u64::from_le_bytes(x.try_into().unwrap()));
    let i = |b: &mut &[u8]| take(b, 4).map(|x| i32::from_le_bytes(x.try_into().unwrap()));
    let b = &mut b;
    let range = u(b)? as usize..u(b)? as usize;
    let nq = u(b)? as usize;
    let mut hits = Vec::with_capacity(nq);
    for _ in 0..nq {
        let record = u(b)? as usize;
        let nl = u(b)? as usize;
        let mut lists = Vec::with_capacity(nl);
        for _ in 0..nl {
            let oid = u32::from_le_bytes(take(b, 4)?.try_into().unwrap());
            let nh = u(b)? as usize;
            let mut hsps = Vec::with_capacity(nh);
            for _ in 0..nh {
                let mut v = [0i32; 9];
                for x in &mut v {
                    *x = i(b)?;
                }
                let evalue = f64::from_bits(u(b)?);
                let bit_score = f64::from_bits(u(b)?);
                let edit = match take(b, 1)?[0] {
                    0 => None,
                    _ => {
                        let n = u(b)? as usize;
                        let mut e = Vec::with_capacity(n);
                        for _ in 0..n {
                            let op = take(b, 1)?[0];
                            e.push((op, i(b)?));
                        }
                        Some(e)
                    }
                };
                let [context, score, q_off, q_end, s_off, s_end, q_gs, s_gs, num_ident] = v;
                hsps.push(TbHsp { context, score, q_off, q_end, s_off, s_end, q_gs, s_gs, num_ident, edit, evalue, bit_score });
            }
            lists.push(HitList { oid, hsps });
        }
        hits.push(QueryHits { record, lists });
    }
    b.is_empty().then_some((range, hits))
}

#[cfg(test)]
mod tests {
    use super::*;

    fn hsp(k: i32, edit: Option<Vec<(u8, i32)>>) -> TbHsp {
        TbHsp { context: k & 1, score: 10 * k, q_off: k, q_end: k + 30, s_off: 7 * k, s_end: 7 * k + 31, q_gs: k + 3,
                s_gs: 7 * k + 3, num_ident: 28, edit, evalue: 1e-30 * k as f64, bit_score: 55.5 + k as f64 }
    }

    fn eq(a: &[QueryHits], b: &[QueryHits]) -> bool {
        a.len() == b.len()
            && a.iter().zip(b).all(|(x, y)| {
                x.record == y.record
                    && x.lists.len() == y.lists.len()
                    && x.lists.iter().zip(&y.lists).all(|(l, m)| {
                        l.oid == m.oid
                            && l.hsps.len() == m.hsps.len()
                            && l.hsps.iter().zip(&m.hsps).all(|(h, g)| {
                                (h.context, h.score, h.q_off, h.q_end, h.s_off, h.s_end, h.q_gs, h.s_gs, h.num_ident)
                                    == (g.context, g.score, g.q_off, g.q_end, g.s_off, g.s_end, g.q_gs, g.s_gs, g.num_ident)
                                    && h.edit == g.edit
                                    && h.evalue.to_bits() == g.evalue.to_bits()
                                    && h.bit_score.to_bits() == g.bit_score.to_bits()
                            })
                    })
            })
    }

    #[test]
    fn spilled_batches_read_back_exactly_and_the_file_goes() {
        let dir = std::env::temp_dir();
        let s = Spill { dir: dir.clone(), bytes: 0 };
        let batches: Vec<(Range<usize>, Vec<QueryHits>)> = (0..3)
            .map(|b| {
                let hits = (0..b + 1)
                    .map(|q| QueryHits {
                        record: 10 * b + q,
                        lists: (0..q + 1)
                            .map(|l| HitList {
                                oid: (100 * l + q) as u32,
                                hsps: (0..3).map(|k| hsp(k, (k != 1).then(|| vec![(0u8, 12), (1, 2), (0, 16 + k)]))).collect(),
                            })
                            .collect(),
                    })
                    .collect();
                (10 * b..10 * b + 5, hits)
            })
            .collect();
        let mut f = SpillFile::create(&s).unwrap();
        let path = f.path.clone();
        for (r, h) in &batches {
            f.push(r.clone(), h).unwrap();
        }
        let mut back = Vec::new();
        f.replay(&mut |r, h| {
            back.push((r, h));
            Ok(())
        })
        .unwrap();
        assert!(!path.exists());
        assert_eq!(back.len(), batches.len());
        for ((r, h), (r2, h2)) in batches.iter().zip(&back) {
            assert_eq!(r, r2);
            assert!(eq(h, h2));
        }
        // dropped unread: removed too
        let f = SpillFile::create(&s).unwrap();
        let path = f.path.clone();
        drop(f);
        assert!(!path.exists());
    }
}
