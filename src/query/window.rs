//! `-query` read in windows: the records of a run arrive in contiguous
//! windows ([`QueryReader`]), so a run holds a window of records at a time
//! instead of the whole file. A [`QueryWindow`] is indexed by the records'
//! run-wide indices (record `n` at index `n - 1`), so everything downstream
//! (the parts, the sinks, the store's order index) keeps global indices.

use std::ops::{Index, Range};

use crate::query::layer::{QueryRecord, cut};
use crate::{db::subjects, seq::fasta};

/// A contiguous run of a query file's records, indexed by their run-wide
/// index (`recs[i]` is record `i + 1`).
pub struct QueryWindow {
    base: usize,
    recs: Vec<QueryRecord>,
    /// `-parse_deflines`: each record's ids, numbered in file order over
    /// the run ([`crate::output::tabular::IdState`])
    ids: Option<Vec<crate::output::tabular::QueryIds>>,
}

impl QueryWindow {
    /// Records `base..base + recs.len()`.
    pub fn new(base: usize, recs: Vec<QueryRecord>) -> Self {
        debug_assert!(recs.iter().enumerate().all(|(i, r)| r.n == base + i + 1));
        QueryWindow { base, recs, ids: None }
    }

    /// The first record's index.
    pub fn start(&self) -> usize {
        self.base
    }

    /// One past the last record's index.
    pub fn end(&self) -> usize {
        self.base + self.recs.len()
    }

    /// The records' indices.
    pub fn range(&self) -> Range<usize> {
        self.start()..self.end()
    }

    /// The records, in order.
    pub fn records(&self) -> &[QueryRecord] {
        &self.recs
    }

    pub fn iter(&self) -> std::slice::Iter<'_, QueryRecord> {
        self.recs.iter()
    }

    pub fn into_records(self) -> Vec<QueryRecord> {
        self.recs
    }

    /// `-parse_deflines` ids of the records (set by the run before the
    /// window is searched).
    pub fn parsed_ids(&self) -> Option<&[crate::output::tabular::QueryIds]> {
        self.ids.as_deref()
    }

    pub(crate) fn set_ids(&mut self, ids: Vec<crate::output::tabular::QueryIds>) {
        debug_assert_eq!(ids.len(), self.recs.len());
        self.ids = Some(ids);
    }

    /// Appends the next window's records (`next` starts where this ends).
    pub(crate) fn append(&mut self, next: QueryWindow) {
        assert_eq!(next.base, self.end(), "windows append in order");
        self.recs.extend(next.recs);
        match (&mut self.ids, next.ids) {
            (Some(a), Some(b)) => a.extend(b),
            (None, None) => {}
            _ => panic!("windows with and without ids"),
        }
    }
}

impl Index<usize> for QueryWindow {
    type Output = QueryRecord;
    fn index(&self, i: usize) -> &QueryRecord {
        &self.recs[i - self.base]
    }
}

impl Index<Range<usize>> for QueryWindow {
    type Output = [QueryRecord];
    fn index(&self, r: Range<usize>) -> &[QueryRecord] {
        &self.recs[r.start - self.base..r.end - self.base]
    }
}

/// The weight a record adds to a window: its residues and title bytes (and
/// one, so empty records count).
pub fn weight(r: &QueryRecord) -> usize {
    r.residues.len() + r.title.len() + 1
}

/// Reads `-query` one record at a time with the reader of the program
/// (blastn's NCBI FASTA rules, or RMBlast's), applying `-query_loc`; the
/// records and their numbering are [`crate::cli::frontend::read_for`]'s.
pub struct QueryReader {
    src: Src,
    loc: Option<crate::query::Range>,
    /// records read so far
    n: usize,
    /// the next record, read ahead (to know whether the input ends)
    peeked: Option<QueryRecord>,
}

enum Src {
    Ncbi { raw: fasta::RawStream, nucl: subjects::NuclReader, done: bool },
    Rmblast { r: Box<dyn std::io::BufRead + Send>, cur: Option<QueryRecord>, line: Vec<u8>, done: bool },
}

impl QueryReader {
    /// Opens `path` (`-`: standard input); `rmblast`: RMBlast's reader.
    pub fn open(path: &str, rmblast: bool, loc: Option<crate::query::Range>) -> Result<Self, String> {
        let src = if rmblast {
            let r: Box<dyn std::io::BufRead + Send> = if path == "-" {
                Box::new(std::io::BufReader::with_capacity(1 << 16, std::io::stdin()))
            } else {
                let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
                Box::new(std::io::BufReader::with_capacity(1 << 16, f))
            };
            Src::Rmblast { r, cur: None, line: Vec::new(), done: false }
        } else {
            Src::Ncbi { raw: fasta::RawStream::open(path)?, nucl: subjects::NuclReader::default(), done: false }
        };
        Ok(QueryReader { src, loc, n: 0, peeked: None })
    }

    /// Reads `src` (`what`: its name in messages); `rmblast`: RMBlast's
    /// reader. Its first record is record `first + 1`.
    pub fn from_reader(src: Box<dyn std::io::Read + Send>, what: &str, rmblast: bool, loc: Option<crate::query::Range>,
                       first: usize) -> Result<Self, String> {
        let src = if rmblast {
            Src::Rmblast { r: Box::new(std::io::BufReader::with_capacity(1 << 16, src)), cur: None, line: Vec::new(),
                           done: false }
        } else {
            Src::Ncbi { raw: fasta::RawStream::from_reader(src, what)?, nucl: subjects::NuclReader::default(), done: false }
        };
        Ok(QueryReader { src, loc, n: first, peeked: None })
    }

    /// The next record, or `None` at the end.
    pub fn next_record(&mut self) -> Result<Option<QueryRecord>, String> {
        if let Some(r) = self.peeked.take() {
            return Ok(Some(r));
        }
        self.read_one()
    }

    /// Whether every record has been read.
    pub fn at_end(&mut self) -> Result<bool, String> {
        if self.peeked.is_none() {
            self.peeked = self.read_one()?;
        }
        Ok(self.peeked.is_none())
    }

    /// The next window: records until their [`weight`] reaches `min`
    /// (at least one), or `None` at the end.
    pub fn window(&mut self, min: usize) -> Result<Option<QueryWindow>, String> {
        let base = self.n - usize::from(self.peeked.is_some());
        let (mut recs, mut w) = (Vec::new(), 0usize);
        while w < min.max(1) {
            let Some(r) = self.next_record()? else { break };
            w += weight(&r);
            recs.push(r);
        }
        Ok((!recs.is_empty()).then(|| QueryWindow::new(base, recs)))
    }

    fn read_one(&mut self) -> Result<Option<QueryRecord>, String> {
        let rec = match &mut self.src {
            Src::Ncbi { raw, nucl, done } => loop {
                if *done {
                    break None;
                }
                // straight from the parser's buffer into the record (the
                // warnings, which a query's reader drops, not made)
                match raw.next_with(|id, seq| nucl.push_parts(id, fasta::lines(seq), seq.len(), None)) {
                    Some(x) => {
                        if let Some(r) = x?? {
                            break Some((r.defline, r.residues, r.masks));
                        }
                    }
                    None => {
                        *done = true;
                        break nucl.finish().map(|r| (r.defline, r.residues, r.masks));
                    }
                }
            },
            Src::Rmblast { r, cur, line, done } => loop {
                if *done {
                    break None;
                }
                line.clear();
                let got = r.read_until(b'\n', line).map_err(|e| e.to_string())?;
                if got == 0 {
                    *done = true;
                    break cur.take().map(|q| (q.title, q.residues, q.lcase));
                }
                let l = line.strip_suffix(b"\n").unwrap_or(line);
                let l = l.strip_suffix(b"\r").unwrap_or(l);
                if let Some(t) = l.strip_prefix(b">") {
                    let fresh = QueryRecord { n: 0, title: t.to_vec(), residues: Vec::new(), lcase: Vec::new(), range: None };
                    if let Some(q) = cur.replace(fresh) {
                        break Some((q.title, q.residues, q.lcase));
                    }
                    continue;
                }
                if let Some(q) = cur.as_mut() {
                    crate::query::layer::rmblast_line(q, l);
                }
            },
        };
        Ok(rec.map(|(title, residues, lcase)| {
            self.n += 1;
            QueryRecord { n: self.n, range: cut(residues.len(), self.loc), title, residues, lcase }
        }))
    }
}

#[cfg(test)]
mod tests {
    use super::*;

    fn same(a: &QueryRecord, b: &QueryRecord) -> bool {
        (a.n, &a.title, &a.residues, &a.lcase, &a.range) == (b.n, &b.title, &b.residues, &b.lcase, &b.range)
    }

    /// Windows of every size give the whole-file readers' records.
    #[test]
    fn windows_read_as_the_whole_file() {
        let text: &[u8] = b">a t\nACgt\nnN-X1;zz\nAC\n>?5\nGG\n>\n>b\r\nacgtACGTNNnn\r\n!x\nTT\n>c d\n\n>e\nRYKM\nuu\n";
        let loc = Some(crate::query::Range { from: 2, to: 5 });
        for rmblast in [false, true] {
            for loc in [None, loc] {
                let want = if rmblast {
                    crate::query::layer::read_bytes_rmblast(text, loc)
                } else {
                    crate::query::layer::read_bytes(text, loc).unwrap().0
                };
                for size in [1, 3, 10, 1000] {
                    let mut rd = QueryReader::from_reader(Box::new(std::io::Cursor::new(text.to_vec())), "t", rmblast, loc, 0)
                        .unwrap();
                    let mut got = Vec::new();
                    while let Some(w) = rd.window(size).unwrap() {
                        assert_eq!(w.start(), got.len());
                        got.extend(w.into_records());
                    }
                    assert!(rd.at_end().unwrap());
                    assert_eq!(got.len(), want.len(), "rmblast {rmblast} size {size}");
                    assert!(got.iter().zip(&want).all(|(a, b)| same(a, b)), "rmblast {rmblast} size {size}");
                }
            }
        }
        // a malformed first data line: the whole-file reader's message
        let bad: &[u8] = b">a\n%%%%%\n";
        let want = crate::query::layer::read_bytes(bad, None).unwrap_err();
        let mut rd = QueryReader::from_reader(Box::new(std::io::Cursor::new(bad.to_vec())), "t", false, None, 0).unwrap();
        assert_eq!(rd.window(10).err(), Some(want));
    }
}
