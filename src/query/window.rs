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

/// A query record borrowed from a library caller ([`crate::rmblastn::search`]):
/// its defline (the text after `>`, no line end) and its residues as a
/// FASTA file's sequence lines hold them, in one slice (line breaks don't
/// matter to the reader). Read with RMBlast's rules, as a query file is.
#[derive(Clone, Copy, Debug)]
pub struct QueryRef<'a> {
    pub title: &'a [u8],
    pub residues: &'a [u8],
}

/// What a library caller's record source yields ([`crate::rmblastn::search`]).
#[derive(Clone, Debug)]
pub enum Query<'a> {
    /// a record in the caller's memory
    Ref(QueryRef<'a>),
    /// a record handed over (a caller whose sequences live elsewhere, e.g.
    /// on other threads, for no longer than the hand-off)
    Owned { title: Vec<u8>, residues: Vec<u8> },
    /// no more records for now: the window in progress is cut here and
    /// searched instead of waiting to fill (a caller feeding the search as
    /// its own work allows, e.g. batches that wait on this search's hits).
    /// Never changes a record's hits, only how windows are cut.
    Flush,
}

impl<'a> From<QueryRef<'a>> for Query<'a> {
    fn from(q: QueryRef<'a>) -> Self {
        Query::Ref(q)
    }
}

/// One step of a [`SourceReader`].
enum Pulled {
    Rec(QueryRecord),
    Flush,
    End,
}

/// Windows of query records from a caller's iterator of [`QueryRef`]s
/// (RMBlast's reader rules, `-query_loc` applied), numbered in the order
/// given. Each window's records are owned copies, freed with the window;
/// nothing else of the caller's data is copied. The iterator may block
/// until the caller has the next record.
pub(crate) struct SourceReader<'a> {
    it: Box<dyn Iterator<Item = Query<'a>> + Send + 'a>,
    loc: Option<crate::query::Range>,
    /// records made so far
    n: usize,
    peeked: Option<QueryRecord>,
    /// the last window ended on a flush: until the next record, asking
    /// for more would wait on the caller (who may be waiting on this
    /// search)
    pub(crate) flushed: bool,
}

impl<'a> SourceReader<'a> {
    pub(crate) fn new(it: Box<dyn Iterator<Item = Query<'a>> + Send + 'a>, loc: Option<crate::query::Range>)
                      -> Self {
        SourceReader { it, loc, n: 0, peeked: None, flushed: false }
    }

    fn pull(&mut self) -> Pulled {
        if let Some(r) = self.peeked.take() {
            return Pulled::Rec(r);
        }
        let (title, residues): (Vec<u8>, &[u8]);
        let owned;
        match self.it.next() {
            None => return Pulled::End,
            Some(Query::Flush) => return Pulled::Flush,
            Some(Query::Ref(q)) => {
                title = q.title.to_vec();
                residues = q.residues;
            }
            Some(Query::Owned { title: t, residues: r }) => {
                owned = r;
                title = t;
                residues = &owned;
            }
        }
        self.n += 1;
        let mut r = QueryRecord { n: self.n, title, residues: Vec::with_capacity(residues.len()), lcase: Vec::new(),
                                  range: None };
        crate::query::layer::rmblast_line(&mut r, residues);
        r.range = crate::query::layer::cut(r.residues.len(), self.loc);
        Pulled::Rec(r)
    }

    /// Whether the caller has no more records. After a flush the answer is
    /// "not known": false, without asking the caller again (it may be
    /// waiting on this search, and a source yields one flush per lull).
    pub(crate) fn at_end(&mut self) -> bool {
        if self.peeked.is_some() || self.flushed {
            return false;
        }
        match self.pull() {
            Pulled::Rec(r) => {
                self.peeked = Some(r);
                false
            }
            Pulled::Flush => false,
            Pulled::End => true,
        }
    }

    /// The next window: records until their [`weight`] reaches `min` or the
    /// caller flushes (at least one record), or `None` at the end.
    pub(crate) fn window(&mut self, min: usize) -> Option<QueryWindow> {
        let base = self.n - usize::from(self.peeked.is_some());
        let (mut recs, mut w) = (Vec::new(), 0usize);
        while w < min.max(1) {
            match self.pull() {
                Pulled::Rec(r) => {
                    self.flushed = false;
                    w += weight(&r);
                    recs.push(r);
                }
                Pulled::Flush if recs.is_empty() => {}
                Pulled::Flush => {
                    self.flushed = true;
                    break;
                }
                Pulled::End => break,
            }
        }
        (!recs.is_empty()).then(|| QueryWindow::new(base, recs))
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

/// A place to start reading a query file again: record `index`'s first
/// byte, the residues of the records before it, and (`-parse_deflines`)
/// the records without an id before it.
#[derive(Clone, Copy, Debug)]
pub struct Checkpoint {
    pub offset: u64,
    pub index: usize,
    pub cum: u128,
    pub anon: usize,
}

/// What [`prescan`] finds: the records, their residues, and a checkpoint
/// every `every` records (the first at record 0).
pub struct Prescan {
    pub records: usize,
    pub total: u128,
    pub checks: Vec<Checkpoint>,
}

/// Whether `path` can be read again from a checkpoint: a regular,
/// uncompressed FASTA/FASTQ file (offsets of a compressed file are into
/// its decompressed stream; standard input reads once).
pub fn seekable(path: &str) -> bool {
    use std::io::Read;
    if path == "-" || !std::fs::metadata(path).map(|m| m.is_file()).unwrap_or(false) {
        return false;
    }
    let mut b = [0u8; 1];
    std::fs::File::open(path).and_then(|mut f| f.read_exact(&mut b)).is_ok() && matches!(b[0], b'>' | b'@')
}

/// Reads a [`seekable`] query file once with blastn's reader (the records,
/// their errors, and `-parse_deflines`' checks of every id: `ids`),
/// keeping only a [`Checkpoint`] every `every` records (32 bytes each).
pub fn prescan(path: &str, ids: Option<&mut crate::output::tabular::IdState>, every: usize)
               -> Result<Prescan, String> {
    collect(Starts::open(path, false, ids)?, every)
}

/// [`prescan`] with RMBlast's reader (`read_bytes_rmblast`: a record
/// starts at each `>` line, and every non-white-space character of its
/// other lines is a residue). Any regular file can be read again from a
/// checkpoint (the reader takes the bytes as they are).
pub fn prescan_rmblast(path: &str, ids: Option<&mut crate::output::tabular::IdState>, every: usize)
                       -> Result<Prescan, String> {
    collect(Starts::open(path, true, ids)?, every)
}

fn collect(mut s: Starts, every: usize) -> Result<Prescan, String> {
    let mut checks = Vec::new();
    while let Some(c) = s.next_start()? {
        if c.index % every.max(1) == 0 {
            checks.push(c);
        }
    }
    let (records, total) = s.done();
    Ok(Prescan { records, total, checks })
}

/// A query file's record starts, read once in order (blastn's reader, or
/// RMBlast's), each as a [`Checkpoint`] to read again from; the records
/// read with their errors, and `-parse_deflines`' checks of every id
/// (`ids`). [`prescan`] keeps some; `engine::procs` cuts the file into
/// units at them as it goes.
pub struct Starts<'i> {
    src: StartSrc,
    ids: Option<&'i mut crate::output::tabular::IdState>,
    /// records done and their residues
    done: usize,
    cum: u128,
    /// records started
    started: usize,
}

enum StartSrc {
    Ncbi { raw: fasta::RawStream, nucl: subjects::NuclReader, end: bool },
    /// RMBlast's: the reader, the offset read to, the line buffer, and the
    /// record being read (its title and residues)
    Rmblast { rd: Box<dyn std::io::BufRead + Send>, off: u64, line: Vec<u8>, cur: Option<(Vec<u8>, usize)>, end: bool },
}

impl<'i> Starts<'i> {
    /// Opens `path` (`rmblast`: RMBlast's reader, else blastn's).
    pub fn open(path: &str, rmblast: bool, ids: Option<&'i mut crate::output::tabular::IdState>)
                -> Result<Self, String> {
        let src = if rmblast {
            let f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
            StartSrc::Rmblast { rd: Box::new(std::io::BufReader::with_capacity(1 << 16, f)), off: 0, line: Vec::new(),
                                cur: None, end: false }
        } else {
            StartSrc::Ncbi { raw: fasta::RawStream::open(path)?, nucl: subjects::NuclReader::default(), end: false }
        };
        Ok(Starts { src, ids, done: 0, cum: 0, started: 0 })
    }

    /// The records read and their residues (all of them once
    /// [`Self::next_start`] gave `None`).
    pub fn done(&self) -> (usize, u128) {
        (self.done, self.cum)
    }

    fn finish(&mut self, title: Vec<u8>, len: usize) -> Result<(), String> {
        self.done += 1;
        self.cum += len as u128;
        if let Some(st) = self.ids.as_deref_mut() {
            let rec = QueryRecord { n: self.done, title, residues: Vec::new(), lcase: Vec::new(), range: None };
            st.parse(std::slice::from_ref(&rec))?;
        }
        Ok(())
    }

    fn check(&mut self, offset: u64) -> Checkpoint {
        let anon = self.ids.as_deref().map_or(0, |s| s.anon());
        let c = Checkpoint { offset, index: self.started, cum: self.cum, anon };
        self.started += 1;
        c
    }

    /// The next record's start (the records before it read), or `None`
    /// at the end (every record read).
    pub fn next_start(&mut self) -> Result<Option<Checkpoint>, String> {
        use std::io::BufRead;
        loop {
            match &mut self.src {
                StartSrc::Ncbi { raw, nucl, end } => {
                    if *end {
                        return Ok(None);
                    }
                    let got = raw.next_at(|at, id, seq| {
                        let starts = nucl.starts_record(id);
                        (at, starts, nucl.push_parts(id, fasta::lines(seq), 0, None))
                    });
                    let Some(got) = got else {
                        *end = true;
                        if let Some(r) = nucl.finish() {
                            self.finish(r.defline, r.residues.len())?;
                        }
                        return Ok(None);
                    };
                    let (at, starts, out) = got?;
                    if let Some(r) = out? {
                        self.finish(r.defline, r.residues.len())?;
                    }
                    if starts {
                        return Ok(Some(self.check(at)));
                    }
                }
                StartSrc::Rmblast { rd, off, line, cur, end } => {
                    if *end {
                        return Ok(None);
                    }
                    line.clear();
                    let got = rd.read_until(b'\n', line).map_err(|e| e.to_string())?;
                    if got == 0 {
                        *end = true;
                        if let Some((t, len)) = cur.take() {
                            self.finish(t, len)?;
                        }
                        return Ok(None);
                    }
                    let at = *off;
                    *off += got as u64;
                    let l = line.strip_suffix(b"\n").unwrap_or(line);
                    let l = l.strip_suffix(b"\r").unwrap_or(l);
                    if let Some(t) = l.strip_prefix(b">") {
                        let prev = cur.replace((t.to_vec(), 0));
                        if let Some((t0, len)) = prev {
                            self.finish(t0, len)?;
                        }
                        return Ok(Some(self.check(at)));
                    }
                    if let Some((_, len)) = cur.as_mut() {
                        *len += l.iter().filter(|c| !c.is_ascii_whitespace()).count();
                    }
                }
            }
        }
    }
}

impl QueryReader {
    /// Reads `path` from checkpoint `c` (`rmblast`: RMBlast's reader, else
    /// blastn's).
    pub fn open_at(path: &str, c: &Checkpoint, rmblast: bool, loc: Option<crate::query::Range>) -> Result<Self, String> {
        use std::io::Seek;
        let mut f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
        f.seek(std::io::SeekFrom::Start(c.offset)).map_err(|e| format!("{path}: {e}"))?;
        QueryReader::from_reader(Box::new(f), path, rmblast, loc, c.index)
    }

    /// Reads `len` bytes of `path` from checkpoint `c` (`None`: to the
    /// end): a unit of a file cut at record starts ([`Starts`]).
    pub fn open_range(path: &str, c: &Checkpoint, len: Option<u64>, rmblast: bool, loc: Option<crate::query::Range>)
                      -> Result<Self, String> {
        use std::io::{Read, Seek};
        let mut f = std::fs::File::open(path).map_err(|e| format!("{path}: {e}"))?;
        f.seek(std::io::SeekFrom::Start(c.offset)).map_err(|e| format!("{path}: {e}"))?;
        let src: Box<dyn Read + Send> = match len {
            Some(n) => Box::new(f.take(n)),
            None => Box::new(f),
        };
        QueryReader::from_reader(src, path, rmblast, loc, c.index)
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
        // reading again from every checkpoint gives the same records
        let dir = std::path::PathBuf::from(env!("CARGO_MANIFEST_DIR")).join("target");
        let _ = std::fs::create_dir_all(&dir);
        let path = dir.join(format!("window_test.{}.fa", std::process::id()));
        std::fs::write(&path, text).unwrap();
        let p = path.to_str().unwrap();
        assert!(seekable(p));
        let want = crate::query::layer::read_bytes(text, None).unwrap().0;
        let pre = prescan(p, None, 2).unwrap();
        assert_eq!(pre.records, want.len());
        assert_eq!(pre.total, want.iter().map(|r| r.residues.len() as u128).sum::<u128>());
        assert_eq!(pre.checks.len(), want.len().div_ceil(2));
        for c in &pre.checks {
            let mut rd = QueryReader::open_at(p, c, false, None).unwrap();
            let got: Vec<QueryRecord> = std::iter::from_fn(|| rd.next_record().unwrap()).collect();
            assert_eq!(c.cum, want[..c.index].iter().map(|r| r.residues.len() as u128).sum::<u128>());
            assert!(got.iter().zip(&want[c.index..]).all(|(a, b)| same(a, b)) && got.len() == want.len() - c.index);
        }
        // RMBlast's reader likewise
        let want = crate::query::layer::read_bytes_rmblast(text, None);
        let pre = prescan_rmblast(p, None, 2).unwrap();
        assert_eq!(pre.records, want.len());
        assert_eq!(pre.total, want.iter().map(|r| r.residues.len() as u128).sum::<u128>());
        for c in &pre.checks {
            let mut rd = QueryReader::open_at(p, c, true, None).unwrap();
            let got: Vec<QueryRecord> = std::iter::from_fn(|| rd.next_record().unwrap()).collect();
            assert_eq!(c.cum, want[..c.index].iter().map(|r| r.residues.len() as u128).sum::<u128>());
            assert!(got.iter().zip(&want[c.index..]).all(|(a, b)| same(a, b)) && got.len() == want.len() - c.index);
        }
        let _ = std::fs::remove_file(&path);
        // a malformed first data line: the whole-file reader's message
        let bad: &[u8] = b">a\n%%%%%\n";
        let want = crate::query::layer::read_bytes(bad, None).unwrap_err();
        let mut rd = QueryReader::from_reader(Box::new(std::io::Cursor::new(bad.to_vec())), "t", false, None, 0).unwrap();
        assert_eq!(rd.window(10).err(), Some(want));
    }
}

#[cfg(test)]
mod source_tests {
    use super::*;

    /// A caller's records read as RMBlast reads the same FASTA text: titles,
    /// residues (U, IUPAC, anything else N), lower-case runs, `-query_loc`,
    /// numbering, and windows cut by weight.
    #[test]
    fn source_reader_matches_the_fasta_reader() {
        let recs: Vec<(&[u8], &[u8])> = vec![
            (b"chr1:1-60 some words", b"ACGTacgtNNxx*UuRYKMswbdhv-ACGT"),
            (b"chr1:41-100", b""),
            (b"two", b"acgtACGTacgt"),
            (b"3", b"TTTTTTTTTTTTTTTTTTTTTTTTTTTTTT"),
        ];
        let mut fasta = Vec::new();
        for (t, r) in &recs {
            fasta.push(b'>');
            fasta.extend_from_slice(t);
            fasta.push(b'\n');
            for l in r.chunks(7) {
                fasta.extend_from_slice(l);
                fasta.push(b'\n');
            }
        }
        for loc in [None, Some(crate::query::Range { from: 2, to: 9 })] {
            let want = crate::query::layer::read_bytes_rmblast(&fasta, loc);
            for min in [1usize, 20, usize::MAX] {
                let it = recs.iter().map(|(t, r)| Query::from(QueryRef { title: t, residues: r }));
                let mut src = SourceReader::new(Box::new(it), loc);
                let mut got = Vec::new();
                assert!(!src.at_end());
                while let Some(w) = src.window(min) {
                    assert_eq!(w.start(), got.len());
                    got.extend(w.into_records());
                }
                assert!(src.at_end());
                assert_eq!(got.len(), want.len());
                for (g, w) in got.iter().zip(&want) {
                    assert_eq!((g.n, &g.title, &g.residues, &g.lcase, &g.range), (w.n, &w.title, &w.residues, &w.lcase, &w.range));
                }
            }
        }
    }

    /// Owned records read as borrowed ones; a flush cuts the window in
    /// progress (and is skipped before a window's first record); at_end
    /// answers a flush with "not at end" without waiting.
    #[test]
    fn owned_records_and_flush() {
        let recs: Vec<(Vec<u8>, Vec<u8>)> =
            (0..6).map(|i| (format!("r{i}").into_bytes(), b"ACGTacgtNN".repeat(i + 1))).collect();
        let items = |flush_after: &[usize]| -> Vec<Query<'static>> {
            let mut v = vec![Query::Flush];
            for (i, (t, r)) in recs.iter().enumerate() {
                v.push(Query::Owned { title: t.clone(), residues: r.clone() });
                if flush_after.contains(&i) {
                    v.push(Query::Flush);
                    v.push(Query::Flush);
                }
            }
            v
        };
        let want: Vec<QueryRecord> = {
            let it = recs.iter().map(|(t, r)| Query::from(QueryRef { title: t, residues: r }));
            let mut src = SourceReader::new(Box::new(it), None);
            src.window(usize::MAX).unwrap().into_records()
        };
        let mut src = SourceReader::new(Box::new(items(&[1, 4]).into_iter()), None);
        // the leading flush: "not at end", nothing consumed but the flush
        assert!(!src.at_end());
        let sizes: Vec<usize> = std::iter::from_fn(|| src.window(usize::MAX)).map(|w| w.records().len()).collect();
        assert_eq!(sizes, vec![2, 3, 1]);
        assert!(src.at_end());
        // after a window cut by a flush, at_end asks nothing of the caller:
        // a source that panics when asked again
        let mut once = vec![Query::Owned { title: b"a".to_vec(), residues: b"ACGT".to_vec() }, Query::Flush].into_iter();
        let it = std::iter::from_fn(move || Some(once.next().expect("asked again after a flush")));
        let mut src = SourceReader::new(Box::new(it), None);
        assert_eq!(src.window(usize::MAX).map(|w| w.records().len()), Some(1));
        assert!(!src.at_end());
        let mut src = SourceReader::new(Box::new(items(&[]).into_iter()), None);
        let got = src.window(usize::MAX).unwrap().into_records();
        assert_eq!(got.len(), want.len());
        for (g, w) in got.iter().zip(&want) {
            assert_eq!((g.n, &g.title, &g.residues, &g.lcase, &g.range), (w.n, &w.title, &w.residues, &w.lcase, &w.range));
        }
    }
}
